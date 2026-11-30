"""
Headless re-implementation of the PAWS pipeline (Freckelton et al. 2024, MNRAS 531, 4085;
https://github.com/alixviolet/PAWS, commit 8ec055c) for running without the Jupyter GUI.

Each stage mirrors the corresponding PAWS function call-for-call:
  prep  -> coadding.degrade_norm   (path for spectra that are already co-added)
  ew    -> pipeline.parameters_from_ew
  synth -> synth.merged_synthesis

Deliberate deviations from upstream PAWS (all exposed as options):
  * --ew-code defaults to 'spectrum' instead of 'width'. WIDTH9 ships only as a Linux binary, so
    on native Windows the curve-of-growth abundances are computed with SPECTRUM, which iSpec
    supports for EW analysis. Upstream PAWS likewise swaps WIDTH for MOOG on macOS.
  * The prepared spectrum is trimmed to [--wmin, --wmax] (default 420-680 nm, the range stated in
    BEBOP V Sec. 4.1). The upstream path for pre-coadded spectra does not trim.
  * --fix-mh fixes [M/H] at the EW value during synthesis, as BEBOP V Appendix A describes.
    Upstream synth.py leaves it free, and that is the default here too.

Options added for Nick's archival co-adds (all off by default, so earlier runs are unchanged):
  * --clean-coadd drops pixels that are not data before anything else: flux <= 0 ("no data"),
    non-finite, > 1.25 (spectra already normalised), runs of identical values (> 20 px), and
    noiseless smooth segments (> 50 px), e.g. the interpolated UVES red-arm CCD gap.
  * --fix-logg G holds log g at G in both the EW stage (free: teff, vmic) and synthesis (free:
    teff, mh, vsini). This matches Nick's pipeline and our ZASPE runs, which both fix log g to TIC.
  * --init-teff T starts the EW stage at T, and the synthesis too when the EW stage is skipped for
    fast rotators, instead of the spectral-type default.
  * --fix-teff T holds Teff at T in both stages, to test how much of a [Fe/H] difference comes from
    Teff alone. Free parameters then are vmic (EW) and [M/H] + vsini (synthesis).
  * --synth-maxiter N is the synthesis iteration cap (PAWS default 6). The log records niter and
    the cap, so collect_results.py can flag fits that hit it.

Usage:
  python paws_headless.py --ispec-dir C:/Users/blaze/ispec_win/iSpec_v20230804 \
      --spectrum ../combined_s1d_harps/combined_s1d_harps/J0500-46_combined.fits \
      --outdir runs/harps/J0500-46 --resolution 115000 --stages prep,ew,synth
"""
import argparse
import os
import sys
import time
import json

import numpy as np
import pandas as pd
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
MASK_DIR = os.path.join(HERE, "paws_masks")


def load_ispec(ispec_dir):
    sys.path.insert(0, os.path.abspath(ispec_dir))
    import ispec  # noqa: E402
    return ispec


def read_combined_fits(path):
    """Read the user's merged s1d files: 1-D primary HDU, linear wavelength in Angstrom."""
    with fits.open(path) as h:
        hdr = h[0].header
        flux = np.asarray(h[0].data, dtype=float)
    wave_A = hdr["CRVAL1"] + hdr["CDELT1"] * np.arange(flux.size)
    return wave_A, flux, hdr


def _flag_runs(cond, bad, run_len, pad=1):
    edges = np.flatnonzero(np.diff(np.concatenate([[0], cond.astype(int), [0]])))
    for a, b in zip(edges[::2], edges[1::2]):
        if b - a > run_len:
            bad[max(a - pad, 0):min(b + pad, bad.size)] = True


def coadd_bad_mask(flux, clip=1.25, run_len=20, smooth_len=50, smooth_tol=1e-5):
    """Pixels in a normalised co-add that are not data (same rules as the ZASPE adapter coadd_to_zaspe.py, not included here)."""
    bad = ~np.isfinite(flux) | (flux <= 0) | (flux > clip)
    f = np.where(np.isfinite(flux), flux, 0.0)
    _flag_runs(np.concatenate([[False], np.diff(f) == 0]), bad, run_len)
    d2 = np.abs(np.concatenate([[np.inf], f[2:] - 2 * f[1:-1] + f[:-2], [np.inf]]))
    _flag_runs(d2 < smooth_tol, bad, smooth_len, pad=2)
    return bad


# --------------------------------------------------------------------------- prep
def stage_prep(ispec, ispec_dir, spec_path, outdir, resolution, wmin, wmax, clean_coadd=False):
    if spec_path.endswith((".txt", ".txt.gz")):  # iSpec-format spectrum (nm), e.g. the NARVAL Sun sanity test
        s = ispec.read_spectrum(spec_path)
        wave, flux, hdr = np.asarray(s["waveobs"], float), np.asarray(s["flux"], float), {}
    else:
        wave_A, flux, hdr = read_combined_fits(spec_path)
        wave = wave_A / 10.0  # PAWS 'Angstroms' unit option -> nm
    n_coadd_bad = 0
    if clean_coadd:
        cb = coadd_bad_mask(flux)
        n_coadd_bad = int((cb & (wave >= wmin) & (wave <= wmax)).sum())
        flux = np.where(cb, np.nan, flux)  # NaN -> dropped by the isfinite test below
    good = np.isfinite(flux) & (wave >= wmin) & (wave <= wmax)
    # The user's HARPS co-adds fill the CCD gap (~530.4-533.7 nm) with flux == 1.0 (real counts ~1e4).
    # Left in, it wrecks the spline continuum over ~525-540 nm and dominates the synthesis chi^2.
    filler = (flux <= 0) | np.isclose(flux, 1.0, rtol=0, atol=1e-6)
    if filler.any() and np.nanmedian(flux[good]) > 100:  # only for count-scaled spectra
        pad = np.convolve(filler.astype(float), np.ones(201), mode="same") > 0  # +-100 px margin
        good &= ~pad
    n_filler_removed = int((~good & np.isfinite(flux) & (wave >= wmin) & (wave <= wmax)).sum())
    wave, flux = wave[good], flux[good]
    cor_spectrum = ispec.create_spectrum_structure(wave, flux)

    snr = ispec.estimate_snr(cor_spectrum["flux"], num_points=20)
    cor_spectrum["err"] = cor_spectrum["flux"] / snr

    template = ispec.read_spectrum(ispec_dir + "/input/spectra/templates/NARVAL.Sun.370_1048nm/template.txt.gz")
    models, ccf = ispec.cross_correlate_with_template(cor_spectrum, template,
                                                      lower_velocity_limit=-1000, upper_velocity_limit=1000,
                                                      velocity_step=1.0, fourier=False)
    rv = np.round(models[0].mu(), 2)
    rv_err = np.round(models[0].emu(), 2)
    cor_spectrum = ispec.correct_velocity(cor_spectrum, rv)

    star_continuum_model = ispec.fit_continuum(cor_spectrum, from_resolution=resolution,
                                               nknots=None, degree=2,
                                               median_wave_range=0.05, max_wave_range=1.0,
                                               model="Splines", order="median+max",
                                               automatic_strong_line_detection=True,
                                               strong_line_probability=0.5,
                                               use_errors_for_fitting=True)
    normalized = ispec.normalize_spectrum(cor_spectrum, star_continuum_model, consider_continuum_errors=False)
    # safety net: drop residual garbage (FGK absorption spectra should not exceed ~1.2 after normalisation)
    ok = np.isfinite(normalized["flux"]) & (normalized["flux"] < 1.5) & (normalized["flux"] > -0.1)
    n_clipped = int((~ok).sum())
    normalized = normalized[ok]
    ispec.write_spectrum(normalized, os.path.join(outdir, "prepared_1_.fits"))
    nfiles = sum(1 for k in hdr.keys() if k.startswith("FILE"))
    return {"snr": float(snr), "rv": float(rv), "rv_err": float(rv_err), "n_spectra_combined": nfiles,
            "n_filler_removed": n_filler_removed, "n_clipped_after_norm": n_clipped,
            "n_coadd_bad": n_coadd_bad, "n_pix": int(len(normalized)),
            "frac_above_1p05": float(np.mean(normalized["flux"] > 1.05))}


# --------------------------------------------------------------------------- shared
INITIAL = {  # PAWS spectral-type initial guesses (pipeline.py)
    "G2": dict(teff=5700, logg=4.0, MH=0.05, alpha=0.00),
    "K5": dict(teff=4440, logg=4.6, MH=0.5, alpha=0.00),
    "F3": dict(teff=6750, logg=4.2, MH=0.00, alpha=0.00),
}


def line_regions_for(ispec, ispec_dir, resolution, kind):
    # kind: 'ew' or 'synth'. Upstream PAWS builds the R<=50k filename from the RT code name
    # ('width' for EW, 'spectrum' for synthesis), but iSpec ships no 'spectrum_ew_*' file,
    # so the line selection is pinned to files that exist.
    if resolution <= 50000:
        fname = ("width_ew_ispec_good_for_params_all_extended.txt" if kind == "ew"
                 else "spectrum_synth_good_for_params_all_extended.txt")
        return ispec.read_line_regions(ispec_dir + "/input/regions/47000_GES/" + fname)
    elif resolution <= 90000:
        return ispec.read_line_regions(os.path.join(MASK_DIR, "SOPHIE", "solar_line_regions_all_ew.txt"))
    return ispec.read_line_regions(os.path.join(MASK_DIR, "HARPS", "solar_line_regions_all_ew_12.txt"))


# --------------------------------------------------------------------------- ew
def initial_guess(mask, init_teff=None, fix_logg=None):
    g = dict(INITIAL[mask])
    if init_teff:
        g["teff"] = float(init_teff)
    if fix_logg:
        g["logg"] = float(fix_logg)
    return g


def stage_ew(ispec, ispec_dir, outdir, resolution, mask, code, init_teff=None, fix_logg=None, fix_teff=None):
    if fix_teff:
        init_teff = fix_teff
    p = outdir
    spectrum = ispec.read_spectrum(p + "/prepared_1_.fits")
    template = ispec.read_spectrum(ispec_dir + "/input/spectra/templates/NARVAL.Sun.370_1048nm/template.txt.gz")
    models, ccf = ispec.cross_correlate_with_template(spectrum, template, lower_velocity_limit=-200,
                                                      upper_velocity_limit=200, velocity_step=1.0, fourier=False)
    fwhmm = models[0].sig() * (2 * np.sqrt(2 * np.log(2)))
    vsini_est = 0.662557 * fwhmm - 6.119825  # calibration from Freckelton et al. 2024
    info = {"ccf_fwhm": float(fwhmm), "vsini_est": float(vsini_est)}

    if vsini_est > 10:
        g = initial_guess(mask, init_teff, fix_logg)
        vmic = ispec.estimate_vmic(g["teff"], g["logg"], g["MH"])
        df = pd.DataFrame(zip(["teff", "logg", "MH", "alpha", "vmic"],
                              [g["teff"], g["logg"], g["MH"], g["alpha"], vmic]), columns=["Parameter", "Value"])
        df["Errors"] = [0, 0, 0, 0, 0]
        df.to_csv(p + "/params.csv", index=False)
        info["ew_skipped"] = True
        return info

    line_regions = line_regions_for(ispec, ispec_dir, resolution, "ew")
    line_regions = line_regions[np.logical_or(line_regions["element"] == "Fe 1", line_regions["element"] == "Fe 2")]
    smoothed = ispec.convolve_spectrum(spectrum, 2 * resolution)
    line_regions = ispec.adjust_linemasks(smoothed, line_regions, max_margin=0.5)
    star_continuum_model = ispec.fit_continuum(spectrum, fixed_value=1.0, model="Fixed value")
    linemasks = ispec.fit_lines(line_regions, spectrum, star_continuum_model, atomic_linelist=None,
                                max_atomic_wave_diff=0.005, check_derivatives=False, discard_gaussian=False,
                                smoothed_spectrum=None, discard_voigt=True, free_mu=True,
                                crossmatch_with_mu=False, closest_match=False)
    linemasks = linemasks[~(linemasks["wave_nm"] == 0)]
    flux_peak = spectrum["flux"][linemasks["peak"]]
    flux_base = spectrum["flux"][linemasks["base"]]
    flux_top = spectrum["flux"][linemasks["top"]]
    bad = np.logical_or(linemasks["wave_peak"] <= linemasks["wave_base"], linemasks["wave_peak"] >= linemasks["wave_top"])
    bad = np.logical_or(bad, flux_peak >= flux_base)
    bad = np.logical_or(bad, flux_peak >= flux_top)
    linemasks = linemasks[~bad]
    linemasks = linemasks[~(linemasks["ew"] == 0)]
    linemasks = linemasks[~(linemasks["telluric_wave_peak"] != 0)]

    g = initial_guess(mask, init_teff, fix_logg)
    initial_vmic = ispec.estimate_vmic(g["teff"], g["logg"], g["MH"])
    ew_free = ["teff", "vmic"] if fix_logg else ["teff", "logg", "vmic"]
    if fix_teff:
        ew_free.remove("teff")
    info["ew_free"] = ew_free
    modeled_layers_pack = ispec.load_modeled_layers_pack(ispec_dir + "/input/atmospheres/ATLAS9.Castelli/")
    solar_abundances = ispec.read_solar_abundances(ispec_dir + "/input/abundances/Grevesse.1998/stdatom.dat")

    efilter = np.logical_and(linemasks["ewr"] >= -6.0, linemasks["ewr"] <= -4.3)
    efilter &= linemasks["lower_state_eV"] <= 5.0
    efilter &= linemasks["lower_state_eV"] >= 0.5
    efilter &= linemasks["rms"] < 1.00
    efilter &= ~(spectrum["flux"][linemasks["peak"]] < 1.0e-10)
    efilter &= ~(linemasks["fwhm"] == 0)
    info["n_fe_lines"] = int(efilter.sum())

    results = ispec.model_spectrum_from_ew(linemasks[efilter], modeled_layers_pack, solar_abundances,
                                           g["teff"], g["logg"], g["MH"], g["alpha"], initial_vmic,
                                           free_params=ew_free, adjust_model_metalicity=True,
                                           max_iterations=15, enhance_abundances=True,
                                           outliers_detection="sigma_clipping", tmp_dir=None, code=code)
    params, errors, status, x_over_h, selected_x_over_h, fitted_lines_params, used_linemasks = results
    df = pd.DataFrame(list(params.items()), columns=["Parameter", "Value"])
    df["Errors"] = list(errors.values())
    df.to_csv(p + "/params.csv", index=False)
    pd.DataFrame(list(status.items())).to_csv(p + "/status.csv", index=False)
    pd.DataFrame(fitted_lines_params).to_csv(p + "/fitted_line_params.csv", index=False)
    pd.DataFrame(used_linemasks).to_csv(p + "/used_linemasks.csv", index=False)
    np.savetxt(p + "/x_over_h_ew.csv", x_over_h, delimiter=",")
    info["ew_skipped"] = False
    return info


# --------------------------------------------------------------------------- synth
def stage_synth(ispec, ispec_dir, outdir, resolution, wmin, wmax, fix_mh=False, tag="", fix_logg=None,
                fix_teff=None, max_iter=6):
    code = "spectrum"
    p = outdir
    spectrum = ispec.read_spectrum(p + "/prepared_1_.fits")
    ew_res = pd.read_csv(p + "/params.csv")
    initial_teff = float(fix_teff) if fix_teff else ew_res.loc[0]["Value"]
    initial_logg = float(fix_logg) if fix_logg else ew_res.loc[1]["Value"]
    initial_MH = min(ew_res.loc[2]["Value"], 0.5)
    initial_alpha = ew_res.loc[3]["Value"]
    initial_vmic = ew_res.loc[4]["Value"]
    initial_vmac = min(ispec.estimate_vmac(initial_teff, initial_logg, initial_MH), 50)

    atomic_linelist = ispec.read_atomic_linelist(ispec_dir + "/input/linelists/transitions/SPECTRUM.300_1100nm/atomic_lines.tsv",
                                                 wave_base=np.min(spectrum["waveobs"]), wave_top=np.max(spectrum["waveobs"]))
    atomic_linelist = atomic_linelist[atomic_linelist["theoretical_depth"] >= 0.01]
    isotopes = ispec.read_isotope_data(ispec_dir + "/input/isotopes/SPECTRUM.lst")
    modeled_layers_pack = ispec.load_modeled_layers_pack(ispec_dir + "/input/atmospheres/ATLAS9.Castelli/")
    solar_abundances = ispec.read_solar_abundances(ispec_dir + "/input/abundances/Grevesse.1998/stdatom.dat")
    free_params = ["vsini", "logg", "teff"] if fix_mh else ["vsini", "logg", "teff", "mh"]
    if fix_logg:
        free_params.remove("logg")
    if fix_teff:
        free_params.remove("teff")

    line_regions = line_regions_for(ispec, ispec_dir, resolution, "synth")
    line_regions = ispec.adjust_linemasks(spectrum, line_regions, max_margin=0.5)
    segments = ispec.create_segments_around_lines(line_regions, margin=0.25)
    star_continuum_model = ispec.fit_continuum(spectrum, fixed_value=1.0, model="Fixed value")

    obs_spec, modeled_synth_spectrum, params, errors, abundances_found, loggf_found, status, stats_linemasks = \
        ispec.model_spectrum(spectrum, star_continuum_model, modeled_layers_pack, atomic_linelist, isotopes,
                             solar_abundances, None, None, initial_teff, initial_logg, initial_MH, initial_alpha,
                             initial_vmic, initial_vmac, 2, 0.6, resolution, 0, free_params,
                             segments=segments, linemasks=line_regions, enhance_abundances=True, use_errors=True,
                             vmic_from_empirical_relation=True, vmac_from_empirical_relation=True,
                             max_iterations=max_iter, tmp_dir=None, code=code,
                             # iSpec default is 1800 s per synthesis; on timeout it silently returns an
                             # all-zero model, which corrupts the fit. Generous limit for busy machines.
                             timeout=7200)
    errs = list(errors.values())
    errs[0] = np.sqrt(errs[0] ** 2 + 100 ** 2)  # +100 K in quadrature (PAWS)
    df = pd.DataFrame(list(params.items()), columns=["Parameter", "Value"])
    df["Errors"] = errs
    df.to_csv(p + f"/params_synth_pipeline{tag}.csv", index=False)
    pd.DataFrame(list(status.items())).to_csv(p + f"/status_synth_pipeline{tag}.csv", index=False)
    wavelengths = np.arange(wmin, wmax, 0.001)
    resampled = ispec.resample_spectrum(modeled_synth_spectrum, wavelengths, method="linear", zero_edges=True)
    ispec.write_spectrum(resampled, p + f"/synthesised_spectrum_pipeline{tag}.fits")
    return {"rms": float(status.get("rms", np.nan)), "niter": int(status.get("niter", -1)),
            "max_iter": int(max_iter), "free_params": free_params}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ispec-dir", required=True)
    ap.add_argument("--spectrum", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--resolution", type=float, required=True)
    ap.add_argument("--wmin", type=float, default=420.0)
    ap.add_argument("--wmax", type=float, default=680.0)
    ap.add_argument("--mask", default="G2", choices=list(INITIAL))
    ap.add_argument("--ew-code", default="spectrum")
    ap.add_argument("--stages", default="prep,ew,synth")
    ap.add_argument("--fix-mh", action="store_true")
    ap.add_argument("--clean-coadd", action="store_true",
                    help="drop non-data pixels of normalised co-adds (flux<=0, filler runs, smooth gap fills)")
    ap.add_argument("--fix-logg", type=float, default=None, help="hold log g at this value (EW + synthesis)")
    ap.add_argument("--init-teff", type=float, default=None, help="initial Teff instead of the --mask default")
    ap.add_argument("--fix-teff", type=float, default=None, help="hold Teff at this value (EW + synthesis)")
    ap.add_argument("--synth-maxiter", type=int, default=6, help="synthesis iteration cap (PAWS default 6)")
    a = ap.parse_args()
    if a.fix_logg is not None and a.fix_logg <= 0:  # task lists use -1 for "no prior"
        a.fix_logg = None

    ispec_dir = a.ispec_dir.rstrip("/\\") + "/"
    os.makedirs(a.outdir, exist_ok=True)
    ispec = load_ispec(ispec_dir)
    log_path = os.path.join(a.outdir, "run_log.json")
    log = json.load(open(log_path)) if os.path.exists(log_path) else {}
    log.update({"spectrum": os.path.abspath(a.spectrum), "resolution": a.resolution, "ew_code": a.ew_code,
                "wmin": a.wmin, "wmax": a.wmax, "mask": a.mask, "clean_coadd": a.clean_coadd,
                "fix_logg": a.fix_logg, "init_teff": a.init_teff, "fix_teff": a.fix_teff,
                "synth_maxiter": a.synth_maxiter})
    for st in a.stages.split(","):
        t0 = time.time()
        if st == "prep":
            log["prep"] = stage_prep(ispec, ispec_dir, a.spectrum, a.outdir, a.resolution, a.wmin, a.wmax,
                                     a.clean_coadd)
        elif st == "ew":
            log["ew"] = stage_ew(ispec, ispec_dir, a.outdir, a.resolution, a.mask, a.ew_code,
                                 a.init_teff, a.fix_logg, a.fix_teff)
        elif st == "synth":
            tag = "_fixmh" if a.fix_mh else ""
            log["synth" + tag] = stage_synth(ispec, ispec_dir, a.outdir, a.resolution, a.wmin, a.wmax, a.fix_mh,
                                             tag, a.fix_logg, a.fix_teff, a.synth_maxiter)
        log[st + "_seconds"] = round(time.time() - t0, 1)
        json.dump(log, open(log_path, "w"), indent=1, default=float)
    print(json.dumps(log, indent=1, default=float))


if __name__ == "__main__":
    main()
