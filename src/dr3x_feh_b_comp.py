"""EXPLORATORY (not pre-registered; DECISIONS E75). Component, measurement-symmetry and shape tests of the E72
sigma_U deficit (Method B, +-0.2 dex GSP-Spec [M/H] window, 92 hosts).

    python -m src.dr3x_feh_b_comp   # -> data/processed/dr3_exploratory/feh_b_components.json, figures/feh_b/

Control samples are regenerated from the dr3x_B_feh_02 streams and guarded against E72. Interval versions:
  H (frozen-style): host resample vs the fixed control median;
  J (joint, primary): host resample b_i paired with control sample i at the same indices.
"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import config, kinematics, main_sequence, seeds
from . import dr3x_diag as D
from . import dr3x_feh_b as B
from . import dr3x_method_a as A
from . import dr3x_stage2 as S

HEADER = "EXPLORATORY — not pre-registered (DECISIONS E75): component / RV / shape tests of the E72 sigma_U deficit"
OUT = A.OUT / "feh_b_components.json"
FIG = config.ROOT / "figures" / "feh_b" / "uv_hosts_vs_matched_controls.png"
LABEL = "dr3x_B_feh_02"
NB = 40000
QS = (50, 75, 90, 95)
C = "UVW"


def boot_idx(cfg, label, n_host, n=NB):
    rng = np.random.default_rng(np.random.SeedSequence([cfg["seed"], seeds.label_code(label), 99]))
    return np.concatenate([rng.integers(0, n_host, (min(5000, n - s), n_host)) for s in range(0, n, 5000)])


def sig(x, kind):
    """Dispersion along the last axis, ignoring NaN: population std or 1.4826 x MAD."""
    if kind == "std":
        return np.nanstd(x, axis=-1)
    med = np.nanmedian(x, axis=-1, keepdims=True)
    return 1.4826 * np.nanmedian(np.abs(x - med), axis=-1)


def ci(v):
    return [float(x) for x in np.percentile(v, [2.5, 97.5])]


def components(hv, cv, P, bidx, kind="std"):
    """hv: host (N,3); cv: control velocities at usable positions (M,3); P: control samples (n,N), -1 = unmatched;
    bidx: host resamples (n,N). Steps 1-2."""
    miss = P < 0
    Pj = np.take_along_axis(P, bidx, axis=1)                           # control i at resampled pairs
    mj = Pj < 0
    out, rH, rJ = {}, {}, {}
    for j, k in enumerate(C):
        ctl = np.where(miss, np.nan, cv[np.clip(P, 0, None), j])
        cmed = float(np.median(sig(ctl, kind)))
        host = float(sig(hv[:, j], kind))
        hb = sig(hv[bidx, j], kind)                                      # H: host resample
        hjv = np.where(mj, np.nan, hv[bidx, j])
        cjv = np.where(mj, np.nan, cv[np.clip(Pj, 0, None), j])
        hj, cj = sig(hjv, kind), sig(cjv, kind)
        rH[k], rJ[k] = hb / cmed, hj / cj
        out[k] = {"host": host, "control_median": cmed, "delta": host - cmed,
                  "delta_ci95_H": ci(hb - cmed), "delta_ci95_J": ci(hj - cj),
                  "ratio": host / cmed, "ratio_ci95_H": ci(rH[k]), "ratio_ci95_J": ci(rJ[k])}
    r0 = {k: out[k]["ratio"] for k in C}
    for a, b in (("U", "W"), ("U", "V")):
        out[f"rU_minus_r{b}"] = {"value": r0[a] - r0[b], "ci95_H": ci(rH[a] - rH[b]), "ci95_J": ci(rJ[a] - rJ[b])}
    return out


def quantile_shape(hu, cu, P, bidx):
    """Step 5: |U| quantiles, hosts vs pooled matched controls; fractional deficit host/control - 1."""
    pooled = cu[P[P >= 0]]
    Pj = np.take_along_axis(P, bidx, axis=1)
    mj = Pj < 0
    hb = hu[bidx]
    hj = np.where(mj, np.nan, hb)
    cj = np.where(mj, np.nan, cu[np.clip(Pj, 0, None)])
    out = {}
    for q in QS:
        qh, qc = float(np.percentile(hu, q)), float(np.percentile(pooled, q))
        bh = np.percentile(hb, q, axis=1)
        out[f"p{q}"] = {"host": qh, "host_ci95": ci(bh), "pooled_controls": qc, "frac_deficit": qh / qc - 1,
                        "frac_deficit_ci95_H": ci(bh / qc - 1),
                        "frac_deficit_ci95_J": ci(np.nanpercentile(hj, q, axis=1) / np.nanpercentile(cj, q, axis=1) - 1)}
    return out


def q3(v):
    return [float(x) for x in np.percentile(v, [16, 50, 84])]


def figure(hv, cv, P):
    pc = P[P >= 0]
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    hb = ax.hexbin(cv[pc, 0], cv[pc, 1], gridsize=70, extent=(-150, 150, -130, 70), bins="log", cmap="Greys",
                   mincnt=1)
    fig.colorbar(hb, ax=ax, label="matched control picks (log count)")
    ax.scatter(hv[:, 0], hv[:, 1], s=14, c="#d95f02", edgecolor="k", linewidth=0.3, label=f"hosts (N = {len(hv)})")
    ax.set(xlabel="U (km/s)", ylabel="V (km/s)", xlim=(-150, 150), ylim=(-130, 70),
           title="Method B, ±0.2 dex [M/H] matched controls (E72 samples)")
    ax.legend(loc="lower left", fontsize=8)
    fig.text(0.5, 0.005, "EXPLORATORY — not pre-registered (DECISIONS E75)", ha="center", fontsize=8, color="#b00")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(FIG, dpi=150)
    plt.close(fig)


def main():
    cfg = config.load()
    hb, _ = D.hosts(cfg)
    fld = pd.read_csv(B.FIELD)
    fmh, _ = B.field_mh(fld)
    hmh_all = B.host_mh(hb)
    has = np.isfinite(hmh_all)
    h, hmh = hb[has].reset_index(drop=True), hmh_all[has]
    smp = B.FehSampler(h, fld, cfg, hmh, fmh, 0.2)
    assert len(h) == 92 and (smp.pool_sizes > 0).all()
    P, ctl, _, _ = B.mc(smp, cfg, LABEL)
    e72 = json.loads(B.OUT.read_text())[LABEL]
    for k in ("sigma_U", "sigma_V", "sigma_W", "sigma_tot", "hs19_eq1"):
        assert abs(float(np.median(ctl[k])) - e72[k]["control_median"]) < 1e-9, k
    S.log("guard: regenerated E72 control medians match")

    hv = h[list(C)].to_numpy(float)
    cv = np.column_stack([smp.fU, smp.fV, smp.fW])
    N = len(h)
    R = {"header": HEADER, "control_samples": f"{LABEL} (E72), regenerated; guard passed", "n_hosts": N,
         "n_samples": NB, "iters_with_unmatched_host": int((P < 0).any(axis=1).sum())}
    bi = boot_idx(cfg, "dr3x_B_comp_boot", N)
    R["1_2_std"] = components(hv, cv, P, bi, "std")
    for k in C:                                                   # E72 medians of sigma_k reproduced by this code
        assert abs(R["1_2_std"][k]["control_median"] - e72[f"sigma_{k}"]["control_median"]) < 1e-9, k
    R["3a_mad"] = components(hv, cv, P, bi, "mad")
    keep = smp.pool_sizes >= 50
    R["3b_pool_ge_50"] = {"n_removed": int((~keep).sum()), "n_hosts": int(keep.sum()),
                          **components(hv[keep], cv, P[:, keep], boot_idx(cfg, "dr3x_B_comp_pool50", int(keep.sum())))}

    # 4. measurement symmetry: hosts' UVW from Gaia DR3 radial_velocity
    g = h.copy()
    g = kinematics.add_kinematics(g, cfg, rv_col="radial_velocity")
    assert np.allclose(g["z"], h["z"])
    sub = h["radial_velocity"].notna().to_numpy()
    bir = boot_idx(cfg, "dr3x_B_comp_rv", int(sub.sum()))
    arch = components(hv[sub], cv, P[:, sub], bir)
    gaia = components(g.loc[sub, list(C)].to_numpy(float), cv, P[:, sub], bir)
    drv = (h["radial_velocity"] - h["rv"]).to_numpy(float)[sub]
    gaps = {k: {"archive": arch[k]["delta"], "gaia_dr3": gaia[k]["delta"],
                "fraction_of_gap_removed": 1 - gaia[k]["delta"] / arch[k]["delta"]} for k in C}
    R["4_rv_symmetry"] = {"n_hosts_with_dr3_rv": int(sub.sum()),
                          "rv_gaia_minus_archive": {"median": float(np.median(drv)),
                                                    "robust_scatter": float(1.4826 * np.median(np.abs(drv - np.median(drv)))),
                                                    "abs_gt_5kms": int((np.abs(drv) > 5).sum())},
                          "archive_rv": arch, "gaia_dr3_rv": gaia, "gaps": gaps}

    # 5. shape of |U|
    R["5_absU_quantiles"] = quantile_shape(np.abs(hv[:, 0]), np.abs(cv[:, 0]), P, bi)
    figure(hv, cv, P)

    # 6. matching audit
    fm = fmh[smp.field_idx]
    col = fld["bp_rp0"].to_numpy(float)[smp.field_idx]
    mg = fld["M_G0"].to_numpy(float)[smp.field_idx]
    coeffs = cfg["main_sequence"]["coeffs"]
    hz = main_sequence.ms_poly(h["bp_rp0"], coeffs) - h["M_G0"].to_numpy(float)
    cz = main_sequence.ms_poly(col, coeffs) - mg
    m = P >= 0
    pc = P[m]
    hcol = np.broadcast_to(np.arange(N), P.shape)[m]
    dmh = fm[pc] - hmh[hcol]
    dz = cz[pc] - hz[hcol]
    R["6_matching_audit"] = {
        "mh": {"hosts_mean": float(hmh.mean()), "hosts_median": float(np.median(hmh)),
               "controls_mean": float(fm[pc].mean()), "controls_median": float(np.median(fm[pc])),
               "pair_diff_control_minus_host_mean": float(dmh.mean()),
               "pair_diff_control_minus_host_median": float(np.median(dmh))},
        "height_above_zams_mag": {"definition": "MS(bp_rp0) - M_G0, published HS19 polynomial; + = above/brighter",
                                  "hosts_q16_50_84": q3(hz), "controls_q16_50_84": q3(cz[pc]),
                                  "pair_diff_control_minus_host_median": float(np.median(dz)),
                                  "pair_diff_control_minus_host_mean": float(dz.mean())}}
    A.write_json(OUT, R)
    return R


if __name__ == "__main__":
    main()
