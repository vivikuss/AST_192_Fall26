"""Can Gaia DR4 add hot-Jupiter hosts or EBLM primaries to the [Fe/H] sample?

Gaia DR4 (Dec 2026) publishes four things that can turn up new targets:

  1. nss_two_body_orbit  single-lined (SB1) RV orbits from the RVS epoch velocities. An F/G/K primary with a
                         short-period SB1 orbit, a minimum companion mass of 0.07-0.65 Msun and an eclipse is an
                         EBLM in all but name. This is the main route.
  2. vari_eclipsing_binary  eclipsing binaries from the G light curves. A shallow primary eclipse with almost no
                         secondary eclipse is EBLM-shaped, but without an orbit it is only a candidate.
  3. vari_planetary_transit / gaia_exoplanet_candidates  transit and exoplanet candidates. Planet-sized,
                         P < 10 d transits are hot-Jupiter *candidates*: they need confirmation before they can
                         join the HJ sample, which is defined by confirmed NASA Exoplanet Archive planets.

A candidate is only useful here if it is new and has spectra we can measure. So each candidate is
  * dropped if it is already in the sample ($METAL_ROOT/catalogs/targets.csv, matched within MATCH_KNOWN_ARCSEC);
  * matched to the ESO (HARPS, FEROS, UVES, ESPRESSO) and SOPHIE footprints with exactly the manifest-stage rules of
    hpc/metallicity_pipeline.py (5150-6100 A covered, public, S/N >= 10 per spectrum, co-added S/N >= 50 per group).

Outputs (in gaia_dr4_data/):
  query_*.csv                  raw Gaia archive results (cached; delete one to re-query)
  dr4_candidates.csv           every candidate after the physical cuts, with tier, spectra and why it was kept
  targets_dr4_additions.csv    tier-A EBLMs and HJ-candidate hosts with archive spectra, in the targets.csv schema
                               (append to $METAL_ROOT/catalogs/targets.csv, then rebuild the manifest)

    python gaia_dr4_targets.py                 # query (or reuse cached queries), select, match spectra, summarise
    python gaia_dr4_targets.py --gmax 12.5     # brighter limit
    python gaia_dr4_targets.py --no-tic        # skip the TIC look-up of Teff/logg priors for the additions

The Gaia archive rate-limits heavily around a data release (HTTP 429). Queries are retried with back-off, and each
finished query is cached, so a run that dies part-way can simply be restarted. Set GAIA_USER / GAIA_PASSWORD to log
in to the archive (higher limits).
"""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'hpc'))
sys.path.insert(0, HERE)

GAIA_TAP = 'https://gea.esac.esa.int/tap-server/tap'
OUT = os.environ.get('GAIA_DR4_OUT', os.path.join(HERE, 'gaia_dr4_data'))
GAIA_T0 = 2455197.5         # Gaia time = BJD(TCB) - 2455197.5
RJ_RSUN = 0.10045           # Jupiter radius in solar radii

# --- selection (defaults follow the existing sample: EBLM IV-like systems, hot Jupiters P < 10 d)
G_MAX = 13.5                # existing sample reaches V ~ 13.7; fainter stars rarely have archival S/N >= 50
P_MAX_EBLM = 30.0           # d; EBLM IV periods are mostly 1-15 d, a few up to ~30 d
M2_MIN, M2_MAX = 0.07, 0.65  # Msun; hydrogen-burning limit to the M-dwarf upper bound used for EBLMs
TEFF_MIN, TEFF_MAX = 4800.0, 7300.0  # primary Teff; 7300 K matches eblm_feh.quality_cuts tic_teff_max
LOGG_MIN = 3.5              # dwarfs and subgiants only
P_MAX_HJ = 10.0             # d; eblm_feh.is_hot_jupiter
RP_MIN_RJ, RP_MAX_RJ = 0.6, 2.2
MATCH_KNOWN_ARCSEC = 10.0   # already-in-sample radius (targets.csv positions mix epochs, so be generous)


# ----------------------------------------------------------------------------- Gaia archive

def _service():
    from astroquery.gaia import Gaia
    Gaia.MAIN_GAIA_TABLE = 'gaiadr4.gaia_source'
    Gaia.ROW_LIMIT = -1
    if os.environ.get('GAIA_USER'):
        Gaia.login(user=os.environ['GAIA_USER'], password=os.environ.get('GAIA_PASSWORD', ''))
    return Gaia


def gaia_query(name, adql, retries=10, wait=60):
    """Run `adql` as an async job, cached in OUT/query_<name>.csv; retry with back-off on rate limits/time-outs."""
    path = os.path.join(OUT, f'query_{name}.csv')
    if os.path.exists(path):
        return pd.read_csv(path)
    gaia = _service()
    for k in range(retries):
        try:
            t0 = time.time()
            df = gaia.launch_job_async(adql, dump_to_file=False, verbose=False).get_results().to_pandas()
            df.columns = [c.lower() for c in df.columns]
            df.to_csv(path, index=False)
            print(f'  {name}: {len(df)} rows ({time.time() - t0:.0f} s)', flush=True)
            return df
        except Exception as e:   # noqa: BLE001 - HTTPError 429/5xx, timeouts, dropped connections
            dt = min(wait * 2 ** k, 1800)
            print(f'  {name}: {type(e).__name__}: {str(e)[:120]} -> retry {k + 1}/{retries} in {dt} s', flush=True)
            time.sleep(dt)
    raise RuntimeError(f'Gaia query {name} failed {retries} times; rerun later (finished queries are cached)')


STAR_COLS = ('g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.teff, g.logg, g.mh, '
             'g.vbroad, g.radial_velocity')


def query_sb1(gmax):
    """SB1 orbits (primary RV amplitude, no secondary) with P < P_MAX_EBLM, plus NSS masses, FLAME and eclipses.

    Selected on the RV columns rather than solution_type names, so it works whatever DR4 calls the SB1,
    SB1+eclipse and astrometric+SB1 combined models."""
    return gaia_query('sb1', f"""
        SELECT n.source_id, n.solution_type, n.period, n.period_error, n.eccentricity, n.inclination,
               n.semi_amplitude_primary AS k1, n.semi_amplitude_primary_error AS k1_err, n.mass_function,
               n.center_of_mass_velocity, n.significance, n.flags AS nss_flags, n.rv_n_good_obs_primary,
               n.eclipse_time_primary, {STAR_COLS},
               m.m1, m.m2, m.m2_lower, m.m2_upper, m.combination_method,
               x.mass_flame, x.radius_flame,
               e.global_ranking AS eb_ranking, e.derived_primary_ecl_depth AS eb_depth1,
               e.derived_secondary_ecl_depth AS eb_depth2, e.frequency AS eb_frequency
        FROM gaiadr4.nss_two_body_orbit AS n
        JOIN gaiadr4.gaia_source AS g ON g.source_id = n.source_id
        LEFT JOIN gaiadr4.nss_masses AS m ON m.source_id = n.source_id
        LEFT JOIN gaiadr4.ap_xp AS x ON x.source_id = n.source_id
        LEFT JOIN gaiadr4.vari_eclipsing_binary AS e ON e.source_id = n.source_id
        WHERE n.period < {P_MAX_EBLM} AND n.semi_amplitude_primary IS NOT NULL
          AND n.semi_amplitude_secondary IS NULL AND g.phot_g_mean_mag < {gmax}""")


def query_eb(gmax):
    """Eclipsing binaries with a shallow (< 0.1 mag) primary eclipse and P < P_MAX_EBLM."""
    return gaia_query('eb', f"""
        SELECT e.source_id, e.global_ranking AS eb_ranking, e.frequency AS eb_frequency, e.model_type,
               e.derived_primary_ecl_depth AS eb_depth1, e.derived_secondary_ecl_depth AS eb_depth2,
               e.derived_primary_ecl_duration AS eb_dur1, e.reference_time, {STAR_COLS},
               x.mass_flame, x.radius_flame
        FROM gaiadr4.vari_eclipsing_binary AS e
        JOIN gaiadr4.gaia_source AS g ON g.source_id = e.source_id
        LEFT JOIN gaiadr4.ap_xp AS x ON x.source_id = e.source_id
        WHERE e.frequency > {1 / P_MAX_EBLM} AND e.derived_primary_ecl_depth < 0.1
          AND g.phot_g_mean_mag < {gmax}""")


def query_transits(gmax):
    return gaia_query('transit', f"""
        SELECT t.source_id, t.transit_reference_time, t.transit_period, t.transit_depth, t.transit_duration,
               t.num_in_transit, {STAR_COLS}, x.mass_flame, x.radius_flame
        FROM gaiadr4.vari_planetary_transit AS t
        JOIN gaiadr4.gaia_source AS g ON g.source_id = t.source_id
        LEFT JOIN gaiadr4.ap_xp AS x ON x.source_id = t.source_id
        WHERE g.phot_g_mean_mag < {gmax}""")


def query_exoplanet_candidates():
    """The whole (small) DR4 exoplanet candidate list; the magnitude cut is applied later."""
    return gaia_query('exocand', f"""
        SELECT c.source_id, c.gaia_candidate_id, c.gaia_confirmed_id, c.known_system, c.origin,
               c.solution_type AS cand_solution_type, c.comments, {STAR_COLS},
               t.transit_period, t.transit_depth, t.transit_reference_time, t.transit_duration,
               x.mass_flame, x.radius_flame
        FROM gaiadr4.gaia_exoplanet_candidates AS c
        JOIN gaiadr4.gaia_source AS g ON g.source_id = c.source_id
        LEFT JOIN gaiadr4.vari_planetary_transit AS t ON t.source_id = c.source_id
        LEFT JOIN gaiadr4.ap_xp AS x ON x.source_id = c.source_id""")


# ----------------------------------------------------------------------------- physics

def mass_function(k1, p, e):
    """SB1 mass function in Msun from K1 (km/s), P (d), e."""
    e = np.nan_to_num(e)
    return 1.0361e-7 * (1 - e ** 2) ** 1.5 * k1 ** 3 * p


def min_m2(f, m1):
    """Minimum secondary mass (sin i = 1): solve m2^3 = f (m1 + m2)^2 by Newton iteration (vectorised)."""
    f, m1 = np.asarray(f, float), np.asarray(m1, float)
    m2 = np.cbrt(f * m1 ** 2) + 1e-3
    for _ in range(50):
        g = m2 ** 3 - f * (m1 + m2) ** 2
        m2 = m2 - g / (3 * m2 ** 2 - 2 * f * (m1 + m2))
    return np.where(np.isfinite(f) & (f > 0) & np.isfinite(m1), m2, np.nan)


def primary_mass(df):
    """NSS-masses m1, else FLAME, else a main-sequence guess from Teff (M ~ (Teff/5772)^1.6)."""
    m1 = df.get('m1', pd.Series(np.nan, index=df.index))
    teff_guess = (df.teff.fillna(5772) / 5772.0) ** 1.6
    return m1.fillna(df.mass_flame).fillna(teff_guess).clip(0.5, 2.5)


def fgk_dwarf(df):
    """Teff and logg inside the analysable range; stars without a Gaia Teff/logg are kept (benefit of the doubt)."""
    return (df.teff.isna() | df.teff.between(TEFF_MIN, TEFF_MAX)) & (df.logg.isna() | (df.logg >= LOGG_MIN))


# ----------------------------------------------------------------------------- selections

def select_eblm_sb1(sb1):
    """Tier A (SB1 orbit + eclipse) and tier C (SB1 orbit, no eclipse seen) EBLM candidates."""
    d = sb1.copy()
    # one row per source: a source can have several NSS-masses rows (combination methods); keep the tightest m2
    d['m2_width'] = (d.m2_upper - d.m2_lower).fillna(np.inf)
    d = d.sort_values(['source_id', 'm2_width']).drop_duplicates('source_id')
    d['fm'] = d.mass_function.fillna(mass_function(d.k1, d.period, d.eccentricity))
    d['m1_adopted'] = primary_mass(d)
    d['m2_min'] = min_m2(d.fm, d.m1_adopted)
    # a published NSS m2 (from a combined astrometric/eclipsing solution) beats the sin i = 1 minimum
    d['m2_adopted'] = d.m2.fillna(d.m2_min)
    d['eclipsing'] = d.eb_depth1.notna() | d.solution_type.astype(str).str.contains('clips', case=False)
    keep = d.m2_adopted.between(M2_MIN, M2_MAX) & fgk_dwarf(d)
    d = d[keep].copy()
    d['sample'] = 'EBLM'
    d['tier'] = np.where(d.eclipsing, 'A', 'C')
    d['route'] = np.where(d.eclipsing, 'SB1 orbit + eclipse', 'SB1 orbit, no eclipse')
    return d


def select_eblm_eb(eb, sb1_ids):
    """Tier B: EBLM-shaped light curve (shallow primary, secondary < 1/4 of it) but no Gaia SB1 orbit."""
    d = eb[~eb.source_id.isin(sb1_ids)].copy()
    d2 = d.eb_depth2.fillna(0)
    d = d[(d.eb_depth1 > 0.005) & (d2 < 0.25 * d.eb_depth1) & fgk_dwarf(d)].copy()
    d['period'] = 1.0 / d.eb_frequency
    d['sample'], d['tier'], d['route'] = 'EBLM', 'B', 'eclipses only (needs RVs)'
    return d


def select_hj(tr, exo):
    """Hot-Jupiter candidates: planet-sized transits with P < P_MAX_HJ, from the transit and exoplanet tables."""
    t = pd.concat([tr.assign(origin='vari_planetary_transit'), exo], ignore_index=True)
    t = t.sort_values('known_system', na_position='last').drop_duplicates('source_id')
    depth = 1 - 10 ** (-0.4 * t.transit_depth / 1000.0)            # mmag -> fractional flux
    t['rstar'] = t.radius_flame.fillna(1.0)
    t['rp_rj'] = np.sqrt(depth.clip(lower=0)) * t.rstar / RJ_RSUN
    t['period'] = t.transit_period
    photometric = t.transit_period.notna()
    hj = photometric & (t.transit_period < P_MAX_HJ) & t.rp_rj.between(RP_MIN_RJ, RP_MAX_RJ)
    # candidates without a transit (astrometric/RV) are kept only when Gaia names them as a known system
    known = ~photometric & t.known_system.notna()
    t = t[(hj | known) & fgk_dwarf(t)].copy()
    t['sample'] = 'HJ'
    t['tier'] = np.where(t.known_system.notna(), 'known', 'cand')
    t['route'] = np.where(t.known_system.notna(), 'Gaia candidate = known system', 'Gaia transit candidate')
    return t


# ----------------------------------------------------------------------------- sample and spectra

def known_sample():
    import metallicity_pipeline as mp
    return mp.build_targets()   # cached $METAL_ROOT/catalogs/targets.csv; never re-built here


def drop_known(c, targets, radius=MATCH_KNOWN_ARCSEC):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    ct = SkyCoord(targets.ra.values, targets.dec.values, unit='deg')
    cc = SkyCoord(c.ra.values, c.dec.values, unit='deg')
    idx, sep, _ = cc.match_to_catalog_sky(ct)
    c = c.copy()
    c['in_sample'] = sep.arcsec < radius
    c['sample_match'] = np.where(c.in_sample, targets.name.values[idx], '')
    return c


def spectra_coverage(c):
    """Per candidate and instrument group: spectra and co-added S/N, using the manifest-stage cuts."""
    import metallicity_pipeline as mp
    import eso_coverage as ec
    import sophie_coverage as sc

    t = c.reset_index(drop=True)
    rows = []
    fp = mp.eso_footprint_full()
    rel = pd.to_datetime(fp.obs_release_date, utc=True, format='ISO8601', errors='coerce')
    fp = fp[(fp.em_min < ec.WAVE_MIN) & (fp.em_max > ec.WAVE_MAX) & (fp.snr >= mp.SNR_SPEC_MIN)
            & (rel < pd.Timestamp.now(tz='UTC'))].dropna(subset=['s_ra', 's_dec']).reset_index(drop=True)
    m = mp._match(t, fp.s_ra.values, fp.s_dec.values, mp.MATCH_ARCSEC)
    e = fp.iloc[m.ifp.values]
    rows.append(pd.DataFrame({'i': m.it.values, 'instrument': e.obs_collection.values, 'snr': e.snr.values}))

    sfp = sc.sophie_footprint()
    sfp = sfp[sfp.public & (sfp.snr >= mp.SNR_SPEC_MIN) & sfp['mode'].isin(mp.SOPHIE_R)].reset_index(drop=True)
    m = mp._match(t, sfp.s_ra.values, sfp.s_dec.values, {'HJ': ec.MATCH_ARCSEC, 'EBLM': ec.MATCH_ARCSEC})
    s = sfp.iloc[m.ifp.values]
    rows.append(pd.DataFrame({'i': m.it.values, 'instrument': ('SOPHIE_' + s['mode']).values,
                              'snr': s.snr.values}))

    sp = pd.concat(rows, ignore_index=True)
    sp = sp.sort_values('snr', ascending=False)
    sp = sp[sp.groupby(['i', 'instrument']).cumcount() < mp.MAX_PER_GROUP]
    g = sp.groupby(['i', 'instrument']).agg(n=('snr', 'size'), snr_coadd=('snr', lambda x: np.sqrt(np.sum(x ** 2))))
    g = g[g.snr_coadd >= mp.SNR_GROUP_MIN].reset_index()
    # rank instruments the way the analysis trusts them; SOPHIE HE is a last resort (~0.1 dex low vs HARPS)
    pref = {'HARPS': 0, 'ESPRESSO': 1, 'UVES': 2, 'SOPHIE_HR': 3, 'FEROS': 4, 'SOPHIE_HE': 5}
    g['pref'] = g.instrument.map(pref).fillna(9)
    best = g.sort_values(['i', 'pref', 'snr_coadd'], ascending=[True, True, False]).drop_duplicates('i')
    summ = g.groupby('i').apply(lambda x: '; '.join(f'{r.instrument} n={r.n} S/N={r.snr_coadd:.0f}'
                                                    for r in x.itertuples()), include_groups=False)
    t['spectra'] = t.index.map(summ).fillna('')
    t['best_instrument'] = t.index.map(best.set_index('i').instrument).fillna('')
    t['best_snr_coadd'] = t.index.map(best.set_index('i').snr_coadd)
    t['has_spectra'] = t.best_instrument != ''
    t['sophie_he_only'] = t.best_instrument == 'SOPHIE_HE'
    return t


def tic_priors(c):
    """Nearest TIC v8 star within 5" of each addition, for Teff/logg priors consistent with the rest of the sample."""
    from astroquery.mast import Catalogs
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    out = []
    for r in c.itertuples():
        try:
            t = Catalogs.query_region(SkyCoord(r.ra, r.dec, unit='deg'), radius=5 * u.arcsec,
                                      catalog='TIC').to_pandas()
            t = t.sort_values('dstArcSec').iloc[:1]
            out.append(t[['ID', 'Teff', 'e_Teff', 'logg', 'e_logg', 'Vmag', 'Tmag', 'GAIA']].assign(source_id=r.source_id))
        except Exception as e:   # noqa: BLE001
            print(f'  TIC look-up failed for {r.source_id}: {e}', flush=True)
    if not out:
        return c
    t = pd.concat(out, ignore_index=True).rename(columns={
        'ID': 'tic', 'Teff': 'tic_teff', 'e_Teff': 'tic_teff_err', 'logg': 'tic_logg', 'e_logg': 'tic_logg_err',
        'Vmag': 'tic_vmag', 'Tmag': 'tmag', 'GAIA': 'gaia_dr2'})
    t['tic'] = pd.to_numeric(t.tic, errors='coerce')
    return c.merge(t, on='source_id', how='left')


def as_targets(c):
    """The additions in the $METAL_ROOT/catalogs/targets.csv schema (TIC priors, Gaia DR4 values as fall-back)."""
    for col in ('tic', 'tic_teff', 'tic_teff_err', 'tic_logg', 'tic_logg_err', 'tic_vmag', 'tmag', 'gaia_dr2'):
        if col not in c:
            c[col] = np.nan
    hj = c['sample'] == 'HJ'
    name = 'Gaia DR4 ' + c.source_id.astype('int64').astype(str)
    t = pd.DataFrame({
        'name': c.known_system.fillna(name),
        'sample': c['sample'], 'pl_name': np.nan, 'ra': c.ra, 'dec': c.dec,
        'vmag': c.tic_vmag, 'tic': c.tic, 'st_teff': c.teff, 'st_met': np.nan,
        'disc_facility': 'Gaia DR4 (' + c.route + ')',
        'pl_tranmid': np.where(hj, c.get('transit_reference_time') + GAIA_T0, np.nan),
        'pl_orbper': np.where(hj, c.period, np.nan),
        'pl_trandur': np.where(hj, c.get('transit_duration') * 24, np.nan),   # d -> h (NASA archive units)
        'have_spectra': c.has_spectra,
        'target_id': 'GDR4_' + c.source_id.astype('int64').astype(str),
        'tic_teff': c.tic_teff.fillna(c.teff), 'tic_teff_err': c.tic_teff_err.fillna(150.0),
        'tic_logg': c.tic_logg.fillna(c.logg), 'tic_logg_err': c.tic_logg_err.fillna(0.15),
        'tic_vmag': c.tic_vmag, 'tmag': c.tmag, 'gaia_dr2': c.gaia_dr2,
        'gaia_dr4': c.source_id.astype('int64')})
    return t


# ----------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--gmax', type=float, default=G_MAX, help='Gaia G limit (default %(default)s)')
    ap.add_argument('--no-tic', action='store_true', help='skip the TIC look-up for the additions')
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    print('Gaia DR4 queries (cached in gaia_dr4_data/query_*.csv):', flush=True)
    sb1, eb = query_sb1(a.gmax), query_eb(a.gmax)
    tr, exo = query_transits(a.gmax), query_exoplanet_candidates()

    eblm_a = select_eblm_sb1(sb1)
    eblm_b = select_eblm_eb(eb, set(sb1.source_id))
    hj = select_hj(tr, exo)
    c = pd.concat([eblm_a, eblm_b, hj], ignore_index=True)
    c = c[c.phot_g_mean_mag < a.gmax]
    print(f'\nAfter physical cuts: {len(eblm_a)} SB1 low-mass-companion systems '
          f'({eblm_a.eclipsing.sum()} eclipsing), {len(eblm_b)} EBLM-shaped EBs without orbit, {len(hj)} HJ candidates')

    targets = known_sample()
    c = drop_known(c, targets)
    print(f'Already in the sample ({len(targets)} targets): '
          f'{c[c.in_sample].groupby(["sample", "tier"]).size().to_dict()}')
    c = spectra_coverage(c)

    cols = ['source_id', 'sample', 'tier', 'route', 'in_sample', 'sample_match', 'known_system', 'ra', 'dec',
            'phot_g_mean_mag', 'bp_rp', 'teff', 'logg', 'mh', 'ruwe', 'vbroad', 'period', 'eccentricity', 'k1',
            'fm', 'm1_adopted', 'm2_min', 'm2', 'm2_adopted', 'eclipsing', 'eb_depth1', 'eb_depth2',
            'transit_depth', 'rp_rj', 'origin', 'solution_type', 'has_spectra', 'best_instrument',
            'best_snr_coadd', 'sophie_he_only', 'spectra']
    c = c.sort_values(['in_sample', 'sample', 'tier', 'has_spectra', 'best_snr_coadd'],
                      ascending=[True, True, True, False, False])
    c[[k for k in cols if k in c]].to_csv(os.path.join(OUT, 'dr4_candidates.csv'), index=False)

    new = c[~c.in_sample]
    print('\nNew (not in sample) candidates, and how many have usable archival spectra:')
    summ = new.groupby(['sample', 'tier', 'route']).agg(n=('source_id', 'size'), with_spectra=('has_spectra', 'sum'),
                                                       sophie_he_only=('sophie_he_only', 'sum'))
    print(summ.to_string())
    if new.has_spectra.any():
        print('\nBest instrument for those with spectra:')
        print(new[new.has_spectra].groupby(['sample', 'best_instrument']).size().unstack(fill_value=0).to_string())

    add = new[new.has_spectra & (((new['sample'] == 'EBLM') & (new.tier == 'A')) | (new['sample'] == 'HJ'))].copy()
    if len(add) and not a.no_tic:
        print(f'\nTIC priors for {len(add)} additions...', flush=True)
        add = tic_priors(add)
    as_targets(add).to_csv(os.path.join(OUT, 'targets_dr4_additions.csv'), index=False)
    print(f'\nWrote {OUT}/dr4_candidates.csv ({len(c)} rows) and targets_dr4_additions.csv ({len(add)} rows: '
          f'{add["sample"].value_counts().to_dict()}).')
    print('HJ rows are Gaia candidates unless `name` is a known system: confirm before adding them to the HJ sample.')


if __name__ == '__main__':
    main()
