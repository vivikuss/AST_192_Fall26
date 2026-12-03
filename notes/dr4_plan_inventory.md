# Gaia DR4: Stage 0 inventory and plan (groundwork only)

**Stage 0 (DECISIONS E79–E81), 2026-12-02, the day of the DR4 release.** No velocity, RV-derived quantity or dispersion of
any WASP host or EBLM was queried, read or computed. Host queries select IDs, positions, magnitudes and binarity /
provenance flags only. Code `src/dr4_stage0.py` refuses any velocity-like column in a host query before it is sent,
and in any host result. Per-star outputs are in `data/processed/dr4_stage0/` (gitignored).

Sources (all read on 2026-12-02; nothing below is from memory):
- ESA Gaia archive VOSI listing `https://gea.esac.esa.int/tap-server/tap/tables` (4.3 MB; SHA-256
  `60bd5b404ee0fc711afbb7cf9f6e4a9e3b8146a673ef871f9930c8892b8ab187`), parsed to
  `data/processed/dr4_stage0/archive_inventory.json`. 120 `gaiadr4.*` tables.
- DR4 documentation release 1.0 (generated 2026-11-30), data model chapter 25: `gaia_source`,
  `all_source_astrometry`, `all_source_photometry`, `all_source_rvs`, `all_source_flags`, `ap_rvs`, `ap_xp`,
  `dr3_neighbourhood`, `nss_two_body_orbit`; §25.20 (differences from earlier data models).
- DR4 content page `https://www.cosmos.esa.int/web/gaia/dr4` and known issues
  `https://www.cosmos.esa.int/web/gaia/dr4-known-issues` (entries published 2026-12-02).
- ARI Heidelberg did not answer (availability and TAP_SCHEMA requests timed out at 30 s and 90 s), so ARI's DR4
  holdings are unknown. Everything below is ESA.

## 1. Archive inventory (DR4 schema names)

### 1.1 Main source table and its complements
- **`gaiadr4.gaia_source`**: 123 columns, 2,000,033,276 rows (content page). It is the "high-quality subset" of
  about 2.8 billion processed sources.
  - **New in DR4: parameters are consolidated.** Each block comes from the module judged best for that source,
    for example a binary model instead of the single-star one. Origin columns record which module was used:
    `astrometry_origin`, `g_photometry_origin`, `colour_origin`, `radial_velocity_origin`, `vbroad_origin`,
    `ap_origin`, `extinction_origin`. Each takes the name of the table holding the full solution, e.g.
    `all_source_astrometry` or `nss_two_body_orbit`.
  - `random_index` is a permutation of 0…N−1 and is indexed. `source_id` keeps the DR3 encoding (HEALPix level 12
    nested in bits 36–63), so the source_id-range chunking of E53/E57 carries over.
  - Reference epoch: the documented crossmatch query propagates DR4 positions by −1.5 yr to J2016.0, so the DR4
    epoch is J2017.5. This is inferred from that query, because the `ref_epoch` text was cut off where it was read.
- **Single-pipeline tables, covering nearly all DR4 sources:**
  - `gaiadr4.all_source_astrometry` (96 columns; AGIS);
  - `gaiadr4.all_source_photometry` (110; PhotPipe);
  - `gaiadr4.all_source_rvs` (101; RVS single-star pipeline);
  - `gaiadr4.all_source_flags` (35).
  - Each has `in_gaia_source`.

### 1.2 Radial velocities and their quality columns
- **`gaia_source` (consolidated):**
  - `radial_velocity`, `radial_velocity_error` and `radial_velocity_origin`. The origin is `all_source_rvs`
    (single-star), or `nss_two_body_orbit` / `nss_non_linear_spectro` / `nss_multiple_orbits` /… (a binary model).
  - `rv_nb_transits` counts epochs used by the fit when the origin is an NSS model.
  - Quality columns: `rv_expected_sig_to_noise`, `rv_renormalised_gof`, `rv_invalid_reason` (64-bit mask),
    `rv_single_outlier_probability`, `has_systemic_rv`, `rv_assumed_sb2`, `fraction_double_lined`,
    `fraction_emission_lines`, `grvs_mag`, `external_apparent_grvs`, and `vbroad` with `vbroad_origin`.
  - **Only valid RVs are published in `gaia_source`.** Valid and invalid RVs are both in `all_source_rvs`.
- **`all_source_rvs` (single-star pipeline, all RVS sources):**
  - `radial_velocity_single` (+`_error`, `_is_valid`) and `raw_rad_vel_single_error`.
  - `rv_single_method_used`: 1 = median of epochs, for G_RVS ≤ 11; 2 = combined CCF, for fainter stars;
    5 = scan-angle model.
  - `radial_velocity_sys` (systemic, when an LIA orbit exists) and `radial_velocity_scan_angle`.
  - `rv_chisq_pvalue`, `rv_renormalised_gof`, `rv_amplitude_robust` and RV time-series statistics (`rv_std_dev`,
    `rv_uwe`, percentiles, …).
  - `rv_template_teff/logg/fe_h`, `rv_visibility_periods_used`, `rv_nb_deblended_transits`.
  - `astrometric_motion_corrected`: about 1.46 M astrometric binaries had their epoch RVs corrected for the orbit.
- **RV coverage (documentation):**
  - `radial_velocity_single` exists for about 250 M stars and is valid for about 85 M.
  - RVs are invalidated for G_RVS > 16 (bit 5). For G_RVS > 14 they are also invalidated on an outlier-probability
    criterion (bit 23) and when the template is outside 3700–6500 K (bit 26).
  - Epoch RVs exist only for G_RVS < 14. Known issue: `all_source_flags.has_epoch_rv` is wrongly true for many
    fainter stars.
  - For scale: the DR3 Method B field had 15,968,381 rows before local cuts (E61).
- **RV corrections:** the data-model pages read here describe calibrated uncertainties, but no magnitude-dependent
  zero-point correction like Katz et al. (2023) for DR3. Whether DR4 RVs need one is in Katz (2026), which was not
  read. This is open.
- **Not in `gaia_source` any more:** `rv_template_teff`, `rv_chisq_pvalue`, `rv_amplitude_robust`,
  `rv_method_used` (now `rv_single_method_used` in `all_source_rvs`), `rv_time_duration`,
  `rv_visibility_periods_used`.

### 1.3 Astrophysical parameters
- **`gaiadr4.ap_rvs` (GSP-Spec + FLAME, from RVS spectra):**
  - **`mh_gspspec_calib`** (+`_lower_calib`/`_upper_calib`) is a calibrated [M/H] "using literature references".
    In DR3 we calibrated ourselves (E66).
  - Also uncalibrated `mh_gspspec`, `feh_gspspec`, `alphafe_gspspec(_calib)`, `teff/logg_gspspec(_calib)`;
    `flags_gspspec`; ANN variants (`mh_gspspec_ann`, `flags_gspspec_ann`); epoch-spectra means and SDs.
  - **Excluded from every host/EBLM query:** `rv_gspspec_epoch_mean` and `rv_gspspec_epoch_std`, which are
    RV-derived.
- **`flags_gspspec` changed.** Characters 1–12 have the DR3 names (vbroadT/G/M, vradT/G/M, fluxNoise, extrapol,
  neg_flux, nanFlux, emission, nullFluxErr). The rest differ:
  - **character 13 is now `validVbroad`. In DR3 it was `KMgiantPar`, which our E66 medium cut requires to be 0;**
  - characters 14–16 are new: `variabilityFlag`, `Mflag`, `loggCalibFlag`;
  - abundance flags start at character 17;
  - flag updates are in Palicio et al. (2026a).

  So the E66 "medium" definition cannot be copied over character for character.
- **`gaiadr4.ap_xp`:** GSP-Phot (`ag_gspphot`, `ebpminrp_gspphot`, `mh_gspphot`, `distance_gspphot`, …), ESP-UCD,
  ESP-ELS and FLAME. GSP-Phot extinction moved out of `gaia_source`.
  - `gaia_source` now has consolidated `ag`, `ebpminrp`, `teff`, `logg`, `mh` with `ap_origin` /
    `extinction_origin`.
  - Known issue: for 71,213 sources `gaia_source` holds ESP-HS values where GSP-Phot should have been used.
- Also new: `ap_chem` (abundances), `ap_hot`, `ap_emission`, `ap_class`, `ap_rvs_epoch`, `ap_xp_supp`.

### 1.4 Non-single-star (binary) solutions
- **Tables:**
  - `nss_two_body_orbit` (+`_supp`), `nss_acceleration_astro` (+`_supp`), `nss_non_linear_spectro`,
    `nss_multiple_orbits` (+`_supp`), `nss_vim_fl`, `nss_resolved_pair` (+`_supp`), `nss_multiplicity`,
    `nss_masses` (+`_supp`), `nss_orbital_alternative_validation_criteria_{k1_a0,k1_a23,k2_a0}`;
  - `rvs_two_body_orbit` (LIA SB1 orbits, no `solution_type` column), `bh_two_body_orbit`,
    `rv_combined_orbital_solutions`, `rv_constrained_{single,multiple}_systems`.
- **`all_source_flags.non_single_star`** (moved out of `gaia_source`). Bits: 0 astrometric, 1 spectroscopic,
  2 eclipsing, **3 resolved (new)**. Known issues:
  - bit 1 is not set for EclipsingSpectroSB1/SB2 (6,178) and PulsationScanAngle solutions;
  - about 619 OrbitalAlternativeMultiple sources lack their bit;
  - solutions in the `_supp` tables, mainly bright stars, are not counted in the flag.

  **A binarity test must therefore query the tables, not only the flag.** `src/dr4_stage0.q_nss` does this.
- **Known issue:** about 3.5 M sources whose astrometry comes from an NSS model have **null parallax and proper
  motion in `gaia_source`**:
  - all 2,995,624 JerkColour, 539,790 OrbitalPoorlyConstrained and 1,108 AstroSpectroSB2 solutions;
  - their values are in the NSS tables;
  - `astrometric_params` describes the expected parameters, not the tabulated ones.

### 1.5 Official DR3 → DR4 crossmatch
- **`gaiadr4.dr3_neighbourhood`**: `source_id` (DR4), `dr3_source_id`, `angular_distance` (mas),
  `magnitude_difference` (DR4 − DR3), `proper_motion_propagation`, and **new `probable_match`**.
  - `probable_match` = separation < 60 mas and −0.25 ≤ ΔG ≤ +0.35. The asymmetry follows the change in the G
    passband and zero point.
  - The table is built from `gaia_source` only, with DR4 positions propagated to J2016.0. A DR4 source can have
    zero, one or several DR3 neighbours (2″ search).
  - Known issue: fewer than 20 high-proper-motion sources with NSS astrometry appear unmatched, because the bug
    in §1.4 left them without proper motions.
- DR3 had `gaiadr3.dr2_neighbourhood` without `probable_match`, so E48 used "closest candidate".

### 1.6 Other DR3 → DR4 differences that bear on our cuts
| DR3 column | DR4 | Consequence |
|---|---|---|
| `astrometric_params_solved` (31 = 5p, 95 = 6p) | **`astrometric_params`**: bit-coded with extra bits (acceleration, jerk, orbital/VIM/resolved); 31 = 5p, 95 = 5p + pseudocolour (6p); 479, 2015, 2079 … | E54 item 4 needs re-expression (§4) |
| `ruwe`, UWE with N = 5 | `ruwe` redefined against the **standard 6-parameter model** (ν = n_good − 6), "more accurately computed"; null for 2p and non-AGIS origins | the HS19 cut 4 UWE = √(χ²/(n−5)) is no longer the archive's convention |
| `astrometric_excess_noise` (+ `_sig`) | **rescaled** ε_R (not DR3's); **`astrometric_excess_noise_sig` removed**; significance now via `astrometric_gof_al` | HS19 cut 6 has no DR4 column |
| `astrometric_gof_al` | same name; the docs call it "probably more useful than ruwe" in DR4 | cut 5 in form only |
| `phot_bp_rp_excess_factor` | **removed** (not in any `gaiadr4` table); BP/RP/G mean fluxes remain | HS19 cut 8 must be rebuilt as (f_BP + f_RP)/f_G, or replaced |
| `mean_varpi_factor_al` (DR2 only; dropped in DR3) | **`all_source_astrometry.mean_parallax_factor_al`** is back (typical 10–90 % range −0.23 … +0.31) | HS19 cut 2 is portable again (dropped for DR3 in E54 item 5) |
| `non_single_star`, `duplicated_source`, `has_epoch_rv`, `rv_template_*`, `scan_direction_*`, GSP-Phot columns | moved to `all_source_flags` / `all_source_astrometry` / `all_source_rvs` / `ap_xp` | joins needed |
| none | `unreliable_astrometry`, `unreliable_g_photometry`, `tentative_parallax_bias`, `blended`, `pseudocolour`, `rv_invalid_reason`, origins | new quality information |
| BJ21 distances `external.gaiaedr3_distance` | **no DR4 distance table** in the listing | Method B's `r_med_geo` reaches DR4 only through the DR3 id (`dr3_neighbourhood`), or another distance must be chosen |

Further known issues relevant to field selection:
- 118,920 pairs in `gaia_source` are closer than 120 mas (duplicates).
- About 9 M sources have `unreliable_g_photometry` true in `gaia_source` but false in `all_source_photometry`
  (fewer than 10 G CCD observations).
- About 33 k sources have G photometry that should have been superseded.

## 2. Host crossmatch, DR3 → DR4 (107 WASP hosts, 79 EBLM primaries)

**Run:** `python -m src.dr4_stage0 hosts`, 2026-12-02 12:50–13:12, authenticated ESA jobs (E80).
- Queries: `dr3_neighbourhood` keeping every candidate, an independent 2″ cone, a same-ID lookup and NSS membership
  (§1.4). Only IDs, positions, magnitudes, origin flags and NSS table/solution type were selected.
- Per-star table (gitignored): `data/processed/dr4_stage0/hosts186_dr3_dr4.csv`.
- **EBLMs are reported by count only**, because all 79 EBLM DR3 ids coincide with 07's extended-sample ids (E79).

**Rules:**
- Official match = the `probable_match` candidate with the smallest `angular_distance`, or the closest candidate
  if none is probable.
- Positional check = the closest DR4 `gaia_source` source within 2″ of the DR3 position, with no proper motions
  used.

| | WASP (107) | EBLM (79) |
|---|---|---|
| exactly one probable match | 104 | 78 |
| no probable match (closest candidate taken) | 3 | 1 |
| more than one probable match | 0 | 0 |
| no candidate at all | 0 | 0 |
| hosts with >1 candidate (extras all non-probable, 0.37–1.85″, 2.2–7.7 mag fainter) | 7 | 11 |
| positional check picks the same DR4 source | 107 | 79 |
| official match is in `gaia_source` | 107 | 79 |
| **source_id changed** (the DR3 id no longer exists in DR4) | **5** | **2** |
| matched astrometry from an NSS model (`astrometry_origin`) | 8 | 16 |
| **in any NSS table** (flag or table) | **22** | **75** |
| `astrometric_params` = 95 (AGIS 6p) / 31 / NSS codes | 98 / 1 / 8 | 63 / 0 / 16 |

- Host names and ids are kept out of this file; they are in the gitignored per-star table.
- **Matched separation:** median 0.23 mas (WASP) and 0.25 mas (EBLM). ΔG = G_DR4 − G_DR3 is +0.010 to +0.027 for
  every star (median +0.015 / +0.014), within the probable-match band.
- **No probable match (3 WASP, 1 EBLM; 109–165 mas):** this is the documented known issue, not a missing star:
  - all four have NSS astrometry with null proper motion in `gaia_source`, so `proper_motion_propagation` = false;
  - 1.5 yr of unpropagated motion exceeds the 60 mas `probable_match` limit;
  - each has a single candidate, normal ΔG, and the same source in the positional check.

  All 16 NSS-astrometry matches (WASP and EBLM) are unpropagated. The other 12 are still within 60 mas (19–53 mas).
- **source_id changed (5 WASP, 2 EBLM):**
  - in all seven the DR3 id is absent from DR4;
  - each has one candidate, and the cone check agrees;
  - one WASP host now takes its astrometry from `gaia_source_environment` (`astrometric_params` = 31);
  - 3 of the 5 WASP hosts also changed id from DR2 to DR3 (E48).
- **Non-single-star solutions, WASP (22):**
  - resolved pair: 9;
  - acceleration/jerk: 7 (1 also with an `OrbitalAlternative` in a `_supp` table);
  - two-body orbit: 3 (2 spectroscopic SB1, 1 `OrbitalPoorlyConstrained`);
  - `nss_two_body_orbit_supp` `OrbitalAlternative` only: 3.
  - The `non_single_star` flag is set for 19 of the 22; the other three are only in `_supp` tables, as the known
    issue describes.
  - Includes 1 of the 4 Method A close-companion hosts (E54 item 3), as a resolved pair.
  - **No interpretation here:** whether an SB1 or acceleration solution reflects a stellar companion or the planet
    itself is not examined. No orbital or RV parameter was read.
  - Names are in the gitignored per-star table only.
- **Non-single-star solutions, EBLM:** 75 of 79 are in an NSS table, mostly spectroscopic SB1 (expected for
  EBLMs). Others are combined with resolved pairs, acceleration or `rvs_two_body_orbit` (LIA). 4 have none.
- **Consequences for the pre-registration (§4):**
  - Most hosts have AGIS **6-parameter** solutions (95). E54's "`astrometric_params_solved = 31`" read literally
    in DR4 would remove 98 of the 107 WASP hosts (decision 15).
  - 22 WASP hosts and nearly every EBLM carry an NSS solution, so any field binarity exclusion must be decided
    together with how hosts are treated (decisions 9 and 21).

## 3. Field plan (DRAFT queries, not run)

Both drafts reuse the E57 downloader design:
- 48 equal source_id ranges, split in half on a timeout or row cap;
- verified gzip leaves, the `.ok` marker and the free-disk guard;
- one job at a time, retries at 1, 2, 4, 8, 16, 30… min;
- output in `~/data/dr4_field_{b,a}/`, outside every repository.

The service is open: ESA anonymous jobs stop at 60 s (E53), and ARI's DR4 holdings are unknown.

The server WHERE holds only cuts that are the same in DR4 as in DR3 *and* shared by both methods. Every other cut
is applied locally from downloaded columns, so each open choice in §4 stays open. This follows the frozen DR2
practice (`cuts.server_lo_b`) and E53.

### 3.1 Method B (HS19-style, as ported in E54–E55; 0.015 excess coefficient)
```sql
SELECT g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.parallax_over_error, g.pmra, g.pmdec,
       g.radial_velocity, g.radial_velocity_error, g.radial_velocity_origin, g.rv_nb_transits,
       g.rv_renormalised_gof, g.rv_single_outlier_probability, g.has_systemic_rv, g.grvs_mag, g.external_apparent_grvs,
       g.phot_g_mean_mag, g.phot_g_mean_flux, g.phot_bp_mean_flux, g.phot_rp_mean_flux, g.bp_rp,
       g.phot_bp_mean_flux_over_error, g.phot_rp_mean_flux_over_error, g.visibility_periods_used,
       g.astrometric_chi2_al, g.astrometric_n_good_obs_al, g.astrometric_gof_al, g.astrometric_excess_noise,
       g.astrometric_params, g.astrometry_origin, g.ruwe, g.unreliable_astrometry,
       a.mean_parallax_factor_al,                                   -- cut 2 (restorable)
       r.rv_template_teff, r.rv_chisq_pvalue, r.rv_amplitude_robust, -- RV quality / binarity (field only)
       f.non_single_star,                                           -- binarity flag (+ NSS-table join, §1.4)
       s.mh_gspspec_calib, s.flags_gspspec,                         -- for a later metallicity-matched line
       n.dr3_source_id, n.angular_distance AS dr3_sep_mas,          -- route to BJ21 distances
       e.r_med_geo, e.r_lo_geo, e.r_hi_geo, e.r_med_photogeo, e.flag AS bj21_flag
FROM gaiadr4.gaia_source AS g
LEFT JOIN gaiadr4.all_source_astrometry AS a ON a.source_id = g.source_id
LEFT JOIN gaiadr4.all_source_rvs        AS r ON r.source_id = g.source_id
LEFT JOIN gaiadr4.all_source_flags      AS f ON f.source_id = g.source_id
LEFT JOIN gaiadr4.ap_rvs                AS s ON s.source_id = g.source_id
LEFT JOIN gaiadr4.dr3_neighbourhood     AS n ON n.source_id = g.source_id AND n.probable_match = 'true'
LEFT JOIN external.gaiaedr3_distance    AS e ON e.source_id = n.dr3_source_id
WHERE g.radial_velocity IS NOT NULL                 -- RV required
  AND g.parallax_over_error > 10                    -- cut 1
  AND g.visibility_periods_used > 8                 -- cut 3
  AND g.rv_nb_transits > 5                          -- cut 7
  AND g.phot_bp_mean_flux_over_error > 10           -- cut 9
  AND g.phot_rp_mean_flux_over_error > 10           -- cut 10
  AND g.source_id >= {lo} AND g.source_id < {hi}
```
- **Applied locally**, each a §4 decision:
  - the 5p restriction (`astrometric_params`);
  - cut 2 (`mean_parallax_factor_al`);
  - cut 4 (UWE with n−5 or n−6, or `ruwe`);
  - cut 5 (`astrometric_gof_al` < 3);
  - cut 6 (no DR4 column);
  - cut 8 (excess rebuilt as (f_BP + f_RP)/f_G with 0.015);
  - the binarity exclusion and RV-origin rule;
  - the distance.
- A DR4 source with more than one probable DR3 neighbour gives several rows; keep the closest locally.
- *Option, if size forces it:* also put the looser rebuilt cut 8 (0.0015) and `astrometric_gof_al < 3` on the server.
  The effect is in §3.3.

### 3.2 Method A (Hu et al. cuts as in Kayla's field, E45/E51)
```sql
SELECT g.source_id, g.ra, g.dec, g.parallax, g.pmra, g.pmdec, g.radial_velocity, g.phot_g_mean_mag, g.bp_rp,
       g.ag, g.ebpminrp, g.extinction_origin,                       -- consolidated; or x.ag_gspphot, x.ebpminrp_gspphot
       g.parallax_over_error, g.visibility_periods_used, g.astrometric_chi2_al, g.astrometric_n_good_obs_al,
       g.astrometric_gof_al, g.ruwe, g.phot_g_mean_flux, g.phot_bp_mean_flux, g.phot_rp_mean_flux,
       g.radial_velocity_origin, g.has_systemic_rv, f.non_single_star,   -- binarity
       x.ag_gspphot, x.ebpminrp_gspphot
FROM gaiadr4.gaia_source AS g
LEFT JOIN gaiadr4.all_source_flags AS f ON f.source_id = g.source_id
LEFT JOIN gaiadr4.ap_xp            AS x ON x.source_id = g.source_id
WHERE g.radial_velocity IS NOT NULL AND g.parallax > 0.4 AND g.parallax_over_error > 10
  AND g.visibility_periods_used > 8 AND g.astrometric_gof_al < 3 AND g.ruwe < 1.4 AND g.rv_nb_transits > 5
  AND g.phot_bp_mean_flux_over_error > 10 AND g.phot_rp_mean_flux_over_error > 10
  AND (g.phot_bp_mean_flux + g.phot_rp_mean_flux) / g.phot_g_mean_flux > 1.0 + 0.0015 * POWER(g.bp_rp, 2)
  AND (g.phot_bp_mean_flux + g.phot_rp_mean_flux) / g.phot_g_mean_flux < 1.3 + 0.06 * POWER(g.bp_rp, 2)
  AND g.source_id >= {lo} AND g.source_id < {hi}
```
- UWE with n−5 is applied locally, as in her script.
- The main-sequence cut, Bayestar19 fallback, d < 600 pc, halo cut and UVW are local, as in Method A for DR3.
- Her `ruwe < 1.4` is applied to the DR4 `ruwe`, whose definition changed (§1.6).

### 3.3 Test slice: row counts and disk (E81)
- **Slice:** `gaiadr4.gaia_source` with `random_index < 1,000,000`, a random 1/2000 of the table, with the
  server WHERE of §3.1 and all local-cut columns (`src.dr4_stage0.q_slice`). Field stars only.
  - Authenticated job, 13:13–13:38, 26,601 rows. Cached in `data/raw/gaia_dr4/` (gitignored).
  - Estimates are the slice counts × 2000. The Poisson error is about 0.7 %; field density varies with the sky,
    but the slice is random over the sky.
- **Method B** (§3.1 + local cuts, 0.015 excess):

  | step (cumulative) | slice | full sky |
  |---|---|---|
  | server cuts | 26,601 | 53.2 M |
  | `astrometric_params` ∈ {31, 95} | 26,601 | 53.2 M |
  | cut 2, −0.23 < `mean_parallax_factor_al` < 0.36 | 26,555 | 53.1 M |
  | cut 4, UWE with n−5 | 26,249 | 52.5 M |
  | cut 5, `astrometric_gof_al` < 3 | 23,530 | 47.1 M |
  | cut 6 (no DR4 column; not applied) | 23,530 | 47.1 M |
  | cut 8, rebuilt excess with 0.015 | **23,156** | **46.3 M** |

  - **The literal E54 port (`astrometric_params = 31`) keeps 0 slice stars:** all 26,601 are 95 (6p).
  - Single-step alternatives against the last row: no 5p/6p restriction 46.3 M; cut 2 not applied 46.3 M;
    UWE with n−6 46.3 M; UWE replaced by `ruwe` < 1.4 46.3 M; excess coefficient 0.0015 46.3 M. Each changes the
    count by under 0.1 %.
  - `astrometric_gof_al` < 3 is the only cut that bites (−10 %).
- **Method A** (Kayla's WHERE): server cuts 53.2 M → parallax > 0.4: 41.7 M → UWE: 41.1 M → gof_al < 3: 36.5 M →
  `ruwe` < 1.4: 36.5 M (no further loss) → rebuilt excess with 0.0015: **35.9 M**.
- **Disk** (gzipped CSV, bytes per row measured on the slice):
  - **Method B: 212 B/row → about 9.8 GB** after all cuts (11.3 GB if only the §3.1 server WHERE is applied).
  - **Method A: 131 B/row → about 4.7 GB** (7.0 GB with the shared server WHERE only).
  - **Free disk is 20 GiB (90 % used). Both fields as drafted need about 14.5 GB, so they cannot both be
    downloaded with a safe margin.** Options: drop columns not needed for a frozen choice, put gof_al < 3 and the
    excess cut on the server once frozen, download one method at a time, or free space. This is the user's
    decision.
- **Method B survivors (descriptive, field only):**
  - median G = **15.0**. The hosts are about 9–13 and the DR3 controls had a median of 14.2 (E62), so the DR4
    field is deeper still;
  - `radial_velocity_origin` = `all_source_rvs` for 23,119, NSS models for 37;
  - `non_single_star` ≠ 0 for 584 (2.5 %);
  - `mh_gspspec_calib` present for 45.9 %;
  - BJ21 `r_med_geo` by the same source_id for 99.5 %.
- **NSS-astrometry stars never reach the field.** Every server survivor has `astrometry_origin` =
  `all_source_astrometry`. Stars whose astrometry comes from an NSS model have a null `gaia_source` parallax (the
  known issue, §1.4), so `parallax_over_error > 10` drops them on the server. Eight WASP hosts have NSS
  astrometry (§2). A host/field-symmetric rule must take parallax from the `astrometry_origin` table in the field
  query too (decision 22).
- **RV coverage (corrected in E83):** 41,843 of the 10⁶ slice rows have `gaia_source.radial_velocity`
  (×2000 ≈ 83.7 M, matching the documented about 85 M valid). E81's "about 248 M" counted `radial_velocity_origin`,
  which is filled for every RVS-processed star, including invalid ones (≈ 248 M = the documented about 250 M with a
  single-star RV). The field condition `radial_velocity IS NOT NULL` was correct.
- **Shrunk Method B field (E83):** about 9.25 M rows, 1.8 GB after local cuts. See E83 and `notes/dr4_status.md`.
- **DR3 for scale:** 15,968,381 rows (E61), against about 53 M here before local cuts.

## 4. Decisions the DR4 pre-registration must make

None of these is made here. Where DR3 practice exists, it is cited.

**A. Status, scope and inference**
1. Which question is confirmatory: Method B Δ (frozen test B form), Method A σ_W, the σ_U deficit hinted at in
   E72/E76, or the metallicity-matched Δ (E72). The DR3 results are exploratory (E52), so every DR3 pattern was
   found in data that overlap DR4. State which DR4 tests are independent of that, and how.
2. The decision rule and interval: the percentile bootstrap with a fixed control median (H), or joint host–control
   resampling (J). E76/E77 showed that the verdict depends on this. Also the α level, one- or two-sided, and the
   six-case reading (descriptive in DR3, E54 item 9).
3. The primary statistic: HS19 eq. 1, σ_tot, σ_W, per-component σ, or ratios; the statistic for a "U-specific"
   claim; and multiplicity control across components and methods.
4. Number of control samples and bootstrap resamples. New seed labels (`src/seeds.py`, collision test).
5. Comparison lines to carry: DR2 frozen, DR3 exploratory, the same stars across releases (as §3.6 of the DR3 plan).
6. Power or expected precision, stated before running (as E77).

**B. Host sample and crossmatch**
7. Membership: the frozen amendment 1 set of 107 (E39), unchanged, or updated for new WASP planets. The EBLM set
   of 79 (frozen EBLM pre-registration).
8. DR3 → DR4 identification rule: `probable_match` plus closest; what to do with several probable matches, no
   match, or a changed source_id; and whether to require agreement with the independent cone check (§2).
9. Hosts whose DR4 astrometry or RV comes from an **NSS model** (`astrometry_origin` / `radial_velocity_origin`
   ≠ the single-star table): keep, drop, or use the single-star value from `all_source_*`. This matters
   especially for EBLMs, which are known SB1s, and for hosts with known companions
   (the four close-companion hosts of E54 item 3).
10. Host RV source: archive `st_radv` (D6, frozen) vs Gaia DR4. Keep rejecting archive RVs that cite Gaia (E54
    item 10)? For EBLMs: our γ fits (frozen D) vs `radial_velocity_sys` / NSS centre-of-mass velocities. The latter
    are RV-derived and must not be looked at before freezing.
11. The 9 hosts lacking GSP-Spec in DR3: is DR4 coverage re-checked only after the freeze?

**C. Field selection (both methods)**
12. **`gaia_source` (consolidated) or `all_source_*` (single-star pipelines, DR3-like)** for astrometry, photometry
    and RV.
13. RV validity: published `gaia_source` RVs (valid only), or `all_source_rvs` with an explicit `_is_valid` and
    `rv_invalid_reason` rule. A magnitude limit (G_RVS ≤ 14 or ≤ 16)? The DR3 controls were about 1.5 mag fainter
    than the hosts (E62, E63).
14. Any RV zero-point or magnitude correction (Katz 2026; DR3 none, E54 item 7).
15. Astrometric solution type: E54 item 4 (`astrometric_params_solved = 31`) has a DR4 form,
    `astrometric_params = 31`. But DR4's standard model is 6-parameter, so decide 31 only, {31, 95}, or no
    restriction. Apply it to hosts as well (it removed 5 WASP hosts in DR3, E55).
16. Cut 2, now possible again via `mean_parallax_factor_al` (−0.23 … 0.36): restore it (exact HS19), or keep it
    dropped (DR3 port).
17. Cut 4: UWE with n−5 (literal), n−6 (DR4 convention), or DR4 `ruwe` (and the threshold).
18. Cut 5: `astrometric_gof_al` < 3 on the recalibrated DR4 statistic.
19. Cut 6: there is no `astrometric_excess_noise_sig`. Drop it, or replace it, e.g. by a gof_al threshold or the
    rescaled ε_R.
20. Cut 8: the excess factor rebuilt from fluxes, (f_BP + f_RP)/f_G with 0.015 (literal) or 0.0015 (Kayla). Or a
    DR4 alternative (`correlation_metric_r`?). The DR4 BP/RP calibration differs from DR2's, which the 0.015 band
    was fitted to.
21. **Binarity exclusion for the field:** none (as before), or exclude `non_single_star ≠ 0`, NSS-table members,
    `has_systemic_rv`, `rv_assumed_sb2`, or large `rv_amplitude_robust` / small `rv_chisq_pvalue`, and apply the
    same rule to hosts. Given the known issues, use the tables, not only the flag.
22. Known-issue handling: null parallax for NSS-astrometry sources; duplicate sources closer than 120 mas;
    unreliable G flags.
23. Planet-host removal from the field (D17 / E61 item 2): build the NEA host lists with DR4 IDs.

**D. Distances, extinction, main sequence, kinematics**
24. Method B distance: BJ21 `r_med_geo` via `dr3_neighbourhood` (EDR3-based; DR4 has no table), 1/parallax with or
    without `tentative_parallax_bias`, or a DR4 distance catalogue if one appears. Stars without a distance are
    dropped and counted (D16).
25. Parallax zero point: apply `tentative_parallax_bias` (new, "tentative")?
26. Extinction: Method B STILISM (frozen). Method A: `ap_xp` GSP-Phot vs `gaia_source.ag` (consolidated, with the
    known ESP-HS issue), then Bayestar19 (E59/E60 order).
27. MS selection with DR4 photometry: same ZAMS polynomial and 1 mag cut? Does the G/BP/RP passband change move
    the sequence?
28. Kinematic frame: unchanged (LSR 11.1, 12.24, 7.25; R0 8.3 kpc, z_sun 27 pc), and the DR4 epoch J2017.5 for
    positions.

**E. Matching and metallicity**
29. Method B matching: z bins + colour 0.025 (frozen). Add G or distance matching, given the DR3 depth problem
    (E62: controls about 1.8× farther and 1.5 mag fainter)?
30. Metallicity: DR4 `mh_gspspec_calib` (official calibration) vs uncalibrated + the E66 polynomial. Define a
    quality cut, since flag character 13 changed. Window ±0.1 / ±0.2 dex (E72). Hosts and field on the same scale.
31. Teammate [Fe/H] (private): a cross-check only, or not used.
32. Method A: pool definitions (E61), close-companion exclusions (E54 item 3), d < 600 pc.

**F. Operations**
33. Service and download plan (ESA vs ARI; anonymous limits), disk budget (§3.3), and a field-freeze hash before
    any host velocity is read.
34. The order of operations that keeps hosts and EBLMs blind: freeze, then the field, then the host DR4
    velocities.

**G. Open questions for the advisor (E84)**
35. Non-standard astrometry origins (PROPOSED in the draft, user's choice; to confirm with the advisor).
    - Main rule: include stars of every `astrometry_origin`, with parallax/error from the origin table.
    - The fit-quality cuts (UWE, `astrometric_gof_al`) apply to standard (`all_source_astrometry`) solutions only.
      For a non-standard origin, DPAC's acceptance of that solution stands in for them.
    - The same rule applies to hosts (98 standard, 9 non-standard) and field.
    - Sensitivity check (exploratory): standard-origin stars only, hosts and field.
    - Is accepting DPAC's NSS/environment solution an adequate substitute for the HS19 fit-quality cuts?
36. `visibility_periods_used` is 0 in `gaia_source` for every non-standard origin. The draft takes the
    `all_source_astrometry` value instead, and a star is excluded where that is 0 or missing (user decision,
    E84; the first version skipped the cut there).

## 5. Documentation answers (Stage 0 addition; schema and documentation only)

Answered from the column listing (`archive_inventory.json`) and the documentation pages linked below, read on
2026-12-02. No host or EBLM value was queried for this section.

**Q1. Where are parallax and proper motion for stars whose `gaia_source` values are blank because of a
binary-model solution?**
- They are in the NSS table named in `gaia_source.astrometry_origin`:
  - **JerkColour** (2,995,624 sources): `gaiadr4.nss_acceleration_astro`, where `solution_type = 'JerkColour'`;
  - **OrbitalPoorlyConstrained** (539,790) and **AstroSpectroSB2** (1,108): `gaiadr4.nss_two_body_orbit`, where
    `solution_type` is one of those two.
- **Columns:** `parallax`, `parallax_error`, `pmra`, `pmra_error`, `pmdec`, `pmdec_error` (mas, mas yr⁻¹). They have
  the same names in both tables; `gaiadr4.nss_multiple_orbits` has the same set.
- Join on `source_id`. The known-issue page gives the recovery query: affected sources have
  `astrometry_origin IN ('nss_acceleration_astro','nss_two_body_orbit') AND parallax IS NULL`.
- In these cases `astrometric_params` gives the parameters expected, not those tabulated in `gaia_source`.
- The same bug left fewer than 20 sources apparently unmatched in `dr3_neighbourhood`. It also explains the 4
  hosts without a probable match in §2.
- Sources: [known issues, "Missing proper motion and parallax…"](https://www.cosmos.esa.int/web/gaia/dr4-known-issues#MissingPMParallax);
  [nss_two_body_orbit](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html);
  [gaia_source](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) (`astrometry_origin`).

**Q2. Do DR4 orbit (SB1) solutions include a centre-of-mass (systemic) velocity?** Yes, in three places:
- **`gaiadr4.nss_two_body_orbit.center_of_mass_velocity`** (km s⁻¹), "the radial velocity of the centre of mass
  for SB1, SB2, Pulsation (and orbits plus ScanAngle) solutions". Uncertainty:
  **`center_of_mass_velocity_error`**, from the solution's covariance matrix. `nss_multiple_orbits` has the same
  two columns.
- `gaiadr4.rvs_two_body_orbit.center_of_mass_velocity` / `center_of_mass_velocity_error` (LIA SB1 orbits), with
  `center_of_mass_vel_semi_ampl_corr`.
- `gaiadr4.all_source_rvs.radial_velocity_sys` / `radial_velocity_sys_error`, when `has_systemic_rv` is true (it
  copies the `rvs_two_body_orbit` value). `gaia_source.radial_velocity` holds the systemic value when
  `radial_velocity_origin` is an NSS table.
- **Blinding note:** these are RV-derived. 75 of 79 EBLMs and 3 WASP hosts have an NSS two-body orbit (§2). The
  columns would give an independent systemic velocity for the EBLMs, competing with our frozen γ fits. They are
  therefore in `src.dr4_stage0.FORBIDDEN` (`center_of_mass_velocity` matches `velocit`, `radial_velocity_sys`
  matches `radial_velocity`) and were not read. Whether and when to use them is pre-registration decision 10.
- Sources: [nss_two_body_orbit](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html);
  [all_source_rvs](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html);
  [gaia_source](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) (`radial_velocity_origin`,
  `has_systemic_rv`).

**Q3. Which astrometric quality indicators does DR4 offer in place of DR3's RUWE / solution-type cuts?**
- **`astrometric_gof_al`:** the docs say "Starting with DR4, astrometric_gof_al is probably more useful than ruwe
  as a general goodness-of-fit measure", being approximately N(0, 1) for good fits, with "values exceeding, say,
  +3" a significantly bad fit. It also carries the significance of the excess noise, replacing DR3's
  `astrometric_excess_noise_sig`. `ruwe` is kept "for continuity", now against the standard **6-parameter**
  model, and is null for 2p and non-AGIS origins.
- **`unreliable_astrometry`** (`gaia_source`, `all_source_astrometry`; new).
  - It is evaluated only for 6p AGIS solutions (`astrometric_params` = 95, `astro_pipeline` = 3,
    `quality_flag` = 0).
  - It is true if R > 1.2; or `visibility_periods_used` < max(10, min(25, 5 + 40R)); or a duplicated, unblended
    source with |parallax| > 90 mas at |ecl_lat| < 15°. Here R = `astrometric_sigma5d_max` / γ4(G).
  - It is null otherwise (about 223 M sources) and true for about 441 M.
  - The docs warn that it "is raised for many perfectly reasonable and useful solutions" and "must be used with
    discretion". Where the two tables disagree, the `gaia_source` value is preferred.
- **`all_source_astrometry.quality_flag`** (bits: position error ellipse > 100 mas; astrometry from an older
  cycle/IDU; < 5 FoV transits; duplicate loser; spurious candidate) and **`spurious_class`** (attitude gaps,
  processing issues, no AGIS solution, single observation, bright-star spikes, SSO-only matches). 0 = high
  confidence.
- **Solution type:** `astrometric_params` (bit code: 31 = 5p, 95 = 6p, higher codes = acceleration, jerk or NSS)
  together with `astrometry_origin`. The 6p solution is the standard model in DR4, so a DR3-style
  "`astrometric_params_solved = 31`" cut has a different meaning (§2: 98 of 107 WASP hosts are 95).
- Also available: `astrometric_excess_noise` (rescaled ε_R; the docs advise studying its empirical distribution
  per sample), the IPD statistics (`ipd_gof_harmonic_amplitude`, `ipd_frac_multi_peak`, `ipd_frac_odd_win`,
  `ipd_frac_high_gof`), `duplicated_source` / `astrometric_duplicate_source_id`, the `gaiadr4.spurious_signal`
  table and `tentative_parallax_bias`.
- **Documentation §4.6.5, "Possible filtering for higher-quality subsets":** there is no single recommended cut.
  - Users are "encouraged to investigate possibilities of defining higher-quality subsets which are adapted to
    their specific scientific questions".
  - Example 1, from a DR4 validation paper: `quality_flag = 0 & astrometric_gof_al < 8 &
    astrometric_sigma5d_max < 5 mas`.
  - Example 2, stricter: also only 6p (`astrometric_params = 95`, removes about 5 M) and only `blended = 0`
    (removes about 2 M). It keeps more than 1,600 M sources but "more strongly disfavours binaries and sources in
    crowded fields".
  - The section warns that filtering "may result in a scientific disadvantage for stellar population studies".
  - Hernandez et al. (2026), "The astrometric solution", is listed as *submitted* in the DR4 bibliography. It was
    not found publicly and **was not read**.
  - Source: [§4.6.5](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/ssec_cu3ast_recomm_quality_astro.html).
- Sources: [gaia_source](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) (`astrometric_gof_al`, `ruwe`,
  `unreliable_astrometry`, `astrometric_params`, `astrometric_excess_noise`);
  [all_source_astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_astrometry.html) (`quality_flag`,
  `spurious_class`, `mean_parallax_factor_al`).

**Q4. Does DR4 provide spectroscopic metallicities (a GSP-Spec equivalent), and with what quality flags?** Yes:
`gaiadr4.ap_rvs` (GSP-Spec MatisseGauguin, from mean RVS spectra).
- **[M/H]:**
  - `mh_gspspec` (median, with `_lower`/`_upper` = 16th/84th percentiles);
  - **`mh_gspspec_calib`** (+`_lower_calib`, `_upper_calib`): calibrated "using literature references". In DR3,
    users applied the Recio-Blanco et al. (2023) polynomial themselves (E66).
  - Also `feh_gspspec`, `alphafe_gspspec(_calib)`, `teff`/`logg_gspspec(_calib)`, and an ANN version
    (`mh_gspspec_ann`, …). Epoch-spectra means and SDs: `mh_gspspec_epoch_mean/std`,
    `mh_gspspec_epoch_ntransits`.
  - Individual abundances are in `gaiadr4.ap_chem`.
  - `gaia_source.mh` is **not** necessarily spectroscopic. Its origin is `ap_origin`, which can be `ap_xp`
    (GSP-Phot), `ap_hot`, `ap_emission` or `vari_rrlyrae`, and it carries a known issue (ESP-HS values for 71,213
    sources).
- **Quality flags:**
  - `flags_gspspec` is a character chain, 0 = best, 9 = worst.
  - Parameter flags 1–16: vbroadT/G/M, vradT/G/M, fluxNoise (0–5, 9), extrapol (0–4, 9), neg_flux, nanFlux,
    emission, nullFluxErr, **13 validVbroad (DR3: KMgiantPar)**, and the new **14 variabilityFlag**,
    **15 Mflag**, **16 loggCalibFlag**.
  - Abundance flags start at character 17.
  - `flags_gspspec_ann` is the ANN chain.
- **Recommended filtering (documentation §16.3.4):** "As for Gaia DR3, we recommend to use calibrated values
  rather than the not-calibrated ones, and make use of the flags … for filtering". Three suggested starting
  selections:
  - **GS** (General Sample, 32.1 M): (logg_cal ≥ 3.6 or Teff_cal ≥ 4150 K or (logg_cal ≤ 2.4 and Teff_cal ≥ 3800 K))
    and [M/H]_cal ≤ 0.75.
  - **MQ** (Medium Quality, 9.5 M): GS, plus:
    - Teff_cal > 3500 K, 0 < logg_cal < 5;
    - errors (half the 16–84 % range) Teff < 375 K, logg < 0.5, [M/H] < 0.25;
    - vbroadT/G/M < 2 when S/N < 15;
    - vradT, vradG, vradM < 2;
    - fluxNoise < 4, extrapol < 3, Mflag < 3;
    - two Teff–logg exclusion clauses.
  - **HQ** (High Quality, 4.7 M): MQ, plus:
    - vbroadT + vbroadG + vbroadM = 0 when S/N < 15;
    - vradT = vradG = vradM = 0;
    - fluxNoise = 0, NegFlux = 0, nanFlux = 0, emission = 0, nullFluxErr = 0.
  - These are "a suggested initial filtering".
  - The DR4 calibration of [M/H] depends on logg, Teff **and vbroad** (each broadening interval uses its own
    grid). The [M/H] bias against the literature before calibration is about −0.13 dex.
  - Table 16.14 indexes the flag characters from 0 (validVbroad = 12), while the data model counts from 1
    (= 13). Character positions must be checked on real strings before coding.
  - Palicio et al. (2026a), "The General Stellar Parametriser from spectroscopy (GSP-Spec)", is listed as
    *submitted*. It was not found publicly and **was not read**. The §16.3.4 recommendations come from the
    documentation that cites it.
  - The E66 medium cut used DR3's character 13 = KMgiantPar, so it must be redefined (decision 30).
  - Source: [§16.3.4 GSP-Spec](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_gspspec.html).
- The calibration's validity range (for example in logg, relevant to dwarfs; E66) is not stated on the
  data-model page.
- Sources: [ap_rvs](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrophysical_parameters/ssec_dm_ap_rvs.html);
  [ap_xp](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrophysical_parameters/ssec_dm_ap_xp.html);
  [gaia_source](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) (`mh`, `ap_origin`);
  [known issues](https://www.cosmos.esa.int/web/gaia/dr4-known-issues).
