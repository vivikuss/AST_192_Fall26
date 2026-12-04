"""FROZEN DR4 analysis: WASP hot-Jupiter hosts vs the metallicity-matched field in Gaia DR4.

Pre-registration: PREREG_dr4_wasp_2026-12-03.txt (sections 3-10). Gaps in it are filled by DECISIONS E87
(decided before any host or EBLM velocity). Every dr4_* stream goes through seeds.dr4_rng / label_code, which
refuse to run unless the frozen file is committed and on origin/victoria-barriola-08.

    python -m src.dr4_wasp hosts_fetch    # DR4 rows of the 107 hosts (authenticated ESA; after the field download)
    python -m src.dr4_wasp host_counts    # hosts kept by each reading of the host cuts (E87 item 1); no velocity
    python -m src.dr4_wasp d17_fetch      # DR4 ids of the frozen planet-host lists (D17; E87 item 3)
    python -m src.dr4_wasp com_fetch      # center_of_mass_velocity of field stars with an orbit RV (E87 item 4)
    python -m src.dr4_wasp field          # process the verified field -> ~/data/dr4_field_b/processed/
    python -m src.dr4_wasp main           # main test, then checks, sensitivity and exploratory runs

Aggregates go to data/processed/dr4_wasp/ (gitignored) and DECISIONS.md; per-host values stay out of git.
"""
import json
import sys

import numpy as np
import pandas as pd

from . import config, extinction, hosts as H, kinematics, main_sequence, seeds
from . import dr3x_feh_b as B
from . import dr3x_feh_b_comp as C
from . import dr3x_hosts
from . import dr4_field_b as FB
from . import dr4_stage0 as s

ROOT = config.ROOT
PREREG = ROOT / "PREREG_dr4_wasp_2026-12-03.txt"
OUT = ROOT / "data" / "processed" / "dr4_wasp"
PRIV = ROOT / "data" / "private" / "dr4_wasp"
FIELD_PROC = FB.ROOT_DIR / "processed"
HOLD = OUT / "HOLD_main_test.json"                    # written by host_counts when the user's guard trips
STD = s.STANDARD
N = 40000
WINDOW = 0.2
DELTA_HS19 = 36.1825 - 42.8234                      # frozen section 7 (Phase 1, -6.64 km/s)
ZD = ["z", "dist_pc"]                               # section 5: z thinning joint with host distance quintiles
ORBIT_RV_TABLES = ("nss_two_body_orbit", "rvs_two_body_orbit")
CASE_TEXT = {1: "supports HS19", 2: "colder than HS19", 3: "smaller deficit",
             4: "no deficit and HS19-sized excluded", 5: "inconclusive", 6: "hotter"}
CASE_SENTENCE = {   # frozen section 7, verbatim where the file gives one
    1: "Case 1 implies a deficit that survives metallicity matching and is consistent with HS19's size. It does "
       "not show that HJs cause it, nor that its size equals HS19's.",
    4: "Case 4 excludes an HS19-sized deficit after matching. It does not exclude a smaller one: a deficit about "
       "half HS19's size (e.g. the DR3 matched -3.49 km/s) stays inside such an interval unless Delta comes out "
       "above about +0.5 km/s (N = 106).",
    5: "Case 5 means the data cannot tell an HS19-sized deficit from none. It is no evidence for or against HS19.",
}


def log(m):
    s.log(f"[dr4_wasp] {m}")


def is_nss(x):
    x = pd.Series(x).fillna("").astype(str)
    return x.str.startswith("nss_") | x.eq("rvs_two_body_orbit")


def case(lo, hi, d=DELTA_HS19):
    """Frozen six-case rule (section 7; PREREG_wasp_kinematics_2026-11-04.txt section B)."""
    if lo > 0:
        return 6
    if hi < d:
        return 2
    c0, cd = lo <= 0 <= hi, lo <= d <= hi
    if c0 and cd:
        return 5
    if cd:
        return 1
    if c0:
        return 4
    return 3


# ----------------------------------------------------------------------------- hosts
def host_ids():
    r = pd.read_csv(s.OUT / "hosts186_dr3_dr4.csv", usecols=["sample", "name", "dr3_source_id", "dr4_source_id"])
    r = r[r["sample"] == "WASP"].reset_index(drop=True)
    assert len(r) == 107
    return r


def q_hosts(ids):
    cols = (["g.source_id", "g.ra", "g.dec", "g.l", "g.b"] + s.astro_cols()
            + ["g.radial_velocity AS rv_dr4", "g.radial_velocity_error AS rv_dr4_error", "g.radial_velocity_origin",
               "g.rv_nb_transits", "g.phot_g_mean_mag", "g.phot_g_mean_flux", "g.phot_bp_mean_flux",
               "g.phot_rp_mean_flux", "g.phot_bp_mean_flux_over_error", "g.phot_rp_mean_flux_over_error", "g.bp_rp",
               "g.visibility_periods_used", "g.astrometric_chi2_al", "g.astrometric_n_good_obs_al",
               "g.astrometric_gof_al", "g.ruwe", "g.astrometry_origin", "a.mean_parallax_factor_al",
               "a.visibility_periods_used AS vpu_agis", "f.non_single_star", "g.rvs_spec_sig_to_noise"] + s.GSP_COLS)
    return (f"SELECT {', '.join(cols)} FROM gaiadr4.gaia_source AS g {s.ASTRO_JOINS} "
            "LEFT JOIN gaiadr4.all_source_astrometry AS a ON a.source_id = g.source_id "
            "LEFT JOIN gaiadr4.all_source_flags AS f ON f.source_id = g.source_id "
            "LEFT JOIN gaiadr4.ap_rvs AS s ON s.source_id = g.source_id "
            f"WHERE g.source_id IN ({', '.join(str(int(i)) for i in ids)})")


def hosts_fetch():
    r = host_ids()
    with s.session():
        s.query(q_hosts(r["dr4_source_id"]), "wasp107_dr4_frozen_rows")


def host_table(cfg):
    """107 hosts: DR4 rows + frozen RV (archive st_radv under D6, else Gaia DR3; E87 item 2) + dereddening."""
    r = host_ids()
    g = pd.read_csv(s._paths("wasp107_dr4_frozen_rows")[0])
    assert len(g) == 107 and g["source_id"].is_unique
    h = r.merge(g, left_on="dr4_source_id", right_on="source_id", how="left", validate="one_to_one")
    _, base_b, _ = dr3x_hosts.bases(cfg)                         # cached DR3 rows + archive RV columns (E55)
    rv = H.assign_rv(base_b.copy(), cfg)[["name", "rv", "rv_source"]]
    rv["rv_source"] = rv["rv_source"].replace({"gaia_dr2": "Gaia DR3"})   # the fallback column holds DR3 RVs
    h = h.merge(rv, on="name", how="left", validate="one_to_one")
    h["dist_pc"] = 1000.0 / h["parallax"]
    extinction.deredden(h, cfg)
    mq, _ = s.mq_pass(h)
    h["mh"] = h["mh_gspspec_calib"].where(mq)
    return h


def _server_like_steps(d):
    """Shared server cuts in the field's form (the frozen field WHERE, minus the field-only RV/colour/distance)."""
    poe = (d["parallax"] / d["parallax_error"]) > 10
    vpu_srv = (d["visibility_periods_used"] > 8) | d["astrometry_origin"].ne(STD)
    return [("cut 1 parallax/error > 10 (origin table)", poe),
            ("cut 3 server form (standard: gaia_source vpu > 8)", vpu_srv),
            ("rv_nb_transits > 5", d["rv_nb_transits"] > 5),
            ("BP flux_over_error > 10", d["phot_bp_mean_flux_over_error"] > 10),
            ("RP flux_over_error > 10", d["phot_rp_mean_flux_over_error"] > 10)]


def host_steps(h, cfg, reading):
    """Ordered (label, mask) steps. reading = 'literal' (main, E87 1) or 'astrometric' (labelled check)."""
    loc = dict(s.b_local_steps(h))                              # the field's own local masks (E84 rule)
    k2, k3, k4, k5, k8 = (next(k for k in loc if k.startswith(p))
                          for p in ("cut 2", "cut 3", "cut 4", "cut 5", "cut 8"))
    srv = _server_like_steps(h)
    if reading == "literal":
        steps = srv + [(k, loc[k]) for k in (k2, k3, k4, k5, k8)]
    elif reading == "astrometric":
        steps = [srv[0], (k2, loc[k2]), srv[1], (k3, loc[k3]), (k4, loc[k4])]
    else:
        raise ValueError(reading)
    steps.append(("main sequence (STILISM at 1000/parallax, published polynomial)",
                  pd.Series(main_sequence.on_main_sequence(h["M_G0"], h["bp_rp0"], cfg), index=h.index)))
    steps.append(("frozen RV available (archive under D6, else Gaia DR3)", h["rv_source"].ne("none")))
    steps.append(("GSP-Spec MQ [M/H] (section 3)", h["mh"].notna()))
    return steps


def apply_steps(h, steps):
    m, rows = pd.Series(True, index=h.index), []
    for lab, k in steps:
        m = m & pd.Series(k, index=h.index).fillna(False).astype(bool)
        rows.append({"step": lab, "n_after": int(m.sum())})
    return m, rows


def host_counts():
    """E87 item 1: hosts kept by each reading. Uses cut columns, presence of an RV and [M/H]; no velocity."""
    cfg = config.load()
    g = pd.read_csv(s._paths("wasp107_dr4_frozen_rows")[0])
    n_rows = int(host_ids()["dr4_source_id"].isin(g["source_id"]).sum())
    h = host_table(cfg)
    out = {"n_start": len(h), "n_with_dr4_row": n_rows, "n_mq_all_107": int(h["mh"].notna().sum())}
    for rd in ("literal", "astrometric"):
        m, rows = apply_steps(h, host_steps(h, cfg, rd))
        out[rd] = {"steps": rows, "n_final": int(m.sum()),
                   "n_final_standard_origin": int((m & h["astrometry_origin"].eq(STD)).sum())}
    # user guard (2026-12-03): hold the main test for the user if any of these holds
    why = []
    if out["literal"]["n_final"] < 90:
        why.append(f"literal reading keeps {out['literal']['n_final']} < 90 hosts")
    if n_rows != 107:
        why.append(f"{107 - n_rows} of the 107 hosts have no DR4 row")
    if out["n_mq_all_107"] != 106:
        why.append(f"{out['n_mq_all_107']} hosts pass the MQ filter, not the Stage 0 count 106")
    out["hold"] = why
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(OUT / "host_counts.json", "w"), indent=1)
    if why:
        json.dump({"hold": why}, open(HOLD, "w"), indent=1)
        log(f"HOLD before the main test: {why}")
    elif HOLD.exists():
        HOLD.unlink()
    return out


# ----------------------------------------------------------------------------- D17 field exclusion
def d17_fetch():
    """DR4 ids of the frozen Phase 1 host lists, via gaiadr4.dr3_neighbourhood (public ids)."""
    from . import dr3x_stage2 as S2
    cfg = config.load()
    ids, info = S2.planet_host_dr3_ids(cfg)                      # cached (E61)
    ids = sorted(ids)
    parts = []
    with s.session():
        for k in range(0, len(ids), 500):
            chunk = ids[k:k + 500]
            q = ("SELECT n.dr3_source_id, n.source_id AS dr4_source_id, n.angular_distance, n.magnitude_difference, "
                 "n.probable_match FROM gaiadr4.dr3_neighbourhood AS n "
                 f"WHERE n.dr3_source_id IN ({', '.join(str(int(i)) for i in chunk)})")
            parts.append(s.query(q, f"d17_planet_hosts_dr4_{k // 500:02d}"))
    t = pd.concat(parts, ignore_index=True)
    t["probable_match"] = t["probable_match"].astype(str).str.lower().isin(["true", "1"])
    best = t.sort_values(["probable_match", "angular_distance"], ascending=[False, True]).groupby("dr3_source_id").first()
    info.update({"n_dr3_ids": len(ids), "n_with_dr4": int(len(best)),
                 "n_probable": int(best["probable_match"].sum())})
    excl = set(best["dr4_source_id"].astype(np.int64)) | set(host_ids()["dr4_source_id"].astype(np.int64))
    info["n_excluded_dr4_ids"] = len(excl)
    OUT.mkdir(parents=True, exist_ok=True)
    pd.Series(sorted(excl), name="source_id").to_csv(FIELD_PROC.parent / "d17_exclude_dr4_ids.csv", index=False)
    json.dump({k: v for k, v in info.items() if k != "from_dr2_neighbourhood"}, open(OUT / "d17_info.json", "w"),
              indent=1)
    return info


# ----------------------------------------------------------------------------- orbit RVs (E87 item 4)
COM_GROUP = 4                                                      # top ranges per COM job


def q_com(lo, hi):
    tmpl = FB.frozen_template()
    head, where = tmpl.split(" WHERE ", 1)
    frm = head[head.index(" FROM "):]
    sel = ("SELECT g.source_id, g.radial_velocity_origin, g.radial_velocity, nto.center_of_mass_velocity AS com_nt, "
           "nto.solution_type AS nt_solution_type, rto.center_of_mass_velocity AS com_rt")
    joins = (" LEFT JOIN gaiadr4.nss_two_body_orbit AS nto ON nto.source_id = g.source_id "
             "AND g.radial_velocity_origin = 'nss_two_body_orbit' "
             "LEFT JOIN gaiadr4.rvs_two_body_orbit AS rto ON rto.source_id = g.source_id "
             "AND g.radial_velocity_origin = 'rvs_two_body_orbit'")
    w = where.replace(FB.SLICE, f"g.source_id >= {lo} AND g.source_id < {hi}")
    return f"{sel}{frm}{joins} WHERE {w} AND g.radial_velocity_origin IN ('nss_two_body_orbit', 'rvs_two_body_orbit')"


def com_fetch():
    """Field stars only. Job k covers COM_GROUP consecutive top ranges."""
    from concurrent.futures import ThreadPoolExecutor
    tops = FB.top_ranges()
    jobs = [(f"com_{i // COM_GROUP:02d}", tops[i][1], tops[min(i + COM_GROUP, len(tops)) - 1][2])
            for i in range(0, len(tops), COM_GROUP)]
    s.MAX_QUEUE_S = FB.SPLIT_AFTER_S
    with s.session():
        with ThreadPoolExecutor(s.MAX_JOBS) as ex:
            list(ex.map(lambda j: s.query(q_com(j[1], j[2]), f"dr4_field_com/{j[0]}"), jobs))


def com_table():
    tops = FB.top_ranges()
    names = [f"com_{i // COM_GROUP:02d}" for i in range(0, len(tops), COM_GROUP)]
    t = pd.concat([pd.read_csv(s._paths(f"dr4_field_com/{n}")[0]) for n in names], ignore_index=True)
    t["com"] = t["com_nt"].where(t["radial_velocity_origin"].eq("nss_two_body_orbit"), t["com_rt"])
    return t


# ----------------------------------------------------------------------------- field
FIELD_KEEP = ["source_id", "ra", "dec", "l", "b", "dist_pc", "bp_rp0", "M_G0", "rv", "U", "V", "W", "z", "mh",
              "is_std", "ruwe", "is_nobinary", "rv_from_com"]


def process_field():
    cfg = config.load()
    excl = set(pd.read_csv(FIELD_PROC.parent / "d17_exclude_dr4_ids.csv")["source_id"].astype(np.int64))
    com = com_table()
    multi = com["source_id"].duplicated(keep=False)
    # E92: a star with several orbit solutions has exactly one solution carrying a center_of_mass_velocity
    # (the others are astrometric-only, COM null); that solution's COM is used. Refuse if it were ever ambiguous.
    cw = com.dropna(subset=["com"])
    assert not (cw.groupby("source_id")["com"].agg(lambda x: x.round(6).nunique()) > 1).any(), "ambiguous COM"
    com_u = cw.drop_duplicates("source_id").set_index("source_id")["com"]
    FIELD_PROC.mkdir(parents=True, exist_ok=True)
    v = json.load(open(FB.ROOT_DIR / "verify.json"))
    assert not v["mismatched"] and not v["duplicates"] and v["full_coverage"], "field not verified"
    tally = {"server_rows": 0, "after_local_cuts": 0, "d17_removed": 0, "after_ms": 0, "with_mq_mh": 0,
             "orbit_rv_rows": 0, "orbit_rv_differs": 0, "orbit_rv_replaced": 0, "orbit_rv_multi_solution": 0}
    parts = []
    for name, _, _ in FB._leaf_bounds():
        df = pd.read_csv(FB._paths(name)[0])
        tally["server_rows"] += len(df)
        m = pd.Series(True, index=df.index)
        for _, k in s.b_local_steps(df):
            m &= k.fillna(False)
        df = df[m].reset_index(drop=True)
        tally["after_local_cuts"] += len(df)
        d17 = df["source_id"].isin(excl)
        tally["d17_removed"] += int(d17.sum())
        df = df[~d17].reset_index(drop=True)
        df["dist_pc"] = 1000.0 / df["parallax"]
        extinction.deredden(df, cfg)
        df = df[main_sequence.on_main_sequence(df["M_G0"], df["bp_rp0"], cfg)].reset_index(drop=True)
        tally["after_ms"] += len(df)
        # E87 item 4: orbit-solution RV origin -> that solution's center_of_mass_velocity where they differ
        orb = df["radial_velocity_origin"].isin(ORBIT_RV_TABLES)
        tally["orbit_rv_rows"] += int(orb.sum())
        cv = df["source_id"].map(com_u)
        diff = orb & cv.notna() & (np.abs(cv - df["radial_velocity"]) > 1e-6)
        tally["orbit_rv_differs"] += int(diff.sum())
        tally["orbit_rv_no_com"] = tally.get("orbit_rv_no_com", 0) + int((orb & cv.isna()).sum())
        tally["orbit_rv_multi_solution"] += int((orb & df["source_id"].isin(com.loc[multi, "source_id"])).sum())
        df["rv"] = np.where(diff, cv, df["radial_velocity"])
        df["rv_from_com"] = diff
        tally["orbit_rv_replaced"] += int(diff.sum())
        mq, _ = s.mq_pass(df)
        df["mh"] = df["mh_gspspec_calib"].where(mq)
        tally["with_mq_mh"] += int(df["mh"].notna().sum())
        df["is_std"] = df["astrometry_origin"].eq(STD)
        df["is_nobinary"] = (df["non_single_star"].fillna(0).eq(0) & ~is_nss(df["astrometry_origin"]).to_numpy()
                             & ~is_nss(df["radial_velocity_origin"]).to_numpy())
        kinematics.add_kinematics(df, cfg, rv_col="rv")
        parts.append(df[FIELD_KEEP])
        log(f"field leaf {name}: {len(df)} kept")
    f = pd.concat(parts, ignore_index=True)
    f.to_pickle(FIELD_PROC / "field_ms.pkl")
    tally["final_field"] = len(f)
    json.dump(tally, open(OUT / "field_tally.json", "w"), indent=1)
    return tally


# ----------------------------------------------------------------------------- Monte Carlo
def mc(smp, cfg, label, n=N):
    """As dr3x_feh_b.mc, with every stream from seeds.dr4_rng(label, chunk) (frozen section 10)."""
    every = cfg["monte_carlo"]["checkpoint_every"]
    picks = []
    for c, st in enumerate(range(0, n, every)):
        rng = seeds.dr4_rng(label, c, seed=cfg["seed"])
        picks.append(np.stack([smp.control(rng) for _ in range(min(every, n - st))]))
        log(f"[{label}] chunk {c + 1}/{-(-n // every)}")
    P = np.concatenate(picks)
    miss = P < 0
    ok = ~miss.any(axis=1)
    keys = ("hs19_eq1", "sigma_tot", "sigma_U", "sigma_V", "sigma_W")
    ctl, hst = {k: np.empty(n) for k in keys}, {k: np.empty(n) for k in keys}
    full = B._stats(smp.hU, smp.hV, smp.hW)
    pc = P[ok]
    for k, v in B._stats(smp.fU[pc], smp.fV[pc], smp.fW[pc]).items():
        ctl[k][ok] = v
        hst[k][ok] = full[k]
    for i in np.flatnonzero(~ok):                                   # D13b
        mm = ~miss[i]
        for k, v in B._stats(smp.fU[P[i][mm]], smp.fV[P[i][mm]], smp.fW[P[i][mm]]).items():
            ctl[k][i] = v
        for k, v in B._stats(smp.hU[mm], smp.hV[mm], smp.hW[mm]).items():
            hst[k][i] = v
    return P, ctl, hst, {k: float(v) for k, v in full.items()}


def boot_idx(label, n_host, cfg, n=N):
    rng = seeds.dr4_rng(label, 99, seed=cfg["seed"])
    return np.concatenate([rng.integers(0, n_host, (min(5000, n - st), n_host)) for st in range(0, n, 5000)])


def intervals(smp, P, ctl, full, bidx, stat="hs19_eq1"):
    """H: host resample vs the fixed control median. J (E75): host resample b_i paired with control sample i."""
    fn = (lambda U, V, W: kinematics.dispersion(U, V, W, "mean_abs")) if stat == "hs19_eq1" else \
         (lambda U, V, W: kinematics.dispersion(U, V, W, "rms"))
    hv = np.column_stack([smp.hU, smp.hV, smp.hW])
    cv = np.column_stack([smp.fU, smp.fV, smp.fW])
    cmed = float(np.median(ctl[stat]))
    hb = np.concatenate([fn(*(hv[bidx[a:a + 5000], j] for j in range(3))) for a in range(0, len(bidx), 5000)])
    H_ = hb - cmed
    Pj = np.take_along_axis(P, bidx, axis=1)
    dj = np.empty(len(bidx))
    for a in range(0, len(bidx), 2000):
        pj, bj = Pj[a:a + 2000], bidx[a:a + 2000]
        mj = pj < 0
        if not mj.any():
            dj[a:a + 2000] = fn(*(hv[bj, j] for j in range(3))) - fn(*(cv[pj, j] for j in range(3)))
        else:
            for r in range(len(pj)):
                k = ~mj[r]
                dj[a + r] = (fn(*(hv[bj[r][k], j] for j in range(3))) - fn(*(cv[pj[r][k], j] for j in range(3))))
    est = full[stat] - cmed
    return {"host": full[stat], "control_median": cmed, "delta": est,
            "ci95_H": C.ci(H_), "ci95_J": C.ci(dj), "boot_bias_H": float(H_.mean() - est),
            "control_sd": float(np.std(ctl[stat], ddof=1))}


def sampler(h, f, cfg, window):
    c = config.variant(cfg, **{"monte_carlo.match_vars": ZD})
    hmh, fmh = h["mh"].to_numpy(float), f["mh"].to_numpy(float)
    smp = B.FehSampler(h, f, c, hmh, fmh, window)
    return smp, c


def run(h, f, cfg, label, window=WINDOW, components=False, comp_label=None):
    smp, c = sampler(h, f, cfg, window)
    empty = smp.pool_sizes == 0
    if empty.any():
        # E88: a host with no field candidate at all (colour + window, usable field) is dropped BEFORE the z
        # weights are computed, as in E70/E71; names go to data/private/dr4_wasp/ only
        PRIV.mkdir(parents=True, exist_ok=True)
        h.loc[empty, ["name"]].assign(label=label).to_csv(PRIV / f"empty_pool_{label}.csv", index=False)
        h = h[~empty].reset_index(drop=True)
        smp, c = sampler(h, f, cfg, window)
        assert (smp.pool_sizes > 0).all()
    P, ctl, hst, full = mc(smp, c, label)
    bidx = boot_idx(label, smp.n_host, cfg)
    r = {"label": label, "n_hosts": smp.n_host, "n_dropped_empty_pool": int(empty.sum()), "window_dex": window, "n_usable_field": int(smp.n_usable),
         "pool_size_median": float(np.median(smp.pool_sizes)), "pool_size_min": int(smp.pool_sizes.min()),
         "hosts_in_empty_bins": int(smp.bin_info["n_hosts_in_empty_bins"]),
         "iters_with_unmatched_host": int((P < 0).any(axis=1).sum()),
         "fraction_controls_le_host": float(np.mean(ctl["hs19_eq1"] <= hst["hs19_eq1"])),
         "eq1": intervals(smp, P, ctl, full, bidx)}
    lo, hi = r["eq1"]["ci95_H"]
    r["case_H"] = case(lo, hi)
    r["case_J"] = case(*r["eq1"]["ci95_J"])
    if components:
        cb = boot_idx(comp_label, smp.n_host, cfg)
        r["sigma_tot"] = intervals(smp, P, ctl, full, cb, "sigma_tot")
        hv = np.column_stack([smp.hU, smp.hV, smp.hW])
        cv = np.column_stack([smp.fU, smp.fV, smp.fW])
        r["components"] = C.components(hv, cv, P, cb)
        r["abs_U_quantiles"] = C.quantile_shape(np.abs(smp.hU), np.abs(smp.fU), P, cb)
    return r


def main_run():
    cfg = config.load()
    seeds.require_frozen_dr4()
    hc = json.load(open(OUT / "host_counts.json"))
    if HOLD.exists() or hc.get("hold") != []:
        raise SystemExit(f"HOLD: the main test waits for the user ({HOLD}): {hc.get('hold')}")
    h0 = host_table(cfg)
    kinematics.add_kinematics(h0, cfg, rv_col="rv")
    f = pd.read_pickle(FIELD_PROC / "field_ms.pkl")
    lit, _ = apply_steps(h0, host_steps(h0, cfg, "literal"))
    ast, _ = apply_steps(h0, host_steps(h0, cfg, "astrometric"))
    hl = h0[lit].reset_index(drop=True)
    res = {"prereg": PREREG.name, "interpretation": "DECISIONS E87", "n_field": len(f)}
    log("main test")
    res["main"] = run(hl, f, cfg, "dr4_B_feh02", components=True, comp_label="dr4_x_comp_boot")
    json.dump(res, open(OUT / "results.json", "w"), indent=1, default=float)
    log("labelled check: astrometric host cuts")
    res["check_host_cuts_astrometric"] = run(h0[ast].reset_index(drop=True), f, cfg, "dr4_x_hostcuts_astro")
    log("check: Gaia DR4 host RVs")
    hr = hl.copy()                                   # E87 item 2: DR4 RV in place of the frozen one where it exists
    hr["rv"] = hr["rv_dr4"].where(hr["rv_dr4"].notna(), hr["rv"])
    kinematics.add_kinematics(hr, cfg, rv_col="rv")
    res["check_dr4_host_rv"] = run(hr, f, cfg, "dr4_x_rv_dr4")
    res["check_dr4_host_rv"]["n_hosts_with_dr4_rv"] = int(hl["rv_dr4"].notna().sum())
    log("sensitivity: standard origin only")
    res["sens_standard_origin"] = run(hl[hl["astrometry_origin"].eq(STD)].reset_index(drop=True),
                                      f[f["is_std"]].reset_index(drop=True), cfg, "dr4_x_stdorigin")
    log("sensitivity: RUWE < 1.4 (standard only)")
    hok = ~hl["astrometry_origin"].eq(STD) | (hl["ruwe"] < 1.4)
    fok = ~f["is_std"] | (f["ruwe"] < 1.4)
    res["sens_ruwe"] = run(hl[hok].reset_index(drop=True), f[fok].reset_index(drop=True), cfg, "dr4_x_ruwe")
    log("sensitivity: binary-solution stars removed")
    hnb = (hl["non_single_star"].fillna(0).eq(0) & ~is_nss(hl["astrometry_origin"]).to_numpy()
           & ~is_nss(hl["radial_velocity_origin"]).to_numpy())
    res["sens_nobinary"] = run(hl[hnb].reset_index(drop=True), f[f["is_nobinary"]].reset_index(drop=True), cfg,
                               "dr4_x_nobinary")
    log("exploratory: unmatched baseline (no [M/H] window)")
    res["expl_no_window"] = run(hl, f, cfg, "dr4_x_B_nofeh", window=None)
    res["expl_hu_sigma_w"] = "not run: needs the deferred Method A field (E87 item 7)"
    json.dump(res, open(OUT / "results.json", "w"), indent=1, default=float)
    return res


# ----------------------------------------------------------------------------- EBLM cross-check (E87 item 8)
def q_eblm(ids):
    return ("SELECT g.source_id, g.radial_velocity_origin, nto.center_of_mass_velocity AS com_nt, "
            "nto.center_of_mass_velocity_error AS com_nt_err, rto.center_of_mass_velocity AS com_rt, "
            "rto.center_of_mass_velocity_error AS com_rt_err FROM gaiadr4.gaia_source AS g "
            "LEFT JOIN gaiadr4.nss_two_body_orbit AS nto ON nto.source_id = g.source_id "
            "AND g.radial_velocity_origin = 'nss_two_body_orbit' "
            "LEFT JOIN gaiadr4.rvs_two_body_orbit AS rto ON rto.source_id = g.source_id "
            "AND g.radial_velocity_origin = 'rvs_two_body_orbit' "
            f"WHERE g.source_id IN ({', '.join(str(int(i)) for i in ids)})")


def eblm_fetch():
    r = pd.read_csv(s.OUT / "hosts186_dr3_dr4.csv", usecols=["sample", "name", "dr4_source_id"])
    r = r[r["sample"] == "EBLM"]
    assert len(r) == 79
    with s.session():
        s.query(q_eblm(r["dr4_source_id"]), "eblm79_dr4_com")


def eblm_crosscheck():
    """DR4 center_of_mass_velocity (the orbit solution radial_velocity_origin points to, as E87 item 4) vs the
    frozen CORALIE gamma. Aggregates only; per-system values go to data/private/dr4_wasp/."""
    from . import eblm_kinematics as EK
    cfg = config.load()
    r = pd.read_csv(s.OUT / "hosts186_dr3_dr4.csv", usecols=["sample", "name", "dr4_source_id"])
    r = r[r["sample"] == "EBLM"].reset_index(drop=True)
    g = pd.read_csv(s._paths("eblm79_dr4_com")[0])
    g["com"] = g["com_nt"].where(g["radial_velocity_origin"].eq("nss_two_body_orbit"), g["com_rt"])
    g["com_err"] = g["com_nt_err"].where(g["radial_velocity_origin"].eq("nss_two_body_orbit"), g["com_rt_err"])
    multi = int(g["source_id"].duplicated(keep=False).sum())
    # E92/E93: several orbit solutions -> the single one carrying a COM (asserted unique), as for the field
    dup = g["source_id"].duplicated(keep=False)
    gw = g[dup].dropna(subset=["com"])
    assert not (gw.groupby("source_id")["com"].agg(lambda x: x.round(6).nunique()) > 1).any(), "ambiguous COM"
    g = pd.concat([g[~dup], gw.drop_duplicates("source_id")], ignore_index=True)
    assert not g["source_id"].duplicated().any()
    gam = pd.read_csv(EK.GAMMA)
    gam = gam[gam["variant"] == "primary"].set_index("name")
    r["key"] = r["name"].str.replace("EBLM ", "", regex=False)
    r = r.merge(g[["source_id", "com", "com_err", "radial_velocity_origin"]], left_on="dr4_source_id",
                right_on="source_id", how="left")
    r["gamma"] = r["key"].map(gam["gamma"]).where(r["key"].map(gam["flag"]).eq("ok"))
    r["gamma_err"] = r["key"].map(gam["sigma_gamma"])
    ok = r["com"].notna() & r["gamma"].notna()
    d = (r.loc[ok, "com"] - r.loc[ok, "gamma"]).to_numpy(float)
    ce = np.sqrt(r.loc[ok, "com_err"] ** 2 + r.loc[ok, "gamma_err"] ** 2).to_numpy(float)
    rng = seeds.dr4_rng("dr4_x_eblm", 99, seed=cfg["seed"])
    bm = np.median(d[rng.integers(0, len(d), (N, len(d)))], axis=1)
    z = d / ce
    rob = lambda x: float(1.4826 * np.median(np.abs(x - np.median(x))))
    out = {"n_eblm": len(r), "n_with_dr4_com": int(r["com"].notna().sum()), "n_compared": int(ok.sum()),
           "n_multi_solution_rows_resolved": multi,
           "rv_origin_counts": r["radial_velocity_origin"].fillna("none").value_counts().to_dict(),
           "median_diff_kms": float(np.median(d)), "median_diff_ci95": C.ci(bm),
           "robust_scatter_diff_kms": rob(d), "robust_scatter_diff_over_err": rob(z)}
    out["agree"] = bool(abs(out["median_diff_kms"]) < 1.0 and out["robust_scatter_diff_over_err"] <= 2.0)
    PRIV.mkdir(parents=True, exist_ok=True)
    r.to_csv(PRIV / "eblm_com_vs_gamma.csv", index=False)
    if out["agree"]:
        t = pd.read_csv(ROOT / "data" / "eblm" / "targets_eblm4.csv", dtype={"source_id": "Int64"})
        t["rv"] = t["name"].map(r.set_index("name")["com"])
        t["rv_err"] = t["name"].map(r.set_index("name")["com_err"])
        t["rv_kind"], t["rv_ref"] = "gamma", "Gaia DR4 center_of_mass_velocity (E87 item 8)"
        p = PRIV / "targets_eblm4_dr4com.csv"
        t.to_csv(p, index=False)
        from . import pipeline
        e, _, _ = pipeline.target_sample(cfg, p, "eblm4")
        fld, _ = EK.field(cfg, t["source_id"].dropna())
        n = cfg["monte_carlo"]["n_iter"]
        blk, _ = EK.primary_block(e, fld, cfg, "dr4_x_eblm", n, n, ["z", "dist_pc"])
        out["eblm_vs_field_gaia_com"] = {"n": blk["n"], "delta": blk["B"]["delta_hat"], "ci95": blk["B"]["ci95"],
                                         "control_median": blk["control_median"],
                                         "frozen_reference": "EBLM primary +0.50 [-4.23, +4.71] (79, CORALIE gamma)"}
    json.dump(out, open(OUT / "eblm_crosscheck.json", "w"), indent=1, default=float)
    return out


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "hosts_fetch":
        hosts_fetch()
    elif cmd == "host_counts":
        print(json.dumps(host_counts(), indent=1))
    elif cmd == "d17_fetch":
        print(json.dumps(d17_fetch(), indent=1, default=str))
    elif cmd == "com_fetch":
        com_fetch()
    elif cmd == "field":
        print(json.dumps(process_field(), indent=1))
    elif cmd == "main":
        main_run()
    elif cmd == "eblm_fetch":
        eblm_fetch()
    elif cmd == "eblm":
        print(json.dumps(eblm_crosscheck(), indent=1, default=float))
    else:
        print(__doc__)
