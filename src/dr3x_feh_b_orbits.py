"""EXPLORATORY (not pre-registered; DECISIONS E77). Mean U / mean V and galpy orbits (guiding radius, eccentricity),
hosts vs the +-0.2 dex [M/H] matched controls of E72 (dr3x_B_feh_02), 92 hosts.

    python -m src.dr3x_feh_b_orbits prep     # ast192-hj: regenerate + guard, subset, orbit inputs (private)
    ~/envs/galpy-08/bin/python src/dr3x_orbits_galpy.py data/private/feh_b_orbits/orbit_input.npz \
        data/private/feh_b_orbits/orbits.npz  # separate venv only
    python -m src.dr3x_feh_b_orbits stats    # ast192-hj: -> data/processed/dr3_exploratory/feh_b_orbits.json, figure

Intervals (E75/E77), both reported: H = host resample vs the fixed control median; J = host resample b_i paired with
control sample i (unmatched pairs dropped from both sides, D13b). Reading rule (E77): supported = H and J exclude 0;
suggestive = only H; not distinguishable from noise = neither.
"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import config, seeds
from . import dr3x_diag as D
from . import dr3x_feh_b as B
from . import dr3x_feh_b_comp as K
from . import dr3x_method_a as A
from . import dr3x_stage2 as S

HEADER = "EXPLORATORY — not pre-registered (DECISIONS E77): mean U/V and galpy orbits, hosts vs matched controls"
LABEL = "dr3x_B_feh_02"
PRIV = config.ROOT / "data" / "private" / "feh_b_orbits"
SAMPLES = PRIV / "samples.npz"
INP = PRIV / "orbit_input.npz"
ORB = PRIV / "orbits.npz"
OUT = A.OUT / "feh_b_orbits.json"
FIG = config.ROOT / "figures" / "feh_b" / "orbits_e_rg_hosts_vs_controls.png"
NB = 40000
S_SUB = 2000
ORBIT_PARAMS = dict(ro=8.2, zo=0.027, vo=220.0, vo_sens=233.0, t_gyr=5.0, n_steps=10001, staeckel_delta=0.4)
QS = (10, 25, 50, 75, 90)


# ----------------------------------------------------------------------------- prep (main env)
def regenerate(cfg):
    """E72 dr3x_B_feh_02 samples, regenerated and guarded as in E76."""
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
    return h, fld, smp, P


def subset_idx(cfg):
    rng = np.random.default_rng(np.random.SeedSequence([cfg["seed"], seeds.label_code("dr3x_B_orbit_subset"), 0]))
    return rng.choice(NB, S_SUB, replace=False)


def prep():
    cfg = config.load()
    h, fld, smp, P = regenerate(cfg)
    fi = smp.field_idx
    assert np.array_equal(smp.fU, fld["U"].to_numpy(float)[fi])
    sub = subset_idx(cfg)
    Ps = P[sub]
    uniq = np.unique(Ps[Ps >= 0])                                # usable-field positions needing an orbit
    rows = fld.iloc[fi[uniq]]
    sm = np.asarray(cfg["kinematics"]["solar_motion_kms"], float)
    cols = {c: np.concatenate([h[c].to_numpy(float), rows[c].to_numpy(float)]) for c in ("l", "b", "U", "V", "W")}
    d = np.concatenate([h["dist_pc"].to_numpy(float), rows["dist_pc"].to_numpy(float)]) / 1e3
    PRIV.mkdir(parents=True, exist_ok=True)
    np.savez(INP, **cols, d_kpc=d, is_host=np.arange(len(d)) < len(h), solar_motion=sm, **ORBIT_PARAMS)
    np.savez(SAMPLES, P=P, sub=sub, uniq=uniq, hv=h[["U", "V", "W"]].to_numpy(float),
             cv=np.column_stack([smp.fU, smp.fV, smp.fW]), n_usable=smp.n_usable)
    S.log(f"prep: {len(h)} hosts, subset {S_SUB} samples, {len(uniq)} unique control stars -> {INP}")


# ----------------------------------------------------------------------------- statistics (main env)
def label(H, J):
    exH, exJ = (not (lo <= 0 <= hi) for lo, hi in (H, J))
    return "supported" if exH and exJ else "suggestive" if exH else "not distinguishable from noise"


def delta_hj(hval, cval, P, bH, bJ, fn):
    """hval (N,), cval (M,) at usable positions (NaN allowed); P (n,N) control samples; bH host resamples for H;
    bJ (n,N) host resamples paired with the rows of P for J. fn: nan-aware numpy reduction, applied along the
    last axis (one value per sample / resample)."""
    f = fn
    fn = lambda a: f(a, axis=-1)                                                         # noqa: E731
    miss = P < 0
    cs = fn(np.where(miss, np.nan, cval[np.clip(P, 0, None)]))
    cmed = float(np.median(cs))
    host = float(fn(hval))
    hH = fn(hval[bH])
    Pj = np.take_along_axis(P, bJ, axis=1)
    mj = Pj < 0
    hJ = fn(np.where(mj, np.nan, hval[bJ]))
    cJ = fn(np.where(mj, np.nan, cval[np.clip(Pj, 0, None)]))
    H, J = K.ci(hH - cmed), K.ci(hJ - cJ)
    return {"host": host, "control_median": cmed, "control_16_84": [float(x) for x in np.percentile(cs, [16, 84])],
            "delta": host - cmed, "ci95_H": H, "ci95_J": J, "n_draws_H": len(bH), "n_draws_J": len(bJ),
            "label": label(H, J)}


def ks_d(x, pooled_sorted):
    """Two-sample KS distance between sample x and a large sorted pooled sample (exact)."""
    x = np.sort(x[np.isfinite(x)])
    n, m = len(x), len(pooled_sorted)
    fr = np.searchsorted(pooled_sorted, x, "right") / m
    fl = np.searchsorted(pooled_sorted, x, "left") / m
    i = np.arange(1, n + 1)
    return float(max(np.max(i / n - fl), np.max(fr - (i - 1) / n), np.max(np.abs(i / n - fr)), np.max(np.abs(fl - (i - 1) / n))))


def distribution(hval, cval, Ps, bH):
    pooled = cval[Ps[Ps >= 0]]
    pooled = np.sort(pooled[np.isfinite(pooled)])
    out = {"n_pooled": int(len(pooled))}
    hb = hval[bH]
    for q in QS:
        out[f"p{q}"] = {"host": float(np.nanpercentile(hval, q)), "host_ci95": K.ci(np.nanpercentile(hb, q, axis=1)),
                        "pooled_controls": float(np.percentile(pooled, q))}
    dh = ks_d(hval, pooled)
    dc = np.array([ks_d(cval[p[p >= 0]], pooled) for p in Ps])
    out["ks"] = {"D_host": dh, "D_control_samples_median": float(np.median(dc)),
                 "fraction_control_samples_D_ge_host": float(np.mean(dc >= dh))}
    return out


def ecdf_band(cval, Ps, grid):
    E = np.empty((len(Ps), len(grid)))
    for i, p in enumerate(Ps):
        v = np.sort(cval[p[p >= 0]])
        v = v[np.isfinite(v)]
        E[i] = np.searchsorted(v, grid, "right") / len(v)
    return np.percentile(E, [16, 84], axis=0)


def figure(he, ce, hr, cr, Ps):
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
    for ax, hv, cv, xl, rng in ((axs[0], he, ce, "orbital eccentricity e", (0, 0.5)),
                                (axs[1], hr, cr, "guiding radius R_g (kpc)", (5.5, 10.5))):
        grid = np.linspace(*rng, 400)
        lo, hi = ecdf_band(cv, Ps, grid)
        pooled = np.sort(cv[Ps[Ps >= 0]])
        pooled = pooled[np.isfinite(pooled)]
        ax.fill_between(grid, lo, hi, color="0.75", step="post", label="control samples, 16–84 %")
        ax.step(grid, np.searchsorted(pooled, grid, "right") / len(pooled), where="post", color="0.25",
                label=f"pooled matched controls ({Ps.shape[0]:,} samples)")
        hs = np.sort(hv[np.isfinite(hv)])
        ax.step(np.r_[rng[0], hs], np.arange(len(hs) + 1) / len(hs), where="post", color="#d95f02", lw=1.8,
                label=f"hosts (N = {len(hs)})")
        ax.set(xlabel=xl, ylabel="cumulative fraction", xlim=rng, ylim=(0, 1))
        ax.legend(loc="lower right", fontsize=8)
    fig.suptitle("Method B, ±0.2 dex [M/H] matched controls; galpy MWPotential2014, R0 = 8.2 kpc, v0 = 220 km/s",
                 fontsize=10)
    fig.text(0.5, 0.005, "EXPLORATORY — not pre-registered (DECISIONS E77)", ha="center", fontsize=9, color="#b00")
    fig.tight_layout(rect=(0, 0.04, 1, 0.95))
    fig.savefig(FIG, dpi=150)
    plt.close(fig)


def stats():
    cfg = config.load()
    s = np.load(SAMPLES)
    o = np.load(ORB)
    P, sub, uniq, hv, cv = s["P"], s["sub"], s["uniq"], s["hv"], s["cv"]
    N = len(hv)
    assert N == 92 and np.array_equal(sub, subset_idx(cfg))
    R = {"header": HEADER, "control_samples": f"{LABEL} (E72), regenerated; guard passed", "n_hosts": N,
         "n_samples": NB, "orbit_params": ORBIT_PARAMS, "solar_motion_kms": cfg["kinematics"]["solar_motion_kms"],
         "galpy_guards": {"sun_vT_kms": float(o["guard_sun_vT"]), "max_uvw_readback_err_kms": float(o["guard_max_uvw_err"])}}

    # 1. mean U, mean V (all 40,000 samples)
    bm = K.boot_idx(cfg, "dr3x_B_meanuv_boot", N)
    R["1_mean_uv"] = {}
    for j, k in enumerate("UV"):
        r = delta_hj(hv[:, j], cv[:, j], P, bm, bm, np.nanmean)
        r["host_se"] = float(np.std(hv[:, j]) / np.sqrt(N))
        R["1_mean_uv"][k] = r
    ss = {k: float(np.median(np.nanmean(np.where(P[sub] < 0, np.nan, cv[np.clip(P[sub], 0, None), j]), axis=1)))
          for j, k in enumerate("UV")}
    R["1_mean_uv"]["subset_control_medians"] = ss

    # 2. orbits: map per-star values to hosts and usable positions
    M = int(s["n_usable"])
    vals = {}
    for k in ("e", "rg", "rg_sens"):
        c = np.full(M, np.nan)
        c[uniq] = o[k][N:]
        vals[k] = (o[k][:N], c)
    lzpos = o["lz_pos"]
    Ps = P[sub]
    bo = K.boot_idx(cfg, "dr3x_B_orbit_boot", N)
    bJ = bo[:S_SUB]
    R["2_orbits"] = {"n_unique_control_stars": int(len(uniq)), "n_subset_samples": S_SUB,
                     "lz_le_0": {"hosts": int((~lzpos[:N]).sum()), "controls": int((~lzpos[N:]).sum())},
                     "e_numeric_minus_staeckel_hosts_median_abs": float(np.median(np.abs(o["e"][:N] - o["e_staeckel"][:N])))}
    for k, name in (("e", "eccentricity"), ("rg", "guiding_radius_kpc")):
        hval, cval = vals[k]
        R["2_orbits"][name] = {"median": delta_hj(hval, cval, Ps, bo, bJ, np.nanmedian),
                               "distribution": distribution(hval, cval, Ps, bo)}
    hval, cval = vals["rg_sens"]
    R["2_orbits"]["guiding_radius_kpc_vo233"] = {"median": delta_hj(hval, cval, Ps, bo, bJ, np.nanmedian)}
    R["reading"] = {"key_delta_meanV": R["1_mean_uv"]["V"]["label"],
                    "direction_meanV": "younger (+)" if R["1_mean_uv"]["V"]["delta"] > 0 else "inner Galaxy (-)"}
    figure(vals["e"][0], vals["e"][1], vals["rg"][0], vals["rg"][1], Ps)
    A.write_json(OUT, R)
    return R


if __name__ == "__main__":
    {"prep": prep, "stats": stats}[sys.argv[1]]()
