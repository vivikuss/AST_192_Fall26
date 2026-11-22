"""EXPLORATORY (not pre-registered; DECISIONS E77), step (b): galpy orbits. Runs ONLY in the separate venv
~/envs/galpy-08 (never in ast192-hj); imports numpy and galpy only, nothing from src.

    ~/envs/galpy-08/bin/python src/dr3x_orbits_galpy.py data/private/feh_b_orbits/orbit_input.npz \
        data/private/feh_b_orbits/orbits.npz

Input npz: l, b [deg], d_kpc, U, V, W [km/s, LSR frame of kinematics.uvw], is_host (bool), solar_motion (U, V, W
of the Sun w.r.t. the LSR, km/s), ro, zo [kpc], vo, vo_sens [km/s], t_gyr, n_steps, staeckel_delta (natural units).
Output npz: e, rg (vo), rg_sens (vo_sens), lz_pos, e_staeckel (hosts; NaN elsewhere), guard values.
"""
import sys
import time

import numpy as np
from galpy.orbit import Orbit
from galpy.potential import MWPotential2014
from galpy.util.conversion import time_in_Gyr

BATCH = 1000          # 1000 orbits x 10,001 steps x 6 = 0.5 GB per batch


def orbits(x, idx, vo, sm):
    """galpy Orbit for rows idx; U, V, W heliocentric = LSR - solar motion; galpy solarmotion is [-U, V, W]."""
    hel = [x[k][idx] - s for k, s in zip("UVW", x["solar_motion"])]
    vxvv = np.column_stack([x["l"][idx], x["b"][idx], x["d_kpc"][idx], *hel])
    return Orbit(vxvv, lb=True, uvw=True, ro=float(x["ro"]), zo=float(x["zo"]), vo=vo,
                 solarmotion=[-sm[0], sm[1], sm[2]])


def main(inp, out):
    x = dict(np.load(inp))
    sm = x["solar_motion"]
    n = len(x["l"])
    vo, vos = float(x["vo"]), float(x["vo_sens"])
    # guard 1: the Sun (zero heliocentric velocity, at d -> 0) moves at vo + V_sun azimuthally
    sun = Orbit([0.0, 0.0, 1e-9, 0.0, 0.0, 0.0], lb=True, uvw=True, ro=float(x["ro"]), zo=float(x["zo"]), vo=vo,
                solarmotion=[-sm[0], sm[1], sm[2]])
    sun_vt = float(sun.vT())
    assert abs(sun_vt - (vo + sm[1])) < 1e-3, sun_vt
    ts = np.linspace(0.0, float(x["t_gyr"]), int(x["n_steps"])) / time_in_Gyr(vo, float(x["ro"]))   # natural units
    e = np.full(n, np.nan)
    rg = np.full(n, np.nan)
    rgs = np.full(n, np.nan)
    es = np.full(n, np.nan)
    lzpos = np.zeros(n, bool)
    max_uvw_err = 0.0
    t0 = time.time()
    for s in range(0, n, BATCH):
        idx = np.arange(s, min(s + BATCH, n))
        o = orbits(x, idx, vo, sm)
        # guard 2: galpy reads back the input (LSR) U, V, W
        for k, f, sv in zip("UVW", (o.U, o.V, o.W), sm):
            max_uvw_err = max(max_uvw_err, float(np.max(np.abs(f() + sv - x[k][idx]))))
        lz = o.Lz(use_physical=False)
        pos = lz > 0
        lzpos[idx] = pos
        if pos.any():
            rg[idx[pos]] = o[pos].rguiding(pot=MWPotential2014)
            rgs[idx[pos]] = orbits(x, idx[pos], vos, sm).rguiding(pot=MWPotential2014)
        h = x["is_host"][idx]
        if h.any():
            es[idx[h]] = o[h].e(analytic=True, type="staeckel", pot=MWPotential2014,
                                 delta=float(x["staeckel_delta"]))
        o.integrate(ts, MWPotential2014, method="dop853_c")
        e[idx] = o.e()
        print(f"{idx[-1] + 1}/{n} orbits, {time.time() - t0:.0f} s", flush=True)
    assert max_uvw_err < 1e-6, max_uvw_err
    np.savez(out, e=e, rg=rg, rg_sens=rgs, lz_pos=lzpos, e_staeckel=es, guard_sun_vT=sun_vt,
             guard_max_uvw_err=max_uvw_err)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
