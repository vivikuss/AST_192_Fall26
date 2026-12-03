"""Gaia DR4 Method B field download with the FROZEN query (PREREG_dr4_wasp_2026-12-03.txt, section 4; E83/E84).

    python -m src.dr4_field_b plan        # print the ADQL of one chunk (no network)
    python -m src.dr4_field_b download    # fetch every source_id range (resumable; authenticated ESA, E80)
    python -m src.dr4_field_b verify      # server COUNT(*) per leaf vs cached rows; duplicates

The query is dr4_stage0.q_slice_b(shrink_params) with `g.random_index < 1000000` replaced by a source_id range,
i.e. the same SELECT, joins and WHERE as the E84 slice whose row estimate was frozen. Field stars only.

Chunking: N_TOP equal source_id ranges up to 12*4^12*2^35; a range whose job does not finish within the time
limit is split in half (<name>a / <name>b), and a split range never keeps a file. Leaves are gzipped CSV with the
query next to them (a changed query invalidates a leaf). At most dr4_stage0.MAX_JOBS jobs at once; the E57 back-off
on 429 / dropped connections. Run under `caffeinate -i`.
"""
import gzip
import hashlib
import json
import shutil
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from . import dr4_stage0 as s

ROOT_DIR = Path.home() / "data" / "dr4_field_b"          # outside every repository (large)
N_TOP = 96
MAX_ID = 12 * 4 ** 12 * 2 ** 35
MIN_FREE_GB = 4.0
SPLIT_AFTER_S = 3600                                       # a job not COMPLETED within 1 h: split the range
SLICE = f"g.random_index < {s.SLICE_K}"
_STOP = threading.Event()


def frozen_template():
    p = json.load(open(s.OUT / "shrink_params.json"))
    q = s.q_slice_b(p)
    assert q.count(SLICE) == 1
    return q


def leaf_query(tmpl, lo, hi):
    return tmpl.replace(SLICE, f"g.source_id >= {lo} AND g.source_id < {hi}")


def top_ranges():
    step = MAX_ID // N_TOP
    return [(f"r{i:03d}", i * step, MAX_ID if i == N_TOP - 1 else (i + 1) * step) for i in range(N_TOP)]


def _paths(name):
    return ROOT_DIR / f"{name}.csv.gz", ROOT_DIR / f"{name}.adql"


def _key(q):
    return hashlib.sha1(q.encode()).hexdigest()


def leaf_complete(name, q):
    out, qp = _paths(name)
    if not (out.exists() and qp.exists() and qp.read_text().splitlines()[0] == f"-- sha1 {_key(q)}"):
        return False
    try:
        with gzip.open(out, "rt") as f:
            for _ in f:
                pass
        return True
    except Exception:
        return False


def fetch(tmpl, name, lo, hi):
    """Fetch one range, splitting it on a time limit. Returns the list of completed leaf names."""
    if _STOP.is_set():
        return []
    q = leaf_query(tmpl, lo, hi)
    if leaf_complete(name, q):
        return [name]
    if shutil.disk_usage(ROOT_DIR).free / 1e9 < MIN_FREE_GB:
        _STOP.set()
        s.log(f"  {name}: free disk below {MIN_FREE_GB} GB; stopping")
        return []
    for i in range(len(s.WAITS_MIN) + 1):
        try:
            tbl = s._run_once(q, f"dr4_field_b/{name}")
            break
        except s.Transient as err:
            e = str(err)
            if "still EXECUTING" in e or "ABORTED" in e or "time limit" in e.lower() or "execution" in e.lower():
                if hi - lo < 2 ** 35:
                    raise
                mid = lo + (hi - lo) // 2
                s.log(f"  {name}: {err}; splitting")
                return fetch(tmpl, name + "a", lo, mid) + fetch(tmpl, name + "b", mid, hi)
            if i == len(s.WAITS_MIN):
                raise
            s.log(f"  {name}: try {i + 1} failed: {err}; waiting {s.WAITS_MIN[i]} min")
            time.sleep(60 * s.WAITS_MIN[i])
    df = tbl.to_pandas()
    df.columns = [c.lower() for c in df.columns]
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
    out, qp = _paths(name)
    tmp = out.with_suffix(".tmp")
    df.to_csv(tmp, index=False, compression="gzip")
    tmp.rename(out)
    qp.write_text(f"-- sha1 {_key(q)}\n{q}\n")
    return [name]


def download():
    s.MAX_QUEUE_S = SPLIT_AFTER_S
    ROOT_DIR.mkdir(parents=True, exist_ok=True)
    for t in ROOT_DIR.glob("*.tmp"):
        t.unlink()
    tmpl = frozen_template()
    rs = top_ranges()
    done = []
    with s.session():
        with ThreadPoolExecutor(s.MAX_JOBS) as ex:
            futs = [ex.submit(fetch, tmpl, n, lo, hi) for n, lo, hi in rs]
            for f in futs:
                done += f.result()
    s.log(f"dr4_field_b: {len(done)} leaves complete")
    json.dump({"leaves": done, "template_sha1": _key(tmpl)}, open(ROOT_DIR / "leaves.json", "w"), indent=1)


def _leaf_bounds():
    """(name, lo, hi) of every cached leaf, from the range names (r###[ab]*)."""
    tops = {n: (lo, hi) for n, lo, hi in top_ranges()}
    out = []
    for p in sorted(ROOT_DIR.glob("r*.csv.gz")):
        name = p.name[:-len(".csv.gz")]
        lo, hi = tops[name[:4]]
        for ch in name[4:]:
            mid = lo + (hi - lo) // 2
            lo, hi = (lo, mid) if ch == "a" else (mid, hi)
        out.append((name, lo, hi))
    return out


def verify():
    """Server COUNT(*) per cached leaf with the same WHERE, against the cached rows; every top range covered."""
    s.MAX_QUEUE_S = SPLIT_AFTER_S
    tmpl = frozen_template()
    head, where = tmpl.split(" WHERE ", 1)
    frm = head[head.index(" FROM "):]
    leaves = _leaf_bounds()
    covered = sorted((lo, hi) for _, lo, hi in leaves)
    gaps = [(a, b) for (_, a), (b, _) in zip(covered[:-1], covered[1:]) if a != b]
    ok_cover = covered[0][0] == 0 and covered[-1][1] == MAX_ID and not gaps
    res, ids = [], []

    def one(leaf):
        name, lo, hi = leaf
        cq = f"SELECT COUNT(*) AS n{frm} WHERE {where}".replace(SLICE, f"g.source_id >= {lo} AND g.source_id < {hi}")
        n_srv = int(s.query(cq, f"dr4_field_b_count/{name}")["n"].iloc[0])
        df = pd.read_csv(_paths(name)[0], usecols=["source_id"])
        return {"leaf": name, "server": n_srv, "cached": len(df)}, df["source_id"].tolist()

    with s.session():
        with ThreadPoolExecutor(s.MAX_JOBS) as ex:
            for r, i in ex.map(one, leaves):
                res.append(r)
                ids += i
    bad = [r for r in res if r["server"] != r["cached"]]
    out = {"leaves": len(res), "server_total": sum(r["server"] for r in res),
           "cached_total": sum(r["cached"] for r in res), "mismatched": bad,
           "duplicates": len(ids) - len(set(ids)), "full_coverage": ok_cover, "gaps": gaps}
    json.dump(out, open(ROOT_DIR / "verify.json", "w"), indent=1)
    s.log(f"dr4_field_b verify: {out['leaves']} leaves, server {out['server_total']}, cached {out['cached_total']}, "
          f"mismatched {len(bad)}, duplicates {out['duplicates']}, full coverage {ok_cover}")
    return out


def load():
    """The whole downloaded field (only after verify passed)."""
    v = json.load(open(ROOT_DIR / "verify.json"))
    if v["mismatched"] or v["duplicates"] or not v["full_coverage"]:
        raise RuntimeError("dr4_field_b is not verified complete; refusing to load")
    return pd.concat([pd.read_csv(_paths(n)[0]) for n, _, _ in _leaf_bounds()], ignore_index=True)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "plan":
        n, lo, hi = top_ranges()[0]
        print(leaf_query(frozen_template(), lo, hi))
    elif cmd == "download":
        download()
    elif cmd == "verify":
        print(json.dumps(verify(), indent=1))
    else:
        print(__doc__)
