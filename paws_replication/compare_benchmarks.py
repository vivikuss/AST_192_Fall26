"""Collect PAWS run outputs and compare them with published values.

usage: python compare_benchmarks.py runs/harps [runs/coralie07 ...]
Writes results_<instrument>.csv next to each run directory and prints a comparison table.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REF = pd.read_csv(os.path.join(HERE, "reference", "published_paws_eblm14_table3.csv"))


def read_params(path):
    if not os.path.exists(path):
        return {}
    d = pd.read_csv(path)
    return {r.Parameter: (r.Value, r.Errors) for r in d.itertuples()}


def collect(run_root):
    rows = []
    for name in sorted(os.listdir(run_root)):
        p = os.path.join(run_root, name)
        if not os.path.isdir(p):
            continue
        log = json.load(open(os.path.join(p, "run_log.json"))) if os.path.exists(os.path.join(p, "run_log.json")) else {}
        ew = read_params(os.path.join(p, "params.csv"))
        row = {"eblm": name, "snr": log.get("prep", {}).get("snr"), "rv": log.get("prep", {}).get("rv"),
               "vsini_est": log.get("ew", {}).get("vsini_est"), "ew_skipped": log.get("ew", {}).get("ew_skipped"),
               "n_fe": log.get("ew", {}).get("n_fe_lines")}
        for k, lab in [("teff", "teff"), ("logg", "logg"), ("MH", "feh"), ("vmic", "vmic")]:
            if k in ew:
                row[f"ew_{lab}"], row[f"ew_{lab}_err"] = ew[k]
        for tag in ["", "_fixmh"]:
            s = read_params(os.path.join(p, f"params_synth_pipeline{tag}.csv"))
            for k, lab in [("teff", "teff"), ("logg", "logg"), ("MH", "feh"), ("vsini", "vsini")]:
                if k in s:
                    row[f"syn{tag}_{lab}"], row[f"syn{tag}_{lab}_err"] = s[k]
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    for root in sys.argv[1:]:
        root = os.path.abspath(root)
        df = collect(root)
        out = df.merge(REF, on="eblm", how="left", suffixes=("", "_pub"))
        out.to_csv(os.path.join(os.path.dirname(root), f"results_{os.path.basename(root)}.csv"), index=False)
        show = ["eblm", "snr", "vsini_est", "ew_teff", "ew_logg", "ew_feh", "ew_vmic",
                "syn_teff", "syn_logg", "syn_feh", "teff", "logg", "feh"]
        show = [c for c in show if c in out.columns]
        print(f"== {root}  (teff/logg/feh without prefix = published)")
        print(out[show].round(2).to_string(index=False))
        if "syn_feh" in out and out["feh"].notna().any():
            d = (out["syn_feh"] - out["feh"]).dropna()
            if len(d):
                print(f"[Fe/H] synth - published: mean {d.mean():+.3f}, std {d.std():.3f}, N={len(d)}")


if __name__ == "__main__":
    main()
