"""Write one target list covering every spectrum, for the Slurm job array.

usage (from the project root, i.e. the folder holding combined_s1d_* and paws_replication/):
    python paws_replication/cluster/make_targets.py > paws_replication/cluster/targets_all.txt

Line format (same as wsl/run_batch.sh): <name> <spectrum_rel> <outdir_rel> <resolution>
CORALIE coordinate IDs (e.g. 000858N025642) are renamed to J-names (J0008+02).
"""
import glob
import os

SETS = [  # (glob, run folder, resolving power)
    ("combined_s1d_harps/combined_s1d_harps/*_combined.fits", "harps", 115000),
    ("combined_s1d_eblm07/combined_s1d_eblm07/*_combined.fits", "coralie07", 60000),
    # CORALIE after the Nov 2014 upgrade; R~60000 assumed as for C07 (check before final analysis)
    ("combined_s1d_eblm14/combined_s1d_eblm14/*_combined.fits", "coralie14", 60000),
]


def jname(stem):
    if stem.startswith("J"):
        return stem
    ra, sign, dec = stem[:4], ("+" if stem[6] == "N" else "-"), stem[7:9]
    return f"J{ra}{sign}{dec}"


for pattern, inst, R in SETS:
    for path in sorted(glob.glob(pattern)):
        stem = os.path.basename(path).replace("_combined.fits", "")
        name = jname(stem)
        print(f"{name} {path.replace(os.sep, '/')}paws_replication/runs/{inst}/{name} {R}")
