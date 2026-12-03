"""Monte Carlo seed labels: derivation, registry, and the amendment-1 guard (DECISIONS D19, E36).

Derivation (D19): every random stream is np.random.SeedSequence([20191021, code, tail]), where
code = sum of the label's character codes (`label_code`) and tail is the stream tag of the call
site: the chunk index c for control samples (0..7 for 40,000 iterations in chunks of 5,000),
99 for bootstraps, 2 / 3 for eblm_kinematics C-2 / evolved fraction, 11 / 12 for eblm_width, and
no tail for hu2026_checks / eblm_compare.control_width. numpy's SeedSequence ignores trailing zero
words, so [seed, code] and [seed, code, 0] are the same stream.

REGISTRY lists every label the project uses, with its tails. tests/test_seeds.py checks that no
two labels produce the same stream, and that the amendment-1 labels share no code with any label.

Labels starting with "wasp_a1_" belong to the rerun of amendment 1. `label_code` refuses them unless
the frozen amendment exists at the repository root, matches its recorded SHA-256, is committed, and its
freeze commit is an ancestor of origin/victoria-barriola-08 after a git fetch (E36 item g, E37).
"""
import hashlib
import subprocess

from .config import ROOT

MASTER = 20191021
CHUNKS = tuple(range(8))            # 40,000 / 5,000
A1_PREFIX = "wasp_a1_"
FROZEN_PREREG_SHA256 = {"PREREG_wasp_kinematics_2026-11-04.txt":
                        "fece9b6608624c8213d1fb5fa96a6223bc07f5328adf820bd133db4a3490ecc4"}
A1_GLOB = "PREREG_wasp_kinematics_amendment1_*.txt"
REMOTE, REMOTE_BRANCH = "origin", "victoria-barriola-08"   # the freeze must be on this branch (E37)

_POWER_SETS = ["WASP, all distances", "WASP, d < 600 pc", "WASP, d < 600 pc, 0.5-1.5",
               "WASP, d < 600 pc, Dec < 0 (proxy for a South-only sample)"]


def _reg():
    r = {}
    for k in ("hj_table1", "hj", "longp"):                                  # phase1 / pipeline
        r[k] = CHUNKS
    for k in ("eblm_precision", "hj_precision"):                            # eblm_compare.control_width
        r[k] = ((),)
    for k in ["eblm_primary"] + [f"eblm_G{i}" for i in range(1, 12)]:      # eblm_kinematics.primary_block
        r[k] = CHUNKS + (99,)
    for k in ("eblm_c2", "eblm_G9c2"):
        r[k] = (2,)
    for k in ("I_main", "I_bw005", "I_bw02", "I_d05", "I_now"):
        r[k] = (3,)
    for k in ("w_e_zd", "w_e_z", "w_h_z", "w_h_zd"):                        # eblm_width (exploratory)
        r[k] = (11,)
    for k in ("w_sub_z", "w_sub_zd"):
        r[k] = (12,)
    for n in _POWER_SETS:                                                   # hu2026_checks (Stage E)
        r[f"hu_pow_hs19_{n}"] = r[f"hu_pow_hu_{n}"] = ((),)
    for k in ("hu_contrast_eblm", "a1_pow_hs19_all", "a1_pow_hs19_d600", "a1_contrast_eblm"):
        r[k] = ((),)
    # frozen WASP-only run (wasp_kinematics, E31)
    r["wasp_primary"] = CHUNKS + (99,)
    for i in range(1, 6):
        r[f"wasp_D{i}"] = CHUNKS + (99,)
    for k in ("eblm_wD3", "eblm_wD4", "eblm_wD5", "eblm_wD6"):
        r[k] = CHUNKS
    for k in ["wasp_C"] + [f"wasp_D{i}C" for i in range(1, 7)] + ["wasp_Eii"]:
        r[k + "_W"] = r[k + "_E"] = (99,)
    r["wasp_E_W"] = r["wasp_E_E"] = CHUNKS
    r["wasp_Ei"] = r["wasp_Eiii"] = (99,)
    r.update(AMENDMENT1)
    return r


# amendment 1, section 5 (draft revision 3)
AMENDMENT1 = {"wasp_a1_primary": CHUNKS + (99,), "wasp_a1_E_W": CHUNKS, "wasp_a1_Ei": (99,)}
for _i in range(1, 6):
    AMENDMENT1[f"wasp_a1_D{_i}"] = CHUNKS + (99,)
for _k in ["wasp_a1_C"] + [f"wasp_a1_D{_i}C" for _i in range(1, 7)] + ["wasp_a1_Eii"]:
    AMENDMENT1[_k + "_W"] = AMENDMENT1[_k + "_E"] = (99,)

# Phase 2 DR3 EXPLORATORY run (DECISIONS E52, E53; not pre-registered). Method A (Hu et al. as implemented by
# Kayla): one stream of 10,000 draws per sample, shared by sigma_W, sigma_tot and eq. 1. Method B (frozen DR2
# primary ported to DR3): control chunks 0-7 and bootstrap tail 99, as the frozen test B.
DR3X_PREFIX = "dr3x_"
DR3X = {"dr3x_A_val_hs19": ((),), "dr3x_A_val_tess": ((),), "dr3x_A_wasp": ((),),
        "dr3x_B_wasp": CHUNKS + (99,),
        # Stage 2 comparison line (E56): frozen test B on DR2 data for exactly the 101 Method B survivors
        "dr3x_B_dr2match": CHUNKS + (99,),
        # POST-HOC DIAGNOSTIC (E62): DR3 field restricted to DR2-field stars; D5 halo cut (5,000 + 5,000)
        "dr3x_B_diag_dr2field": CHUNKS + (99,), "dr3x_B_diag_halo": (0, 99),
        # EXPLORATORY metallicity-matched Method A (E69): one stream of 10,000 draws per variant
        "dr3x_A_feh_matched": ((),), "dr3x_A_feh_matched_w02": ((),), "dr3x_A_feh_matched_nick": ((),),
        "dr3x_A_feh_subset": ((),), "dr3x_A_feh_gsponly": ((),), "dr3x_A_feh_subset_nick": ((),),
        # EXPLORATORY metallicity-matched Method B (E71): chunks 0-7 + bootstrap tail 99
        "dr3x_B_feh_none": CHUNKS + (99,), "dr3x_B_feh_02": CHUNKS + (99,), "dr3x_B_feh_01": CHUNKS + (99,),
        # E73: controls restricted to stars with a medium GSP-Spec [M/H], no window
        "dr3x_B_feh_selonly": CHUNKS + (99,),
        # E75: host resample indices for the component / RV / shape tests of the E72 sigma_U deficit
        "dr3x_B_comp_boot": (99,), "dr3x_B_comp_pool50": (99,), "dr3x_B_comp_rv": (99,),
        # E77: mean U/V host resamples; choice of the 2,000 orbit control samples; orbit host resamples
        "dr3x_B_meanuv_boot": (99,), "dr3x_B_orbit_subset": (0,), "dr3x_B_orbit_boot": (99,)}

# DR4 WASP analysis (DECISIONS E82; DRAFT pre-registration prereg_drafts/DRAFT_PREREG_dr4_wasp_*.txt, not frozen).
# Every dr4_* stream refuses to start until the frozen pre-registration exists at the repository root, matches its
# .sha256, is committed, and its freeze commit is on origin/victoria-barriola-08 (`require_frozen_dr4`).
# Use `dr4_rng(label, tail)`, which always goes through `label_code`, never stream_entropy directly.
DR4_PREFIX = "dr4_"
DR4_GLOB = "PREREG_dr4_wasp_*.txt"
DR4 = {"dr4_B_feh02": CHUNKS + (99,),            # main: +-0.2 dex matched controls (0-7) and H host bootstrap (99)
       # EXPLORATORY lines (section 8 of the draft)
       "dr4_x_B_nofeh": CHUNKS + (99,),          # same pipeline without the [M/H] window (baseline)
       "dr4_x_comp_boot": (99,),                 # U/V/W components and |U| tail quantiles, host resamples
       "dr4_x_A_hu": ((),),                      # Hu et al. method (one stream of 10,000 draws)
       "dr4_x_eblm": CHUNKS + (99,),             # EBLM cross-check
       "dr4_x_ruwe": CHUNKS + (99,),             # RUWE < 1.4 added
       "dr4_x_nobinary": CHUNKS + (99,),         # all binary-solution stars removed from hosts and field
       "dr4_x_stdorigin": CHUNKS + (99,),        # standard (all_source_astrometry) origin only, hosts and field (E84)
       "dr4_x_hostcuts_astro": CHUNKS + (99,),   # labelled check: astrometric host cuts only (E87 item 1)
       "dr4_x_rv_dr4": CHUNKS + (99,)}           # check: Gaia DR4 host RVs in place of the frozen ones (E87 item 2)

REGISTRY = _reg()
REGISTRY.update(DR3X)
REGISTRY.update(DR4)
# Streams seeded without a label (entropy as numpy normalizes it; E38). Listed so the registry is complete.
UNLABELLED = {"eblm_compare.main: SeedSequence([seed, 7])": (MASTER, 7),
              "eblm_compare.astrometric_error: default_rng(seed=1)": (1,)}
# Two pairs of existing labels share a code (found 2026-11-10, E36). Their streams differ by tail
# (chunk 0 / bootstrap 99 vs eblm_width 11), so no stream is shared. Kept as is: changing them would
# change results already reported.
KNOWN_CODE_SHARES = {frozenset({"eblm_G2", "w_e_zd"}), frozenset({"eblm_G5", "w_h_zd"})}


def stream_entropy(label, tail=()):
    """The SeedSequence entropy of a stream (trailing zeros dropped, as numpy does)."""
    tail = tail if isinstance(tail, tuple) else (tail,)
    e = [MASTER, sum(map(ord, label)), *tail]
    while e and e[-1] == 0:
        e.pop()
    return tuple(e)


def _sha256(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _git_clean_and_tracked(root, paths):
    for p in paths:
        rel = str(p.relative_to(root))
        if subprocess.run(["git", "-C", str(root), "ls-files", "--error-unmatch", rel],
                          capture_output=True).returncode != 0:
            return f"{rel} is not committed"
        if subprocess.run(["git", "-C", str(root), "diff", "--quiet", "HEAD", "--", rel],
                          capture_output=True).returncode != 0:
            return f"{rel} differs from the committed version"
    return None


def _freeze_commit_on_remote(root, paths, remote=REMOTE, branch=REMOTE_BRANCH):
    """git fetch <remote> <branch>, then require the last commit touching `paths` to be an ancestor of
    <remote>/<branch>. Returns an error string or None."""
    rel = [str(p.relative_to(root)) for p in paths]
    c = subprocess.run(["git", "-C", str(root), "log", "-n", "1", "--format=%H", "--", *rel],
                       capture_output=True, text=True).stdout.strip()
    if not c:
        return "no freeze commit found"
    f = subprocess.run(["git", "-C", str(root), "fetch", "--quiet", remote, branch], capture_output=True, text=True)
    if f.returncode != 0:
        return f"git fetch {remote} {branch} failed ({f.stderr.strip()[:200]})"
    a = subprocess.run(["git", "-C", str(root), "merge-base", "--is-ancestor", c,
                        f"refs/remotes/{remote}/{branch}"], capture_output=True)
    if a.returncode != 0:
        return f"the freeze commit {c[:7]} is not an ancestor of {remote}/{branch}"
    return None


def require_frozen_amendment(root=ROOT, remote=REMOTE, branch=REMOTE_BRANCH):
    """Raise unless exactly one frozen amendment 1 exists, matches its committed .sha256, cites the
    frozen WASP pre-registration's hash, and its freeze commit is on <remote>/<branch> after a fetch.
    Returns the amendment path."""
    found = sorted(root.glob(A1_GLOB))
    if len(found) != 1:
        raise RuntimeError(f"amendment 1 is not frozen: expected one {A1_GLOB} at the repository root, "
                           f"found {len(found)}. The wasp_a1_* rerun refuses to run (DECISIONS E36).")
    txt = found[0]
    side = txt.with_suffix(".sha256")
    if not side.exists():
        raise RuntimeError(f"{txt.name} has no recorded hash ({side.name}); the rerun refuses to run.")
    rec = side.read_text().split()[0].lower()
    if _sha256(txt) != rec:
        raise RuntimeError(f"{txt.name} does not match its recorded SHA-256; the rerun refuses to run.")
    text = txt.read_text()
    if not all(h in text for h in FROZEN_PREREG_SHA256.values()):
        raise RuntimeError(f"{txt.name} does not cite the frozen pre-registration's hash; refusing.")
    for name, h in FROZEN_PREREG_SHA256.items():
        if _sha256(root / name) != h:
            raise RuntimeError(f"{name} no longer matches its frozen hash; refusing.")
    err = _git_clean_and_tracked(root, [txt, side])
    if err:
        raise RuntimeError(f"{err}; the rerun refuses to run until the frozen amendment is committed.")
    err = _freeze_commit_on_remote(root, [txt, side], remote, branch)
    if err:
        raise RuntimeError(f"{err}; the rerun refuses to run until the freeze commit is on {remote}/{branch}.")
    return txt


def require_frozen_dr4(root=ROOT, remote=REMOTE, branch=REMOTE_BRANCH):
    """Raise unless exactly one frozen DR4 WASP pre-registration (DR4_GLOB) exists at the repository root, matches
    its committed .sha256, and its freeze commit is on <remote>/<branch> after a fetch (E82). Returns its path."""
    found = sorted(root.glob(DR4_GLOB))
    if len(found) != 1:
        raise RuntimeError(f"the DR4 pre-registration is not frozen: expected one {DR4_GLOB} at the repository "
                           f"root, found {len(found)}. dr4_* streams refuse to run (DECISIONS E82).")
    txt = found[0]
    side = txt.with_suffix(".sha256")
    if not side.exists():
        raise RuntimeError(f"{txt.name} has no recorded hash ({side.name}); dr4_* streams refuse to run.")
    if _sha256(txt) != side.read_text().split()[0].lower():
        raise RuntimeError(f"{txt.name} does not match its recorded SHA-256; dr4_* streams refuse to run.")
    err = _git_clean_and_tracked(root, [txt, side])
    if err:
        raise RuntimeError(f"{err}; dr4_* streams refuse to run until the frozen pre-registration is committed.")
    err = _freeze_commit_on_remote(root, [txt, side], remote, branch)
    if err:
        raise RuntimeError(f"{err}; dr4_* streams refuse to run until the freeze commit is on {remote}/{branch}.")
    return txt


def label_code(label, root=ROOT):
    """Seed code of a label (sum of character codes; D19). wasp_a1_* labels require the frozen amendment;
    dr4_* labels require the frozen DR4 pre-registration (E82)."""
    if label.startswith(A1_PREFIX):
        require_frozen_amendment(root)
    if label.startswith(DR4_PREFIX):
        if label not in DR4:
            raise KeyError(f"{label} is not a registered dr4_ label")
        require_frozen_dr4(root)
    return sum(map(ord, label))


def dr4_rng(label, tail, seed=MASTER, root=ROOT):
    """The only way to make a dr4_* generator: goes through label_code (the freeze guard) first."""
    import numpy as np
    return np.random.default_rng(np.random.SeedSequence([seed, label_code(label, root), tail]))
