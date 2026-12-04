"""DR4 STAGE 0: groundwork only (DECISIONS E79). No velocity, RV-derived quantity or dispersion of any WASP host or
EBLM is queried, read or computed.

    python -m src.dr4_stage0 inventory <vosi_tables.xml>   # archive table listing -> JSON inventory (no network)
    python -m src.dr4_stage0 hosts                          # DR3 -> DR4 crossmatch of the 107 WASP + 79 EBLM
    python -m src.dr4_stage0 slice                          # field test slice (random_index < SLICE_K), counts only
    python -m src.dr4_stage0 report                         # local summaries of the cached results (no network)

Service: ESA Gaia archive (ARI did not answer on 2026-12-02), through an AUTHENTICATED account (E80): one login per
run (`session`, credentials read by astroquery from ~/.gaia/credentials, never logged), logout at the end, at most
MAX_JOBS = 2 async jobs running at once. Each result is cached under data/raw/gaia_dr4/ with its ADQL (a changed
query invalidates the cache), so a rerun resumes. HTTP 429, timeouts, dropped connections and jobs left QUEUED are
retried with the E57 waits (1, 2, 4, 8, 16, 30, 30, 30, 30 min); a rejected query (ERROR) is not retried.

Hosts: DR3 source_ids from the E64 list (SHA-256 checked), cross-checked against data/processed/dr3_crossmatch/ (WASP)
and data/processed/eblm/eblm4_dr3_crosscheck.csv (EBLM). Every host query selects IDs, positions, magnitudes and
binarity/provenance flags only; `guard_select` refuses any velocity-like column before a query is sent, and
`guard_columns` refuses one in any result.
"""
import gzip
import hashlib
import io
import json
import re
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from .config import RAW

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed" / "dr4_stage0"
CACHE = RAW / "gaia_dr4"
LOG = ROOT / "logs" / "dr4_stage0.log"
TAP = "https://gea.esac.esa.int/tap-server/tap"

STAR_LIST = Path.home() / "Desktop" / "for_metallicity" / "hj_eblm_star_list.csv"
STAR_LIST_SHA256 = "0d9451ac3ef71dd51c872b83e423cf392156e40caac3a26f6f084e6563ed7230"     # E64
WASP_SUMMARY = ROOT / "data" / "processed" / "dr3_crossmatch" / "wasp107_dr2_dr3_summary.csv"
EBLM_SAMPLE = ROOT / "data" / "processed" / "eblm" / "eblm4_sample.csv"
EBLM_DR3 = ROOT / "data" / "processed" / "eblm" / "eblm4_dr3_crosscheck.csv"

N_GAIA_SOURCE = 2_000_033_276        # gaiadr4.gaia_source rows (DR4 content page, cosmos.esa.int/web/gaia/dr4)
SLICE_K = 1_000_000                  # random_index < SLICE_K: a random 1/2000 of gaia_source
CONE_ARCSEC = 2.0

WAITS_MIN = (1, 2, 4, 8, 16, 30, 30, 30, 30)       # E57 schedule, 10 tries
POLL_S = 15
MAX_QUEUE_S = 1800                                  # abort and back off if a job is not done within 30 min

# Velocity-like names, as dr3_crossmatch.FORBIDDEN plus DR4 RV/broadening products. `has_systemic_rv` and
# `radial_velocity_origin` are refused too: they are derived from the RV time series.
FORBIDDEN = re.compile(r"radial_velocity|(^|[._ ])rv|_rv|radv|vbroad|velocit|systemic|^[UVW]$|v_tot|vrad", re.I)


def log(msg):
    line = f"{datetime.now():%Y-%m-%d %H:%M:%S} {msg}"
    print(line, flush=True)
    LOG.parent.mkdir(parents=True, exist_ok=True)
    with open(LOG, "a") as fh:
        fh.write(line + "\n")


# ----------------------------------------------------------------------------- guards
def select_list(adql):
    """Column expressions of every SELECT ... FROM in the query (subqueries and UNION branches included)."""
    return [c.strip() for part in re.findall(r"SELECT\s+(.*?)\s+FROM\s", adql, flags=re.I | re.S)
            for c in part.split(",")]


# Allowed despite matching FORBIDDEN: not velocities (E83). rvs_spec_sig_to_noise = S/N of the mean RVS spectrum,
# needed by the GSP-Spec MQ selection.
ALLOWED = {"rvs_spec_sig_to_noise"}


def _forbidden(col):
    c = re.sub(r"'[^']*'", "", col)
    name = re.split(r"\s+AS\s+", c, flags=re.I)[-1].strip().split(".")[-1]
    src = c.split()[0].split(".")[-1] if c.split() else ""
    if name in ALLOWED and src in ALLOWED:
        return False
    return bool(FORBIDDEN.search(c))


def guard_select(adql):
    bad = [c for c in select_list(adql) if _forbidden(c)]
    if bad:
        raise SystemExit(f"host query refused: velocity-like column(s) selected: {bad}")


def guard_columns(cols):
    bad = [c for c in cols if FORBIDDEN.search(c) and c not in ALLOWED]
    if bad:
        raise SystemExit(f"host result refused: velocity-like column(s): {bad}")


# ----------------------------------------------------------------------------- slow ESA runner
class Transient(RuntimeError):
    """429, timeout, dropped connection, or a job still queued after MAX_QUEUE_S: back off and retry."""


class BadQuery(RuntimeError):
    """The archive rejected the query (job ERROR): never retried."""


def _key(adql):
    return hashlib.sha1(adql.encode()).hexdigest()


def _paths(name):
    return CACHE / f"{name}.csv.gz", CACHE / f"{name}.adql"


def cached(name, adql):
    out, q = _paths(name)
    return out.exists() and q.exists() and q.read_text().splitlines()[0] == f"-- sha1 {_key(adql)}"


# Authenticated ESA session (E80): one login per run, logout at the end; at most MAX_JOBS async jobs at once.
# Login/logout output is suppressed so that no account detail reaches stdout or the log; credentials are read by
# astroquery from the file and never handled here.
CREDENTIALS = Path.home() / ".gaia" / "credentials"
MAX_JOBS = 2
SOCKET_TIMEOUT_S = 120                                  # as gaia_tap (config gaia.network.socket_timeout_s)
_SESSION = {"gaia": None}
_HTTP_LOCK = __import__("threading").Lock()             # serialise HTTP calls on the one shared client
_SLOTS = __import__("threading").BoundedSemaphore(MAX_JOBS)


class session:
    """`with session(): ...` logs in once and always logs out."""

    def __enter__(self):
        import contextlib
        from astroquery.gaia import GaiaClass
        import socket
        socket.setdefaulttimeout(SOCKET_TIMEOUT_S)      # a dropped connection must not block forever (E83)
        g = GaiaClass(show_server_messages=False)
        for i in range(len(WAITS_MIN) + 1):                 # the login request itself can be dropped on busy days
            try:
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    g.login(credentials_file=str(CREDENTIALS))
                break
            except Exception as err:                         # message not logged: it could echo account details
                import http.client
                network = isinstance(err, (ConnectionError, TimeoutError, http.client.HTTPException))
                busy = re.search(r"\b(429|50[0234])\b", str(err)) is not None      # never retry 401/403
                if i == len(WAITS_MIN) or not (network or busy):
                    log(f"ESA: login failed ({type(err).__name__}); giving up")
                    raise SystemExit("ESA login failed") from None
                log(f"ESA: login try {i + 1} failed ({type(err).__name__}); waiting {WAITS_MIN[i]} min")
                time.sleep(60 * WAITS_MIN[i])
        _SESSION["gaia"] = g
        log("ESA: logged in (authenticated session)")
        return g

    def __exit__(self, *exc):
        import contextlib
        g, _SESSION["gaia"] = _SESSION["gaia"], None
        try:
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                g.logout()
            log("ESA: logged out")
        except Exception as err:
            log(f"ESA: logout failed ({type(err).__name__})")
        return False


_TRANSIENT_RE = re.compile(r"\b429\b|rate limit|maximum number of jobs|timed? ?out|timeout|time ?limit|exceeded|"
                           r"connection|remote end|temporarily|\b50[0234]\b", re.I)
_PERMANENT_RE = re.compile(r"cannot parse|syntax|unknown (column|table)|does not exist", re.I)   # E91


def _run_once(adql, name):
    g = _SESSION["gaia"]
    if g is None:
        raise RuntimeError("no ESA session: wrap the run in `with session():`")
    with _SLOTS:
        try:
            with _HTTP_LOCK:
                job = g.launch_job_async(adql, background=True, verbose=False)
        except Exception as err:
            if _TRANSIENT_RE.search(f"{type(err).__name__} {err}"):
                raise Transient(f"submit: {type(err).__name__}: {str(err)[:200]}") from err
            raise BadQuery(f"submit rejected: {type(err).__name__}: {str(err)[:300]}") from err
        log(f"  {name}: job {job.jobid} submitted (authenticated)")
        t0 = time.time()
        try:
            while True:
                try:
                    with _HTTP_LOCK:
                        phase = job.get_phase(update=True).upper().strip()
                except Exception as err:                   # poll failure: keep the same job
                    log(f"  {name}: poll failed ({type(err).__name__}); waiting")
                    phase = "UNKNOWN"
                if phase == "COMPLETED":
                    break
                if phase == "ERROR":
                    try:
                        with _HTTP_LOCK:
                            msg = str(job.get_error())
                    except Exception:
                        msg = ""
                    if not _PERMANENT_RE.search(msg) and _TRANSIENT_RE.search(msg):
                        raise Transient(f"job {job.jobid} ERROR (service): {msg[:200]}")
                    raise BadQuery(f"job {job.jobid} ERROR: {msg[:300]}")
                if phase == "ABORTED":
                    raise Transient(f"job {job.jobid} ABORTED after {time.time() - t0:.0f} s")
                if time.time() - t0 > MAX_QUEUE_S:
                    raise Transient(f"job {job.jobid} still {phase} after {MAX_QUEUE_S} s")
                time.sleep(POLL_S)
            try:
                with _HTTP_LOCK:
                    tbl = job.get_results()
            except Exception as err:                       # E90: a dropped result transfer is a network failure
                import http.client
                if isinstance(err, (ConnectionError, TimeoutError, http.client.HTTPException, OSError)) \
                        or _TRANSIENT_RE.search(f"{type(err).__name__} {err}"):
                    raise Transient(f"job {job.jobid} result download: {type(err).__name__}: {str(err)[:150]}") \
                        from err
                raise
        except BaseException:
            try:
                with _HTTP_LOCK:
                    g.remove_jobs([job.jobid], verbose=False)       # aborts if running, then deletes
            except Exception:
                pass
            raise
        try:
            with _HTTP_LOCK:
                g.remove_jobs([job.jobid], verbose=False)
        except Exception:
            pass
    log(f"  {name}: COMPLETED in {time.time() - t0:.0f} s, {len(tbl)} rows")
    return tbl


def query(adql, name, host=False):
    """Run one async job (cached; resumable). Returns a DataFrame with lower-case columns."""
    if host:
        guard_select(adql)
    out, q = _paths(name)
    if cached(name, adql):
        df = pd.read_csv(out)
        if host:
            guard_columns(df.columns)
        return df
    out.parent.mkdir(parents=True, exist_ok=True)
    for i in range(len(WAITS_MIN) + 1):
        try:
            tbl = _run_once(adql, name)
            break
        except Transient as err:
            if i == len(WAITS_MIN):
                log(f"  {name}: giving up after {i + 1} tries: {err}")
                raise
            log(f"  {name}: try {i + 1} failed: {err}; waiting {WAITS_MIN[i]} min")
            time.sleep(60 * WAITS_MIN[i])
    df = tbl.to_pandas()
    df.columns = [c.lower() for c in df.columns]
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
    if host:
        guard_columns(df.columns)
    tmp = out.with_suffix(".tmp")
    df.to_csv(tmp, index=False, compression="gzip")
    tmp.rename(out)
    q.write_text(f"-- sha1 {_key(adql)}\n{adql}\n")
    return df


# ----------------------------------------------------------------------------- inventory (step 1)
def inventory(xml_path):
    """Parse the archive's VOSI /tables document into {table: {description, columns[name, unit, dtype, desc,
    indexed]}} for the gaiadr4 and gaiadr3 schemas and the external distance tables."""
    import xml.etree.ElementTree as ET
    strip = lambda t: t.split("}")[-1]
    res = {}
    for el in ET.parse(xml_path).getroot().iter():
        if strip(el.tag) != "table":
            continue
        name = desc = None
        cols = []
        for ch in el:
            t = strip(ch.tag)
            if t == "name":
                name = (ch.text or "").strip()
            elif t == "description":
                desc = (ch.text or "").strip()
            elif t == "column":
                c = {"flags": []}
                for x in ch:
                    k = strip(x.tag)
                    if k == "flag":
                        c["flags"].append((x.text or "").strip())
                    elif k in ("name", "description", "unit", "ucd", "dataType"):
                        c[k] = (x.text or "").strip()
                cols.append(c)
        if name and (name.startswith(("gaiadr4.", "gaiadr3.")) or name.startswith("external.gaia")):
            res[name] = {"description": desc, "columns": cols}
    OUT.mkdir(parents=True, exist_ok=True)
    sha = hashlib.sha256(Path(xml_path).read_bytes()).hexdigest()
    json.dump({"source": f"{TAP}/tables", "retrieved": "2026-12-02", "sha256_of_listing": sha, "tables": res},
              open(OUT / "archive_inventory.json", "w"), indent=1)
    n4 = sum(k.startswith("gaiadr4.") for k in res)
    log(f"inventory: {n4} gaiadr4 tables, listing sha256 {sha}")
    return res


# ----------------------------------------------------------------------------- hosts (step 2)
def host_ids():
    """186 rows: sample, name, dr3 (str). From the E64 list, checked against the in-repo derivations."""
    if hashlib.sha256(STAR_LIST.read_bytes()).hexdigest() != STAR_LIST_SHA256:
        raise SystemExit("E64 star list changed (SHA-256 mismatch); stop")
    s = pd.read_csv(STAR_LIST, usecols=["sample", "name", "gaia_dr3_source_id"], dtype=str)
    s = s.rename(columns={"gaia_dr3_source_id": "dr3"})
    if len(s) != 186 or (s["sample"] == "WASP").sum() != 107 or (s["sample"] == "EBLM").sum() != 79:
        raise SystemExit(f"unexpected star list composition: {s['sample'].value_counts().to_dict()}")
    if s["dr3"].isna().any() or s["dr3"].duplicated().any():
        raise SystemExit("missing or duplicate DR3 id in the star list")
    w = pd.read_csv(WASP_SUMMARY, usecols=["nea_dr3_source_id", "closest_dr3_source_id"], dtype=str)
    if set(w["nea_dr3_source_id"]) != set(s.loc[s["sample"] == "WASP", "dr3"]) or \
            (w["nea_dr3_source_id"] != w["closest_dr3_source_id"]).any():
        raise SystemExit("WASP DR3 ids differ from data/processed/dr3_crossmatch (E48)")
    e = pd.read_csv(EBLM_DR3, usecols=["dr3_source_id", "dr3_07", "agree"], dtype=str)
    eb = set(s.loc[s["sample"] == "EBLM", "dr3"])
    ok = e[e["dr3_source_id"].isin(eb)]
    if len(ok) != 79 or (ok["agree"] != "True").any():
        raise SystemExit("EBLM DR3 ids not all confirmed by eblm4_dr3_crosscheck.csv")
    return s


def privacy_check(ids):
    """The outgoing IDs against the private reference sets (E48 practice). Prints counts only."""
    sys.path.insert(0, str(ROOT / "scripts" / "hooks"))
    import privacy_scan
    refs = privacy_scan.references()
    hits = privacy_scan.scan([("outgoing-ids", "TEXT", " ".join(ids))], refs)
    log(f"privacy check of {len(ids)} outgoing DR3 ids: {len(hits)} hit(s)")
    return hits


def _in(ids):
    return ", ".join(ids)


def q_xmatch(ids):
    return ("SELECT n.dr3_source_id, n.source_id, n.angular_distance, n.magnitude_difference, "
            "n.proper_motion_propagation, n.probable_match, g.ra, g.dec, g.phot_g_mean_mag, g.astrometry_origin, "
            "g.astrometric_params, g.ref_epoch, f.non_single_star, f.in_gaia_source "
            "FROM gaiadr4.dr3_neighbourhood AS n "
            "LEFT JOIN gaiadr4.gaia_source AS g ON g.source_id = n.source_id "
            "LEFT JOIN gaiadr4.all_source_flags AS f ON f.source_id = n.source_id "
            f"WHERE n.dr3_source_id IN ({_in(ids)})")


def q_cone(ids):
    """Independent positional check: every DR4 gaia_source row within CONE_ARCSEC of the DR3 position (no proper
    motion used; DR4 is 1.5 yr later)."""
    r = CONE_ARCSEC / 3600
    return ("SELECT d3.source_id AS dr3_source_id, d4.source_id, "
            "DISTANCE(POINT(d3.ra, d3.dec), POINT(d4.ra, d4.dec)) * 3600000 AS sep_mas, "
            "d3.ra AS ra_dr3, d3.dec AS dec_dr3, d3.phot_g_mean_mag AS g_dr3, d4.phot_g_mean_mag AS g_dr4 "
            "FROM gaiadr3.gaia_source AS d3 JOIN gaiadr4.gaia_source AS d4 "
            f"ON DISTANCE(POINT(d3.ra, d3.dec), POINT(d4.ra, d4.dec)) < {r!r} "
            f"WHERE d3.source_id IN ({_in(ids)})")


def q_same_id(ids):
    """Does each DR3 source_id exist in DR4 at all (all_source_astrometry covers nearly every DR4 source)?"""
    return ("SELECT a.source_id, a.ra, a.dec, a.raw_g_mean_mag, a.in_gaia_source, a.duplicated_source, "
            "a.astrometric_duplicate_source_id, a.astrometric_params "
            f"FROM gaiadr4.all_source_astrometry AS a WHERE a.source_id IN ({_in(ids)})")


NSS_TABLES = ["nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_acceleration_astro",
              "nss_acceleration_astro_supp", "nss_non_linear_spectro", "nss_multiple_orbits",
              "nss_multiple_orbits_supp", "nss_vim_fl", "nss_resolved_pair", "nss_resolved_pair_supp",
              "bh_two_body_orbit"]


def q_nss(ids):
    """Membership in every NSS table: source_id, solution type and table name only. rvs_two_body_orbit (LIA) has no
    solution_type column, so a literal is used. Resolved pairs are matched on either component."""
    parts = []
    for t in NSS_TABLES:
        cond = f"source_id IN ({_in(ids)})"
        if t.startswith("nss_resolved_pair"):
            cond = f"(source_id IN ({_in(ids)}) OR source_id_secondary IN ({_in(ids)}))"
        parts.append(f"SELECT source_id, solution_type, '{t}' AS nss_table FROM gaiadr4.{t} WHERE {cond}")
    parts.append(f"SELECT source_id, 'LIA' AS solution_type, 'rvs_two_body_orbit' AS nss_table "
                 f"FROM gaiadr4.rvs_two_body_orbit WHERE source_id IN ({_in(ids)})")
    return " UNION ALL ".join(parts)


def classify(stars, xm, cone, same, nss):
    """One row per star: official match, positional check, ID change, NSS membership. Pure function (tested)."""
    rows = []
    for _, s in stars.iterrows():
        d3 = int(s["dr3"])
        c = xm[xm["dr3_source_id"] == d3].sort_values("angular_distance")
        pm = c[c["probable_match"].astype(str).str.lower() == "true"]
        best = (pm if len(pm) else c).head(1)
        dr4 = int(best["source_id"].iloc[0]) if len(best) else None
        k = cone[cone["dr3_source_id"] == d3].sort_values("sep_mas")
        cone_best = int(k["source_id"].iloc[0]) if len(k) else None
        nss_rows = nss[nss["source_id"] == dr4] if dr4 is not None else nss.iloc[0:0]
        nssf = int(best["non_single_star"].iloc[0]) if len(best) and pd.notna(best["non_single_star"].iloc[0]) else 0
        sm = same[same["source_id"] == d3]
        rows.append({
            "sample": s["sample"], "name": s["name"], "dr3_source_id": d3, "dr4_source_id": dr4,
            "n_candidates": len(c), "n_probable": len(pm),
            "angular_distance_mas": float(best["angular_distance"].iloc[0]) if len(best) else np.nan,
            "magnitude_difference": float(best["magnitude_difference"].iloc[0]) if len(best) else np.nan,
            "id_changed": dr4 is not None and dr4 != d3,
            "dr3_id_in_dr4": len(sm) > 0,
            "dr3_id_in_gaia_source": bool(len(sm)) and str(sm["in_gaia_source"].iloc[0]).lower() == "true",
            "match_in_gaia_source": len(best) > 0 and pd.notna(best["ra"].iloc[0]),
            "cone_n": len(k), "cone_closest": cone_best,
            "cone_agrees": dr4 is not None and cone_best == dr4,
            "cone_sep_mas": float(k["sep_mas"].iloc[0]) if len(k) else np.nan,
            "cone_dg": float(k["g_dr4"].iloc[0] - k["g_dr3"].iloc[0]) if len(k) else np.nan,
            "astrometry_origin": best["astrometry_origin"].iloc[0] if len(best) else None,
            "astrometric_params": best["astrometric_params"].iloc[0] if len(best) else None,
            "non_single_star_flag": nssf,
            "nss_tables": ";".join(sorted(set(nss_rows["nss_table"]))),
            "nss_solution_types": ";".join(sorted(set(nss_rows["solution_type"].astype(str)))),
        })
    r = pd.DataFrame(rows)
    r["nss_any"] = (r["non_single_star_flag"] != 0) | (r["nss_tables"] != "")
    r["status"] = np.select(
        [r["n_candidates"] == 0, r["n_probable"] > 1, (r["n_probable"] == 0) & (r["n_candidates"] > 0),
         r["id_changed"]],
        ["no match", "more than one probable match", "candidate(s) but none probable", "source_id changed"],
        default="same source_id")
    return r


def hosts():
    stars = host_ids()
    ids = list(stars["dr3"])
    # Checked one id at a time. Public Gaia DR3 ids of the 186 public WASP hosts / EBLM IV primaries may coincide with
    # the 07 extended sample (it was built from these systems; 2026-12-02: 79 EBLM + 1 WASP). Sending such an id to the
    # archive discloses no private value (it is a public catalogue id; E66 sent the same 186), so that kind is logged
    # and allowed; it must never enter git (pre-commit hook). Any other kind of match stops before anything is sent.
    sys.path.insert(0, str(ROOT / "scripts" / "hooks"))
    import privacy_scan
    refs = privacy_scan.references()
    kinds = [k for i in ids for _, k in privacy_scan.scan([("id", "TEXT", i)], refs)]
    log(f"privacy check of {len(ids)} outgoing DR3 ids: {len(kinds)} coincide with the private reference sets "
        f"({pd.Series(kinds, dtype=str).value_counts().to_dict()})")
    if any(k != "extended-sample id" for k in kinds):
        raise SystemExit("STOP: an outgoing id matches a private value other than an extended-sample id; nothing sent")
    from concurrent.futures import ThreadPoolExecutor
    jobs = {"xm": (q_xmatch(ids), "hosts186_dr3_neighbourhood"), "cone": (q_cone(ids), "hosts186_cone2as"),
            "same": (q_same_id(ids), "hosts186_same_id_astrometry")}
    with ThreadPoolExecutor(MAX_JOBS) as ex:                # independent queries; _SLOTS caps running jobs at 2
        fut = {k: ex.submit(query, q, nm, True) for k, (q, nm) in jobs.items()}
        xm, cone, same = (fut[k].result() for k in ("xm", "cone", "same"))
    dr4_ids = sorted({str(int(x)) for x in xm["source_id"].dropna()})
    nss = query(q_nss(dr4_ids), "hosts186_nss_membership", host=True)
    r = classify(stars, xm, cone, same, nss)
    OUT.mkdir(parents=True, exist_ok=True)
    r.to_csv(OUT / "hosts186_dr3_dr4.csv", index=False)
    log(f"hosts: wrote {OUT / 'hosts186_dr3_dr4.csv'} ({len(r)} rows)")
    return r


# ----------------------------------------------------------------------------- field test slice (step 3)
# Server WHERE of the slice: only cuts that are common to Method A and Method B AND whose DR4 definition is
# unchanged in form (RV present, parallax_over_error > 10, visibility_periods_used > 8, rv_nb_transits > 5,
# BP/RP flux_over_error > 10). Every other cut is evaluated locally from downloaded columns.
SLICE_WHERE = ["g.radial_velocity IS NOT NULL", "g.parallax_over_error > 10", "g.visibility_periods_used > 8",
               "g.rv_nb_transits > 5", "g.phot_bp_mean_flux_over_error > 10", "g.phot_rp_mean_flux_over_error > 10"]
SLICE_COLUMNS = [
    "g.source_id", "g.ra", "g.dec", "g.l", "g.b", "g.parallax", "g.parallax_error", "g.parallax_over_error",
    "g.pmra", "g.pmdec", "g.radial_velocity", "g.radial_velocity_error", "g.radial_velocity_origin",
    "g.has_systemic_rv", "g.rv_nb_transits", "g.rv_renormalised_gof", "g.rv_single_outlier_probability",
    "g.rv_assumed_sb2", "g.grvs_mag", "g.external_apparent_grvs", "g.phot_g_mean_mag", "g.phot_g_mean_flux",
    "g.phot_bp_mean_flux", "g.phot_rp_mean_flux", "g.bp_rp", "g.phot_bp_mean_flux_over_error",
    "g.phot_rp_mean_flux_over_error", "g.visibility_periods_used", "g.astrometric_chi2_al",
    "g.astrometric_n_good_obs_al", "g.astrometric_gof_al", "g.astrometric_excess_noise", "g.astrometric_params",
    "g.astrometry_origin", "g.ruwe", "g.unreliable_astrometry", "g.colour_origin", "g.g_photometry_origin",
    "g.ag", "g.ebpminrp", "g.extinction_origin", "g.mh", "g.ap_origin",
    "a.mean_parallax_factor_al", "r.rv_template_teff", "r.rv_chisq_pvalue", "r.rv_amplitude_robust",
    "f.non_single_star", "s.mh_gspspec_calib", "s.flags_gspspec",
    "e.r_med_geo", "e.r_med_photogeo", "e.flag AS bj21_flag"]


def q_slice():
    return (f"SELECT {', '.join(SLICE_COLUMNS)} FROM gaiadr4.gaia_source AS g "
            "LEFT JOIN gaiadr4.all_source_astrometry AS a ON a.source_id = g.source_id "
            "LEFT JOIN gaiadr4.all_source_rvs AS r ON r.source_id = g.source_id "
            "LEFT JOIN gaiadr4.all_source_flags AS f ON f.source_id = g.source_id "
            "LEFT JOIN gaiadr4.ap_rvs AS s ON s.source_id = g.source_id "
            "LEFT JOIN external.gaiaedr3_distance AS e ON e.source_id = g.source_id "
            f"WHERE g.random_index < {SLICE_K} AND {' AND '.join(SLICE_WHERE)}")


def q_rv_origin():
    return ("SELECT g.radial_velocity_origin, COUNT(*) AS n FROM gaiadr4.gaia_source AS g "
            f"WHERE g.random_index < {SLICE_K} GROUP BY g.radial_velocity_origin")


def slice_():
    df = query(q_slice(), f"field_slice_ri{SLICE_K}")
    rvo = query(q_rv_origin(), f"field_rv_origin_ri{SLICE_K}")
    return df, rvo


# ----------------------------------------------------------------------------- local evaluation of the cuts
def excess_factor(df):
    """(BP + RP) / G flux ratio: the DR2/DR3 definition of phot_bp_rp_excess_factor, rebuilt from DR4 fluxes."""
    return (df["phot_bp_mean_flux"] + df["phot_rp_mean_flux"]) / df["phot_g_mean_flux"]


def uwe(df, n_par):
    return np.sqrt(df["astrometric_chi2_al"] / (df["astrometric_n_good_obs_al"] - n_par))


def uwe_ok(df, n_par):
    lim = 1.2 * np.maximum(1.0, np.exp(-0.2 * (df["phot_g_mean_mag"] - 19.5)))
    return uwe(df, n_par) < lim


def cut_steps(df):
    """Sequential masks for Method B (literal DR3 port, E54/E55) and Method A (Kayla's field WHERE, E45/E51).
    Each step is (label, mask) applied cumulatively; the server cuts are already applied."""
    E, c2 = excess_factor(df), df["bp_rp"] ** 2
    exc_hi = E < 1.3 + 0.06 * c2
    b = [("server cuts (RV, poe>10, vpu>8, rv_nb>5, BP/RP foe>10)", pd.Series(True, index=df.index)),
         # literal E54 port (= 31) keeps no DR4 slice star (all are 95); the tally uses {31, 95} and the literal
         # count is reported as an alternative
         ("astrometric_params in {31, 95} (5p or 6p)", df["astrometric_params"].isin([31, 95])),
         ("cut 2 -0.23 < mean_parallax_factor_al < 0.36 (restorable in DR4)",
          df["mean_parallax_factor_al"].between(-0.23, 0.36, inclusive="neither")),
         ("cut 4 UWE, n-5 (literal)", uwe_ok(df, 5)),
         ("cut 5 astrometric_gof_al < 3", df["astrometric_gof_al"] < 3),
         ("cut 6 (astrometric_excess_noise_sig: no DR4 column; not applied)", pd.Series(True, index=df.index)),
         ("cut 8 rebuilt excess, 1.0 + 0.015 c^2 < E < 1.3 + 0.06 c^2", (E > 1.0 + 0.015 * c2) & exc_hi)]
    a = [("server cuts", pd.Series(True, index=df.index)),
         ("parallax > 0.4", df["parallax"] > 0.4),
         ("UWE, n-5 (literal)", uwe_ok(df, 5)),
         ("astrometric_gof_al < 3", df["astrometric_gof_al"] < 3),
         ("ruwe < 1.4", df["ruwe"] < 1.4),
         ("rebuilt excess, 1.0 + 0.0015 c^2 < E < 1.3 + 0.06 c^2", (E > 1.0 + 0.0015 * c2) & exc_hi)]
    return b, a


def report():
    df = pd.read_csv(_paths(f"field_slice_ri{SLICE_K}")[0])
    rvo = pd.read_csv(_paths(f"field_rv_origin_ri{SLICE_K}")[0])
    scale = N_GAIA_SOURCE / SLICE_K
    b, a = cut_steps(df)
    out = {"slice": f"gaiadr4.gaia_source random_index < {SLICE_K} (1/{scale:.0f})", "rows_server": len(df),
           "scale": scale}

    def run(steps):
        m, res = pd.Series(True, index=df.index), []
        for lab, s in steps:
            m = m & s.fillna(False)
            res.append({"step": lab, "rows_slice": int(m.sum()), "rows_full_est": int(round(m.sum() * scale))})
        return res, m

    out["method_b"], mb = run(b)
    out["method_a"], ma = run(a)
    # alternatives that change the Method B count most (one change at a time, against the literal port)
    E, c2 = excess_factor(df), df["bp_rp"] ** 2
    base = {lab: s.fillna(False) for lab, s in b}
    alts = {
        "literal E54 port: astrometric_params = 31 only": ("astrometric_params in {31, 95} (5p or 6p)", df["astrometric_params"] == 31),
        "no 5p/6p restriction": ("astrometric_params in {31, 95} (5p or 6p)", pd.Series(True, index=df.index)),
        "cut 2 not applied": ("cut 2 -0.23 < mean_parallax_factor_al < 0.36 (restorable in DR4)", pd.Series(True, index=df.index)),
        "UWE with n-6": ("cut 4 UWE, n-5 (literal)", uwe_ok(df, 6)),
        "UWE replaced by ruwe < 1.4": ("cut 4 UWE, n-5 (literal)", df["ruwe"] < 1.4),
        "excess lower coeff 0.0015": ("cut 8 rebuilt excess, 1.0 + 0.015 c^2 < E < 1.3 + 0.06 c^2",
                                      (E > 1.0 + 0.0015 * c2) & (E < 1.3 + 0.06 * c2)),
    }
    alt_res = {}
    for k, (lab, s) in alts.items():
        m = pd.Series(True, index=df.index)
        for l2, s2 in base.items():
            m &= (s.fillna(False) if l2 == lab else s2)
        alt_res[k] = {"rows_slice": int(m.sum()), "rows_full_est": int(round(m.sum() * scale))}
    out["method_b_alternatives"] = alt_res
    # descriptive fractions on the Method B survivors (field stars only)
    sb = df[mb]
    out["method_b_survivors"] = {
        "radial_velocity_origin": sb["radial_velocity_origin"].fillna("null").value_counts().to_dict(),
        "astrometry_origin": sb["astrometry_origin"].fillna("null").value_counts().to_dict(),
        "non_single_star_nonzero": int((sb["non_single_star"].fillna(0) != 0).sum()),
        "has_systemic_rv": int((sb["has_systemic_rv"].astype(str).str.lower() == "true").sum()),
        "bj21_same_id_coverage": float(sb["r_med_geo"].notna().mean()) if len(sb) else None,
        "gspspec_calib_coverage": float(sb["mh_gspspec_calib"].notna().mean()) if len(sb) else None,
        "median_g": float(sb["phot_g_mean_mag"].median()) if len(sb) else None,
    }
    out["slice_all_server_rows"] = {
        "astrometric_params": df["astrometric_params"].value_counts().to_dict(),
        "radial_velocity_origin": df["radial_velocity_origin"].fillna("null").value_counts().to_dict(),
    }
    out["rv_origin_all_gaia_source_slice"] = {str(k): int(v) for k, v in zip(rvo.iloc[:, 0].fillna("null"), rvo["n"])}
    # disk: gzipped CSV bytes per row for each method's column set (written in memory)
    colsets = {"method_b": [c for c in df.columns if c not in ("ag", "ebpminrp", "extinction_origin", "mh", "ap_origin")],
               "method_a": ["source_id", "ra", "dec", "parallax", "pmra", "pmdec", "radial_velocity",
                            "phot_g_mean_mag", "bp_rp", "ag", "ebpminrp", "extinction_origin", "parallax_over_error",
                            "visibility_periods_used", "astrometric_chi2_al", "astrometric_n_good_obs_al",
                            "astrometric_gof_al", "ruwe", "phot_bp_mean_flux", "phot_rp_mean_flux",
                            "phot_g_mean_flux", "non_single_star", "radial_velocity_origin", "has_systemic_rv"]}
    for k, cols in colsets.items():
        rows = df[mb if k == "method_b" else ma][cols]
        buf = io.BytesIO()
        with gzip.GzipFile(fileobj=buf, mode="wb") as gz:
            gz.write(rows.to_csv(index=False).encode())
        bpr = buf.tell() / max(len(rows), 1)
        server_rows = len(df) * scale          # what a download with only the slice's server WHERE would hold
        out[f"{k}_bytes_per_row_gz"] = round(bpr, 1)
        out[f"{k}_disk_gb_final_cuts"] = round(bpr * (mb.sum() if k == "method_b" else ma.sum()) * scale / 1e9, 2)
        out[f"{k}_disk_gb_if_only_slice_server_where"] = round(bpr * server_rows / 1e9, 2)
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(OUT / "field_slice_estimate.json", "w"), indent=1, default=str)
    return out


# ----------------------------------------------------------------------------- pre-freeze checks (E83)
NSS_NULL_ASTRO = {"nss_acceleration_astro": "('JerkColour')",
                  "nss_two_body_orbit": "('OrbitalPoorlyConstrained', 'AstroSpectroSB2')"}   # known issue


def astro_cols(prefix="g"):
    """Parallax and proper motion from the table astrometry_origin points to: gaia_source where filled, else the
    NSS solution of the known issue (JerkColour / OrbitalPoorlyConstrained / AstroSpectroSB2)."""
    out = []
    for c in ("parallax", "parallax_error", "pmra", "pmdec"):
        out.append(f"COALESCE({prefix}.{c}, na.{c}, nt.{c}) AS {c}")
    return out


ASTRO_JOINS = ("LEFT JOIN gaiadr4.nss_acceleration_astro AS na ON na.source_id = g.source_id "
               "AND g.astrometry_origin = 'nss_acceleration_astro' AND na.solution_type IN "
               + NSS_NULL_ASTRO["nss_acceleration_astro"] + " "
               "LEFT JOIN gaiadr4.nss_two_body_orbit AS nt ON nt.source_id = g.source_id "
               "AND g.astrometry_origin = 'nss_two_body_orbit' AND nt.solution_type IN "
               + NSS_NULL_ASTRO["nss_two_body_orbit"])
PLX = "COALESCE(g.parallax, na.parallax, nt.parallax)"
PLX_ERR = "COALESCE(g.parallax_error, na.parallax_error, nt.parallax_error)"


def q_rv_diag():
    """Field aggregate: why does gaia_source seem to hold ~248 M RVs (E81)? Counts only. Plain GROUP BY (ESA's ADQL
    parser rejected SUM(CASE ... = 'true') on 2026-12-02)."""
    return ("SELECT g.radial_velocity_origin AS origin, r.radial_velocity_single_is_valid AS single_valid, "
            "COUNT(*) AS n_rows, COUNT(g.radial_velocity) AS n_rv, COUNT(r.radial_velocity_single) AS n_rv_single, "
            "COUNT(g.rv_invalid_reason) AS n_invalid_reason_filled "
            "FROM gaiadr4.gaia_source AS g LEFT JOIN gaiadr4.all_source_rvs AS r ON r.source_id = g.source_id "
            f"WHERE g.random_index < {SLICE_K} "
            "GROUP BY g.radial_velocity_origin, r.radial_velocity_single_is_valid")


GSP_COLS = ["s.mh_gspspec_calib", "s.mh_gspspec_lower_calib", "s.mh_gspspec_upper_calib", "s.teff_gspspec_calib",
            "s.teff_gspspec_lower_calib", "s.teff_gspspec_upper_calib", "s.logg_gspspec_calib",
            "s.logg_gspspec_lower_calib", "s.logg_gspspec_upper_calib", "s.flags_gspspec"]


def q_host_props(ids):
    """WASP hosts, DR4: colour, G, l/b, parallax (origin table) and GSP-Spec columns. No velocity."""
    return (f"SELECT g.source_id, g.l, g.b, g.bp_rp, g.phot_g_mean_mag, g.astrometry_origin, "
            f"{PLX} AS parallax, {PLX_ERR} AS parallax_error, g.rvs_spec_sig_to_noise, {', '.join(GSP_COLS)} "
            f"FROM gaiadr4.gaia_source AS g {ASTRO_JOINS} "
            f"LEFT JOIN gaiadr4.ap_rvs AS s ON s.source_id = g.source_id WHERE g.source_id IN ({_in(ids)})")


def mq_pass(d):
    """GSP-Spec Medium Quality selection, DR4 documentation section 16.3.4 (eqs. 16.27-16.28). Flag characters
    1-based as in the data model (verified on field strings, E83)."""
    T, g, M = d["teff_gspspec_calib"], d["logg_gspspec_calib"], d["mh_gspspec_calib"]
    eT = (d["teff_gspspec_upper_calib"] - d["teff_gspspec_lower_calib"]) / 2
    eg = (d["logg_gspspec_upper_calib"] - d["logg_gspspec_lower_calib"]) / 2
    eM = (d["mh_gspspec_upper_calib"] - d["mh_gspspec_lower_calib"]) / 2
    f = d["flags_gspspec"].fillna("").astype(str)
    ch = lambda i: pd.to_numeric(f.str[i - 1], errors="coerce")
    sn = d["rvs_spec_sig_to_noise"]
    gs = ((g >= 3.6) | (T >= 4150) | ((g <= 2.4) & (T >= 3800))) & (M <= 0.75)
    mq = (gs & (T > 3500) & (g > 0) & (g < 5) & (eT < 375) & (eg < 0.5) & (eM < 0.25)
          & ((T >= 3800) | (g <= 3.5)) & ((T >= 4150) | (g <= 2.4) | (g >= 3.6))
          & (((ch(1) < 2) & (ch(2) < 2) & (ch(3) < 2) & (sn < 15)) | (sn >= 15))
          & (ch(4) < 2) & (ch(5) < 2) & (ch(6) < 2) & (ch(7) < 4) & (ch(8) < 3) & (ch(15) < 3))
    return mq.fillna(False) & M.notna(), gs.fillna(False) & M.notna()


def prefreeze():
    """Field RV diagnosis + WASP host properties (two jobs at once, authenticated)."""
    from concurrent.futures import ThreadPoolExecutor
    r = pd.read_csv(OUT / "hosts186_dr3_dr4.csv", usecols=["sample", "dr4_source_id"])
    ids = [str(int(x)) for x in r.loc[r["sample"] == "WASP", "dr4_source_id"]]
    assert len(ids) == 107
    with ThreadPoolExecutor(MAX_JOBS) as ex:
        a = ex.submit(query, q_rv_diag(), f"field_rv_diag_ri{SLICE_K}")
        b = ex.submit(query, q_host_props(ids), "wasp107_props_gspspec", True)
        return a.result(), b.result()


STANDARD = "all_source_astrometry"


def q_slice_b(p):
    """Method B field, shrunk server-side (E83): RV published in gaia_source, astrometry from the origin table,
    the shared cuts, (BP-RP) within the hosts' dereddened range (+ tolerance; + max reddening on the red side),
    parallax above the farthest host distance edge (+ margin). Method B columns only."""
    cols = (["g.source_id", "g.ra", "g.dec", "g.l", "g.b"] + astro_cols()
            + ["g.radial_velocity", "g.radial_velocity_error",
               "g.radial_velocity_origin", "g.rv_nb_transits", "g.phot_g_mean_mag", "g.phot_g_mean_flux",
               "g.phot_bp_mean_flux", "g.phot_rp_mean_flux", "g.bp_rp", "g.visibility_periods_used",
               "g.astrometric_chi2_al", "g.astrometric_n_good_obs_al", "g.astrometric_gof_al", "g.ruwe",
               "g.astrometry_origin", "g.astrometric_params", "a.mean_parallax_factor_al",
               "a.visibility_periods_used AS vpu_agis", "f.non_single_star",
               "g.rvs_spec_sig_to_noise"] + GSP_COLS)
    # ESA's ADQL parser rejects arithmetic or comparisons on COALESCE(...) (E83), so each source is tested on its
    # own; the NSS joins only exist for the known-issue solution types, whose gaia_source parallax is null.
    # E84: parallax/error from the origin table for every origin. gaia_source.parallax_over_error is blank for
    # non-standard origins, so it is computed per source (plain division parses; COALESCE arithmetic does not).
    poe = ("(g.parallax / g.parallax_error > 10 OR na.parallax / na.parallax_error > 10 "
           "OR nt.parallax / nt.parallax_error > 10)")
    plx = f"(g.parallax > {p['plx_min']:.5f} OR na.parallax > {p['plx_min']:.5f} OR nt.parallax > {p['plx_min']:.5f})"
    # E84: gaia_source.visibility_periods_used is 0 (a placeholder) for every non-standard origin, so cut 3 is
    # applied on the server to standard solutions only; non-standard rows are judged locally (b_local_steps).
    vpu = f"(g.visibility_periods_used > 8 OR g.astrometry_origin <> '{STANDARD}')"
    where = ["g.radial_velocity IS NOT NULL", poe, vpu,
             "g.rv_nb_transits > 5", "g.phot_bp_mean_flux_over_error > 10", "g.phot_rp_mean_flux_over_error > 10",
             f"g.bp_rp >= {p['bp_lo']:.4f}",
             "(" + " OR ".join(f"(ABS(g.b) >= {x['b_lo']} AND ABS(g.b) < {x['b_hi']} AND g.bp_rp <= {x['bp_hi']:.4f})"
                               for x in p["bands"]) + ")",
             plx]
    return (f"SELECT {', '.join(cols)} FROM gaiadr4.gaia_source AS g {ASTRO_JOINS} "
            "LEFT JOIN gaiadr4.all_source_astrometry AS a ON a.source_id = g.source_id "
            "LEFT JOIN gaiadr4.all_source_flags AS f ON f.source_id = g.source_id "
            "LEFT JOIN gaiadr4.ap_rvs AS s ON s.source_id = g.source_id "
            f"WHERE g.random_index < {SLICE_K} AND {' AND '.join(where)}")


def b_local_steps(df, standard_only=False):
    """Method B local cuts on the shrunk field, rule E84 (PROPOSED). Main rule: every astrometry origin; the
    fit-quality cuts (cut 4 UWE, cut 5 gof_al) apply to standard solutions only, DPAC's acceptance of a
    non-standard solution standing in for them. Sensitivity (standard_only=True): standard-origin stars only."""
    std = df["astrometry_origin"] == STANDARD
    nonstd_pass = ~std
    E, c2 = excess_factor(df), df["bp_rp"] ** 2
    steps = [("server (shrunk) WHERE", pd.Series(True, index=df.index))]
    if standard_only:
        steps.append(("standard origin only (sensitivity)", std))
    steps += [
        ("cut 2 mean_parallax_factor_al (standard; non-standard where filled)",
         df["mean_parallax_factor_al"].between(-0.23, 0.36, inclusive="neither")
         | (nonstd_pass & df["mean_parallax_factor_al"].isna())),
        ("cut 3 vpu > 8 (non-standard: all_source_astrometry value; excluded where 0 or missing)",
         std | (df["vpu_agis"] > 8).fillna(False)),
        ("cut 4 UWE n-5 (standard only)", uwe_ok(df, 5).fillna(False) | nonstd_pass),
        ("cut 5 gof_al < 3 (standard only)", (df["astrometric_gof_al"] < 3).fillna(False) | nonstd_pass),
        ("cut 8 rebuilt excess 0.015", (E > 1.0 + 0.015 * c2) & (E < 1.3 + 0.06 * c2))]
    return steps


def estimate_b_shrunk():
    """Rows and disk for the shrunk Method B field under rule E84 (main and standard-only sensitivity)."""
    from . import config, extinction
    df = pd.read_csv(_paths(f"field_slice_b_shrunk_ri{SLICE_K}")[0])
    scale = N_GAIA_SOURCE / SLICE_K
    p = json.load(open(OUT / "shrink_params.json"))
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb") as gz:
        gz.write(df.to_csv(index=False).encode())
    bpr = buf.tell() / max(len(df), 1)
    out = {"slice": f"random_index < {SLICE_K} (1/{scale:.0f})", "rule": "E84 (PROPOSED)",
           "rows_server": len(df), "rows_server_full": int(round(len(df) * scale)),
           "astrometry_origin_server_rows": df["astrometry_origin"].value_counts().to_dict(),
           "bytes_per_row_gz": round(bpr, 1), "disk_gb_server_rows": round(bpr * len(df) * scale / 1e9, 2)}
    cfg = config.load()
    d = df.copy()
    d["dist_pc"] = 1000.0 / d["parallax"]
    d = extinction.deredden(d, cfg)
    in_range = d["bp_rp0"].between(p["host_bp_rp0_min"] - COLOUR_TOL, p["host_bp_rp0_max"] + COLOUR_TOL)
    mq, _ = mq_pass(df)
    for key, so in (("main", False), ("standard_only", True)):
        m, res = pd.Series(True, index=df.index), []
        for lab, s in b_local_steps(df, so):
            m = m & s.fillna(False)
            res.append({"step": lab, "rows_slice": int(m.sum()), "rows_full_est": int(round(m.sum() * scale))})
        f = df[m]
        out[key] = {"steps": res, "final_rows_slice": int(m.sum()),
                    "final_rows_full_est": int(round(m.sum() * scale)),
                    "disk_gb_after_local_cuts": round(bpr * m.sum() * scale / 1e9, 2),
                    "final_by_origin": f["astrometry_origin"].value_counts().to_dict(),
                    "final_dereddened_in_host_range": int((in_range & m).sum()),
                    "final_with_rv": int(f["radial_velocity"].notna().sum()),
                    "gspspec_mq_pass_final": int((mq & m).sum()),
                    "median_g_final": float(f["phot_g_mean_mag"].median())}
    json.dump(out, open(OUT / "field_slice_b_shrunk_estimate.json", "w"), indent=1, default=str)
    return out


def q_origin_cols():
    """E84 diagnosis, field only: per astrometry_origin, how many rows have each column a Method B cut uses, and
    whether the row has an all_source_astrometry entry. Counts only."""
    cnt = ["g.parallax", "g.parallax_error", "g.parallax_over_error", "g.astrometric_n_good_obs_al",
           "g.astrometric_chi2_al", "g.astrometric_gof_al", "g.ruwe", "g.visibility_periods_used",
           "g.phot_bp_mean_flux_over_error", "g.phot_rp_mean_flux_over_error", "g.bp_rp",
           "a.source_id", "a.mean_parallax_factor_al", "na.parallax", "nt.parallax"]
    sel = ", ".join(f"COUNT({c}) AS n_{c.replace('.', '_')}" for c in cnt)
    return (f"SELECT g.astrometry_origin, COUNT(*) AS n, {sel} FROM gaiadr4.gaia_source AS g {ASTRO_JOINS} "
            "LEFT JOIN gaiadr4.all_source_astrometry AS a ON a.source_id = g.source_id "
            f"WHERE g.random_index < {SLICE_K} GROUP BY g.astrometry_origin")


COLOUR_TOL = 0.025          # frozen matching tolerance in (BP-RP)0 (D12)
DIST_MARGIN = 1.05          # field kept to 1.05 x the farthest host distance (the top distance-bin edge)


B_EDGES = [0, 2, 5, 10, 15, 20, 30, 45, 90.0001]
E_MARGIN = 0.10             # allowance for reddening peaks between the sampled sky directions


def shrink_params(n_dir=400_000, seed=20261202):
    """Server cut for the shrunk Method B field from DR4 host colours/distances (no velocity):
    bp_lo = min host (BP-RP)0 - tolerance                     (field reddening only makes colours redder)
    bp_hi = max host (BP-RP)0 + tolerance + max E(BP-RP) of STILISM out to the distance limit (dense sky grid)
    plx_min = 1000 / (DIST_MARGIN x max host distance)."""
    from . import config, extinction
    cfg = config.load()
    h = pd.read_csv(_paths("wasp107_props_gspspec")[0])
    guard_columns(h.columns)
    h["dist_pc"] = 1000.0 / h["parallax"]
    h = extinction.deredden(h, cfg)
    d_max = float(h["dist_pc"].max())
    d_lim = DIST_MARGIN * d_max
    rng = np.random.default_rng(seed)                          # sky directions only (not an analysis stream)
    l = rng.uniform(0, 360, n_dir)
    b = np.degrees(np.arcsin(rng.uniform(-1, 1, n_dir)))
    _, e_bprp = extinction.gaia_extinction(extinction.ebv_los(l, b, np.full(n_dir, d_lim), cfg), cfg)
    e_max = float(np.nanmax(e_bprp))
    bands = []                                                 # red edge per |b| band: max E + E_MARGIN
    for lo, hi in zip(B_EDGES[:-1], B_EDGES[1:]):
        m = (np.abs(b) >= lo) & (np.abs(b) < hi)
        bands.append({"b_lo": lo, "b_hi": hi, "E_max": float(np.nanmax(e_bprp[m])),
                      "bp_hi": float(h["bp_rp0"].max() + COLOUR_TOL + np.nanmax(e_bprp[m]) + E_MARGIN)})
    c0 = h["bp_rp0"]
    out = {"n_hosts": int(len(h)), "n_nss_astrometry": int((h["astrometry_origin"] != "all_source_astrometry").sum()),
           "host_bp_rp0_min": float(c0.min()), "host_bp_rp0_max": float(c0.max()),
           "host_E_BPRP_max": float(h["E_BPRP"].max()), "host_d_max_pc": d_max, "d_limit_pc": d_lim,
           "field_E_BPRP_max_to_d_limit": e_max, "n_directions": n_dir,
           "bp_lo": float(c0.min() - COLOUR_TOL), "bp_hi": float(c0.max() + COLOUR_TOL + e_max),
           "plx_min": 1000.0 / d_lim, "E_margin": E_MARGIN, "bands": bands}
    json.dump(out, open(OUT / "shrink_params.json", "w"), indent=1)
    return out


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "inventory":
        inventory(sys.argv[2])
    elif cmd == "hosts":
        with session():
            hosts()
    elif cmd == "slice":
        with session():
            slice_()
    elif cmd == "prefreeze":
        with session():
            prefreeze()
    elif cmd == "slice_b":
        p = json.load(open(OUT / "shrink_params.json"))
        with session():
            query(q_slice_b(p), f"field_slice_b_shrunk_ri{SLICE_K}")
    elif cmd == "shrink_params":
        print(json.dumps(shrink_params(), indent=1))
    elif cmd == "e83":
        # one session: parse-check the shrunk slice on random_index < 5 (sync), then the RV diagnosis and the
        # shrunk slice as two async jobs
        import contextlib
        from concurrent.futures import ThreadPoolExecutor
        p = json.load(open(OUT / "shrink_params.json"))
        qb = q_slice_b(p)
        with session() as g:
            try:
                with _HTTP_LOCK, contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    g.launch_job(qb.replace(f"g.random_index < {SLICE_K}", "g.random_index < 5")).get_results()
                log("  slice_b parse check on random_index < 5: OK")
            except Exception as err:                       # 408 = parsed, then hit the sync time limit
                if "408" not in str(err):
                    raise
                log("  slice_b parse check: parsed (sync execution timed out, 408)")
            with ThreadPoolExecutor(MAX_JOBS) as ex:
                a = ex.submit(query, q_rv_diag(), f"field_rv_diag_ri{SLICE_K}")
                b = ex.submit(query, qb, f"field_slice_b_shrunk_ri{SLICE_K}")
                a.result(), b.result()
    elif cmd == "nss_cols":
        q = ("SELECT g.astrometry_origin, COUNT(*) AS n, COUNT(g.parallax) AS n_plx, "
             "COUNT(g.visibility_periods_used) AS n_vpu, COUNT(g.astrometric_gof_al) AS n_gof, "
             "COUNT(g.astrometric_chi2_al) AS n_chi2, COUNT(g.ruwe) AS n_ruwe, COUNT(g.radial_velocity) AS n_rv "
             "FROM gaiadr4.gaia_source AS g "
             f"WHERE g.random_index < {SLICE_K} GROUP BY g.astrometry_origin")
        with session():
            print(query(q, f"field_nss_cols_ri{SLICE_K}").to_string(index=False))
    elif cmd == "origin_cols":
        # E84: which cut columns are blank per astrometry_origin (field only, counts only, no velocity)
        with session():
            print(query(q_origin_cols(), f"field_origin_cols_ri{SLICE_K}").to_string(index=False))
    elif cmd == "nonstd_cuts":
        # E84: field stars with a non-standard astrometry origin and a published RV; cut columns only (no velocity
        # values), to see which server cut removes them
        q = ("SELECT g.source_id, g.astrometry_origin, g.l, g.b, g.bp_rp, g.phot_g_mean_mag, "
             "g.parallax, g.parallax_error, na.parallax AS na_parallax, na.parallax_error AS na_parallax_error, "
             "nt.parallax AS nt_parallax, nt.parallax_error AS nt_parallax_error, g.rv_nb_transits, "
             "g.visibility_periods_used, g.phot_bp_mean_flux_over_error, g.phot_rp_mean_flux_over_error "
             f"FROM gaiadr4.gaia_source AS g {ASTRO_JOINS} "
             f"WHERE g.random_index < {SLICE_K} AND g.astrometry_origin <> '{STANDARD}' "
             "AND g.radial_velocity IS NOT NULL")
        with session():
            print(len(query(q, f"field_nonstd_cuts_ri{SLICE_K}")))
    elif cmd == "slice_b_e84":
        # E84: rerun the shrunk slice with the origin-table parallax/error rule, then estimate locally
        p = json.load(open(OUT / "shrink_params.json"))
        with session():
            query(q_slice_b(p), f"field_slice_b_shrunk_ri{SLICE_K}")
        print(json.dumps(estimate_b_shrunk(), indent=1, default=str))
    elif cmd == "estimate_b":
        print(json.dumps(estimate_b_shrunk(), indent=1, default=str))
    elif cmd == "report":
        print(json.dumps(report(), indent=1, default=str))
    else:
        print(__doc__)
