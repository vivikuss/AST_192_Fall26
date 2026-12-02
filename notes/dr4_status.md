# DR4 status (2026-12-02, end of day)

The draft pre-registration is **NOT frozen**. No host or EBLM velocity, RV or dispersion has been queried or
computed in DR4. Decisions: E79–E83. Draft: `prereg_drafts/DRAFT_PREREG_dr4_wasp_2026-12-02.txt` (revision 2).

## Done
- **Stage 0 inventory, host crossmatch and field test slice** (E79–E81): `notes/dr4_plan_inventory.md`.
- **RV-count check (E83): resolved.**
  - About 84 M stars have a published (valid) `gaia_source.radial_velocity`, as documented.
  - E81's 248 M counted `radial_velocity_origin`. The field condition was already correct.
- **Shrunk Method B field slice (E83):** about 9.25 M rows, 1.8 GB after local cuts (was 46 M / 9.8 GB).
  - Parameters in `data/processed/dr4_stage0/shrink_params.json`.
  - Estimate in `data/processed/dr4_stage0/field_slice_b_shrunk_estimate.json`.
- **Host metallicity counts (E83):** 107/107 have `mh_gspspec_calib`; **106 pass the proposed MQ filter**.
- **GSP-Spec flag positions:** verified on 12,456 field strings; the 1-based (data-model) positions are correct.
- **Draft updates (E83):**
  - six-case rule, with what cases 1, 4 and 5 imply;
  - case 3 cannot occur at this precision;
  - the probability table (N = 92 / 106) as the power statement;
  - the RV rule and the shrunk field rule.
- **Method A field:** deferred (exploratory only).

## Pending (in this order)
1. **NSS-origin stars in the field (blocks the freeze).**
   - The shrunk query returned 0 field stars with NSS astrometry. The slice holds 1,484 `nss_acceleration_astro`
     (parallax null in `gaia_source`, 1,181 with RV) and 2,039 `nss_two_body_orbit` rows
     (`field_nss_cols_ri1000000`).
   - Suspects: `gaia_source.parallax_over_error` null for NSS-origin rows (the `g.` branch of the poe test fails),
     or the OR-branch evaluation of the NSS joins.
   - Next step: a small authenticated query on `random_index < 10⁶ AND astrometry_origin <> 'all_source_astrometry'`
     selecting `parallax`, `parallax_over_error`, `na.parallax`, `nt.parallax` (field only) to see which is null.
     Then compute the poe as parallax/parallax_error per source (no COALESCE arithmetic: ESA rejects it).
2. **UWE for NSS-origin stars.** `astrometric_chi2_al` and `ruwe` are null for all of them, so cut 4 as written
   drops them (hosts too). Decide: take the UWE equivalent from the NSS table (e.g. `gof`), or apply cut 4 only to
   AGIS solutions. Same rule for hosts and field. Then update draft section 4.
3. **Re-run the shrunk slice** after the fix (`python -m src.dr4_stage0 e83`; delete
   `data/raw/gaia_dr4/field_slice_b_shrunk_ri1000000.*` first, because the cache is keyed on the query text and a
   changed query re-fetches anyway). Re-estimate rows and disk.
4. **User review of the draft** (E82 choices list; E83 corrections), then the freeze: move the file to the
   repository root as `PREREG_dr4_wasp_<date>.txt`, add a `.sha256`, commit, push. The `dr4_*` seeds refuse to run
   until that is on origin/victoria-barriola-08.
5. Only after the freeze: the full field download and any host velocity.

## How to resume
- Environment: `ast192-hj` (`/Users/victoriabarriola/miniforge3/envs/ast192-hj/bin/python`), from the 08
  repository root.
- ESA access: authenticated (E80). Each run of `python -m src.dr4_stage0 <cmd>` logs in once and logs out at the
  end. Run long ones under `caffeinate -i` with `nohup`. Login drops (RemoteDisconnected) are retried
  automatically.
- **Cache:** `data/raw/gaia_dr4/<name>.csv.gz` + `.adql` (sha1 of the query text). A completed query is never
  re-sent. Nothing is partial: no `.tmp` files at shutdown. All 11 cached queries are complete.
- **Server-side state at shutdown:** no job running.
  - The last job, `cf13a915-ee90-11f1-983c-bc97e148b76b-O` (field_nss_cols), COMPLETED and is cached.
  - The orphaned job `07cedaa5-ee84-11f1-983c-bc97e148b76b-O` was removed at 15:18.
  - Logouts at 14:39, 15:29, 15:41 and 15:47 did not complete (dropped connections / shutdown interrupt). Those
    server sessions expire on their own; no local session is open.
- Logs (untracked): `logs/dr4_stage0.log` and `logs/dr4_stage0_*.stdout`.
