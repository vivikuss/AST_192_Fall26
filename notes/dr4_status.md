# DR4 status (2026-12-02, updated 21:40 after E84)

The draft pre-registration is **NOT frozen**. No host or EBLM velocity, RV or dispersion has been queried or
computed in DR4. Decisions: E79–E84. Draft: `prereg_drafts/DRAFT_PREREG_dr4_wasp_2026-12-02.txt` (revision 3).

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
- **Non-standard astrometry origins (E84): resolved.**
  - Cause: `gaia_source.visibility_periods_used` is 0 for every non-standard origin, so cut 3 removed them all.
  - Rule (user decision, PROPOSED, advisor question in notes §4 G): every origin included; parallax/error from the
    origin table; fit-quality cuts on standard solutions only. Sensitivity: standard origin only.
  - Re-run shrunk slice: main rule ≈ 11.07 M rows / 2.17 GB after local cuts (16 % non-standard); standard only
    ≈ 9.25 M / 1.81 GB. Hosts passing MQ: 106 (main) / 97 (standard only).

## Pending (in this order)
1. **User review of the draft** (revision 3): E82 choices, E83 corrections, E84 rule (the three E84 choices are settled:
   gof standard-only and cut 2 where filled accepted; cut 3 excludes non-standard stars with no AGIS value). Advisor
   question: notes §4 item 35.
2. **Freeze:** move the file to the repository root as `PREREG_dr4_wasp_<date>.txt`, add a `.sha256`, commit,
   push (the user pushes). The `dr4_*` seeds refuse to run until that is on origin/victoria-barriola-08.
3. Only after the freeze: the full field download (about 13.4 M server rows, 2.6 GB) and any host velocity.

## How to resume
- Environment: `ast192-hj` (`/Users/victoriabarriola/miniforge3/envs/ast192-hj/bin/python`), from the 08
  repository root.
- ESA access: authenticated (E80). Each run of `python -m src.dr4_stage0 <cmd>` logs in once and logs out at the
  end. Run long ones under `caffeinate -i` with `nohup`. Login drops (RemoteDisconnected) are retried
  automatically.
- **Cache:** `data/raw/gaia_dr4/<name>.csv.gz` + `.adql` (sha1 of the query text). A completed query is never
  re-sent. **12 complete queries**, no `.tmp` files (the E83 note said 11; there were 10). The E83 shrunk slice
  was replaced by the E84 one.
- **Server-side state:** no job running. Last job 5266c805-eec0-11f1-983c-bc97e148b76b-O (E84 shrunk slice),
  COMPLETED and cached. The 21:14 and 21:35 logouts failed (RemoteDisconnected); those sessions expire on their own.
- Logs (untracked): `logs/dr4_stage0.log` and `logs/dr4_stage0_*.stdout`.
