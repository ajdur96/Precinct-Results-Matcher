# Precinct-Results-Matcher

ArcGIS Pro Python Toolbox that matches state precinct election results CSVs to
precinct geometry shapefiles.

## What it does

Given a precinct-level results table and a precinct-geometry feature layer
for a state, the tool:

1. Aggregates the input table to one row per precinct (FIPS + normalized
   precinct name).
2. **Dissolves** polygons whose FIPS + base PNAME + base PR agree — "base"
   strips a trailing `-XX` ballot-style suffix — so stacked duplicates and
   ballot-style splits (e.g. `14-0-FG`, `14-0-LP`, `14-0-RR`) collapse to a
   single feature.
3. Auto-matches each result row to a polygon with a max-cardinality
   bipartite match. Each polygon exposes multiple candidate keys (base
   PNAME, base PR, plus alt forms: sub-precinct-stripped, town-suffix-
   stripped, first-dash-segment); each result row exposes the same kinds of
   variants from its `pname`, `vf_pname`, and `tname` (where present). The
   algorithm finds the pairing that matches the most pairs overall, with
   strongest-source edges preferred — natural PNAME↔PNAME matches land
   first, PR disambiguates PNAME collisions, and the stripped-form alts
   serve as last-resort fallbacks for town-reporting states where
   conventions drift (e.g. `ALBANY TWP` ↔ `ALBANY TOWNSHIP`,
   `ATKINSON TWP` ↔ `ATKINSON TWPS`, `SWAN'S ISLAND` ↔ `SWANS ISLAND`,
   `ST. GEORGE` ↔ `SAINT GEORGE`). A follow-up
   strength-improvement pass preserves cardinality while swapping or
   reassigning pairs whose total edge strength can be strictly increased
   (fixes cases like `RANGELEY PLT` losing to `RANGELEY/TWPS` on a weak
   stripped edge). Rows changed by this pass carry a `+swap` suffix on
   `MATCH_SOURCE` for auditing.
4. Writes editable working artifacts (polygon FC + results table) to the Pro
   project's default GDB, each stamped with `MATCH` and `MATCH_STATUS`.
5. Writes the joined deliverable feature class to
   `R:\PrecinctDev{YR}\Results\PrecinctResults{YR}.gdb` (creating the folder
   and GDB if they don't exist). Only `MATCHED` rows contribute result columns
   to the deliverable — conflict/orphan polygons get nulls so totals never
   double-count.
6. Writes a reconciliation CSV `{STATE}_{YR}_MatchReport.csv` next to the GDB.
7. Adds the working FC + results table + report to the active map with a live
   join on `MATCH` and definition queries filtered to
   `MATCH_STATUS <> 'MATCHED'` so problems show first.

Rows in the input table that can't be matched to a polygon are kept in the
working results table (and in the match report CSV) with status `ORPHAN_RESULT`,
so result totals reconcile to the input table exactly.

## Install

Put the repo contents in any folder on the machine that runs ArcGIS Pro, then
add the toolbox in Pro. The toolbox is **two files that must live side by
side**: `PrecinctMatching.pyt` (the arcpy toolbox) and `matchnorm.py` (the
stdlib-only normalizers + bipartite matcher the `precinct-match-review`
Claude skill also imports). The `.pyt` refuses to load if `matchnorm.py`
is missing from its folder.

- With git:
  ```
  git clone https://github.com/ajdur96/Precinct-Results-Matcher.git
  ```
- Without git (e.g. a VD with no git installed): download the files from
  GitHub (Code → Download ZIP, or copy and paste **both**
  `PrecinctMatching.pyt` **and** `matchnorm.py` from another machine) into
  a folder on the VD.

In ArcGIS Pro: open the Catalog pane, right-click **Toolboxes**,
**Add Toolbox**, and pick `PrecinctMatching.pyt`.

To update on a machine without git, replace **both** files with the newer
copies. Updating only one risks an import error or a silent version skew
between the toolbox and the review skill.

## Use

Open the **Match Precinct Results to Geometry** tool:

| Parameter | Description |
| --- | --- |
| Input results table | Standalone table or GDB table holding the precinct results (standard column scheme). Drag from the Contents pane. |
| Input precinct feature layer | Feature layer of precinct geometry (shapefile, GDB FC, or layer on the map). Drag from the Contents pane. |
| Election code | `G26` for 2026 general; year drives the output paths |
| Refresh from edits | Leave unchecked on first run |
| Previous matched precincts (optional) | Prior-election matched-results feature layer (e.g. `WY_2024_Results`). When supplied, adds prior-year context to help resolve orphans without changing auto-match assignments, **and** narrows the retained result-column schema to match the prior FC's (year-translated) so the deliverable schema stays stable across elections. |
| Also export deliverable as shapefile | When checked, writes the deliverable to `R:\PrecinctDev{YR}\Results\{STATE}_{YR}_Results.shp` (legacy naming) in addition to the GDB FC. The export runs after every build (initial and refresh). If Pro drops null-geometry orphan rows during the shapefile conversion, the tool writes a sibling `{STATE}_{YR}_Results_Orphans.dbf` so sum(shapefile) + sum(orphan dbf) still equals the input table total. |
| Write review exports | When checked, writes two stripped CSVs next to the match report: `{STATE}_{YR}_ReviewResults.csv` (every row from the working results table — identity + status/diagnostic fields, no vote columns and no race TOTAL/MARGIN) and `{STATE}_{YR}_ReviewPolygons.csv` (every row from the working polygon FC including `OBJECTID` + every diagnostic field). Feeds the `precinct-match-review` skill. Runs on first run and refresh. |
| Ignore absentee / provisional / early-vote rows when flagging county issues | Checked by default. Result rows tagged `BUCKET = 1` (countywide `ABSENTEE`, `ABS LD24`, `PROVISIONAL`, `EARLY VOTING` …) stay `ORPHAN_RESULT` but don't set `COUNTY_HAS_ISSUES`, so a county whose only leftover is its absentee row drops out of the map filter and review exports. |

The state code and year come from the input table's `sta` and `yr` columns;
no need to type them.

### Workflow

1. **First run** (Refresh unchecked) — auto-matches, writes all four outputs,
   adds the working FC + results table to the active map with a live join.
2. **Manually review** — the layers are filtered to non-`MATCHED` rows. Edit
   `MATCH` on an unmatched polygon or an unmatched result row until the
   join shows what you expect.
3. **Re-run with Refresh from edits checked** — honors your edits, rebuilds
   the deliverable FC and match report. No auto-match overwrites your work.

## Outputs

| Path | What it is |
| --- | --- |
| `{defaultGDB}\{STATE}_{YR}_WorkingPrecincts` | Polygon FC, editable, with `MATCH` and `MATCH_STATUS` |
| `{defaultGDB}\{STATE}_{YR}_WorkingResults` | Results table, editable, same stamp fields |
| `R:\PrecinctDev{YR}\Results\PrecinctResults{YR}.gdb\{STATE}_{YR}_PrecinctResults` | Joined deliverable feature class — original shapefile fields + `MATCH` + joined result columns + `{RACE}_TOTAL` / `{RACE}_MARGIN` for PRES / SEN / HOUSE / GOV / SPSEN when the race has both an R and a D column. Includes null-geometry rows with `NOGEO='Y'` for result rows that couldn't be matched to a polygon, so totals reconcile to the input table. |
| `R:\PrecinctDev{YR}\Results\{STATE}_{YR}_MatchReport.csv` | Per-row reconciliation report |

### `MATCH_STATUS` values

- `MATCHED` — joined to exactly one polygon.
- `MATCHED_MERGED` — intentionally-merged key (multiple polygons dissolved
  together, multiple results aggregated together, or both). Promoted from a
  `CONFLICT_DUP_*` status on refresh when the user sets
  `EDIT_ACTION = 'DISSOLVE'` on at least one polygon of the key, or
  `EDIT_ACTION = 'AGGREGATE'` on at least one result row. Counts as clean
  for `COUNTY_HAS_ISSUES`.
- `ORPHAN_RESULT` — result row with no polygon.
- `ORPHAN_POLYGON` — polygon with no results.
- `CONFLICT_DUP_POLY` — multiple polygons share one result row. Usually a
  "didn't fully dissolve" case; decide whether to further merge polygons or
  disambiguate `MATCH`.
- `CONFLICT_DUP_RESULT` — multiple result rows share one polygon. Usually
  the input table has rows that should have aggregated together but didn't.
- `CONFLICT_AMBIGUOUS` — multiple polygons AND multiple result rows under
  the same key.
- `CONFLICT_NUMBER_ONLY` — the bipartite matcher paired a polygon and a
  result row on the PR number alone (both match sources are `pr` /
  `pr_*`), but at least one of three red flags fired: the names on the
  two sides are unrelated (`UNRELATED_NAMES`), the polygon's
  `PRIOR_PNAME` shows the number changed hands between elections
  (`PRIOR_CHANGED_HANDS`), or the county's result precinct numbers run
  past the polygon layer's highest `PR` (`COUNTY_STALE`). Each side
  keeps its own base key; `NUM_PAIR` carries the partner side's base
  key and `NUM_WHY` lists the firing codes. Usually means the polygon
  layer is stale for that county — pull a refreshed shapefile. The
  status survives a refresh until you resolve it with `EDIT_ACTION`
  (dissolve, aggregate, or edit `MATCH` on both sides to agree).

### Intentional merges via `EDIT_ACTION`

Set on either working artifact to tell refresh that a shared `MATCH` value
is intentional, not a conflict:

- `DISSOLVE` on a polygon that you moved into a key already held by another
  polygon — on refresh, all polygons sharing that key become `MATCHED_MERGED`
  and the deliverable dissolves them into one feature. The host (the
  polygon that already held the key, i.e. the one with blank `EDIT_ACTION`)
  keeps its attributes; the others' geometry unions into the host, then
  they're dropped from the deliverable. The working FC stays undissolved
  so edits remain reversible.
- `AGGREGATE` on a result row that you moved into a key already held by
  another result — on refresh, both result rows become `MATCHED_MERGED` and
  the deliverable sums their vote columns. Race `{RACE}_MARGIN` columns are
  recomputed from the summed RV / DV / TOTAL (margins can't themselves be
  summed).

`MERGE_COUNT` on the deliverable (and working FC) reports how many source
polygons were dissolved into each host feature. Deliverable + NOGEO rows
still reconcile to the input table total.

### Diagnostic fields on the working FC

- `DISSOLVE_COUNT` — how many source polygons the auto-dissolve step
  (during first-run matching) collapsed into this feature.
- `SPLIT_COUNT` — on the working results table: how many input-table
  rows aggregated into this precinct record (rows sharing FIPS + the
  normalized precinct name). Compare against the state's usual value,
  not 1: Idaho ships 2 rows per precinct, so 8 there means four
  precincts reported together.
- `MERGE_COUNT` — on the working FC and the deliverable: how many
  source polygons were intentionally dissolved into this feature on a
  `MATCHED_MERGED` key (see **Intentional merges via `EDIT_ACTION`**).
- `PNAME_PR_MISMATCH` — 1 when a polygon's base PNAME and base PR
  canonicalize to different keys. Filter to this to see cases where
  the source shapefile is internally inconsistent (PNAME edited
  without updating PR, or county uses different conventions for the
  two fields).
- `MATCH_SOURCE` — which variant source won the auto-match (`pname`,
  `pr`, `pname_clean`, `pname_nosuffix`, `vf_pname_nosubp`, …).
  Carries a `+swap` suffix when the post-match strength-improvement
  pass changed the pairing. `pr_num` means the pair met on precinct
  number alone (`MATCH` like `16005-#PR#61`): the polygon's number
  comes from `PR` (Idaho's 17-digit code decodes to its precinct
  part), or from its name when `PR` has none; the result's comes from
  its name (`AHSAHKA #11`, `040 APACHE JUNCTION`), else `VF_PNAME`. A
  number only pairs when exactly one polygon and one result row in the
  county carry it, and every such pair goes through the
  `CONFLICT_NUMBER_ONLY` check.
- `BUCKET` — on the working results table: 1 on countywide absentee /
  provisional / early-vote rows. They never take a number key.
- `COUNTY_HAS_ISSUES` — 1 on every record in a county that holds at
  least one non-clean (not `MATCHED` and not `MATCHED_MERGED`) record.
  Drives the map's definition query so you see affected precincts in
  context.
- `SUGGEST_KEY` / `SUGGEST_REASON` — advisory hints for orphan
  polygons that match a composite-result tail segment (see
  **Composite host suggestions**).
- `EDIT_ACTION` — user- or skill-settable intent flag; see
  **Intentional merges via `EDIT_ACTION`**.
- `PRIOR_PNAME` / `PRIOR_PR` / `PRIOR_KEY` / `PRIOR_NAME_KEY` /
  `PRIOR_FIPS_DIFFERS` — written when a previous-election layer is
  supplied; see **Prior-election hints**.

### Composite host suggestions

For each orphan polygon, the tool checks whether the polygon's name (or
any segment of it, after section-3 normalization — `_clean` and
`_nosuffix`) equals a non-first segment of a MATCHED result row's
composite PNAME in the same county. If exactly one such MATCHED result
exists, `SUGGEST_KEY` and `SUGGEST_REASON` are written on the polygon:

- `SUGGEST_KEY` — the MATCH value of the composite result (what the
  polygon would dissolve into)
- `SUGGEST_REASON` — the result's composite PNAME (the evidence)

Example: result row `STOCKHOLM/MADAWASKA LAKE` is MATCHED to the
`STOCKHOLM` polygon. The `MADAWASKA LAKE` orphan polygon in the same
county gets `SUGGEST_KEY = 23003-STOCKHOLM` /
`SUGGEST_REASON = STOCKHOLM/MADAWASKA LAKE`. To apply the suggestion,
set MATCH on the `MADAWASKA LAKE` polygon to `23003-STOCKHOLM` and
EDIT_ACTION to `DISSOLVE`, then refresh — the two polygons become
`MATCHED_MERGED` and the deliverable gets one feature with the union
geometry.

Advisory only: the tool doesn't change MATCH or EDIT_ACTION. When more
than one MATCHED result would hit, `SUGGEST_REASON` is suffixed with
"(and N other)" so the skill knows to ask rather than auto-apply.

### Prior-election hints (optional)

When a previous matched-precincts feature layer is supplied, the tool
spatial-joins current polygons to prior polygons (`LARGEST_OVERLAP`) and
writes three advisory fields onto the working polygon FC:

- `PRIOR_PNAME` — the prior-year PNAME of the overlapping precinct
- `PRIOR_PR` — the prior-year PR
- `PRIOR_KEY` — a normalized key computed from the prior polygon's FIPS + PR
  (empty when `PRIOR_PR` is a `9999…` placeholder code)
- `PRIOR_NAME_KEY` — a normalized key computed from the prior polygon's
  FIPS + cleaned PRIOR_PNAME (parentheticals and trailing sub-precinct
  suffixes stripped). Fills in for town-reporting states where
  `PRIOR_PR` is a town code that can never equal a PNAME-based result key
- `PRIOR_FIPS_DIFFERS` — 1 when `LARGEST_OVERLAP` picked a prior polygon
  whose FIPS differs from the current polygon's (indicates the overlap
  crossed a county boundary and the hint is probably off)

It also adds a `HINT_POLY_OIDS` field on the working results table pointing
to the current polygon-OIDs whose `PRIOR_KEY` **or** `PRIOR_NAME_KEY`
matches that result row's `MATCH` — i.e. "last year this result row
belonged to the polygon that currently lives here." Useful for untangling
orphans caused by renames or splits between elections. Auto-match
assignments do not change based on hints; they are advisory only.

## Assumptions

- Input table has columns: `sta`, `yr`, `fips`, `cname`, `pname`, `vf_pname`,
  plus result columns beginning with the election code (e.g. `g26s_rv`,
  `g26g_dv`). Column names are compared case-insensitively.
- Input feature layer has fields: `FIPS`, `CNAME`, `PNAME`, `PR`.
- Field names are stable across states. If any expected field is missing the
  tool logs a warning and continues.
