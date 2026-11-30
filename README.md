# Precinct-Results-Matcher

ArcGIS Pro Python Toolbox that matches state precinct election results CSVs to
precinct geometry shapefiles.

## What it does

Given a precinct-level results CSV and a precinct-geometry shapefile for a
state, the tool:

1. Aggregates the CSV to one row per precinct (FIPS + normalized precinct name).
2. Auto-matches each CSV row to a polygon, trying `PNAME` then `PR` on the
   shapefile side and `pname` then `vf_pname` on the CSV side.
3. Writes editable working artifacts (polygon FC + results table) to the Pro
   project's default GDB, each stamped with `MATCH_KEY` and `MATCH_STATUS`.
4. Writes the joined deliverable feature class to
   `R:\PrecinctDev{YR}\Results\PrecinctResults{YR}.gdb` (creating the folder
   and GDB if they don't exist).
5. Writes a reconciliation CSV `{STATE}_{YR}_MatchReport.csv` next to the GDB.
6. Adds the working FC + results table + report to the active map with a live
   join on `MATCH_KEY` and definition queries filtered to
   `MATCH_STATUS <> 'MATCHED'` so problems show first.

Rows in the results CSV that can't be matched to a polygon are kept in the
working results table (and in the match report CSV) with status `ORPHAN_RESULT`,
so result totals reconcile to the input CSV exactly.

## Install

Put the repo contents in any folder on the machine that runs ArcGIS Pro, then
add the toolbox in Pro.

- With git:
  ```
  git clone https://github.com/ajdur96/Precinct-Results-Matcher.git
  ```
- Without git (e.g. a VD with no git installed): download the files from
  GitHub (Code → Download ZIP, or copy and paste `PrecinctMatching.pyt`
  from another machine) into a folder on the VD.

In ArcGIS Pro: open the Catalog pane, right-click **Toolboxes**,
**Add Toolbox**, and pick `PrecinctMatching.pyt`.

To update on a machine without git, replace the `PrecinctMatching.pyt` file
with the newer copy.

## Use

Open the **Match Precinct Results to Geometry** tool:

| Parameter | Description |
| --- | --- |
| Input results table | Standalone table or GDB table holding the precinct results (standard column scheme). Drag from the Contents pane. |
| Input precinct feature layer | Feature layer of precinct geometry (shapefile, GDB FC, or layer on the map). Drag from the Contents pane. |
| Election code | `G26` for 2026 general; year drives the output paths |
| Refresh from edits | Leave unchecked on first run |

The state code and year come from the input table's `sta` and `yr` columns;
no need to type them.

### Workflow

1. **First run** (Refresh unchecked) — auto-matches, writes all four outputs,
   adds the working FC + results table to the active map with a live join.
2. **Manually review** — the layers are filtered to non-`MATCHED` rows. Edit
   `MATCH_KEY` on an unmatched polygon or an unmatched result row until the
   join shows what you expect.
3. **Re-run with Refresh from edits checked** — honors your edits, rebuilds
   the deliverable FC and match report. No auto-match overwrites your work.

## Outputs

| Path | What it is |
| --- | --- |
| `{defaultGDB}\{STATE}_{YR}_WorkingPrecincts` | Polygon FC, editable, with `MATCH_KEY` and `MATCH_STATUS` |
| `{defaultGDB}\{STATE}_{YR}_WorkingResults` | Results table, editable, same stamp fields |
| `R:\PrecinctDev{YR}\Results\PrecinctResults{YR}.gdb\{STATE}_{YR}_Precincts` | Joined deliverable feature class |
| `R:\PrecinctDev{YR}\Results\{STATE}_{YR}_MatchReport.csv` | Per-row reconciliation report |

### `MATCH_STATUS` values

- `MATCHED` — joined to exactly one polygon.
- `ORPHAN_RESULT` — CSV row with no polygon.
- `ORPHAN_POLYGON` — polygon with no results.
- `CONFLICT` — the same `MATCH_KEY` appears on multiple polygons or multiple
  result rows. Review and edit.

## Assumptions

- Input table has columns: `sta`, `yr`, `fips`, `cname`, `pname`, `vf_pname`,
  plus result columns beginning with the election code (e.g. `g26s_rv`,
  `g26g_dv`). Column names are compared case-insensitively.
- Input feature layer has fields: `FIPS`, `CNAME`, `PNAME`, `PR`.
- Field names are stable across states. If any expected field is missing the
  tool logs a warning and continues.
