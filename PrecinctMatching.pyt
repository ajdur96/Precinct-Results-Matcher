"""
PrecinctMatching.pyt - ArcGIS Pro Python Toolbox for matching a state precinct
election-results CSV to a precinct-geometry shapefile.

Tool: "Match Precinct Results to Geometry"

Parameters:
    - Input results CSV (state precinct-level results, standard column scheme)
    - Input precinct shapefile (state precinct geometry)
    - Election code (e.g. G26 - G for General, YY for year)
    - Refresh from edits (bool)

Outputs:
    - Working polygon FC in the Pro project's default GDB
        ({STATE}_{YEAR}_WorkingPrecincts)
    - Working results standalone table in the default GDB
        ({STATE}_{YEAR}_WorkingResults)
    - Joined deliverable FC in R:\\PrecinctDev{YEAR}\\Results\\PrecinctResults{YEAR}.gdb
        ({STATE}_{YEAR}_Precincts)
    - Match report CSV at R:\\PrecinctDev{YEAR}\\Results\\{STATE}_{YEAR}_MatchReport.csv

On first run the working artifacts are populated with auto-matched MATCH_KEYs,
added to the active map with a live join on MATCH_KEY, and the layers get a
definition query filtering to MATCH_STATUS <> 'MATCHED' so the problems show
first. The deliverable FC and match report are written at the same time.

When the user has manually edited MATCH_KEY values on either side to resolve
unmatched rows, they re-run the tool with Refresh from edits checked. That
rebuilds the deliverable FC and match report from the current (edited)
working artifacts without re-running auto-match.
"""
from __future__ import annotations

import csv as _csv
import os
import re
from pathlib import Path

import arcpy
import pandas as pd


EXPECTED_CSV_COLUMNS = ["sta", "yr", "fips", "cname", "pname", "vf_pname"]
EXPECTED_SHP_FIELDS = ["FIPS", "CNAME", "PNAME", "PR"]
MATCH_KEY_LEN = 150


# ---------- Normalization helpers ----------

def norm_pname(s) -> str:
    """Canonical precinct-name form: upper, stripped, '/' -> '-', each dash
    segment zero-padded to 2 digits if numeric."""
    if s is None:
        return ""
    if isinstance(s, float) and pd.isna(s):
        return ""
    s = str(s).strip().strip("'").upper().replace("/", "-")
    if not s:
        return ""
    return "-".join(p.zfill(2) if p.isdigit() else p for p in s.split("-"))


def fips5(v) -> str:
    """Zero-padded 5-digit county FIPS."""
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return ""
    s = str(v).strip()
    if not s:
        return ""
    try:
        return f"{int(float(s)):05d}"
    except (TypeError, ValueError):
        return s


def make_key(fips, pname) -> str:
    f = fips5(fips)
    n = norm_pname(pname)
    if not f or not n:
        return ""
    return f"{f}|{n}"


def year_from_df(df: pd.DataFrame) -> int:
    for col in ("yr", "YR"):
        if col in df.columns:
            v = df[col].dropna()
            if len(v):
                return int(float(v.iloc[0]))
    raise RuntimeError("Input table has no usable 'yr' column; cannot detect year.")


def read_table_as_strings(in_table) -> pd.DataFrame:
    """Read any arcpy-addressable table (GDB table, CSV-as-table-view,
    feature-class attribute table, standalone table) into a DataFrame with
    every column coerced to string. Null values become ''. Column names are
    lowercased."""
    fields = [f.name for f in arcpy.ListFields(in_table)
              if f.type not in ("Geometry", "OID", "Blob", "Raster")]
    if not fields:
        raise RuntimeError(f"Input table has no readable fields: {in_table}")
    rows = []
    with arcpy.da.SearchCursor(in_table, fields) as cur:
        for row in cur:
            rows.append(["" if v is None else str(v) for v in row])
    df = pd.DataFrame(rows, columns=fields)
    df.columns = [c.lower() for c in df.columns]
    return df


# ---------- Toolbox ----------

class Toolbox:
    def __init__(self):
        self.label = "Precinct Matching"
        self.alias = "precinctmatching"
        self.tools = [MatchPrecincts]


class MatchPrecincts:
    def __init__(self):
        self.label = "Match Precinct Results to Geometry"
        self.description = (
            "Match a state precinct results table to a precinct-geometry "
            "feature layer. Produces editable working artifacts in the "
            "project's default GDB plus a joined deliverable FC and a match "
            "report CSV in the year's PrecinctResults GDB."
        )
        self.canRunInBackground = False

    def getParameterInfo(self):
        p_csv = arcpy.Parameter(
            displayName="Input results table",
            name="input_table",
            datatype="GPTableView",
            parameterType="Required",
            direction="Input",
        )

        p_shp = arcpy.Parameter(
            displayName="Input precinct feature layer",
            name="input_features",
            datatype="GPFeatureLayer",
            parameterType="Required",
            direction="Input",
        )

        p_elec = arcpy.Parameter(
            displayName="Election code (e.g. G26)",
            name="election_code",
            datatype="GPString",
            parameterType="Required",
            direction="Input",
        )
        p_elec.value = "G26"

        p_refresh = arcpy.Parameter(
            displayName="Refresh from edits (rebuild deliverable from working artifacts)",
            name="refresh",
            datatype="GPBoolean",
            parameterType="Optional",
            direction="Input",
        )
        p_refresh.value = False

        return [p_csv, p_shp, p_elec, p_refresh]

    def isLicensed(self):
        return True

    def execute(self, parameters, messages):
        arcpy.env.overwriteOutput = True

        table_input = parameters[0].valueAsText
        features_input = parameters[1].valueAsText
        election = parameters[2].valueAsText.upper().strip()
        refresh = bool(parameters[3].value)

        # --- Read input table (all strings, then numerics coerced) ---
        arcpy.AddMessage(f"Reading input table: {table_input}")
        df = read_table_as_strings(table_input)

        missing = [c for c in EXPECTED_CSV_COLUMNS if c not in df.columns]
        if missing:
            arcpy.AddWarning(
                f"Input table missing expected columns {missing} - schema "
                "may have drifted; proceeding but review the tool output "
                "carefully."
            )

        year = year_from_df(df)
        elec_yy = re.sub(r"^[A-Z]+", "", election)
        if elec_yy.isdigit():
            elec_year = 2000 + int(elec_yy) if len(elec_yy) <= 2 else int(elec_yy)
            if elec_year != year:
                arcpy.AddWarning(
                    f"Election code implies year {elec_year} but CSV yr "
                    f"column says {year}. Using {year}."
                )

        state = str(df["sta"].iloc[0]).upper().strip()
        arcpy.AddMessage(f"State={state}  Year={year}  Election={election}")

        # Result columns = numeric columns whose name starts with the election code
        prefix = election.lower()
        result_cols = [c for c in df.columns
                       if c.startswith(prefix) and c not in EXPECTED_CSV_COLUMNS]
        if not result_cols:
            raise RuntimeError(
                f"No result columns in CSV start with '{prefix}'. Check the "
                "election code parameter."
            )
        arcpy.AddMessage(f"Result columns detected: {len(result_cols)}")
        for c in result_cols:
            df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0).astype(int)

        # --- Resolve output paths ---
        gdb_folder = Path(fr"R:\PrecinctDev{year}\Results")
        gdb_folder.mkdir(parents=True, exist_ok=True)
        gdb_path = gdb_folder / f"PrecinctResults{year}.gdb"
        if not arcpy.Exists(str(gdb_path)):
            arcpy.AddMessage(f"Creating year GDB: {gdb_path}")
            arcpy.management.CreateFileGDB(str(gdb_folder), gdb_path.name)

        try:
            aprx = arcpy.mp.ArcGISProject("CURRENT")
        except (OSError, RuntimeError) as e:
            raise RuntimeError(
                "This tool requires an active ArcGIS Pro project (uses the "
                "default GDB and active map)."
            ) from e
        default_gdb = aprx.defaultGeodatabase

        active_map = None
        try:
            active_map = aprx.activeMap
        except Exception:
            pass
        if active_map is None:
            maps = aprx.listMaps()
            if not maps:
                raise RuntimeError(
                    "No map in the active Pro project. Add a map and re-run."
                )
            active_map = maps[0]

        work_fc_name = f"{state}_{year}_WorkingPrecincts"
        work_tbl_name = f"{state}_{year}_WorkingResults"
        joined_fc_name = f"{state}_{year}_Precincts"

        work_fc = os.path.join(default_gdb, work_fc_name)
        work_tbl = os.path.join(default_gdb, work_tbl_name)
        joined_fc = os.path.join(str(gdb_path), joined_fc_name)
        report_path = gdb_folder / f"{state}_{year}_MatchReport.csv"

        if refresh:
            arcpy.AddMessage(
                "Refresh mode - rebuilding deliverable from current working "
                "artifacts, honoring manual edits."
            )
            self._refresh(work_fc, work_tbl, joined_fc, report_path, result_cols)
            arcpy.AddMessage("Refresh complete.")
            return

        # --- Validate shapefile fields ---
        shp_fields = {f.name for f in arcpy.ListFields(features_input)}
        missing_shp = [f for f in EXPECTED_SHP_FIELDS if f not in shp_fields]
        if missing_shp:
            arcpy.AddWarning(
                f"Precinct feature layer missing expected fields "
                f"{missing_shp} - schema may have drifted; results may degrade."
            )

        # --- Aggregate CSV by (fips5, norm_pname) ---
        df["_fips5"] = df["fips"].apply(fips5)
        df["_npname"] = df["pname"].apply(norm_pname)
        df = df[(df["_fips5"] != "") & (df["_npname"] != "")].copy()

        grouped = df.groupby(["_fips5", "_npname"], as_index=False)
        sums = grouped[result_cols].sum()
        ids = grouped.agg(
            STA=("sta", "first"),
            CNAME=("cname", "first"),
            PNAME=("pname", "first"),
            VF_PNAME=("vf_pname", "first"),
            SPLIT_COUNT=("pname", "size"),
        )
        agg = pd.merge(ids, sums, on=["_fips5", "_npname"])
        agg = agg.rename(columns={"_fips5": "FIPS"})
        agg["MATCH_KEY"] = agg["FIPS"] + "|" + agg["_npname"]
        agg = agg.drop(columns=["_npname"])

        arcpy.AddMessage(
            f"Aggregated CSV: {len(df)} rows -> {len(agg)} precinct records "
            f"({(agg['SPLIT_COUNT'] > 1).sum()} collapsed splits)."
        )

        # --- Copy shapefile into default GDB as working FC ---
        arcpy.AddMessage(f"Creating working polygon FC: {work_fc_name}")
        if arcpy.Exists(work_fc):
            arcpy.management.Delete(work_fc)
        arcpy.management.CopyFeatures(features_input, work_fc)

        existing = {f.name for f in arcpy.ListFields(work_fc)}
        if "MATCH_KEY" not in existing:
            arcpy.management.AddField(work_fc, "MATCH_KEY", "TEXT",
                                      field_length=MATCH_KEY_LEN)
        if "MATCH_STATUS" not in existing:
            arcpy.management.AddField(work_fc, "MATCH_STATUS", "TEXT",
                                      field_length=20)

        # --- Compute candidate match keys from polygons ---
        poly_candidate_fields = [f for f in ("PNAME", "PR") if f in shp_fields]
        poly_cur_fields = ["OID@", "FIPS"] + poly_candidate_fields
        poly_rows = []
        with arcpy.da.SearchCursor(work_fc, poly_cur_fields) as cur:
            for row in cur:
                d = dict(zip(poly_cur_fields, row))
                f5 = fips5(d["FIPS"])
                cands = []
                for fld in poly_candidate_fields:
                    v = d.get(fld)
                    if v is None or str(v).strip() == "":
                        continue
                    k = make_key(f5, v)
                    if k and k not in cands:
                        cands.append(k)
                poly_rows.append({
                    "oid": d["OID@"],
                    "fips5": f5,
                    "candidates": cands,
                })

        # Candidate keys from result rows (pname = primary, vf_pname = fallback)
        result_candidates = {}  # agg_idx -> list[str]
        for idx, row in agg.iterrows():
            cands = [row["MATCH_KEY"]]
            vf = str(row.get("VF_PNAME", "") or "").strip()
            if vf:
                k2 = make_key(row["FIPS"], vf)
                if k2 and k2 not in cands:
                    cands.append(k2)
            result_candidates[idx] = cands

        # Inverted index: key -> {poly_oids, res_idxs}
        key_index = {}
        for prow in poly_rows:
            for k in prow["candidates"]:
                e = key_index.setdefault(k, {"poly_oids": set(), "res_idxs": set()})
                e["poly_oids"].add(prow["oid"])
        for idx, cands in result_candidates.items():
            for k in cands:
                e = key_index.setdefault(k, {"poly_oids": set(), "res_idxs": set()})
                e["res_idxs"].add(idx)

        def _conflict(entry):
            return len(entry["poly_oids"]) > 1 or len(entry["res_idxs"]) > 1

        # Assign each polygon a MATCH_KEY (first candidate that joins; else first)
        poly_assigned = {}  # oid -> (key, status)
        for prow in poly_rows:
            chosen = None
            for k in prow["candidates"]:
                if key_index[k]["res_idxs"]:
                    chosen = k
                    break
            if chosen is None:
                chosen = prow["candidates"][0] if prow["candidates"] else ""
                status = "ORPHAN_POLYGON"
            else:
                status = "CONFLICT" if _conflict(key_index[chosen]) else "MATCHED"
            poly_assigned[prow["oid"]] = (chosen, status)

        # Assign each result row a MATCH_KEY
        res_assigned = {}  # idx -> (key, status)
        for idx, cands in result_candidates.items():
            chosen = None
            for k in cands:
                if key_index[k]["poly_oids"]:
                    chosen = k
                    break
            if chosen is None:
                chosen = cands[0] if cands else ""
                status = "ORPHAN_RESULT"
            else:
                status = "CONFLICT" if _conflict(key_index[chosen]) else "MATCHED"
            res_assigned[idx] = (chosen, status)

        # --- Write MATCH_KEY, MATCH_STATUS to polygon FC ---
        with arcpy.da.UpdateCursor(
                work_fc, ["OID@", "MATCH_KEY", "MATCH_STATUS"]) as cur:
            for row in cur:
                k, s = poly_assigned.get(row[0], ("", "ORPHAN_POLYGON"))
                cur.updateRow([row[0], k, s])

        # --- Create working results standalone table ---
        arcpy.AddMessage(f"Creating working results table: {work_tbl_name}")
        if arcpy.Exists(work_tbl):
            arcpy.management.Delete(work_tbl)
        arcpy.management.CreateTable(default_gdb, work_tbl_name)
        arcpy.management.AddField(work_tbl, "STA", "TEXT", field_length=2)
        arcpy.management.AddField(work_tbl, "FIPS", "TEXT", field_length=5)
        arcpy.management.AddField(work_tbl, "CNAME", "TEXT", field_length=50)
        arcpy.management.AddField(work_tbl, "PNAME", "TEXT", field_length=50)
        arcpy.management.AddField(work_tbl, "VF_PNAME", "TEXT", field_length=50)
        arcpy.management.AddField(work_tbl, "MATCH_KEY", "TEXT",
                                  field_length=MATCH_KEY_LEN)
        arcpy.management.AddField(work_tbl, "MATCH_STATUS", "TEXT",
                                  field_length=20)
        arcpy.management.AddField(work_tbl, "SPLIT_COUNT", "SHORT")
        for c in result_cols:
            arcpy.management.AddField(work_tbl, c.upper(), "LONG")

        ins_fields = ["STA", "FIPS", "CNAME", "PNAME", "VF_PNAME",
                      "MATCH_KEY", "MATCH_STATUS", "SPLIT_COUNT"] + \
                     [c.upper() for c in result_cols]
        with arcpy.da.InsertCursor(work_tbl, ins_fields) as cur:
            for idx, row in agg.iterrows():
                k, s = res_assigned.get(idx, ("", "ORPHAN_RESULT"))
                vals = [
                    (row.get("STA") or state),
                    row["FIPS"],
                    row.get("CNAME") or "",
                    row.get("PNAME") or "",
                    row.get("VF_PNAME") or "",
                    k,
                    s,
                    int(row.get("SPLIT_COUNT") or 1),
                ]
                for c in result_cols:
                    v = row.get(c)
                    try:
                        vals.append(int(v) if v not in (None, "") else 0)
                    except (TypeError, ValueError):
                        vals.append(0)
                cur.insertRow(vals)

        # --- Build deliverable + report ---
        self._build_joined_and_report(
            work_fc, work_tbl, joined_fc, report_path, result_cols
        )

        # --- Wire up map ---
        self._wire_up_map(active_map, work_fc, work_tbl, report_path)

        arcpy.AddMessage(
            "Done. Review the joined working layers in the map (filtered to "
            "non-MATCHED by default). Edit MATCH_KEY on either side to resolve "
            "problems, then re-run with 'Refresh from edits' checked."
        )

    # ---------- Refresh mode ----------

    def _refresh(self, work_fc, work_tbl, joined_fc, report_path, result_cols):
        if not arcpy.Exists(work_fc):
            raise RuntimeError(
                f"Working FC not found: {work_fc}. Run the tool without "
                "'Refresh from edits' first."
            )
        if not arcpy.Exists(work_tbl):
            raise RuntimeError(
                f"Working results table not found: {work_tbl}. Run the tool "
                "without 'Refresh from edits' first."
            )

        # Recount MATCH_KEYs on both sides and recompute MATCH_STATUS
        poly_counts = {}
        with arcpy.da.SearchCursor(work_fc, ["MATCH_KEY"]) as cur:
            for (k,) in cur:
                k = k or ""
                poly_counts[k] = poly_counts.get(k, 0) + 1
        res_counts = {}
        with arcpy.da.SearchCursor(work_tbl, ["MATCH_KEY"]) as cur:
            for (k,) in cur:
                k = k or ""
                res_counts[k] = res_counts.get(k, 0) + 1

        def poly_status(k):
            if not k:
                return "ORPHAN_POLYGON"
            if res_counts.get(k, 0) == 0:
                return "ORPHAN_POLYGON"
            if poly_counts.get(k, 0) > 1 or res_counts.get(k, 0) > 1:
                return "CONFLICT"
            return "MATCHED"

        def res_status(k):
            if not k:
                return "ORPHAN_RESULT"
            if poly_counts.get(k, 0) == 0:
                return "ORPHAN_RESULT"
            if poly_counts.get(k, 0) > 1 or res_counts.get(k, 0) > 1:
                return "CONFLICT"
            return "MATCHED"

        with arcpy.da.UpdateCursor(
                work_fc, ["MATCH_KEY", "MATCH_STATUS"]) as cur:
            for row in cur:
                cur.updateRow([row[0], poly_status(row[0] or "")])
        with arcpy.da.UpdateCursor(
                work_tbl, ["MATCH_KEY", "MATCH_STATUS"]) as cur:
            for row in cur:
                cur.updateRow([row[0], res_status(row[0] or "")])

        self._build_joined_and_report(
            work_fc, work_tbl, joined_fc, report_path, result_cols
        )

    # ---------- Build deliverable + match report ----------

    def _build_joined_and_report(self, work_fc, work_tbl, joined_fc,
                                 report_path, result_cols):
        arcpy.AddMessage(f"Building joined feature class: {joined_fc}")
        if arcpy.Exists(joined_fc):
            arcpy.management.Delete(joined_fc)
        arcpy.management.CopyFeatures(work_fc, joined_fc)

        result_fields_upper = [c.upper() for c in result_cols]
        arcpy.management.JoinField(
            in_data=joined_fc,
            in_field="MATCH_KEY",
            join_table=work_tbl,
            join_field="MATCH_KEY",
            fields=result_fields_upper,
        )

        arcpy.AddMessage(f"Writing match report: {report_path}")
        self._write_report(work_fc, work_tbl, report_path, result_cols)

    def _write_report(self, work_fc, work_tbl, report_path, result_cols):
        """One-row-per-pair / per-orphan reconciliation CSV.
        Sum of result columns across rows with MATCH_STATUS != 'ORPHAN_POLYGON'
        equals the sum of the input CSV."""
        result_fields_upper = [c.upper() for c in result_cols]

        poly_fields = ["OID@", "FIPS", "CNAME", "PNAME", "PR",
                       "MATCH_KEY", "MATCH_STATUS"]
        # Tolerate missing PR/PNAME
        existing_fc_fields = {f.name for f in arcpy.ListFields(work_fc)}
        poly_fields = [f for f in poly_fields
                       if f in ("OID@",) or f in existing_fc_fields]

        poly_by_key = {}
        with arcpy.da.SearchCursor(work_fc, poly_fields) as cur:
            for row in cur:
                d = dict(zip(poly_fields, row))
                poly_by_key.setdefault(d.get("MATCH_KEY", ""), []).append(d)

        res_fields = ["STA", "FIPS", "CNAME", "PNAME", "VF_PNAME",
                      "MATCH_KEY", "MATCH_STATUS", "SPLIT_COUNT"] + \
                     result_fields_upper
        res_rows = []
        with arcpy.da.SearchCursor(work_tbl, res_fields) as cur:
            for row in cur:
                res_rows.append(dict(zip(res_fields, row)))

        report_cols = (
            ["MATCH_STATUS", "STA", "FIPS", "CNAME", "MATCH_KEY",
             "RESULT_PNAME", "RESULT_VF_PNAME",
             "POLYGON_OID", "POLYGON_PNAME", "POLYGON_PR",
             "SPLIT_COUNT"]
            + result_fields_upper
        )

        matched_poly_oids = set()
        report_rows = []

        for r in res_rows:
            polys = poly_by_key.get(r["MATCH_KEY"], [])
            if polys:
                for p in polys:
                    matched_poly_oids.add(p["OID@"])
                    row = {
                        "MATCH_STATUS": r["MATCH_STATUS"],
                        "STA": r.get("STA", ""),
                        "FIPS": r.get("FIPS", ""),
                        "CNAME": r.get("CNAME", ""),
                        "MATCH_KEY": r["MATCH_KEY"],
                        "RESULT_PNAME": r.get("PNAME", ""),
                        "RESULT_VF_PNAME": r.get("VF_PNAME", ""),
                        "POLYGON_OID": p["OID@"],
                        "POLYGON_PNAME": p.get("PNAME", ""),
                        "POLYGON_PR": p.get("PR", ""),
                        "SPLIT_COUNT": r.get("SPLIT_COUNT", ""),
                    }
                    for c in result_fields_upper:
                        row[c] = r.get(c, 0)
                    report_rows.append(row)
            else:
                row = {
                    "MATCH_STATUS": r["MATCH_STATUS"],
                    "STA": r.get("STA", ""),
                    "FIPS": r.get("FIPS", ""),
                    "CNAME": r.get("CNAME", ""),
                    "MATCH_KEY": r["MATCH_KEY"],
                    "RESULT_PNAME": r.get("PNAME", ""),
                    "RESULT_VF_PNAME": r.get("VF_PNAME", ""),
                    "POLYGON_OID": "",
                    "POLYGON_PNAME": "",
                    "POLYGON_PR": "",
                    "SPLIT_COUNT": r.get("SPLIT_COUNT", ""),
                }
                for c in result_fields_upper:
                    row[c] = r.get(c, 0)
                report_rows.append(row)

        # Orphan polygons (not reached by any result row's join)
        for key, polys in poly_by_key.items():
            for p in polys:
                if p["OID@"] in matched_poly_oids:
                    continue
                status = p.get("MATCH_STATUS", "ORPHAN_POLYGON") or "ORPHAN_POLYGON"
                row = {
                    "MATCH_STATUS": status,
                    "STA": "",
                    "FIPS": p.get("FIPS", ""),
                    "CNAME": p.get("CNAME", ""),
                    "MATCH_KEY": p.get("MATCH_KEY", ""),
                    "RESULT_PNAME": "",
                    "RESULT_VF_PNAME": "",
                    "POLYGON_OID": p["OID@"],
                    "POLYGON_PNAME": p.get("PNAME", ""),
                    "POLYGON_PR": p.get("PR", ""),
                    "SPLIT_COUNT": "",
                }
                for c in result_fields_upper:
                    row[c] = 0
                report_rows.append(row)

        status_order = {"MATCHED": 0, "CONFLICT": 1,
                        "ORPHAN_RESULT": 2, "ORPHAN_POLYGON": 3}
        report_rows.sort(key=lambda r: (
            str(r.get("FIPS", "")),
            status_order.get(r.get("MATCH_STATUS", ""), 9),
            str(r.get("MATCH_KEY", "")),
        ))

        with open(report_path, "w", newline="", encoding="utf-8") as f:
            w = _csv.DictWriter(f, fieldnames=report_cols)
            w.writeheader()
            for row in report_rows:
                w.writerow({k: row.get(k, "") for k in report_cols})

        counts = {}
        for r in report_rows:
            counts[r["MATCH_STATUS"]] = counts.get(r["MATCH_STATUS"], 0) + 1
        arcpy.AddMessage(
            "Match summary -- "
            f"MATCHED: {counts.get('MATCHED', 0)}, "
            f"ORPHAN_RESULT: {counts.get('ORPHAN_RESULT', 0)}, "
            f"ORPHAN_POLYGON: {counts.get('ORPHAN_POLYGON', 0)}, "
            f"CONFLICT: {counts.get('CONFLICT', 0)}"
        )

    # ---------- Wire up map ----------

    def _wire_up_map(self, active_map, work_fc, work_tbl, report_path):
        """Add working FC + table + report CSV to the active map, with a
        live join on MATCH_KEY and definition queries filtered to
        MATCH_STATUS <> 'MATCHED'."""
        fc_name = os.path.basename(work_fc)
        tbl_name = os.path.basename(work_tbl)
        report_name = os.path.basename(report_path)

        # Remove any existing matching layers/tables so we start clean
        for lyr in list(active_map.listLayers()):
            if lyr.name in (fc_name,):
                try:
                    active_map.removeLayer(lyr)
                except Exception:
                    pass
        for tbl in list(active_map.listTables()):
            if tbl.name in (tbl_name, report_name):
                try:
                    active_map.removeTable(tbl)
                except Exception:
                    pass

        fc_layer = active_map.addDataFromPath(work_fc)
        if fc_layer is None:
            fc_layer = next(
                (l for l in active_map.listLayers() if l.name == fc_name), None
            )
        tbl_obj = active_map.addDataFromPath(work_tbl)
        if tbl_obj is None:
            tbl_obj = next(
                (t for t in active_map.listTables() if t.name == tbl_name), None
            )

        if fc_layer is not None and tbl_obj is not None:
            try:
                arcpy.management.AddJoin(
                    in_layer_or_view=fc_layer,
                    in_field="MATCH_KEY",
                    join_table=tbl_obj,
                    join_field="MATCH_KEY",
                    join_type="KEEP_ALL",
                )
            except Exception as e:
                arcpy.AddWarning(
                    f"AddJoin failed ({e}). The layers are in the map; create "
                    "the join manually on MATCH_KEY."
                )

        # Definition queries - show problems only
        if fc_layer is not None:
            try:
                fc_layer.definitionQuery = (
                    f"{fc_name}.MATCH_STATUS <> 'MATCHED'"
                )
            except Exception:
                try:
                    fc_layer.definitionQuery = "MATCH_STATUS <> 'MATCHED'"
                except Exception:
                    pass
        if tbl_obj is not None:
            try:
                tbl_obj.definitionQuery = "MATCH_STATUS <> 'MATCHED'"
            except Exception:
                pass

        # Add the match report CSV as a standalone table
        try:
            active_map.addDataFromPath(str(report_path))
        except Exception as e:
            arcpy.AddWarning(f"Could not auto-add match report to map: {e}")
