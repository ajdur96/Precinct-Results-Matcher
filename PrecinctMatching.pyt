"""
PrecinctMatching.pyt - ArcGIS Pro Python Toolbox for matching a state precinct
election-results table to a precinct-geometry feature layer.

Tool: "Match Precinct Results to Geometry"

Parameters:
    - Input results table (standard precinct results scheme)
    - Input precinct feature layer
    - Election code (e.g. G26 - G for General, YY for year)
    - Refresh from edits (bool)

Outputs:
    - Working polygon FC in the Pro project's default GDB
        ({STATE}_{YEAR}_WorkingPrecincts)  -- auto-dissolved stacked
        duplicates and ballot-style splits.
    - Working results standalone table in the default GDB
        ({STATE}_{YEAR}_WorkingResults)
    - Joined deliverable FC in R:\\PrecinctDev{YEAR}\\Results\\PrecinctResults{YEAR}.gdb
        ({STATE}_{YEAR}_Precincts)  -- results joined on MATCHED rows only;
        conflict / orphan polygons get null result columns.
    - Match report CSV at R:\\PrecinctDev{YEAR}\\Results\\{STATE}_{YEAR}_MatchReport.csv
        -- one row per result record + one row per orphan polygon. Sum of
        result columns across rows whose MATCH_STATUS != 'ORPHAN_POLYGON'
        equals the sum of the input table byte-for-byte.

v2 changes:
    - Dissolve step runs before matching. Polygons with identical
      (FIPS, base PNAME, base PR) collapse to one feature; "base" strips a
      trailing -XX ballot-style suffix.
    - Two-pass bipartite match: pass 1 on PNAME, pass 2 on PR for polygons
      still unmatched. Polygons and result rows always share the same
      MATCH_KEY on a matched pair.
    - CONFLICT is subtyped: CONFLICT_DUP_POLY, CONFLICT_DUP_RESULT,
      CONFLICT_AMBIGUOUS.
    - Deliverable FC only joins MATCHED rows so totals don't double-count.
"""
from __future__ import annotations

import csv as _csv
import os
import re
from collections import Counter, defaultdict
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


_BALLOT_SUFFIX_RE = re.compile(r"-[A-Z]{2}$")


def strip_ballot_suffix(s: str) -> str:
    """Strip a trailing '-XX' where XX is two uppercase letters. Call AFTER
    norm_pname. This folds ballot-style splits like 14-00-FG, 14-00-LP,
    14-00-RR down to a common base 14-00."""
    return _BALLOT_SUFFIX_RE.sub("", s)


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


def base_key(fips_v, raw) -> str:
    """Normalized-and-stripped match key used for dissolve / matching."""
    f = fips5(fips_v)
    n = strip_ballot_suffix(norm_pname(raw))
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
    """Read any arcpy-addressable table into a DataFrame with every column
    coerced to string. Null values become ''. Column names are lowercased."""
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


def classify_status(key: str, poly_count: int, res_count: int) -> str:
    """Map (polygon-count, result-count) under a MATCH_KEY to a status label."""
    if not key:
        return "ORPHAN_POLYGON" if poly_count > 0 else "ORPHAN_RESULT"
    if poly_count == 1 and res_count == 1:
        return "MATCHED"
    if poly_count >= 1 and res_count == 0:
        return "ORPHAN_POLYGON"
    if poly_count == 0 and res_count >= 1:
        return "ORPHAN_RESULT"
    if poly_count > 1 and res_count > 1:
        return "CONFLICT_AMBIGUOUS"
    if poly_count > 1:
        return "CONFLICT_DUP_POLY"
    if res_count > 1:
        return "CONFLICT_DUP_RESULT"
    return "MATCHED"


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
        p_tbl = arcpy.Parameter(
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

        return [p_tbl, p_shp, p_elec, p_refresh]

    def isLicensed(self):
        return True

    def execute(self, parameters, messages):
        arcpy.env.overwriteOutput = True

        table_input = parameters[0].valueAsText
        features_input = parameters[1].valueAsText
        election = parameters[2].valueAsText.upper().strip()
        refresh = bool(parameters[3].value)

        # --- Read input table ---
        arcpy.AddMessage(f"Reading input table: {table_input}")
        df = read_table_as_strings(table_input)
        missing = [c for c in EXPECTED_CSV_COLUMNS if c not in df.columns]
        if missing:
            arcpy.AddWarning(
                f"Input table missing expected columns {missing} - schema may "
                "have drifted; proceeding but review the tool output carefully."
            )

        year = year_from_df(df)
        elec_yy = re.sub(r"^[A-Z]+", "", election)
        if elec_yy.isdigit():
            elec_year = 2000 + int(elec_yy) if len(elec_yy) <= 2 else int(elec_yy)
            if elec_year != year:
                arcpy.AddWarning(
                    f"Election code implies year {elec_year} but table yr "
                    f"column says {year}. Using {year}."
                )

        state = str(df["sta"].iloc[0]).upper().strip()
        arcpy.AddMessage(f"State={state}  Year={year}  Election={election}")

        prefix = election.lower()
        result_cols = [c for c in df.columns
                       if c.startswith(prefix) and c not in EXPECTED_CSV_COLUMNS]
        if not result_cols:
            raise RuntimeError(
                f"No result columns in table start with '{prefix}'."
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
                "This tool requires an active ArcGIS Pro project."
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
                raise RuntimeError("No map in the active Pro project.")
            active_map = maps[0]

        work_fc_name = f"{state}_{year}_WorkingPrecincts"
        work_tbl_name = f"{state}_{year}_WorkingResults"
        joined_fc_name = f"{state}_{year}_Precincts"

        work_fc = os.path.join(default_gdb, work_fc_name)
        work_tbl = os.path.join(default_gdb, work_tbl_name)
        joined_fc = os.path.join(str(gdb_path), joined_fc_name)
        report_path = gdb_folder / f"{state}_{year}_MatchReport.csv"

        if refresh:
            arcpy.AddMessage("Refresh mode - honoring manual MATCH_KEY edits.")
            self._refresh(work_fc, work_tbl, joined_fc, report_path, result_cols)
            arcpy.AddMessage("Refresh complete.")
            return

        # --- Validate feature-layer fields ---
        shp_fields = {f.name for f in arcpy.ListFields(features_input)}
        missing_shp = [f for f in EXPECTED_SHP_FIELDS if f not in shp_fields]
        if missing_shp:
            arcpy.AddWarning(
                f"Precinct feature layer missing expected fields "
                f"{missing_shp} - schema may have drifted; results may degrade."
            )

        # --- Aggregate input table by (fips5, norm_pname) ---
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
        # alt key from vf_pname (same post-strip form as match key)
        agg["ALT_KEY"] = agg.apply(
            lambda r: base_key(r["FIPS"], r["VF_PNAME"]) if r["VF_PNAME"] else "",
            axis=1,
        )
        agg.loc[agg["ALT_KEY"] == agg["MATCH_KEY"], "ALT_KEY"] = ""
        agg = agg.drop(columns=["_npname"])

        arcpy.AddMessage(
            f"Aggregated input: {len(df)} rows -> {len(agg)} precinct records "
            f"({(agg['SPLIT_COUNT'] > 1).sum()} collapsed splits)."
        )

        # --- Dissolve step: build pre-dissolve FC with BASE_PNAME / BASE_PR ---
        pre_dissolve_name = f"{work_fc_name}_Pre"
        pre_dissolve = os.path.join(default_gdb, pre_dissolve_name)
        if arcpy.Exists(pre_dissolve):
            arcpy.management.Delete(pre_dissolve)
        arcpy.management.CopyFeatures(features_input, pre_dissolve)

        pre_fields = {f.name for f in arcpy.ListFields(pre_dissolve)}
        has_pname = "PNAME" in pre_fields
        has_pr = "PR" in pre_fields

        new_fields = []
        if "BASE_PNAME" not in pre_fields:
            new_fields.append(["BASE_PNAME", "TEXT", None, 100])
        if "BASE_PR" not in pre_fields:
            new_fields.append(["BASE_PR", "TEXT", None, 100])
        if new_fields:
            arcpy.management.AddFields(pre_dissolve, new_fields)

        upd_fields = ["FIPS"]
        if has_pname:
            upd_fields.append("PNAME")
        if has_pr:
            upd_fields.append("PR")
        upd_fields += ["BASE_PNAME", "BASE_PR"]

        with arcpy.da.UpdateCursor(pre_dissolve, upd_fields) as cur:
            for row in cur:
                vals = list(row)
                d = dict(zip(upd_fields, vals))
                f5 = fips5(d["FIPS"])
                pname_raw = d.get("PNAME", "") if has_pname else ""
                pr_raw = d.get("PR", "") if has_pr else ""
                bp = strip_ballot_suffix(norm_pname(pname_raw))
                br = strip_ballot_suffix(norm_pname(pr_raw))
                d["BASE_PNAME"] = bp
                d["BASE_PR"] = br
                d["FIPS"] = d["FIPS"] if d["FIPS"] not in (None, "") else ""
                cur.updateRow([d[f] for f in upd_fields])

        # --- Dissolve on (FIPS, BASE_PNAME, BASE_PR) ---
        arcpy.AddMessage("Dissolving stacked / ballot-style polygons...")
        if arcpy.Exists(work_fc):
            arcpy.management.Delete(work_fc)

        oid_fld = arcpy.Describe(pre_dissolve).OIDFieldName
        stat_fields = []
        for f in ("CNAME", "PNAME", "PR", "SD", "LD"):
            if f in pre_fields:
                stat_fields.append([f, "FIRST"])
        stat_fields.append([oid_fld, "COUNT"])

        arcpy.management.Dissolve(
            in_features=pre_dissolve,
            out_feature_class=work_fc,
            dissolve_field=["FIPS", "BASE_PNAME", "BASE_PR"],
            statistics_fields=stat_fields,
            multi_part="MULTI_PART",
        )
        arcpy.management.Delete(pre_dissolve)

        # Rename FIRST_<field> back to <field>
        work_fields = {f.name for f in arcpy.ListFields(work_fc)}
        for orig in ("CNAME", "PNAME", "PR", "SD", "LD"):
            stat_name = f"FIRST_{orig}"
            if stat_name in work_fields and orig not in work_fields:
                try:
                    arcpy.management.AlterField(
                        work_fc, stat_name, orig, orig
                    )
                except Exception as e:
                    arcpy.AddWarning(f"Rename {stat_name} -> {orig} failed: {e}")
        work_fields = {f.name for f in arcpy.ListFields(work_fc)}
        count_name = f"COUNT_{oid_fld}"
        if count_name in work_fields and "DISSOLVE_COUNT" not in work_fields:
            try:
                arcpy.management.AlterField(
                    work_fc, count_name, "DISSOLVE_COUNT", "Dissolve Count"
                )
            except Exception as e:
                arcpy.AddWarning(f"Rename {count_name} failed: {e}")

        n_pre = int(arcpy.management.GetCount(features_input)[0])
        n_post = int(arcpy.management.GetCount(work_fc)[0])
        arcpy.AddMessage(
            f"Polygons: {n_pre} -> {n_post} after dissolve "
            f"({n_pre - n_post} merged away)."
        )

        # Add MATCH_KEY / MATCH_STATUS
        work_fields = {f.name for f in arcpy.ListFields(work_fc)}
        add_batch = []
        if "MATCH_KEY" not in work_fields:
            add_batch.append(["MATCH_KEY", "TEXT", None, MATCH_KEY_LEN])
        if "MATCH_STATUS" not in work_fields:
            add_batch.append(["MATCH_STATUS", "TEXT", None, 25])
        if add_batch:
            arcpy.management.AddFields(work_fc, add_batch)

        # --- Two-pass matching ---
        poly_rows = []
        with arcpy.da.SearchCursor(
                work_fc, ["OID@", "FIPS", "BASE_PNAME", "BASE_PR"]) as cur:
            for oid, f, bp, br in cur:
                f5 = fips5(f)
                poly_rows.append({
                    "oid": oid,
                    "pname_key": f"{f5}|{bp}" if bp else "",
                    "pr_key": f"{f5}|{br}" if br else "",
                })

        csv_pname_keys = set(k for k in agg["MATCH_KEY"] if k)
        csv_alt_keys = set(k for k in agg["ALT_KEY"] if k)
        csv_any_keys = csv_pname_keys | csv_alt_keys

        # Pass 1: polygons whose BASE_PNAME matches an input-table key
        poly_pname_matched = set()
        for p in poly_rows:
            if p["pname_key"] and p["pname_key"] in csv_any_keys:
                poly_pname_matched.add(p["pname_key"])

        poly_key = {}
        for p in poly_rows:
            if p["pname_key"] and p["pname_key"] in csv_any_keys:
                poly_key[p["oid"]] = p["pname_key"]
            elif (p["pr_key"]
                  and p["pr_key"] in csv_any_keys
                  and p["pr_key"] not in poly_pname_matched):
                # Pass 2: PR fallback, only if the key isn't claimed by another polygon's PNAME
                poly_key[p["oid"]] = p["pr_key"]
            else:
                # Fallback for display when unmatched
                poly_key[p["oid"]] = p["pname_key"] or p["pr_key"] or ""

        poly_keys_in_use = set(k for k in poly_key.values() if k)

        # Result side picks the same key its matched polygon(s) picked
        res_key = {}
        for idx, row in agg.iterrows():
            mk = row["MATCH_KEY"]
            ak = row["ALT_KEY"]
            if mk and mk in poly_keys_in_use:
                res_key[idx] = mk
            elif ak and ak in poly_keys_in_use:
                res_key[idx] = ak
            else:
                res_key[idx] = mk  # orphan -- display as its pname-derived key

        poly_key_counts = Counter(k for k in poly_key.values() if k)
        res_key_counts = Counter(k for k in res_key.values() if k)

        poly_status = {}
        for oid, k in poly_key.items():
            pc = poly_key_counts.get(k, 0)
            rc = res_key_counts.get(k, 0)
            poly_status[oid] = classify_status(k, pc, rc) if pc > 0 else "ORPHAN_POLYGON"

        res_status = {}
        for idx, k in res_key.items():
            pc = poly_key_counts.get(k, 0)
            rc = res_key_counts.get(k, 0)
            res_status[idx] = classify_status(k, pc, rc) if rc > 0 else "ORPHAN_RESULT"

        # Write to polygon FC
        with arcpy.da.UpdateCursor(
                work_fc, ["OID@", "MATCH_KEY", "MATCH_STATUS"]) as cur:
            for row in cur:
                oid = row[0]
                cur.updateRow([
                    oid,
                    poly_key.get(oid, ""),
                    poly_status.get(oid, "ORPHAN_POLYGON"),
                ])

        # --- Create working results table ---
        arcpy.AddMessage(f"Creating working results table: {work_tbl_name}")
        if arcpy.Exists(work_tbl):
            arcpy.management.Delete(work_tbl)
        arcpy.management.CreateTable(default_gdb, work_tbl_name)

        id_fields = [
            ["STA", "TEXT", None, 2],
            ["FIPS", "TEXT", None, 5],
            ["CNAME", "TEXT", None, 50],
            ["PNAME", "TEXT", None, 50],
            ["VF_PNAME", "TEXT", None, 50],
            ["MATCH_KEY", "TEXT", None, MATCH_KEY_LEN],
            ["MATCH_STATUS", "TEXT", None, 25],
            ["SPLIT_COUNT", "SHORT"],
        ]
        batch_add = id_fields + [[c.upper(), "LONG"] for c in result_cols]
        arcpy.management.AddFields(work_tbl, batch_add)

        ins_fields = (
            ["STA", "FIPS", "CNAME", "PNAME", "VF_PNAME",
             "MATCH_KEY", "MATCH_STATUS", "SPLIT_COUNT"]
            + [c.upper() for c in result_cols]
        )
        with arcpy.da.InsertCursor(work_tbl, ins_fields) as cur:
            for idx, row in agg.iterrows():
                vals = [
                    (row.get("STA") or state),
                    row["FIPS"],
                    row.get("CNAME") or "",
                    row.get("PNAME") or "",
                    row.get("VF_PNAME") or "",
                    res_key.get(idx, ""),
                    res_status.get(idx, "ORPHAN_RESULT"),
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
            "non-MATCHED by default). Edit MATCH_KEY on either side to "
            "resolve problems, then re-run with 'Refresh from edits' checked."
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

        poly_counts = Counter()
        with arcpy.da.SearchCursor(work_fc, ["MATCH_KEY"]) as cur:
            for (k,) in cur:
                poly_counts[k or ""] += 1
        res_counts = Counter()
        with arcpy.da.SearchCursor(work_tbl, ["MATCH_KEY"]) as cur:
            for (k,) in cur:
                res_counts[k or ""] += 1

        with arcpy.da.UpdateCursor(
                work_fc, ["MATCH_KEY", "MATCH_STATUS"]) as cur:
            for row in cur:
                k = row[0] or ""
                pc = poly_counts.get(k, 0)
                rc = res_counts.get(k, 0)
                s = classify_status(k, pc, rc) if pc > 0 else "ORPHAN_POLYGON"
                cur.updateRow([row[0], s])
        with arcpy.da.UpdateCursor(
                work_tbl, ["MATCH_KEY", "MATCH_STATUS"]) as cur:
            for row in cur:
                k = row[0] or ""
                pc = poly_counts.get(k, 0)
                rc = res_counts.get(k, 0)
                s = classify_status(k, pc, rc) if rc > 0 else "ORPHAN_RESULT"
                cur.updateRow([row[0], s])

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

        # Only MATCHED results contribute to the deliverable's result columns.
        matched_view = "_matched_results_view"
        if arcpy.Exists(matched_view):
            arcpy.management.Delete(matched_view)
        arcpy.management.MakeTableView(
            work_tbl, matched_view, "MATCH_STATUS = 'MATCHED'"
        )
        try:
            arcpy.management.JoinField(
                in_data=joined_fc,
                in_field="MATCH_KEY",
                join_table=matched_view,
                join_field="MATCH_KEY",
                fields=result_fields_upper,
            )
        finally:
            try:
                arcpy.management.Delete(matched_view)
            except Exception:
                pass

        arcpy.AddMessage(f"Writing match report: {report_path}")
        self._write_report(work_fc, work_tbl, report_path, result_cols)

    def _write_report(self, work_fc, work_tbl, report_path, result_cols):
        """One row per result entry + one row per orphan polygon. Sum of
        result columns across rows whose MATCH_STATUS != 'ORPHAN_POLYGON'
        equals the input-table sum, regardless of conflict multiplicity."""
        result_fields_upper = [c.upper() for c in result_cols]

        existing_fc_fields = {f.name for f in arcpy.ListFields(work_fc)}
        poly_fields = ["OID@", "FIPS", "CNAME"]
        for f in ("PNAME", "PR", "MATCH_KEY", "MATCH_STATUS"):
            if f in existing_fc_fields or f in ("MATCH_KEY", "MATCH_STATUS"):
                poly_fields.append(f)

        poly_by_key = defaultdict(list)
        all_polys = []
        with arcpy.da.SearchCursor(work_fc, poly_fields) as cur:
            for row in cur:
                d = dict(zip(poly_fields, row))
                k = d.get("MATCH_KEY", "") or ""
                poly_by_key[k].append(d)
                all_polys.append(d)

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
             "POLY_COUNT", "POLY_OIDS", "POLY_PNAMES", "POLY_PRS",
             "SPLIT_COUNT"]
            + result_fields_upper
        )

        def _poly_cell(polys, field, sep=" | "):
            vals = [str(p.get(field, "") or "") for p in polys]
            return sep.join(vals)

        report_rows = []
        keys_covered_by_results = set()

        for r in res_rows:
            k = r.get("MATCH_KEY", "") or ""
            polys = poly_by_key.get(k, []) if k else []
            keys_covered_by_results.add(k)
            row = {
                "MATCH_STATUS": r.get("MATCH_STATUS", ""),
                "STA": r.get("STA", ""),
                "FIPS": r.get("FIPS", ""),
                "CNAME": r.get("CNAME", ""),
                "MATCH_KEY": k,
                "RESULT_PNAME": r.get("PNAME", ""),
                "RESULT_VF_PNAME": r.get("VF_PNAME", ""),
                "POLY_COUNT": len(polys),
                "POLY_OIDS": ",".join(str(p["OID@"]) for p in polys),
                "POLY_PNAMES": _poly_cell(polys, "PNAME"),
                "POLY_PRS": _poly_cell(polys, "PR"),
                "SPLIT_COUNT": r.get("SPLIT_COUNT", ""),
            }
            for c in result_fields_upper:
                row[c] = r.get(c, 0)
            report_rows.append(row)

        for p in all_polys:
            k = p.get("MATCH_KEY", "") or ""
            if k in keys_covered_by_results:
                continue
            row = {
                "MATCH_STATUS": p.get("MATCH_STATUS", "") or "ORPHAN_POLYGON",
                "STA": "",
                "FIPS": p.get("FIPS", ""),
                "CNAME": p.get("CNAME", ""),
                "MATCH_KEY": k,
                "RESULT_PNAME": "",
                "RESULT_VF_PNAME": "",
                "POLY_COUNT": 1,
                "POLY_OIDS": str(p["OID@"]),
                "POLY_PNAMES": str(p.get("PNAME", "") or ""),
                "POLY_PRS": str(p.get("PR", "") or ""),
                "SPLIT_COUNT": "",
            }
            for c in result_fields_upper:
                row[c] = 0
            report_rows.append(row)

        status_order = {
            "MATCHED": 0,
            "CONFLICT_DUP_POLY": 1,
            "CONFLICT_DUP_RESULT": 2,
            "CONFLICT_AMBIGUOUS": 3,
            "ORPHAN_RESULT": 4,
            "ORPHAN_POLYGON": 5,
        }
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

        counts = Counter(r["MATCH_STATUS"] for r in report_rows)
        arcpy.AddMessage(
            "Match summary -- "
            + ", ".join(f"{k}: {v}" for k, v in sorted(
                counts.items(), key=lambda kv: status_order.get(kv[0], 9)))
        )

    # ---------- Wire up map ----------

    def _wire_up_map(self, active_map, work_fc, work_tbl, report_path):
        fc_name = os.path.basename(work_fc)
        tbl_name = os.path.basename(work_tbl)
        report_name = os.path.basename(report_path)

        for lyr in list(active_map.listLayers()):
            if lyr.name == fc_name:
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
                    f"AddJoin failed ({e}). Layers are in the map; create the "
                    "join manually on MATCH_KEY."
                )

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

        try:
            active_map.addDataFromPath(str(report_path))
        except Exception as e:
            arcpy.AddWarning(f"Could not auto-add match report to map: {e}")
