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
        ({STATE}_{YEAR}_PrecinctResults)  -- results joined on MATCHED rows
        only; conflict / orphan polygons get null result columns.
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
import time
from collections import Counter, defaultdict
from contextlib import contextmanager
from pathlib import Path

import arcpy
import pandas as pd


@contextmanager
def phase_timer(label):
    """Print `label: X.Xs` to the tool messages window when the block
    exits. Cheap -- a single time.perf_counter() delta -- so it can wrap
    every major step without adding real cost."""
    t0 = time.perf_counter()
    try:
        yield
    finally:
        dt = time.perf_counter() - t0
        try:
            arcpy.AddMessage(f"  [{label}] {dt:.1f}s")
        except Exception:
            pass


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
_SUBPRECINCT_SUFFIX_RE = re.compile(r"\s+\d+-\d+.*$")
_TOWN_SUFFIX_RES = [
    re.compile(r"\s+TOWNSHIPS$"),
    re.compile(r"\s+TOWNSHIP$"),
    re.compile(r"\s+TWPS$"),
    re.compile(r"\s+TWP$"),
    re.compile(r"\s+UNORGANIZED$"),
    re.compile(r"\s+UT$"),
    re.compile(r"\s+PLANTATION$"),
    re.compile(r"\s+PLT$"),
    re.compile(r"\s+GORE$"),
]


def _clean_variant(n: str) -> str:
    """Produce the `_clean` alt variant key from an already-norm'd name:
    remove internal apostrophes, replace periods with spaces (so "ST."
    and "ST. " and "ST.GEORGE" all parse the same way), collapse runs of
    whitespace within each dash segment, and expand a leading two-letter
    "ST " to "SAINT " ONLY as the first word of a segment with at least
    two words. A lone or trailing "ST" is left alone (usually STREET).
    Returns "" if the result is identical to the input."""
    if not n:
        return ""
    s = n.replace("'", "").replace(".", " ")
    out_segs = []
    for seg in s.split("-"):
        parts = seg.split()
        if len(parts) >= 2 and parts[0] == "ST":
            parts[0] = "SAINT"
        out_segs.append(" ".join(parts))
    cleaned = "-".join(out_segs)
    return cleaned if cleaned != n else ""


def strip_ballot_suffix(s: str) -> str:
    """Strip a trailing '-XX' where XX is two uppercase letters. Call AFTER
    norm_pname. This folds ballot-style splits like 14-00-FG, 14-00-LP,
    14-00-RR down to a common base 14-00."""
    return _BALLOT_SUFFIX_RE.sub("", s)


def name_variants(raw, source_label, enable_aggressive=False):
    """Return a list of (normalized_variant, variant_source_label) tuples
    for a raw precinct / town name. The first entry is the canonical base
    key (norm + ballot-suffix strip); subsequent entries are alt forms:

      * `<source>`          - canonical base (highest-priority candidate)
      * `<source>_nosuffix` - strips common town suffixes
                              (TOWNSHIP(S), TWP(S), UNORGANIZED, UT,
                              PLANTATION, PLT, GORE). Low collision risk;
                              always on.
      * `<source>_clean`    - internal apostrophes stripped, periods
                              normalized to spaces, leading "ST " expanded
                              to "SAINT " ("SWAN'S ISLAND" -> "SWANS
                              ISLAND"; "ST. GEORGE" -> "SAINT GEORGE").
                              Low collision risk; always on.
      * `<source>_nosubp`   - strips a trailing " N-N" sub-precinct suffix
                              ("LEWISTON 1-1" -> "LEWISTON"). High
                              collision risk for precinct-reporting states
                              (collapses every EVANSTON 1-N, 2-N, ...
                              together), so only emitted when
                              enable_aggressive=True.
      * `<source>_firstseg` - first dash-segment of a non-numeric compound
                              name ("ALBION-UNITY" -> "ALBION"). Same risk
                              class as _nosubp; gated the same way.

    enable_aggressive should be set to True only for town-reporting states
    (where the input table carries a `tname` column we'd aggregate on);
    precinct-reporting states should get the safer default of primary +
    _nosuffix only."""
    if raw is None or (isinstance(raw, float) and pd.isna(raw)):
        return []
    n = strip_ballot_suffix(norm_pname(raw))
    if not n:
        return []
    out = [(n, source_label)]
    seen = {n}

    for rx in _TOWN_SUFFIX_RES:
        m = rx.sub("", n).strip()
        if m and m != n and m not in seen:
            out.append((m, f"{source_label}_nosuffix"))
            seen.add(m)
            break

    cleaned = _clean_variant(n)
    if cleaned and cleaned not in seen:
        out.append((cleaned, f"{source_label}_clean"))
        seen.add(cleaned)

    if enable_aggressive:
        m = _SUBPRECINCT_SUFFIX_RE.sub("", n).strip()
        if m and m != n and m not in seen:
            out.append((m, f"{source_label}_nosubp"))
            seen.add(m)

        if "-" in n:
            first = n.split("-")[0].strip()
            if first and not first.isdigit() and first not in seen:
                out.append((first, f"{source_label}_firstseg"))
                seen.add(first)

    return out


def composite_tail_segments(name):
    """Normalized TAIL segments of a composite name: every dash-separated
    segment after the first, in canonical and _nosuffix / _clean forms.
    The head segment is excluded because the primary auto-match already
    fires on it; section 4 is about rescuing tail places that `_firstseg`
    threw away (STOCKHOLM/MADAWASKA LAKE -> MADAWASKA LAKE, and so on)."""
    if not name:
        return set()
    norm = strip_ballot_suffix(norm_pname(name))
    if not norm:
        return set()
    parts = [p.strip() for p in norm.split(MATCH_KEY_SEPARATOR) if p.strip()]
    if len(parts) < 2:
        return set()
    out = set()
    for seg in parts[1:]:
        if not seg:
            continue
        out.add(seg)
        for rx in _TOWN_SUFFIX_RES:
            m = rx.sub("", seg).strip()
            if m and m != seg:
                out.add(m)
                break
        cleaned = _clean_variant(seg)
        if cleaned:
            out.add(cleaned)
    return out


def polygon_name_variants(name):
    """Normalized lookup variants for a polygon's own PNAME. Includes the
    whole name (plus _nosuffix / _clean), and if the name is itself a
    composite ("GOULDSBORO/T7 SD TWP"), each of its segments with the
    same variants, so a composite polygon can match a composite result's
    tail segment."""
    if not name:
        return set()
    norm = strip_ballot_suffix(norm_pname(name))
    if not norm:
        return set()
    out = {norm}
    for rx in _TOWN_SUFFIX_RES:
        m = rx.sub("", norm).strip()
        if m and m != norm:
            out.add(m)
            break
    cleaned = _clean_variant(norm)
    if cleaned:
        out.add(cleaned)
    parts = [p.strip() for p in norm.split(MATCH_KEY_SEPARATOR) if p.strip()]
    if len(parts) > 1:
        for seg in parts:
            out.add(seg)
            for rx in _TOWN_SUFFIX_RES:
                m = rx.sub("", seg).strip()
                if m and m != seg:
                    out.add(m)
                    break
            cleaned_seg = _clean_variant(seg)
            if cleaned_seg:
                out.add(cleaned_seg)
    return out


_PRIMARY_SOURCE_LABELS = {"pname", "pr", "vf_pname", "tname"}


def _edge_strength(poly_src: str, csv_src: str) -> int:
    """Rank an edge between a polygon candidate and a result candidate.
    Higher wins in augmenting-path order."""
    poly_primary = poly_src in _PRIMARY_SOURCE_LABELS
    csv_primary = csv_src in _PRIMARY_SOURCE_LABELS
    if poly_primary and csv_primary:
        # Same-field match (e.g. pname<->pname) is stronger than cross-field.
        if poly_src == csv_src or {poly_src, csv_src} == {"pname", "tname"}:
            return 10
        return 8
    if poly_primary or csv_primary:
        return 5
    return 2  # both from alt-variants (stripped forms)


def prior_result_column_filter(prior_input, current_election):
    """If a prior-election feature layer is supplied, extract its result
    columns (those starting with G<yy>) and translate them to current-year
    equivalents. Returns a set of lowercase current-year column names to
    retain, or None if nothing matched (no filter applied)."""
    if not prior_input:
        return None
    try:
        prior_fields = [f.name for f in arcpy.ListFields(prior_input)]
    except Exception:
        return None
    year_rx = re.compile(r"^G(\d{2})", re.IGNORECASE)
    prior_yy = None
    for fname in prior_fields:
        m = year_rx.match(fname)
        if m:
            prior_yy = m.group(1)
            break
    if not prior_yy:
        return None
    current_yy = re.sub(r"[A-Z]+", "", current_election.upper())
    if not current_yy:
        return None
    keep = set()
    prefix_up = f"G{prior_yy}".upper()
    for fname in prior_fields:
        if fname.upper().startswith(prefix_up):
            suffix = fname[len(prefix_up):]
            keep.add(f"G{current_yy}{suffix}".lower())
    return keep or None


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


MATCH_KEY_SEPARATOR = "-"


# Prior-election PR codes starting with "9999" are placeholder / unknown
# identifiers shared across unrelated places and must not be used to key
# a PRIOR_* field. Hard-coded list rather than a regex so grep finds it.
_PRIOR_PLACEHOLDER_PREFIXES = ("9999",)


def _is_prior_placeholder(raw) -> bool:
    if raw is None:
        return False
    s = str(raw).strip()
    if not s:
        return False
    return any(s.startswith(p) for p in _PRIOR_PLACEHOLDER_PREFIXES)


_PAREN_RE = re.compile(r"\s*\([^)]*\)")


def _clean_prior_pname(raw) -> str:
    """Prepare a prior-election PNAME for base_key by stripping any
    parenthetical annotation ("MILBRIDGE (T10 SD)") and any trailing
    sub-precinct suffix ("MILLINOCKET 1-1" -> "MILLINOCKET"). Lets the
    prior layer's PNAME line up with the current layer's even when the
    prior data carried extra detail."""
    if raw is None:
        return ""
    if isinstance(raw, float) and pd.isna(raw):
        return ""
    s = str(raw)
    s = _PAREN_RE.sub("", s).strip()
    s = _SUBPRECINCT_SUFFIX_RE.sub("", s).strip()
    return s


def base_key(fips_v, raw) -> str:
    """Normalized-and-stripped match key used for dissolve / matching.
    Format: '{fips5}-{normalized_name}' (e.g. '16003-NEW MEADOWS'), matching
    legacy MATCH-field convention."""
    f = fips5(fips_v)
    n = strip_ballot_suffix(norm_pname(raw))
    if not f or not n:
        return ""
    return f"{f}{MATCH_KEY_SEPARATOR}{n}"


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


def add_fields_safe(table, batch):
    """Add many fields to a table, batched when possible, with per-field
    fallback. Logs and skips fields that already exist or fail individually
    instead of failing the whole run (ERROR 000852 "Cannot add field ..." is
    often a schema-lock artifact from an attribute-table view still open in
    Pro from a prior run, not a real problem with the field)."""
    if not batch:
        return
    try:
        arcpy.management.AddFields(table, batch)
        return
    except Exception as e:
        arcpy.AddWarning(
            f"Batch AddFields on {os.path.basename(str(table))} failed ({e}); "
            "falling back to per-field adds. If this happens often, close any "
            "open attribute-table views of the working outputs in Pro before "
            "re-running."
        )

    existing = {f.name.upper() for f in arcpy.ListFields(table)}
    for fld in batch:
        name = fld[0]
        ftype = fld[1]
        if name.upper() in existing:
            continue
        length = None
        if ftype == "TEXT" and len(fld) > 3 and fld[3]:
            length = fld[3]
        try:
            if length is not None:
                arcpy.management.AddField(table, name, ftype, field_length=length)
            else:
                arcpy.management.AddField(table, name, ftype)
        except Exception as fe:
            arcpy.AddWarning(f"  Skipping field {name}: {fe}")


def release_dataset(path, active_map=None):
    """Try to release Pro's grip on an existing dataset before deleting /
    recreating it: remove any layers/tables pointing at it, then clear the
    workspace cache so a stale lock from an earlier run doesn't block AddFields."""
    name = os.path.basename(str(path)).lower()
    workspace = os.path.dirname(str(path))
    if active_map is not None:
        try:
            for lyr in list(active_map.listLayers()):
                if lyr.name.lower() == name:
                    try:
                        active_map.removeLayer(lyr)
                    except Exception:
                        pass
        except Exception:
            pass
        try:
            for tbl in list(active_map.listTables()):
                if tbl.name.lower() == name:
                    try:
                        active_map.removeTable(tbl)
                    except Exception:
                        pass
        except Exception:
            pass
    if workspace:
        try:
            arcpy.management.ClearWorkspaceCache(workspace)
        except Exception:
            pass


RISKY_SOURCE_SUFFIXES = ("_nosubp", "_firstseg")


def _is_risky_source(src_label: str) -> bool:
    return any(src_label.endswith(s) for s in RISKY_SOURCE_SUFFIXES)


def max_bipartite_match_weighted(poly_rows, agg_df):
    """Max-cardinality bipartite match between polygons and aggregated
    result rows. Each side exposes a list of candidate (key, source_label)
    tuples in `candidates`; edges exist wherever any key matches. Stronger
    edges (both primary sources, same-field) are preferred in the
    augmenting-path exploration.

    Safety pass: before matching, drops any 'risky' stripped-variant edge
    (_nosubp, _firstseg) when the same variant key is claimed by more than
    one polygon. That prevents counties with many precincts sharing a
    stripped form (Evanston 1-1 through 9-5 all collapsing to EVANSTON)
    from silently producing arbitrary matches when the primary key misses.

    Returns (poly_key, res_key, match_pairs, poly_source, res_source):
      * poly_key    - dict {oid: assigned MATCH}
      * res_key     - dict {agg_idx: assigned MATCH}
      * match_pairs - dict {oid: agg_idx}
      * poly_source - dict {oid: source label that won the match
                      (e.g. 'pname', 'pr', 'pname_nosuffix');
                      '' for orphans}
      * res_source  - dict {agg_idx: source label that won the match}
    """
    csv_by_key = defaultdict(list)  # key -> list of (agg_idx, src_label)
    for idx, row in agg_df.iterrows():
        for k, src in row.get("CANDIDATES", []) or []:
            if k:
                csv_by_key[k].append((idx, src))

    poly_risky_users = defaultdict(set)
    for p in poly_rows:
        for k, src in p.get("candidates", []) or []:
            if _is_risky_source(src):
                poly_risky_users[k].add(p["oid"])
    dangerous_keys = {k for k, oids in poly_risky_users.items() if len(oids) > 1}
    dropped_edges = 0
    if dangerous_keys:
        for p in poly_rows:
            kept = []
            for k, src in p.get("candidates", []) or []:
                if k in dangerous_keys and _is_risky_source(src):
                    dropped_edges += 1
                    continue
                kept.append((k, src))
            p["candidates"] = kept

    poly_adj = {}  # oid -> list of (agg_idx, strength, key, poly_src, csv_src)
    for p in poly_rows:
        oid = p["oid"]
        neighbors = {}
        for poly_k, poly_src in p.get("candidates", []) or []:
            if not poly_k:
                continue
            for agg_idx, csv_src in csv_by_key.get(poly_k, []):
                strength = _edge_strength(poly_src, csv_src)
                prev = neighbors.get(agg_idx)
                if prev is None or prev[0] < strength:
                    neighbors[agg_idx] = (strength, poly_k, poly_src, csv_src)
        poly_adj[oid] = sorted(
            ((c, s, k, ps, cs) for c, (s, k, ps, cs) in neighbors.items()),
            key=lambda t: -t[1],
        )

    match_p2c = {}  # oid -> (agg_idx, key_used, poly_src, csv_src)
    match_c2p = {}

    def try_augment(oid, visited):
        for agg_idx, _s, key_used, poly_src, csv_src in poly_adj.get(oid, ()):
            if agg_idx in visited:
                continue
            visited.add(agg_idx)
            if (agg_idx not in match_c2p
                    or try_augment(match_c2p[agg_idx], visited)):
                match_p2c[oid] = (agg_idx, key_used, poly_src, csv_src)
                match_c2p[agg_idx] = oid
                return True
        return False

    poly_order = sorted(
        poly_adj.keys(),
        key=lambda oid: (len(poly_adj[oid]), oid),
    )
    for oid in poly_order:
        if oid not in match_p2c:
            try_augment(oid, set())

    # --- Strength improvement pass ---------------------------------------
    # The augmenting loop above maximizes cardinality, but once a polygon
    # has claimed a result through a weak stripped-variant edge, a later
    # polygon with a strictly stronger edge to the same result can be
    # left orphaned: its augmenting search fails because the weakly
    # matched polygon has no alternative result to kick over to.
    # (Reproduced with Maine 2026's RANGELEY PLT / RANGELEY/TWPS pair.)
    # Two operations, iterated until stable; both preserve |match_c2p|:
    #   (1) Pair swap: (A -> X, B -> Y) -> (A -> Y, B -> X) when both
    #       new edges exist and total strength strictly increases.
    #   (2) Stronger-edge steal: an unmatched polygon with a stronger
    #       edge to a currently-matched result takes that result; the
    #       displaced polygon tries to re-augment elsewhere.
    # Entries changed by this pass get a '+swap' suffix on their
    # MATCH_SOURCE labels so the audit trail distinguishes them.
    edge_info = {}  # (oid, agg_idx) -> (strength, key, poly_src, csv_src)
    for oid, edges in poly_adj.items():
        for (agg_idx, strength, key_used, poly_src, csv_src) in edges:
            edge_info[(oid, agg_idx)] = (strength, key_used, poly_src, csv_src)
    res_adj_sorted = defaultdict(list)  # agg_idx -> [(strength, oid, key, poly_src, csv_src), ...]
    for oid, edges in poly_adj.items():
        for (agg_idx, strength, key_used, poly_src, csv_src) in edges:
            res_adj_sorted[agg_idx].append((strength, oid, key_used, poly_src, csv_src))
    for lst in res_adj_sorted.values():
        lst.sort(key=lambda t: -t[0])

    def _add_swap_tag(src: str) -> str:
        return src if (not src or src.endswith("+swap")) else f"{src}+swap"

    swap_pair_count = 0
    swap_steal_count = 0
    for _round in range(50):
        did = False
        # Op 1: pair swap
        oids_now = list(match_p2c.keys())
        for i in range(len(oids_now)):
            a_oid = oids_now[i]
            if a_oid not in match_p2c:
                continue
            a_agg = match_p2c[a_oid][0]
            a_s = edge_info[(a_oid, a_agg)][0]
            for j in range(i + 1, len(oids_now)):
                b_oid = oids_now[j]
                if b_oid not in match_p2c:
                    continue
                b_agg = match_p2c[b_oid][0]
                b_s = edge_info[(b_oid, b_agg)][0]
                ab = edge_info.get((a_oid, b_agg))
                ba = edge_info.get((b_oid, a_agg))
                if ab and ba and (ab[0] + ba[0]) > (a_s + b_s):
                    match_p2c[a_oid] = (
                        b_agg, ab[1],
                        _add_swap_tag(ab[2]), _add_swap_tag(ab[3]),
                    )
                    match_p2c[b_oid] = (
                        a_agg, ba[1],
                        _add_swap_tag(ba[2]), _add_swap_tag(ba[3]),
                    )
                    match_c2p[b_agg] = a_oid
                    match_c2p[a_agg] = b_oid
                    swap_pair_count += 1
                    did = True
                    break
            if did:
                break
        if did:
            continue

        # Op 2: stronger-edge steal via unmatched polygon
        for agg_idx in list(match_c2p.keys()):
            curr_oid = match_c2p[agg_idx]
            curr_s = edge_info[(curr_oid, agg_idx)][0]
            for (cand_s, cand_oid, cand_key, cand_ps, cand_cs) in res_adj_sorted[agg_idx]:
                if cand_s <= curr_s:
                    break  # sorted descending
                if cand_oid == curr_oid or cand_oid in match_p2c:
                    continue
                # Perform the steal
                match_p2c[cand_oid] = (
                    agg_idx, cand_key,
                    _add_swap_tag(cand_ps), _add_swap_tag(cand_cs),
                )
                match_c2p[agg_idx] = cand_oid
                del match_p2c[curr_oid]
                # Try to find curr_oid a new home (don't let it steal agg_idx back)
                try_augment(curr_oid, {agg_idx})
                swap_steal_count += 1
                did = True
                break
            if did:
                break
        if not did:
            break

    poly_key = {}
    poly_source = {}
    for p in poly_rows:
        oid = p["oid"]
        if oid in match_p2c:
            poly_key[oid] = match_p2c[oid][1]
            poly_source[oid] = match_p2c[oid][2]
        else:
            poly_key[oid] = p.get("fallback_key", "") or ""
            poly_source[oid] = ""

    res_key = {}
    res_source = {}
    for idx, row in agg_df.iterrows():
        if idx in match_c2p:
            info = match_p2c[match_c2p[idx]]
            res_key[idx] = info[1]
            res_source[idx] = info[3]
        else:
            res_key[idx] = row["MATCH"]
            res_source[idx] = ""

    simple_pairs = {oid: info[0] for oid, info in match_p2c.items()}
    if dropped_edges:
        try:
            arcpy.AddMessage(
                f"Safety: dropped {dropped_edges} risky stripped-variant edge(s) "
                f"shared by multiple polygons."
            )
        except Exception:
            pass
    if swap_pair_count or swap_steal_count:
        try:
            arcpy.AddMessage(
                f"Strength improvement pass: {swap_pair_count} pair-swap(s), "
                f"{swap_steal_count} stronger-edge steal(s). "
                f"Affected rows carry '+swap' in MATCH_SOURCE."
            )
        except Exception:
            pass
    return poly_key, res_key, simple_pairs, poly_source, res_source


RACE_PREFIXES = {
    "p": "PRES",
    "s": "SEN",
    "w": "SPSEN",
    "h": "HOUSE",
    "g": "GOV",
}
# @ (Special House) can't be in a column name directly so we skip it.
# Users that need it can add a race code prefix without touching the rest.


def detect_races(result_cols, election):
    """Inspect the detected result columns and figure out which races are
    represented. Returns a dict {race_letter: {'all': [...], 'rv': col_or_None,
    'dv': col_or_None, 'prefix': PRES/SEN/...}}.

    Each race's columns are every col matching G<yy><race><party><suffix>V,
    so TOTAL can sum them and MARGIN can pull RV / DV for (R - D) / TOTAL."""
    elec_up = election.upper()
    yy_match = re.match(r"^G(\d{2})$", elec_up)
    if not yy_match:
        return {}
    yy = yy_match.group(1)

    races = {}
    for col in result_cols:
        c = col.lower()
        # pattern: g{yy}{race_letter}{party_suffix}v where party_suffix is
        # one or more alphanumerics ending in 'v' (RV, DV, TV, O1V, D2V, ...)
        m = re.match(rf"^g{yy}([a-z@])_([a-z0-9]+)v$", c)
        if not m:
            continue
        race_letter = m.group(1)
        party_suffix = m.group(2) + "v"  # 'rv', 'dv', 'o1v', ...
        race = races.setdefault(race_letter, {"all": [], "rv": None, "dv": None,
                                              "prefix": RACE_PREFIXES.get(race_letter)})
        race["all"].append(col)
        if party_suffix == "rv":
            race["rv"] = col
        elif party_suffix == "dv":
            race["dv"] = col
    return races


def race_summary_columns(races):
    """Given the races dict from detect_races, return [(TOTAL_name, MARGIN_name,
    all_result_cols, rv_col, dv_col), ...] for races that have a known prefix
    AND both RV + DV columns (needed for margin). Races without a prefix or
    without both parties contribute no computed columns."""
    out = []
    for letter, info in races.items():
        prefix = info.get("prefix")
        if not prefix or not info.get("rv") or not info.get("dv"):
            continue
        out.append((
            f"{prefix}_TOTAL",
            f"{prefix}_MARGIN",
            info["all"],
            info["rv"],
            info["dv"],
        ))
    return out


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


def classify_with_merge(key, poly_count, res_count,
                        poly_dissolve, res_aggregate):
    """Extension of classify_status that honors EDIT_ACTION flags on
    shared keys: a CONFLICT_DUP_POLY key promotes to MATCHED_MERGED when
    any polygon on it carries EDIT_ACTION='DISSOLVE' (intent to merge
    polygons); a CONFLICT_DUP_RESULT key promotes when any result on it
    carries EDIT_ACTION='AGGREGATE' (intent to sum results); and a
    CONFLICT_AMBIGUOUS key promotes only when both are flagged. Every
    polygon and every result on a promoted key gets MATCHED_MERGED."""
    base = classify_status(key, poly_count, res_count)
    if base == "CONFLICT_DUP_POLY" and poly_dissolve and res_count >= 1:
        return "MATCHED_MERGED"
    if base == "CONFLICT_DUP_RESULT" and res_aggregate and poly_count >= 1:
        return "MATCHED_MERGED"
    if base == "CONFLICT_AMBIGUOUS" and poly_dissolve and res_aggregate:
        return "MATCHED_MERGED"
    return base


def is_clean_status(status: str) -> bool:
    """A status that should NOT trip COUNTY_HAS_ISSUES."""
    return status in ("MATCHED", "MATCHED_MERGED")


def race_margin_from_cols(result_cols):
    """Reconstruct the {MARGIN_col: (TOTAL_col, RV_col, DV_col)} map for
    use at deliverable-build time: when we sum vote columns across
    aggregated result rows we must recompute race margins from the
    summed RV / DV / TOTAL because margins can't themselves be summed.
    Detects the election year from the result column prefixes."""
    yy = None
    for col in result_cols:
        m = re.match(r"^g(\d{2})[a-z@]_", col.lower())
        if m:
            yy = m.group(1)
            break
    if not yy:
        return {}
    races = detect_races(result_cols, f"G{yy}")
    out = {}
    for info in races.values():
        prefix = info.get("prefix")
        if not prefix or not info.get("rv") or not info.get("dv"):
            continue
        out[f"{prefix}_MARGIN"] = (
            f"{prefix}_TOTAL", info["rv"].upper(), info["dv"].upper()
        )
    return out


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

        p_prior = arcpy.Parameter(
            displayName="Previous matched precincts (optional)",
            name="prior_features",
            datatype="GPFeatureLayer",
            parameterType="Optional",
            direction="Input",
        )

        p_export_shp = arcpy.Parameter(
            displayName="Also export deliverable as shapefile",
            name="export_shapefile",
            datatype="GPBoolean",
            parameterType="Optional",
            direction="Input",
        )
        p_export_shp.value = False

        p_review = arcpy.Parameter(
            displayName="Write review exports (stripped CSVs for the match-review skill)",
            name="write_review_exports",
            datatype="GPBoolean",
            parameterType="Optional",
            direction="Input",
        )
        p_review.value = False

        return [p_tbl, p_shp, p_elec, p_refresh, p_prior, p_export_shp, p_review]

    def isLicensed(self):
        return True

    def execute(self, parameters, messages):
        arcpy.env.overwriteOutput = True

        table_input = parameters[0].valueAsText
        features_input = parameters[1].valueAsText
        election = parameters[2].valueAsText.upper().strip()
        refresh = bool(parameters[3].value)
        prior_input = parameters[4].valueAsText if parameters[4].value else None
        export_shp = bool(parameters[5].value) if len(parameters) > 5 else False
        write_review = bool(parameters[6].value) if len(parameters) > 6 else False

        # Stash on self so _build_joined_and_report can trigger the export(s)
        # after rebuilding the deliverable in both initial and refresh paths.
        self._export_shp = export_shp
        self._write_review = write_review
        self._state = None
        self._year = None
        self._gdb_folder = None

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
        # Dedupe while preserving order (defensive: duplicate columns in the
        # source table would otherwise cause AddFields to fail on the repeat)
        result_cols = list(dict.fromkeys(result_cols))
        if not result_cols:
            raise RuntimeError(
                f"No result columns in table start with '{prefix}'."
            )
        arcpy.AddMessage(f"Result columns detected: {len(result_cols)}")

        # Narrow retained columns to those that the prior-election FC also
        # carried (year-translated): keeps the deliverable schema consistent
        # across elections and drops ballot-question columns the team never
        # publishes. No-op when no prior shapefile is supplied or when its
        # schema doesn't look like a result FC.
        keep_from_prior = prior_result_column_filter(prior_input, election)
        if keep_from_prior:
            before = len(result_cols)
            result_cols = [c for c in result_cols if c.lower() in keep_from_prior]
            arcpy.AddMessage(
                f"Prior-election column filter: {before} -> {len(result_cols)} "
                f"result columns retained."
            )
            if not result_cols:
                raise RuntimeError(
                    "Prior-election column filter removed every result column. "
                    "Check that the previous shapefile's G<yy>* fields line up "
                    "with the current election code."
                )

        for c in result_cols:
            df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0).astype(int)

        # --- Resolve output paths ---
        gdb_folder = Path(fr"R:\PrecinctDev{year}\Results")
        gdb_folder.mkdir(parents=True, exist_ok=True)
        gdb_path = gdb_folder / f"PrecinctResults{year}.gdb"
        self._state = state
        self._year = year
        self._gdb_folder = gdb_folder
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
        joined_fc_name = f"{state}_{year}_PrecinctResults"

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

        # --- Aggregate input table by (fips5, aggregation_name) ---
        # For precinct-reporting states aggregation_name = norm(pname).
        # For town-reporting states (ME) tname is populated and is the real
        # town identifier; fall back to it when pname is blank. This collapses
        # sub-precincts like "LEWISTON 1-1", "LEWISTON 2-1", "LEWISTON" (blank
        # pname, tname = LEWISTON) into one row per town.
        has_tname = "tname" in df.columns
        df["_fips5"] = df["fips"].apply(fips5)
        if has_tname:
            df["_agg_name"] = df.apply(
                lambda r: r["tname"] if str(r.get("tname", "")).strip()
                else r["pname"],
                axis=1,
            )
        else:
            df["_agg_name"] = df["pname"]
        df["_nagg"] = df["_agg_name"].apply(norm_pname)
        df = df[(df["_fips5"] != "") & (df["_nagg"] != "")].copy()

        grouped = df.groupby(["_fips5", "_nagg"], as_index=False)
        sums = grouped[result_cols].sum()
        id_aggs = {
            "STA": ("sta", "first"),
            "CNAME": ("cname", "first"),
            "PNAME": ("pname", "first"),
            "VF_PNAME": ("vf_pname", "first"),
            "SPLIT_COUNT": ("_nagg", "size"),
        }
        if has_tname:
            id_aggs["TNAME"] = ("tname", "first")
        ids = grouped.agg(**id_aggs)
        agg = pd.merge(ids, sums, on=["_fips5", "_nagg"])
        agg = agg.rename(columns={"_fips5": "FIPS"})
        agg["MATCH"] = agg["FIPS"] + MATCH_KEY_SEPARATOR + agg["_nagg"].apply(
            strip_ballot_suffix
        )

        # Build CSV candidate list per row: primary from the chosen agg name,
        # plus variants from pname / vf_pname / tname so matching can reach
        # town-suffix-stripped or sub-precinct-stripped polygon keys.
        def _row_candidates(row):
            fips = row["FIPS"]
            cands = []
            seen = set()

            def add_variants(raw, label):
                for variant_str, variant_src in name_variants(
                        raw, label, enable_aggressive=has_tname):
                    k = f"{fips}{MATCH_KEY_SEPARATOR}{variant_str}" if fips and variant_str else ""
                    if k and k not in seen:
                        cands.append((k, variant_src))
                        seen.add(k)

            # Primary comes from whichever agg_name was used -- that's what
            # MATCH_KEY is built on, so register it as source "pname" so it
            # carries primary-weight strength during matching.
            add_variants(row["TNAME"] if has_tname and str(
                row.get("TNAME", "")).strip() else row["PNAME"], "pname")
            add_variants(row.get("VF_PNAME", ""), "vf_pname")
            if has_tname:
                add_variants(row.get("TNAME", ""), "tname")
                add_variants(row.get("PNAME", ""), "pname_alt")
            return cands

        agg["CANDIDATES"] = agg.apply(_row_candidates, axis=1)
        # Keep ALT_KEY populated for refresh-mode compatibility (unused in v4
        # matching, but write_report / older pathways may still read it).
        agg["ALT_KEY"] = agg.apply(
            lambda r: base_key(r["FIPS"], r["VF_PNAME"]) if r["VF_PNAME"] else "",
            axis=1,
        )
        agg.loc[agg["ALT_KEY"] == agg["MATCH"], "ALT_KEY"] = ""
        agg = agg.drop(columns=["_nagg"])

        arcpy.AddMessage(
            f"Aggregated input: {len(df)} rows -> {len(agg)} precinct records "
            f"({(agg['SPLIT_COUNT'] > 1).sum()} collapsed splits; "
            f"aggregated on {'tname' if has_tname else 'pname'})."
        )

        # Compute per-race TOTAL and MARGIN columns (PRES / SEN / HOUSE / GOV
        # / SPSEN, when the race's RV and DV columns both exist).
        races = detect_races(result_cols, election)
        race_summaries = race_summary_columns(races)
        summary_cols = []
        for total_name, margin_name, race_cols, rv_col, dv_col in race_summaries:
            totals = agg[race_cols].sum(axis=1)
            agg[total_name] = totals.astype(int)
            margins = (agg[rv_col] - agg[dv_col]) / totals.replace({0: 1}) * 100
            agg[margin_name] = margins.where(totals > 0, 0).round(3)
            summary_cols.append(total_name)
            summary_cols.append(margin_name)
        if summary_cols:
            arcpy.AddMessage(
                f"Computed race summary columns: {', '.join(summary_cols)}"
            )

        # --- Dissolve step: build pre-dissolve FC with BASE_PNAME / BASE_PR ---
        pre_dissolve_name = f"{work_fc_name}_Pre"
        pre_dissolve = os.path.join(default_gdb, pre_dissolve_name)
        if arcpy.Exists(pre_dissolve):
            arcpy.management.Delete(pre_dissolve)

        # Skip junk shapefile features (empty FIPS, empty PNAME). ME 2026
        # shipped with 386/898 polygons that had no attributes; without this
        # filter they'd dissolve together and inflate the ORPHAN_POLYGON count.
        # Build the SQL per field type -- comparing a numeric FIPS to '' fails
        # with ERROR 000358, so we only use the string form on string fields.
        src_field_info = {f.name: f for f in arcpy.ListFields(features_input)}
        _NUMERIC_TYPES = {"Integer", "SmallInteger", "BigInteger",
                          "Double", "Single", "OID"}

        def _nonempty_clause(fname):
            info = src_field_info.get(fname)
            if info is None:
                return None
            delim = arcpy.AddFieldDelimiters(features_input, fname)
            if info.type in _NUMERIC_TYPES:
                return f"{delim} IS NOT NULL AND {delim} <> 0"
            return f"{delim} IS NOT NULL AND {delim} <> ''"

        junk_where_parts = [c for c in (_nonempty_clause("FIPS"),
                                        _nonempty_clause("PNAME")) if c]
        junk_where = " AND ".join(junk_where_parts)

        filter_layer = "_src_valid_rows"
        try:
            if arcpy.Exists(filter_layer):
                arcpy.management.Delete(filter_layer)
        except Exception:
            pass
        n_src_total = int(arcpy.management.GetCount(features_input)[0])
        filtered_copied = False
        if junk_where:
            try:
                arcpy.management.MakeFeatureLayer(
                    features_input, filter_layer, where_clause=junk_where
                )
                n_kept = int(arcpy.management.GetCount(filter_layer)[0])
                if n_kept < n_src_total:
                    arcpy.AddMessage(
                        f"Filtered source: {n_src_total} -> {n_kept} features "
                        f"({n_src_total - n_kept} with empty FIPS / PNAME "
                        "dropped)."
                    )
                arcpy.management.CopyFeatures(filter_layer, pre_dissolve)
                filtered_copied = True
                try:
                    arcpy.management.Delete(filter_layer)
                except Exception:
                    pass
            except arcpy.ExecuteError as e:
                arcpy.AddWarning(
                    f"Junk-feature filter failed ({e}); copying all source "
                    "features unfiltered. Expect extra ORPHAN_POLYGONs if the "
                    "source contains attribute-empty rows."
                )
        if not filtered_copied:
            arcpy.management.CopyFeatures(features_input, pre_dissolve)

        pre_fields = {f.name for f in arcpy.ListFields(pre_dissolve)}
        has_pname = "PNAME" in pre_fields
        has_pr = "PR" in pre_fields

        new_fields = []
        if "BASE_PNAME" not in pre_fields:
            new_fields.append(["BASE_PNAME", "TEXT", None, 100])
        if "BASE_PR" not in pre_fields:
            new_fields.append(["BASE_PR", "TEXT", None, 100])
        add_fields_safe(pre_dissolve, new_fields)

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
        _t = time.perf_counter()
        release_dataset(work_fc, active_map)
        if arcpy.Exists(work_fc):
            arcpy.management.Delete(work_fc)
        release_dataset(work_fc, active_map)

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
        arcpy.AddMessage(f"  [dissolve] {time.perf_counter() - _t:.1f}s")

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

        # Add MATCH_KEY / MATCH_STATUS / PNAME_PR_MISMATCH + EDIT_ACTION /
        # MERGE_COUNT (section 1: intentional-merge support).
        work_fields = {f.name for f in arcpy.ListFields(work_fc)}
        add_batch = []
        if "MATCH" not in work_fields:
            add_batch.append(["MATCH", "TEXT", None, MATCH_KEY_LEN])
        if "MATCH_STATUS" not in work_fields:
            add_batch.append(["MATCH_STATUS", "TEXT", None, 25])
        if "PNAME_PR_MISMATCH" not in work_fields:
            add_batch.append(["PNAME_PR_MISMATCH", "SHORT"])
        if "EDIT_ACTION" not in work_fields:
            add_batch.append(["EDIT_ACTION", "TEXT", None, 30])
        if "MERGE_COUNT" not in work_fields:
            add_batch.append(["MERGE_COUNT", "SHORT"])
        if "SUGGEST_KEY" not in work_fields:
            add_batch.append(["SUGGEST_KEY", "TEXT", None, MATCH_KEY_LEN])
        if "SUGGEST_REASON" not in work_fields:
            add_batch.append(["SUGGEST_REASON", "TEXT", None, 100])
        add_fields_safe(work_fc, add_batch)

        # --- Max-weight bipartite matching ---
        # Read PNAME/PR too so we can build full variant sets per polygon;
        # BASE_PNAME / BASE_PR remain the canonical primary keys.
        work_fc_fields = {f.name for f in arcpy.ListFields(work_fc)}
        cursor_fields = ["OID@", "FIPS", "BASE_PNAME", "BASE_PR"]
        if "PNAME" in work_fc_fields:
            cursor_fields.append("PNAME")
        if "PR" in work_fc_fields:
            cursor_fields.append("PR")

        poly_rows = []
        with arcpy.da.SearchCursor(work_fc, cursor_fields) as cur:
            for row in cur:
                d = dict(zip(cursor_fields, row))
                f5 = fips5(d["FIPS"])
                pname_key = (f"{f5}{MATCH_KEY_SEPARATOR}{d['BASE_PNAME']}"
                             if d.get("BASE_PNAME") else "")
                pr_key = (f"{f5}{MATCH_KEY_SEPARATOR}{d['BASE_PR']}"
                          if d.get("BASE_PR") else "")

                # Build full variant candidates from PNAME and PR.
                # Stripped variants (_nosubp, _firstseg) are only emitted
                # when has_tname (town-reporting states) to avoid silently
                # collapsing precinct-level codes like EVANSTON 1-1 /
                # EVANSTON 1-2 / ... into a single alt key.
                cands = []
                seen = set()
                for v_str, v_src in (
                        name_variants(d.get("PNAME"), "pname",
                                      enable_aggressive=has_tname)
                        + name_variants(d.get("PR"), "pr",
                                        enable_aggressive=has_tname)):
                    k = f"{f5}{MATCH_KEY_SEPARATOR}{v_str}" if f5 and v_str else ""
                    if k and k not in seen:
                        cands.append((k, v_src))
                        seen.add(k)

                poly_rows.append({
                    "oid": d["OID@"],
                    "candidates": cands,
                    "fallback_key": pname_key or pr_key or "",
                    "pname_key": pname_key,
                    "pr_key": pr_key,
                    "fips5": f5,
                    "pname_raw": str(d.get("PNAME", "") or ""),
                })

        _t = time.perf_counter()
        (poly_key, res_key, match_pairs,
         poly_source, res_source) = max_bipartite_match_weighted(
            poly_rows, agg
        )
        arcpy.AddMessage(f"  [bipartite match] {time.perf_counter() - _t:.1f}s")

        # Cross-field conflict detection: a match where the polygon's
        # candidate came from PR but the CSV candidate came from PNAME
        # (or vice versa), AND another polygon in the same county has a
        # direct PNAME<->PNAME candidate for that CSV key. The direct
        # candidate didn't win the bipartite assignment, but the match we
        # kept is suspicious enough to call out.
        poly_by_oid = {p["oid"]: p for p in poly_rows}
        # Index: (fips5, pname_key) -> set of OIDs with that pname candidate
        pname_key_by_county = defaultdict(set)
        for p in poly_rows:
            for k, src in p.get("candidates", []):
                if src == "pname":
                    pname_key_by_county[(p["fips5"], k)].add(p["oid"])

        def _is_crossfield(poly_src: str, csv_src: str) -> bool:
            if not poly_src or not csv_src:
                return False
            poly_from_pr = poly_src == "pr" or poly_src.startswith("pr_")
            csv_from_pname = csv_src == "pname" or csv_src.startswith("pname_")
            if poly_from_pr and csv_from_pname:
                return True
            poly_from_pname = poly_src == "pname" or poly_src.startswith("pname_")
            csv_from_pr = csv_src == "pr" or csv_src.startswith("pr_")
            if poly_from_pname and csv_from_pr:
                return True
            return False

        crossfield_oids = set()
        for oid, agg_idx in match_pairs.items():
            poly_src = poly_source.get(oid, "")
            csv_src = res_source.get(agg_idx, "")
            if not _is_crossfield(poly_src, csv_src):
                continue
            # Would another polygon in the same county offer a same-field
            # PNAME<->PNAME edge for this CSV record?
            f5 = poly_by_oid[oid]["fips5"]
            csv_candidates = (agg.at[agg_idx, "CANDIDATES"]
                              if "CANDIDATES" in agg.columns else [])
            csv_pname_keys = [k for k, s in (csv_candidates or [])
                              if s == "pname"]
            for ck in csv_pname_keys:
                rivals = pname_key_by_county.get((f5, ck), set()) - {oid}
                if rivals:
                    crossfield_oids.add(oid)
                    break

        # PNAME <> PR mismatch flag per polygon (true when the two canonical
        # base keys disagree on the same polygon -- a signal of data
        # inconsistency in the source shapefile).
        pname_pr_mismatch = {}
        for p in poly_rows:
            pname_pr_mismatch[p["oid"]] = (
                1 if p["pname_key"] and p["pr_key"]
                and p["pname_key"] != p["pr_key"] else 0
            )

        poly_key_counts = Counter(k for k in poly_key.values() if k)
        res_key_counts = Counter(k for k in res_key.values() if k)

        poly_status = {}
        for oid, k in poly_key.items():
            pc = poly_key_counts.get(k, 0)
            rc = res_key_counts.get(k, 0)
            s = classify_status(k, pc, rc) if pc > 0 else "ORPHAN_POLYGON"
            # Promote matched polygons to CONFLICT_CROSSFIELD when the match
            # looks suspicious (see detection block above).
            if s == "MATCHED" and oid in crossfield_oids:
                s = "CONFLICT_CROSSFIELD"
            poly_status[oid] = s

        # For CSV rows, match the polygon's CROSSFIELD status so both sides
        # show the same label for a paired record.
        res_status = {}
        for idx, k in res_key.items():
            pc = poly_key_counts.get(k, 0)
            rc = res_key_counts.get(k, 0)
            s = classify_status(k, pc, rc) if rc > 0 else "ORPHAN_RESULT"
            if s == "MATCHED":
                paired_oid = None
                for oid, agg_idx in match_pairs.items():
                    if agg_idx == idx:
                        paired_oid = oid
                        break
                if paired_oid is not None and paired_oid in crossfield_oids:
                    s = "CONFLICT_CROSSFIELD"
            res_status[idx] = s

        # Add MATCH_SOURCE column alongside MATCH / MATCH_STATUS on the FC.
        work_fields = {f.name for f in arcpy.ListFields(work_fc)}
        extras = []
        if "MATCH_SOURCE" not in work_fields:
            extras.append(["MATCH_SOURCE", "TEXT", None, 30])
        add_fields_safe(work_fc, extras)

        # --- Section 4: composite host suggestions (advisory) ---
        # For each orphan polygon, check whether its name (or any of its
        # own composite segments) equals a non-first segment of a
        # MATCHED result row's composite PNAME in the same county, after
        # section 3 normalization. If so, write SUGGEST_KEY (that
        # result's MATCH) and SUGGEST_REASON (that result's PNAME) on
        # the polygon so the skill can propose a DISSOLVE merge.
        # Advisory only -- does not change MATCH or EDIT_ACTION on the
        # polygon, so first-run cardinality is unchanged.
        tail_by_fips = defaultdict(dict)  # fips -> {tail_seg: (match_key, pname)}
        if "PNAME" in agg.columns:
            for idx in agg.index:
                if res_status.get(idx) != "MATCHED":
                    continue
                row_fips = fips5(agg.at[idx, "FIPS"])
                row_pname = str(agg.at[idx, "PNAME"] or "")
                match_key = res_key.get(idx, "")
                if not row_fips or not match_key or not row_pname:
                    continue
                for tail_seg in composite_tail_segments(row_pname):
                    tail_by_fips[row_fips].setdefault(
                        tail_seg, (match_key, row_pname)
                    )
        suggestions = {}  # oid -> (suggest_key, suggest_reason)
        for p in poly_rows:
            oid = p["oid"]
            if poly_status.get(oid) != "ORPHAN_POLYGON":
                continue
            pname = p.get("pname_raw", "")
            fips = p.get("fips5", "")
            if not pname or not fips:
                continue
            hits = {}  # match_key -> pname
            for v in polygon_name_variants(pname):
                tail_map = tail_by_fips.get(fips, {})
                if v in tail_map:
                    mk, rn = tail_map[v]
                    hits.setdefault(mk, rn)
            if not hits:
                continue
            if len(hits) == 1:
                mk = next(iter(hits))
                suggestions[oid] = (mk, hits[mk])
            else:
                mk = sorted(hits.keys())[0]
                suggestions[oid] = (
                    mk, f"{hits[mk]} (and {len(hits) - 1} other)"
                )

        work_fields = {f.name for f in arcpy.ListFields(work_fc)}
        cur_fields = ["OID@", "MATCH", "MATCH_STATUS", "MATCH_SOURCE"]
        has_mismatch_col = "PNAME_PR_MISMATCH" in work_fields
        if has_mismatch_col:
            cur_fields.append("PNAME_PR_MISMATCH")
        has_suggest_cols = {"SUGGEST_KEY", "SUGGEST_REASON"} <= work_fields
        if has_suggest_cols:
            cur_fields += ["SUGGEST_KEY", "SUGGEST_REASON"]
        with arcpy.da.UpdateCursor(work_fc, cur_fields) as cur:
            for row in cur:
                oid = row[0]
                new_row = [
                    oid,
                    poly_key.get(oid, ""),
                    poly_status.get(oid, "ORPHAN_POLYGON"),
                    poly_source.get(oid, ""),
                ]
                if has_mismatch_col:
                    new_row.append(pname_pr_mismatch.get(oid, 0))
                if has_suggest_cols:
                    sk, sr = suggestions.get(oid, ("", ""))
                    new_row += [sk, sr[:100]]
                cur.updateRow(new_row)

        crossfield_count = len(crossfield_oids)
        arcpy.AddMessage(
            f"Matching: paired {len(match_pairs)} polygons with result rows "
            f"({sum(pname_pr_mismatch.values())} polygons had PNAME <> PR, "
            f"{crossfield_count} CONFLICT_CROSSFIELD flagged)."
        )
        if suggestions:
            arcpy.AddMessage(
                f"Composite host suggestions: {len(suggestions)} orphan "
                "polygon(s) match a tail segment of a MATCHED composite "
                "result in the same county (see SUGGEST_KEY, "
                "SUGGEST_REASON)."
            )

        # --- Create working results table ---
        arcpy.AddMessage(f"Creating working results table: {work_tbl_name}")
        _t = time.perf_counter()
        release_dataset(work_tbl, active_map)
        if arcpy.Exists(work_tbl):
            arcpy.management.Delete(work_tbl)
        release_dataset(work_tbl, active_map)
        arcpy.management.CreateTable(default_gdb, work_tbl_name)

        id_fields = [
            ["STA", "TEXT", None, 2],
            ["FIPS", "TEXT", None, 5],
            ["CNAME", "TEXT", None, 50],
            ["PNAME", "TEXT", None, 50],
            ["VF_PNAME", "TEXT", None, 50],
            ["MATCH", "TEXT", None, MATCH_KEY_LEN],
            ["MATCH_STATUS", "TEXT", None, 25],
            ["MATCH_SOURCE", "TEXT", None, 30],
            ["COUNTY_HAS_ISSUES", "SHORT"],
            ["SPLIT_COUNT", "SHORT"],
            ["EDIT_ACTION", "TEXT", None, 30],
            ["MERGE_COUNT", "SHORT"],
        ]
        result_field_specs = [[c.upper(), "LONG"] for c in result_cols]
        # Summary fields: TOTAL as LONG (big counts), MARGIN as DOUBLE (%).
        summary_field_specs = []
        for total_name, margin_name, *_ in race_summaries:
            summary_field_specs.append([total_name, "LONG"])
            summary_field_specs.append([margin_name, "DOUBLE"])
        batch_add = id_fields + result_field_specs + summary_field_specs
        add_fields_safe(work_tbl, batch_add)

        # County-has-issues flag: any county containing a non-MATCHED record
        # (polygon OR result) gets 1 on every row in that county. Used as the
        # map's definition query so you see affected precincts in context.
        bad_county_fips = set()
        poly_fips_by_oid = {p["oid"]: None for p in poly_rows}
        with arcpy.da.SearchCursor(work_fc, ["OID@", "FIPS"]) as cur:
            for oid, f in cur:
                poly_fips_by_oid[oid] = fips5(f)
        for oid, s in poly_status.items():
            if not is_clean_status(s):
                bad_county_fips.add(poly_fips_by_oid.get(oid) or "")
        for idx, s in res_status.items():
            if not is_clean_status(s):
                bad_county_fips.add(agg.at[idx, "FIPS"])
        bad_county_fips.discard("")

        ins_fields = (
            ["STA", "FIPS", "CNAME", "PNAME", "VF_PNAME",
             "MATCH", "MATCH_STATUS", "MATCH_SOURCE",
             "COUNTY_HAS_ISSUES", "SPLIT_COUNT"]
            + [c.upper() for c in result_cols]
            + [name for total, margin, *_ in race_summaries for name in (total, margin)]
        )
        with arcpy.da.InsertCursor(work_tbl, ins_fields) as cur:
            for idx, row in agg.iterrows():
                row_fips = row["FIPS"]
                vals = [
                    (row.get("STA") or state),
                    row_fips,
                    row.get("CNAME") or "",
                    row.get("PNAME") or "",
                    row.get("VF_PNAME") or "",
                    res_key.get(idx, ""),
                    res_status.get(idx, "ORPHAN_RESULT"),
                    res_source.get(idx, ""),
                    1 if row_fips in bad_county_fips else 0,
                    int(row.get("SPLIT_COUNT") or 1),
                ]
                for c in result_cols:
                    v = row.get(c)
                    try:
                        vals.append(int(v) if v not in (None, "") else 0)
                    except (TypeError, ValueError):
                        vals.append(0)
                for total_name, margin_name, *_ in race_summaries:
                    try:
                        vals.append(int(row.get(total_name) or 0))
                    except (TypeError, ValueError):
                        vals.append(0)
                    try:
                        vals.append(float(row.get(margin_name) or 0))
                    except (TypeError, ValueError):
                        vals.append(0.0)
                cur.insertRow(vals)

        # Add COUNTY_HAS_ISSUES on the polygon FC too
        poly_work_fields = {f.name for f in arcpy.ListFields(work_fc)}
        if "COUNTY_HAS_ISSUES" not in poly_work_fields:
            add_fields_safe(work_fc, [["COUNTY_HAS_ISSUES", "SHORT"]])
        with arcpy.da.UpdateCursor(
                work_fc, ["FIPS", "COUNTY_HAS_ISSUES"]) as cur:
            for row in cur:
                f5 = fips5(row[0])
                cur.updateRow([row[0], 1 if f5 in bad_county_fips else 0])
        arcpy.AddMessage(f"  [working artifacts] {time.perf_counter() - _t:.1f}s")

        # --- Prior-election hints (optional) ---
        if prior_input:
            _t = time.perf_counter()
            try:
                self._apply_prior_hints(work_fc, work_tbl, prior_input)
            except Exception as e:
                arcpy.AddWarning(
                    f"Prior-election hinting failed: {e}. Continuing without hints."
                )
            arcpy.AddMessage(f"  [prior hints] {time.perf_counter() - _t:.1f}s")

        # --- Build deliverable + report ---
        _t = time.perf_counter()
        self._build_joined_and_report(
            work_fc, work_tbl, joined_fc, report_path, result_cols
        )
        arcpy.AddMessage(f"  [deliverable + report] {time.perf_counter() - _t:.1f}s")

        # --- Wire up map ---
        self._wire_up_map(active_map, work_fc, work_tbl, report_path)

        arcpy.AddMessage(
            "Done. Review the joined working layers in the map (filtered to "
            "counties containing non-MATCHED rows by default). Edit MATCH "
            "on either side to "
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

        # Migrate: add EDIT_ACTION + MERGE_COUNT if missing (pre-v7 working
        # artifacts). Section 1 of TOOLBOX_CHANGES.md added them to first-
        # run; a refresh of an older run needs them now.
        fc_fields_now = {f.name for f in arcpy.ListFields(work_fc)}
        migrate_fc = []
        if "EDIT_ACTION" not in fc_fields_now:
            migrate_fc.append(["EDIT_ACTION", "TEXT", None, 30])
        if "MERGE_COUNT" not in fc_fields_now:
            migrate_fc.append(["MERGE_COUNT", "SHORT"])
        if migrate_fc:
            add_fields_safe(work_fc, migrate_fc)
        tbl_fields_now = {f.name for f in arcpy.ListFields(work_tbl)}
        migrate_tbl = []
        if "EDIT_ACTION" not in tbl_fields_now:
            migrate_tbl.append(["EDIT_ACTION", "TEXT", None, 30])
        if "MERGE_COUNT" not in tbl_fields_now:
            migrate_tbl.append(["MERGE_COUNT", "SHORT"])
        if migrate_tbl:
            add_fields_safe(work_tbl, migrate_tbl)

        poly_counts = Counter()
        poly_dissolve_keys = set()
        with arcpy.da.SearchCursor(work_fc, ["MATCH", "EDIT_ACTION"]) as cur:
            for k, ea in cur:
                k = k or ""
                poly_counts[k] += 1
                if (ea or "").strip().upper() == "DISSOLVE":
                    poly_dissolve_keys.add(k)
        res_counts = Counter()
        res_aggregate_keys = set()
        with arcpy.da.SearchCursor(work_tbl, ["MATCH", "EDIT_ACTION"]) as cur:
            for k, ea in cur:
                k = k or ""
                res_counts[k] += 1
                if (ea or "").strip().upper() == "AGGREGATE":
                    res_aggregate_keys.add(k)

        def _classify(k, pc, rc):
            return classify_with_merge(
                k, pc, rc,
                k in poly_dissolve_keys,
                k in res_aggregate_keys,
            )

        # First pass: recompute status from current MATCH + EDIT_ACTION
        poly_status_by_oid = {}
        with arcpy.da.UpdateCursor(
                work_fc, ["OID@", "FIPS", "MATCH", "MATCH_STATUS"]) as cur:
            for row in cur:
                k = row[2] or ""
                pc = poly_counts.get(k, 0)
                rc = res_counts.get(k, 0)
                s = _classify(k, pc, rc) if pc > 0 else "ORPHAN_POLYGON"
                poly_status_by_oid[row[0]] = (fips5(row[1]), s)
                cur.updateRow([row[0], row[1], row[2], s])

        res_status_rows = []
        with arcpy.da.UpdateCursor(
                work_tbl, ["OID@", "FIPS", "MATCH", "MATCH_STATUS"]) as cur:
            for row in cur:
                k = row[2] or ""
                pc = poly_counts.get(k, 0)
                rc = res_counts.get(k, 0)
                s = _classify(k, pc, rc) if rc > 0 else "ORPHAN_RESULT"
                res_status_rows.append((row[0], fips5(row[1]), s))
                cur.updateRow([row[0], row[1], row[2], s])

        merged_total = sum(1 for _, (_, s) in poly_status_by_oid.items()
                           if s == "MATCHED_MERGED")
        if merged_total:
            arcpy.AddMessage(
                f"Refresh: {merged_total} polygon(s) classified as "
                "MATCHED_MERGED via EDIT_ACTION."
            )

        # Second pass: rebuild COUNTY_HAS_ISSUES on both sides. MATCHED_MERGED
        # keys are intentional and don't trip the issues flag.
        bad_county_fips = set()
        for oid, (f5, s) in poly_status_by_oid.items():
            if not is_clean_status(s):
                bad_county_fips.add(f5)
        for oid, f5, s in res_status_rows:
            if not is_clean_status(s):
                bad_county_fips.add(f5)
        bad_county_fips.discard("")

        work_fields = {f.name for f in arcpy.ListFields(work_fc)}
        if "COUNTY_HAS_ISSUES" not in work_fields:
            add_fields_safe(work_fc, [["COUNTY_HAS_ISSUES", "SHORT"]])
        tbl_fields = {f.name for f in arcpy.ListFields(work_tbl)}
        if "COUNTY_HAS_ISSUES" not in tbl_fields:
            add_fields_safe(work_tbl, [["COUNTY_HAS_ISSUES", "SHORT"]])

        with arcpy.da.UpdateCursor(
                work_fc, ["FIPS", "COUNTY_HAS_ISSUES"]) as cur:
            for row in cur:
                f5 = fips5(row[0])
                cur.updateRow([row[0], 1 if f5 in bad_county_fips else 0])
        with arcpy.da.UpdateCursor(
                work_tbl, ["FIPS", "COUNTY_HAS_ISSUES"]) as cur:
            for row in cur:
                f5 = fips5(row[0])
                cur.updateRow([row[0], 1 if f5 in bad_county_fips else 0])

        self._build_joined_and_report(
            work_fc, work_tbl, joined_fc, report_path, result_cols
        )

    # ---------- Prior-election hints ----------

    def _apply_prior_hints(self, work_fc, work_tbl, prior_input):
        """Tag each current polygon with the PNAME / PR / normalized key of the
        prior-election polygon it most overlaps, and tag each result row with
        the current polygon-OIDs whose prior hint matches that result's
        MATCH_KEY. Advisory only -- does not change auto-match assignments."""
        arcpy.AddMessage(f"Applying hints from prior election: {prior_input}")

        existing = {f.name for f in arcpy.ListFields(work_fc)}
        hint_fields = []
        for name, length in (
            ("PRIOR_PNAME", 100),
            ("PRIOR_PR", 30),
            ("PRIOR_KEY", MATCH_KEY_LEN),
            ("PRIOR_NAME_KEY", MATCH_KEY_LEN),
        ):
            if name not in existing:
                hint_fields.append([name, "TEXT", None, length])
        if "PRIOR_FIPS_DIFFERS" not in existing:
            hint_fields.append(["PRIOR_FIPS_DIFFERS", "SHORT", None, None])
        add_fields_safe(work_fc, hint_fields)

        prior_fields_present = {f.name for f in arcpy.ListFields(prior_input)}
        if "PNAME" not in prior_fields_present and "PR" not in prior_fields_present:
            raise RuntimeError(
                "Previous shapefile has neither PNAME nor PR field; cannot "
                "build hints."
            )

        # Spatial join current -> prior with LARGEST_OVERLAP.
        # Prefer the in_memory workspace for the intermediate FCs -- it skips
        # the GDB schema roundtrip and typically halves this step. Fall back
        # to the default GDB if in_memory refuses (locked-down Pro builds).
        # Also reproject the join features into the target CRS when they
        # differ, otherwise SpatialJoin raises ERROR 000224.
        default_gdb_for_sj = os.path.dirname(work_fc)
        use_in_memory = True
        try:
            sj_fc = "in_memory\\_prior_sj"
            if arcpy.Exists(sj_fc):
                arcpy.management.Delete(sj_fc)
        except Exception:
            use_in_memory = False
        if not use_in_memory:
            sj_fc = os.path.join(default_gdb_for_sj, "_prior_sj")
            if arcpy.Exists(sj_fc):
                arcpy.management.Delete(sj_fc)

        target_sr = arcpy.Describe(work_fc).spatialReference
        join_sr = arcpy.Describe(prior_input).spatialReference
        join_features_for_sj = prior_input
        reprojected = None
        if (target_sr and join_sr
                and target_sr.factoryCode != join_sr.factoryCode
                and target_sr.factoryCode and join_sr.factoryCode):
            reprojected = ("in_memory\\_prior_sj_proj" if use_in_memory
                           else os.path.join(default_gdb_for_sj, "_prior_sj_proj"))
            if arcpy.Exists(reprojected):
                arcpy.management.Delete(reprojected)
            try:
                arcpy.management.Project(
                    in_dataset=prior_input,
                    out_dataset=reprojected,
                    out_coor_system=target_sr,
                )
                join_features_for_sj = reprojected
                arcpy.AddMessage(
                    f"Reprojected prior shapefile to match current "
                    f"({join_sr.name} -> {target_sr.name})."
                )
            except Exception as e:
                arcpy.AddWarning(
                    f"Could not reproject prior shapefile ({e}); SpatialJoin "
                    "may fail."
                )
                join_features_for_sj = prior_input

        _t_sj = time.perf_counter()
        arcpy.analysis.SpatialJoin(
            target_features=work_fc,
            join_features=join_features_for_sj,
            out_feature_class=sj_fc,
            join_operation="JOIN_ONE_TO_ONE",
            join_type="KEEP_ALL",
            match_option="LARGEST_OVERLAP",
        )
        arcpy.AddMessage(
            f"    [SpatialJoin LARGEST_OVERLAP] {time.perf_counter() - _t_sj:.1f}s"
        )

        if reprojected is not None:
            try:
                arcpy.management.Delete(reprojected)
            except Exception:
                pass

        sj_fields = {f.name for f in arcpy.ListFields(sj_fc)}

        def resolve(name):
            """SpatialJoin suffixes with _1 on collision; prior fields usually win that suffix."""
            for cand in (name + "_1", name):
                if cand in sj_fields:
                    return cand
            return None

        # Prior-side field names in SJ output: FIPS from prior is likely FIPS_1
        prior_pname_fld = resolve("PNAME")
        prior_pr_fld = resolve("PR")
        prior_fips_fld = resolve("FIPS")

        read_fields = ["TARGET_FID"]
        for f in (prior_pname_fld, prior_pr_fld, prior_fips_fld):
            if f:
                read_fields.append(f)

        # Current polygon fips (for PRIOR_FIPS_DIFFERS flag).
        current_fips_by_oid = {}
        cur_fips_fields = {f.name for f in arcpy.ListFields(work_fc)}
        if "FIPS" in cur_fips_fields:
            with arcpy.da.SearchCursor(work_fc, ["OID@", "FIPS"]) as _c:
                for oid, f in _c:
                    current_fips_by_oid[oid] = fips5(f)

        hints = {}
        with arcpy.da.SearchCursor(sj_fc, read_fields) as cur:
            for row in cur:
                d = dict(zip(read_fields, row))
                tfid = d["TARGET_FID"]
                pname_v = d.get(prior_pname_fld, "") if prior_pname_fld else ""
                pr_v = d.get(prior_pr_fld, "") if prior_pr_fld else ""
                fips_v = d.get(prior_fips_fld, "") if prior_fips_fld else ""
                # PR-based key: suppress 9999x placeholder codes.
                pk_pr = ""
                if pr_v and not _is_prior_placeholder(pr_v):
                    pk_pr = base_key(fips_v, pr_v)
                # Name-based key: rescue town-reporting states where PRIOR_PR
                # is a town/census code that can't ever equal a result's
                # PNAME-based MATCH. Strip parentheticals and trailing
                # sub-precinct ("MILLINOCKET 1-1" -> "MILLINOCKET").
                pk_name = ""
                if pname_v and not _is_prior_placeholder(pname_v):
                    cleaned = _clean_prior_pname(pname_v)
                    if cleaned:
                        pk_name = base_key(fips_v, cleaned)
                # Cross-county LARGEST_OVERLAP flag.
                cur_f = current_fips_by_oid.get(tfid, "")
                prior_f = fips5(fips_v)
                fips_differs = 1 if (cur_f and prior_f and cur_f != prior_f) else 0
                hints[tfid] = {
                    "PRIOR_PNAME": str(pname_v) if pname_v else "",
                    "PRIOR_PR": str(pr_v) if pr_v else "",
                    "PRIOR_KEY": pk_pr,
                    "PRIOR_NAME_KEY": pk_name,
                    "PRIOR_FIPS_DIFFERS": fips_differs,
                }

        with arcpy.da.UpdateCursor(
            work_fc,
            ["OID@", "PRIOR_PNAME", "PRIOR_PR", "PRIOR_KEY",
             "PRIOR_NAME_KEY", "PRIOR_FIPS_DIFFERS"],
        ) as cur:
            for row in cur:
                h = hints.get(row[0], {})
                cur.updateRow([
                    row[0],
                    h.get("PRIOR_PNAME", ""),
                    h.get("PRIOR_PR", ""),
                    h.get("PRIOR_KEY", ""),
                    h.get("PRIOR_NAME_KEY", ""),
                    h.get("PRIOR_FIPS_DIFFERS", 0),
                ])

        try:
            arcpy.management.Delete(sj_fc)
        except Exception:
            pass

        # Reverse-lookup: for each result row, find current polygon OIDs whose
        # PRIOR_KEY OR PRIOR_NAME_KEY matches the result's MATCH. Union both
        # so town-reporting states (PNAME-keyed) and precinct-reporting
        # states (PR-keyed) both get hints.
        key_to_oids = defaultdict(set)
        with arcpy.da.SearchCursor(
            work_fc, ["OID@", "PRIOR_KEY", "PRIOR_NAME_KEY"]
        ) as cur:
            for oid, pk, pnk in cur:
                if pk:
                    key_to_oids[pk].add(oid)
                if pnk:
                    key_to_oids[pnk].add(oid)

        tbl_fields = {f.name for f in arcpy.ListFields(work_tbl)}
        if "HINT_POLY_OIDS" not in tbl_fields:
            # Use the same lock-tolerant adder as the FC side so a stray
            # attribute-table view of the just-created results table in
            # Pro doesn't nuke the whole prior-hints step with ERROR
            # 000852 "Cannot add field HINT_POLY_OIDS".
            release_dataset(work_tbl, getattr(self, "_active_map", None))
            add_fields_safe(
                work_tbl, [["HINT_POLY_OIDS", "TEXT", None, 100]]
            )

        tagged = 0
        with arcpy.da.UpdateCursor(
            work_tbl, ["MATCH", "HINT_POLY_OIDS"]
        ) as cur:
            for row in cur:
                mk = row[0] or ""
                oids = sorted(key_to_oids.get(mk, ()))
                hint = ",".join(str(o) for o in oids)
                if hint:
                    tagged += 1
                cur.updateRow([row[0], hint])

        matched_hints = sum(
            1 for v in hints.values()
            if v.get("PRIOR_KEY") or v.get("PRIOR_NAME_KEY")
        )
        fips_mismatch = sum(
            1 for v in hints.values() if v.get("PRIOR_FIPS_DIFFERS")
        )
        arcpy.AddMessage(
            f"Prior hints: tagged {matched_hints} current polygons with a prior "
            f"overlap; {tagged} result rows got a current-polygon suggestion. "
            f"{fips_mismatch} prior overlap(s) crossed county boundaries "
            f"(see PRIOR_FIPS_DIFFERS)."
        )

    # ---------- Build deliverable + match report ----------

    # Diagnostic / internal fields that belong on the working FC but not on
    # the deliverable. Dropped after CopyFeatures to the deliverable FC.
    DIAGNOSTIC_FIELDS = (
        "MATCH_STATUS", "MATCH_SOURCE", "BASE_PNAME", "BASE_PR",
        "DISSOLVE_COUNT", "PNAME_PR_MISMATCH", "PRIOR_PNAME", "PRIOR_PR",
        "PRIOR_KEY", "PRIOR_NAME_KEY", "PRIOR_FIPS_DIFFERS",
        "COUNTY_HAS_ISSUES", "EDIT_ACTION",
        "SUGGEST_KEY", "SUGGEST_REASON",
    )

    def _build_joined_and_report(self, work_fc, work_tbl, joined_fc,
                                 report_path, result_cols):
        arcpy.AddMessage(f"Building joined feature class: {joined_fc}")
        _t_copy = time.perf_counter()
        if arcpy.Exists(joined_fc):
            arcpy.management.Delete(joined_fc)
        arcpy.management.CopyFeatures(work_fc, joined_fc)
        arcpy.AddMessage(f"    [copy to deliverable] {time.perf_counter() - _t_copy:.1f}s")

        result_fields_upper = [c.upper() for c in result_cols]

        # --- Section 1: intentional merges on MATCHED_MERGED keys -----------
        # Read EDIT_ACTION-flagged merge intent from both working artifacts
        # BEFORE dropping diagnostics or joining results. Dissolve polygon
        # geometry on the deliverable (not the working FC -- working stays
        # undissolved so edits remain reversible), host polygon survives.
        fc_fields = {f.name for f in arcpy.ListFields(work_fc)}
        tbl_fields = {f.name for f in arcpy.ListFields(work_tbl)}
        has_edit_action_fc = "EDIT_ACTION" in fc_fields
        has_edit_action_tbl = "EDIT_ACTION" in tbl_fields

        # Build poly merge groups: key -> {oid -> (shape, edit_action)}
        poly_merge_groups = defaultdict(dict)
        if has_edit_action_fc:
            with arcpy.da.SearchCursor(
                joined_fc,
                ["OID@", "MATCH", "MATCH_STATUS", "EDIT_ACTION", "SHAPE@"],
            ) as cur:
                for oid, mk, status, ea, shape in cur:
                    if status == "MATCHED_MERGED" and mk:
                        poly_merge_groups[mk][oid] = (
                            shape, (ea or "").strip().upper()
                        )

        # For each merged key with multiple polygons, dissolve into a host.
        # Host preference: polygon with blank EDIT_ACTION (the pre-edit
        # holder of the key), else lowest OID.
        host_by_key = {}
        host_union = {}  # host_oid -> (union_shape, count)
        oids_to_delete = set()
        for mk, rows in poly_merge_groups.items():
            if len(rows) < 2:
                continue
            blank_hosts = sorted(
                oid for oid, (_, ea) in rows.items() if not ea
            )
            host_oid = blank_hosts[0] if blank_hosts else min(rows.keys())
            host_by_key[mk] = host_oid
            shapes = [s for _, (s, _) in rows.items() if s is not None]
            if not shapes:
                continue
            union_shape = shapes[0]
            for s in shapes[1:]:
                try:
                    union_shape = union_shape.union(s)
                except Exception as e:
                    arcpy.AddWarning(
                        f"Could not union geometry for merged key {mk!r}: {e}"
                    )
            host_union[host_oid] = (union_shape, len(rows))
            for oid in rows:
                if oid != host_oid:
                    oids_to_delete.add(oid)

        # Apply host geometry + MERGE_COUNT and drop non-host rows in a
        # SINGLE UpdateCursor pass. Each separate pass over a 500-row FC
        # in Pro costs ~10-30s of commit overhead, so we fold both
        # operations into one iteration.
        if host_union or oids_to_delete:
            has_merge_count = "MERGE_COUNT" in {
                f.name for f in arcpy.ListFields(joined_fc)
            }
            upd_fields = ["OID@", "SHAPE@"]
            if has_merge_count:
                upd_fields.append("MERGE_COUNT")
            with arcpy.da.UpdateCursor(joined_fc, upd_fields) as cur:
                for row in cur:
                    oid = row[0]
                    if oid in oids_to_delete:
                        cur.deleteRow()
                        continue
                    if oid in host_union:
                        shp, cnt = host_union[oid]
                        new_row = [oid, shp]
                        if has_merge_count:
                            new_row.append(cnt)
                        cur.updateRow(new_row)
            arcpy.AddMessage(
                f"Dissolved {len(host_union)} merged polygon group(s) "
                f"({len(oids_to_delete)} polygon(s) collapsed into hosts)."
            )

        # Collect which race summary columns exist on the working table so we
        # join them onto the deliverable alongside the result columns.
        work_tbl_fields = {f.name for f in arcpy.ListFields(work_tbl)}
        summary_cols = [c for c in work_tbl_fields
                        if re.fullmatch(r"(PRES|SEN|HOUSE|GOV|SPSEN|SPHOUSE)"
                                        r"_(TOTAL|MARGIN)", c)]
        join_cols = result_fields_upper + summary_cols

        # Pre-sum vote columns across MATCHED_MERGED aggregate groups: a key
        # with multiple result rows flagged AGGREGATE needs its votes
        # collapsed BEFORE the join, since JoinField would otherwise pick an
        # arbitrary row. Race margins can't be summed, so we recompute them
        # from the summed RV / DV / TOTAL. For non-aggregated MATCHED_MERGED
        # keys (single result, multi-poly) the regular join suffices.
        agg_summed_values = {}  # match_key -> {col: summed_value}
        margin_map = race_margin_from_cols(result_cols)
        if has_edit_action_tbl:
            agg_groups = defaultdict(list)  # match_key -> list of {col: val}
            read_fields = ["MATCH", "MATCH_STATUS", "EDIT_ACTION"] + join_cols
            with arcpy.da.SearchCursor(work_tbl, read_fields) as cur:
                for row in cur:
                    mk = row[0] or ""
                    status = row[1]
                    ea = (row[2] or "").strip().upper()
                    if status != "MATCHED_MERGED" or not mk:
                        continue
                    agg_groups[mk].append((ea, dict(zip(join_cols, row[3:]))))
            for mk, rows in agg_groups.items():
                if len(rows) < 2:
                    continue
                if not any(ea == "AGGREGATE" for ea, _ in rows):
                    continue
                summed = {}
                for col in join_cols:
                    if col.endswith("_MARGIN"):
                        continue
                    total = 0
                    for _, vals in rows:
                        v = vals.get(col)
                        if v is None:
                            continue
                        try:
                            total += v
                        except TypeError:
                            pass
                    summed[col] = total
                # Recompute race margins from summed RV / DV / TOTAL.
                for margin_col, (total_col, rv_col, dv_col) in margin_map.items():
                    if margin_col not in join_cols:
                        continue
                    t = summed.get(total_col, 0)
                    rv = summed.get(rv_col, 0) or 0
                    dv = summed.get(dv_col, 0) or 0
                    if t and t > 0:
                        summed[margin_col] = round((rv - dv) / t * 100.0, 3)
                    else:
                        summed[margin_col] = 0
                agg_summed_values[mk] = summed
            if agg_summed_values:
                arcpy.AddMessage(
                    f"Aggregated {len(agg_summed_values)} merged result "
                    "group(s) into their host polygons."
                )

        # Drop internal / working-only columns so the deliverable schema
        # matches the legacy convention.
        joined_existing = {f.name for f in arcpy.ListFields(joined_fc)}
        drop_now = [f for f in self.DIAGNOSTIC_FIELDS if f in joined_existing]
        if drop_now:
            try:
                arcpy.management.DeleteField(joined_fc, drop_now)
            except Exception as e:
                arcpy.AddWarning(
                    f"Could not drop diagnostic fields from deliverable: {e}"
                )

        # MATCHED and MATCHED_MERGED both contribute to the deliverable's
        # joined columns. Instead of arcpy.management.JoinField (which does
        # an O(n*m) lookup and is one of Pro's slowest operations -- 2-5 min
        # on this workload), build a dict in memory and update via cursor.
        _t_join = time.perf_counter()
        tbl_field_info = {f.name: f for f in arcpy.ListFields(work_tbl)}
        joined_existing = {f.name.upper() for f in arcpy.ListFields(joined_fc)}
        type_map = {
            "SmallInteger": "SHORT",
            "Integer": "LONG",
            "Single": "FLOAT",
            "Double": "DOUBLE",
            "String": "TEXT",
            "Date": "DATE",
        }
        to_add = []
        for col in join_cols:
            if col.upper() in joined_existing:
                continue
            tf = tbl_field_info.get(col)
            if tf is None:
                continue
            at = type_map.get(tf.type)
            if not at:
                continue
            if at == "TEXT":
                to_add.append([col, "TEXT", None, tf.length or 50])
            else:
                to_add.append([col, at])
        if to_add:
            add_fields_safe(joined_fc, to_add)

        # Read matched/merged result rows into a dict keyed by MATCH.
        matched_values = {}  # match_key -> {col: value}
        tbl_read_fields = ["MATCH", "MATCH_STATUS"] + join_cols
        with arcpy.da.SearchCursor(work_tbl, tbl_read_fields) as cur:
            for row in cur:
                mk = row[0]
                status = row[1]
                if status not in ("MATCHED", "MATCHED_MERGED") or not mk:
                    continue
                # If a key already has an entry (duplicate MATCHED_MERGED
                # rows), keep the first -- the agg_summed_values pass
                # overrides vote cols below anyway.
                matched_values.setdefault(
                    mk, dict(zip(join_cols, row[2:]))
                )

        # Write via UpdateCursor in one pass. Fold the aggregated-group
        # overwrite (MATCHED_MERGED keys with multiple result rows summed
        # together) into the same pass so we only iterate the deliverable
        # FC once.
        upd_fields = ["MATCH"] + join_cols
        with arcpy.da.UpdateCursor(joined_fc, upd_fields) as cur:
            for row in cur:
                mk = row[0] or ""
                vals = matched_values.get(mk)
                summed = agg_summed_values.get(mk)
                if not vals and not summed:
                    continue
                new_row = list(row)
                for i, col in enumerate(join_cols, start=1):
                    # Aggregated sum wins over the join-picked row's value
                    # on MATCHED_MERGED aggregate keys.
                    if summed is not None and col in summed:
                        new_row[i] = summed[col]
                    elif vals is not None and col in vals:
                        new_row[i] = vals[col]
                cur.updateRow(new_row)
        arcpy.AddMessage(
            f"    [join results] {time.perf_counter() - _t_join:.1f}s "
            f"({len(matched_values)} key(s))"
        )

        # (The aggregated-group overwrite is folded into the join-write
        # pass above so we don't re-walk the deliverable FC a second time.)

        # Add NOGEO column (empty for matched polygons, 'Y' for null-geometry
        # orphan rows appended below).
        joined_existing = {f.name for f in arcpy.ListFields(joined_fc)}
        if "NOGEO" not in joined_existing:
            add_fields_safe(joined_fc, [["NOGEO", "TEXT", None, 2]])

        # Append null-geometry rows for ORPHAN_RESULT records so the
        # deliverable's result-column sums reconcile to the input table.
        self._append_nogeo_orphan_rows(joined_fc, work_tbl, join_cols)

        arcpy.AddMessage(f"Writing match report: {report_path}")
        _t_report = time.perf_counter()
        self._write_report(work_fc, work_tbl, report_path, result_cols)
        arcpy.AddMessage(f"    [match report] {time.perf_counter() - _t_report:.1f}s")

        if getattr(self, "_export_shp", False):
            self._export_shapefile(joined_fc)

        if getattr(self, "_write_review", False):
            _t_review = time.perf_counter()
            self._write_review_exports(work_fc, work_tbl, result_cols)
            arcpy.AddMessage(
                f"    [review exports] {time.perf_counter() - _t_review:.1f}s"
            )

    def _export_shapefile(self, joined_fc):
        """Write the deliverable FC as a shapefile at the legacy path pattern
        R:\\PrecinctDev{YR}\\Results\\{STATE}_{YR}_Results.shp. After the
        export, verifies the shapefile row count matches the FC's; if the
        shapefile dropped null-geometry orphan rows (some Pro versions do),
        writes those rows to a sibling {STATE}_{YR}_Results_Orphans.dbf so
        sum(shapefile) + sum(orphan dbf) == sum(FC) still reconciles to the
        input table."""
        state = getattr(self, "_state", None)
        year = getattr(self, "_year", None)
        gdb_folder = getattr(self, "_gdb_folder", None)
        if not state or not year or gdb_folder is None:
            arcpy.AddWarning(
                "Shapefile export skipped: output path metadata missing."
            )
            return

        base = f"{state}_{year}_Results"
        shp_path = gdb_folder / f"{base}.shp"
        arcpy.AddMessage(f"Exporting deliverable shapefile: {shp_path}")

        # Clean every shapefile companion file so CopyFeatures doesn't fight
        # a stale .cpg or .shp.xml with a different schema.
        for ext in (".shp", ".shx", ".dbf", ".prj", ".cpg", ".sbn",
                    ".sbx", ".shp.xml"):
            p = gdb_folder / (base + ext)
            if p.exists():
                try:
                    p.unlink()
                except Exception as e:
                    arcpy.AddWarning(f"Could not delete {p.name}: {e}")

        try:
            arcpy.management.CopyFeatures(joined_fc, str(shp_path))
        except arcpy.ExecuteError as e:
            arcpy.AddWarning(
                f"Shapefile export failed ({e}); deliverable FC in the GDB "
                "is still available."
            )
            return

        try:
            gdb_count = int(arcpy.management.GetCount(joined_fc)[0])
            shp_count = int(arcpy.management.GetCount(str(shp_path))[0])
        except Exception as e:
            arcpy.AddWarning(f"Could not verify shapefile row count: {e}")
            return

        if shp_count == gdb_count:
            arcpy.AddMessage(
                f"Shapefile export verified: {shp_count} rows match the "
                "deliverable FC."
            )
            return

        # Shapefile dropped rows (almost certainly the null-geometry NOGEO='Y'
        # orphans). Preserve them in a sibling .dbf so totals still reconcile.
        dropped = gdb_count - shp_count
        arcpy.AddWarning(
            f"Shapefile export dropped {dropped} row(s) (likely null-"
            "geometry orphan rows). Writing sibling .dbf to preserve "
            "reconciliation."
        )

        existing_fields = {f.name for f in arcpy.ListFields(joined_fc)}
        if "NOGEO" not in existing_fields:
            arcpy.AddWarning(
                "No NOGEO field on the deliverable; cannot isolate the "
                "dropped rows for the sibling .dbf. Totals won't reconcile "
                "in the shapefile alone."
            )
            return

        nogeo_view = "_nogeo_export_view"
        try:
            if arcpy.Exists(nogeo_view):
                arcpy.management.Delete(nogeo_view)
        except Exception:
            pass

        orphan_dbf = gdb_folder / f"{base}_Orphans.dbf"
        if orphan_dbf.exists():
            try:
                orphan_dbf.unlink()
            except Exception as e:
                arcpy.AddWarning(f"Could not delete stale {orphan_dbf.name}: {e}")

        try:
            arcpy.management.MakeFeatureLayer(
                joined_fc, nogeo_view, "NOGEO = 'Y'"
            )
            arcpy.management.CopyRows(nogeo_view, str(orphan_dbf))
            arcpy.AddMessage(
                f"Orphan rows preserved at: {orphan_dbf.name} "
                "(sum shapefile + orphan .dbf = input CSV total)."
            )
        except Exception as e:
            arcpy.AddWarning(f"Could not write sibling orphan .dbf: {e}")
        finally:
            try:
                arcpy.management.Delete(nogeo_view)
            except Exception:
                pass

    def _write_review_exports(self, work_fc, work_tbl, result_cols):
        """Write stripped CSVs next to the match report for the
        precinct-match-review skill: {STATE}_{YR}_ReviewResults.csv and
        {STATE}_{YR}_ReviewPolygons.csv. Every row (not filtered to
        COUNTY_HAS_ISSUES=1) with identity + diagnostic fields, no vote
        columns and no race TOTAL/MARGIN. OBJECTID is included on the
        polygon export so the skill can point at specific features."""
        state = getattr(self, "_state", None)
        year = getattr(self, "_year", None)
        gdb_folder = getattr(self, "_gdb_folder", None)
        if not state or not year or gdb_folder is None:
            arcpy.AddWarning(
                "Review exports skipped: output path metadata missing."
            )
            return

        # Field filters: skip result (vote) columns and race summary cols.
        result_set = {c.upper() for c in result_cols}
        race_rx = re.compile(
            r"^(PRES|SEN|HOUSE|GOV|SPSEN|SPHOUSE)_(TOTAL|MARGIN)$"
        )

        def _is_vote_or_race(fname):
            up = fname.upper()
            return up in result_set or race_rx.fullmatch(up) is not None

        # ---- ReviewResults.csv ----
        results_path = gdb_folder / f"{state}_{year}_ReviewResults.csv"
        tbl_fields = [
            f.name for f in arcpy.ListFields(work_tbl)
            if f.type not in ("Geometry", "Blob", "Raster")
            and not _is_vote_or_race(f.name)
        ]
        with arcpy.da.SearchCursor(work_tbl, tbl_fields) as cur, \
                open(results_path, "w", newline="", encoding="utf-8") as fh:
            w = _csv.writer(fh)
            w.writerow(tbl_fields)
            for row in cur:
                w.writerow(["" if v is None else v for v in row])
        arcpy.AddMessage(f"Wrote review results CSV: {results_path}")

        # ---- ReviewPolygons.csv ----
        polys_path = gdb_folder / f"{state}_{year}_ReviewPolygons.csv"
        fc_fields = [
            f.name for f in arcpy.ListFields(work_fc)
            if f.type not in ("Geometry", "Blob", "Raster")
        ]
        # Prepend OBJECTID (OID@) so the skill has a stable row id.
        read_fields = ["OID@"] + fc_fields
        header = ["OBJECTID"] + fc_fields
        with arcpy.da.SearchCursor(work_fc, read_fields) as cur, \
                open(polys_path, "w", newline="", encoding="utf-8") as fh:
            w = _csv.writer(fh)
            w.writerow(header)
            for row in cur:
                w.writerow(["" if v is None else v for v in row])
        arcpy.AddMessage(f"Wrote review polygons CSV: {polys_path}")

    def _append_nogeo_orphan_rows(self, joined_fc, work_tbl, join_cols):
        """Insert one null-geometry row per ORPHAN_RESULT record on the
        deliverable, carrying result values + NOGEO='Y'. Keeps the
        deliverable's totals equal to the input table total."""
        joined_fields = {f.name for f in arcpy.ListFields(joined_fc)}

        # Fields we populate on the orphan row: the identifier fields that
        # exist on both sides + join_cols + MATCH + NOGEO.
        carry_fields = []
        for f in ("STA", "FIPS", "CNAME", "PNAME", "PR", "CD", "SD", "LD",
                  "MATCH", "SPLIT"):
            if f in joined_fields:
                carry_fields.append(f)
        carry_fields += [c for c in join_cols if c in joined_fields]
        if "NOGEO" not in carry_fields:
            carry_fields.append("NOGEO")

        # Read orphan-result rows from the working table.
        src_fields = [f for f in carry_fields if f != "NOGEO"]
        src_fields_read = [f for f in src_fields
                           if f in {g.name for g in arcpy.ListFields(work_tbl)}]
        orphan_rows = []
        with arcpy.da.SearchCursor(
                work_tbl, src_fields_read + ["MATCH_STATUS"]) as cur:
            for row in cur:
                d = dict(zip(src_fields_read + ["MATCH_STATUS"], row))
                if d["MATCH_STATUS"] == "ORPHAN_RESULT":
                    orphan_rows.append(d)

        if not orphan_rows:
            return

        insert_fields = ["SHAPE@"] + carry_fields
        inserted = 0
        with arcpy.da.InsertCursor(joined_fc, insert_fields) as cur:
            for d in orphan_rows:
                vals = [None]  # null geometry
                for f in carry_fields:
                    if f == "NOGEO":
                        vals.append("Y")
                    else:
                        vals.append(d.get(f))
                try:
                    cur.insertRow(vals)
                    inserted += 1
                except Exception as e:
                    arcpy.AddWarning(
                        f"Could not insert null-geometry orphan row "
                        f"(MATCH={d.get('MATCH')}): {e}"
                    )
        if inserted:
            arcpy.AddMessage(
                f"Appended {inserted} null-geometry orphan-result row(s) "
                "to the deliverable with NOGEO='Y'."
            )

    def _write_report(self, work_fc, work_tbl, report_path, result_cols):
        """One row per result entry + one row per orphan polygon. Sum of
        result columns across rows whose MATCH_STATUS != 'ORPHAN_POLYGON'
        equals the input-table sum, regardless of conflict multiplicity."""
        result_fields_upper = [c.upper() for c in result_cols]

        existing_fc_fields = {f.name for f in arcpy.ListFields(work_fc)}
        has_prior = {"PRIOR_PNAME", "PRIOR_PR", "PRIOR_KEY"} <= existing_fc_fields
        has_prior_name_key = "PRIOR_NAME_KEY" in existing_fc_fields
        has_prior_fips_diff = "PRIOR_FIPS_DIFFERS" in existing_fc_fields
        has_mismatch = "PNAME_PR_MISMATCH" in existing_fc_fields
        has_source = "MATCH_SOURCE" in existing_fc_fields
        poly_fields = ["OID@", "FIPS", "CNAME"]
        for f in ("PNAME", "PR", "MATCH", "MATCH_STATUS"):
            if f in existing_fc_fields or f in ("MATCH", "MATCH_STATUS"):
                poly_fields.append(f)
        if has_prior:
            poly_fields += ["PRIOR_PNAME", "PRIOR_PR", "PRIOR_KEY"]
        if has_prior_name_key:
            poly_fields.append("PRIOR_NAME_KEY")
        if has_prior_fips_diff:
            poly_fields.append("PRIOR_FIPS_DIFFERS")
        if has_mismatch:
            poly_fields.append("PNAME_PR_MISMATCH")
        if has_source:
            poly_fields.append("MATCH_SOURCE")

        poly_by_key = defaultdict(list)
        all_polys = []
        with arcpy.da.SearchCursor(work_fc, poly_fields) as cur:
            for row in cur:
                d = dict(zip(poly_fields, row))
                k = d.get("MATCH", "") or ""
                poly_by_key[k].append(d)
                all_polys.append(d)

        existing_tbl_fields = {f.name for f in arcpy.ListFields(work_tbl)}
        has_tbl_hint = "HINT_POLY_OIDS" in existing_tbl_fields
        res_fields = ["STA", "FIPS", "CNAME", "PNAME", "VF_PNAME",
                      "MATCH", "MATCH_STATUS", "SPLIT_COUNT"] + \
                     result_fields_upper
        if has_tbl_hint:
            res_fields.append("HINT_POLY_OIDS")
        res_rows = []
        with arcpy.da.SearchCursor(work_tbl, res_fields) as cur:
            for row in cur:
                res_rows.append(dict(zip(res_fields, row)))

        base_cols = [
            "MATCH_STATUS", "STA", "FIPS", "CNAME", "MATCH",
            "RESULT_PNAME", "RESULT_VF_PNAME",
            "POLY_COUNT", "POLY_OIDS", "POLY_PNAMES", "POLY_PRS",
            "SPLIT_COUNT",
        ]
        if has_prior:
            base_cols += ["POLY_PRIOR_PNAMES", "POLY_PRIOR_PRS", "POLY_PRIOR_KEYS"]
        if has_prior_name_key:
            base_cols += ["POLY_PRIOR_NAME_KEYS"]
        if has_prior_fips_diff:
            base_cols += ["POLY_PRIOR_FIPS_DIFFERS"]
        if has_source:
            base_cols += ["POLY_MATCH_SOURCES"]
        if has_mismatch:
            base_cols += ["POLY_PNAME_PR_MISMATCH"]
        if has_tbl_hint:
            base_cols += ["HINT_POLY_OIDS"]
        report_cols = base_cols + result_fields_upper

        def _poly_cell(polys, field, sep=" | "):
            vals = [str(p.get(field, "") or "") for p in polys]
            return sep.join(vals)

        report_rows = []
        keys_covered_by_results = set()

        for r in res_rows:
            k = r.get("MATCH", "") or ""
            polys = poly_by_key.get(k, []) if k else []
            keys_covered_by_results.add(k)
            row = {
                "MATCH_STATUS": r.get("MATCH_STATUS", ""),
                "STA": r.get("STA", ""),
                "FIPS": r.get("FIPS", ""),
                "CNAME": r.get("CNAME", ""),
                "MATCH": k,
                "RESULT_PNAME": r.get("PNAME", ""),
                "RESULT_VF_PNAME": r.get("VF_PNAME", ""),
                "POLY_COUNT": len(polys),
                "POLY_OIDS": ",".join(str(p["OID@"]) for p in polys),
                "POLY_PNAMES": _poly_cell(polys, "PNAME"),
                "POLY_PRS": _poly_cell(polys, "PR"),
                "SPLIT_COUNT": r.get("SPLIT_COUNT", ""),
            }
            if has_prior:
                row["POLY_PRIOR_PNAMES"] = _poly_cell(polys, "PRIOR_PNAME")
                row["POLY_PRIOR_PRS"] = _poly_cell(polys, "PRIOR_PR")
                row["POLY_PRIOR_KEYS"] = _poly_cell(polys, "PRIOR_KEY")
            if has_prior_name_key:
                row["POLY_PRIOR_NAME_KEYS"] = _poly_cell(polys, "PRIOR_NAME_KEY")
            if has_prior_fips_diff:
                row["POLY_PRIOR_FIPS_DIFFERS"] = _poly_cell(polys, "PRIOR_FIPS_DIFFERS")
            if has_source:
                row["POLY_MATCH_SOURCES"] = _poly_cell(polys, "MATCH_SOURCE")
            if has_mismatch:
                row["POLY_PNAME_PR_MISMATCH"] = _poly_cell(
                    polys, "PNAME_PR_MISMATCH"
                )
            if has_tbl_hint:
                row["HINT_POLY_OIDS"] = r.get("HINT_POLY_OIDS", "") or ""
            for c in result_fields_upper:
                row[c] = r.get(c, 0)
            report_rows.append(row)

        for p in all_polys:
            k = p.get("MATCH", "") or ""
            if k in keys_covered_by_results:
                continue
            row = {
                "MATCH_STATUS": p.get("MATCH_STATUS", "") or "ORPHAN_POLYGON",
                "STA": "",
                "FIPS": p.get("FIPS", ""),
                "CNAME": p.get("CNAME", ""),
                "MATCH": k,
                "RESULT_PNAME": "",
                "RESULT_VF_PNAME": "",
                "POLY_COUNT": 1,
                "POLY_OIDS": str(p["OID@"]),
                "POLY_PNAMES": str(p.get("PNAME", "") or ""),
                "POLY_PRS": str(p.get("PR", "") or ""),
                "SPLIT_COUNT": "",
            }
            if has_prior:
                row["POLY_PRIOR_PNAMES"] = str(p.get("PRIOR_PNAME", "") or "")
                row["POLY_PRIOR_PRS"] = str(p.get("PRIOR_PR", "") or "")
                row["POLY_PRIOR_KEYS"] = str(p.get("PRIOR_KEY", "") or "")
            if has_prior_name_key:
                row["POLY_PRIOR_NAME_KEYS"] = str(p.get("PRIOR_NAME_KEY", "") or "")
            if has_prior_fips_diff:
                row["POLY_PRIOR_FIPS_DIFFERS"] = str(p.get("PRIOR_FIPS_DIFFERS", "") or "")
            if has_source:
                row["POLY_MATCH_SOURCES"] = str(p.get("MATCH_SOURCE", "") or "")
            if has_mismatch:
                row["POLY_PNAME_PR_MISMATCH"] = str(
                    p.get("PNAME_PR_MISMATCH", "") or ""
                )
            if has_tbl_hint:
                row["HINT_POLY_OIDS"] = ""
            for c in result_fields_upper:
                row[c] = 0
            report_rows.append(row)

        status_order = {
            "MATCHED": 0,
            "CONFLICT_CROSSFIELD": 1,
            "CONFLICT_DUP_POLY": 2,
            "CONFLICT_DUP_RESULT": 3,
            "CONFLICT_AMBIGUOUS": 4,
            "ORPHAN_RESULT": 5,
            "ORPHAN_POLYGON": 6,
        }
        report_rows.sort(key=lambda r: (
            str(r.get("FIPS", "")),
            status_order.get(r.get("MATCH_STATUS", ""), 9),
            str(r.get("MATCH", "")),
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
                    in_field="MATCH",
                    join_table=tbl_obj,
                    join_field="MATCH",
                    join_type="KEEP_ALL",
                )
            except Exception as e:
                arcpy.AddWarning(
                    f"AddJoin failed ({e}). Layers are in the map; create the "
                    "join manually on MATCH."
                )

        # Definition query shows every row in a county that has at least one
        # non-MATCHED record, so you can see problem precincts in context.
        if fc_layer is not None:
            try:
                fc_layer.definitionQuery = (
                    f"{fc_name}.COUNTY_HAS_ISSUES = 1"
                )
            except Exception:
                try:
                    fc_layer.definitionQuery = "COUNTY_HAS_ISSUES = 1"
                except Exception:
                    pass
        if tbl_obj is not None:
            try:
                tbl_obj.definitionQuery = "COUNTY_HAS_ISSUES = 1"
            except Exception:
                pass

        try:
            active_map.addDataFromPath(str(report_path))
        except Exception as e:
            arcpy.AddWarning(f"Could not auto-add match report to map: {e}")
