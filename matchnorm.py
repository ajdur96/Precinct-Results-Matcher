"""matchnorm.py -- arcpy-free normalizers and bipartite matcher for
Precinct-Results-Matcher.

The main `PrecinctMatching.pyt` ArcGIS Pro toolbox imports from here so
the precinct-match-review skill (which runs outside Pro) can re-use the
same canonical name normalization, variant generation, classification,
and max-cardinality bipartite matcher without pinning to a commit hash.

Standard library only -- no arcpy, no pandas, no numpy. This keeps the
skill portable.
"""

from __future__ import annotations

import re
from collections import defaultdict


# ---------- constants ----------

MATCH_KEY_SEPARATOR = "-"
MATCH_KEY_LEN = 150
RISKY_SOURCE_SUFFIXES = ("_nosubp", "_firstseg")
_PRIMARY_SOURCE_LABELS = frozenset({"pname", "pr", "vf_pname", "tname"})

# Prior-election PR codes starting with "9999" are placeholder / unknown
# identifiers shared across unrelated places and must not be used to key
# a PRIOR_* field. Hard-coded list rather than a regex so grep finds it.
_PRIOR_PLACEHOLDER_PREFIXES = ("9999",)

# Race letter -> deliverable prefix. '@' (Special House) can't be in a
# column name directly so we skip it; users that need it add a race-code
# prefix without touching the rest.
RACE_PREFIXES = {
    "p": "PRES",
    "s": "SEN",
    "w": "SPSEN",
    "h": "HOUSE",
    "g": "GOV",
}


# ---------- generic helpers ----------

def _is_nan(x):
    return isinstance(x, float) and x != x


def _is_blank(x):
    if x is None or _is_nan(x):
        return True
    return str(x).strip() == ""


def fips5(v) -> str:
    """Zero-padded 5-digit county FIPS."""
    if _is_blank(v):
        return ""
    s = str(v).strip()
    try:
        return f"{int(float(s)):05d}"
    except (TypeError, ValueError):
        return s


# ---------- name normalization ----------

# Several states prefix result PNAMEs with the precinct code:
#   AK: "01-600 KETCHIKAN NO. 1"  (district-dash-precinct)
#   AZ Apache:   "02 ALPINE"       (precinct number alone)
#   AZ Coconino: "01 - FLAGSTAFF 1" (number, space, dash, space, name)
# Strip the prefix before normalization so the result name lines up
# with the polygon's bare PNAME ("Ketchikan No. 1 Precinct", "Alpine",
# "Flagstaff 1"). The three alternatives (dash-digit, space-dash, bare
# digits) are tried in order; a real precinct name never starts with
# any of them because legitimate numeric segments appear WITHIN the
# name ("LEWISTON 1-1", "100TH STREET"), not as a leading group
# followed by a word boundary.
_RESULT_CODE_PREFIX_RE = re.compile(
    r"^(?:\d{1,4}-\d{1,4}|\d{1,4}\s*-|\d{1,4})\s+"
)

# Trailing parenthetical annotations that aren't part of the precinct
# name: "(part)" (AK polygons split across multiple boroughs) and
# "(NNN)" (AZ Gila polygons that bake the PR into the PNAME, e.g.
# "GLOBE #1 (100)"). Never legitimately part of a precinct identity.
_POLYGON_ANNOTATION_RE = re.compile(
    r"\s*\(\s*(?:PART|\d+)\s*\)\s*$", re.IGNORECASE
)


def norm_pname(s) -> str:
    """Canonical precinct-name form: upper, stripped, '/' -> '-', each
    dash segment zero-padded to 2 digits if numeric. A leading
    DD(D)-NNN(N) precinct-code prefix (AK result convention) is
    stripped first, and a trailing "(part)" cartography annotation is
    removed; a real precinct name carries neither, so the strips are
    safe for all states."""
    if _is_blank(s):
        return ""
    s = str(s).strip().strip("'")
    s = _RESULT_CODE_PREFIX_RE.sub("", s).strip()
    s = _POLYGON_ANNOTATION_RE.sub("", s).strip()
    s = s.upper().replace("/", "-")
    if not s:
        return ""
    return "-".join(p.zfill(2) if p.isdigit() else p for p in s.split("-"))


def extract_result_code_prefix(s):
    """Return the precinct-code prefix a result PNAME carries, as a
    raw PR-style string, or "" when the name has no such prefix.
    Examples: "01-600 KETCHIKAN NO. 1" -> "01-600"; "02 ALPINE" ->
    "02"; "01 - FLAGSTAFF 1" -> "01"; "LEWISTON 1-1" -> "".

    Used by the toolbox to emit a PR candidate from result rows whose
    polygons distinguish within-county precincts by PR alone (AZ
    Coconino: 16 polygons all named "FLAGSTAFF", distinguished only
    by PR = 1..16, paired with result PNAMEs "01 - FLAGSTAFF 1" ..
    "16 - FLAGSTAFF 16")."""
    if _is_blank(s):
        return ""
    raw = str(s).strip().strip("'")
    m = _RESULT_CODE_PREFIX_RE.match(raw)
    if not m:
        return ""
    prefix = m.group(0).rstrip()
    # Trim a lone trailing hyphen the "NN -" alternative leaves behind.
    return prefix.rstrip("-").strip()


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
    # AK: polygons carry a " PRECINCT" suffix that result names don't
    # (results already stripped the code prefix we handle above).
    re.compile(r"\s+PRECINCT$"),
]


def strip_ballot_suffix(s: str) -> str:
    """Strip a trailing '-XX' where XX is two uppercase letters.
    Call AFTER norm_pname."""
    return _BALLOT_SUFFIX_RE.sub("", s)


def _clean_variant(n: str) -> str:
    """Produce the `_clean` alt variant key from an already-norm'd name:
    remove internal apostrophes, replace periods with spaces (so "ST."
    and "ST. " and "ST.GEORGE" all parse the same way), collapse runs
    of whitespace within each dash segment, and expand a leading two-
    letter "ST " to "SAINT " ONLY as the first word of a segment with
    at least two words. A lone or trailing "ST" is left alone (usually
    STREET). Returns "" if the result equals the input."""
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


# Collapse "NO. N", "NO N", and "#N" ordinal suffixes to just " N" so
# "GLOBE #1" matches "GLOBE NO. 1" (AZ Gila's polygon file uses "#",
# the result file uses "NO. "). Applied as a variant, not in
# norm_pname, so the base identity form is preserved.
_NO_HASH_NUM_RE = re.compile(r"\s+(?:NO\.?|#)\s*(\d+)")


def _shortnum_variant(n: str) -> str:
    """Return a variant with "NO. N" / "NO N" / "#N" ordinals reduced
    to just " N". "" when the result equals the input."""
    if not n:
        return ""
    v = _NO_HASH_NUM_RE.sub(r" \1", n)
    return v if v != n else ""


def name_variants(raw, source_label, enable_aggressive=False):
    """Return a list of (normalized_variant, variant_source_label)
    tuples for a raw precinct / town name. See PrecinctMatching.pyt
    docstring for the full tier description."""
    if _is_blank(raw):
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

    # Collapse "NO. N" / "NO N" / "#N" ordinal suffixes to " N". Apply
    # to both the base and the _clean forms since one side's "NO. 1"
    # (periods intact) and the other's "#1" both need to normalize to
    # the same shortnum key for a match to land.
    for src in (n, cleaned) if cleaned else (n,):
        short = _shortnum_variant(src)
        if short and short not in seen:
            out.append((short, f"{source_label}_shortnum"))
            seen.add(short)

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


def base_key(fips_v, raw) -> str:
    """Normalized-and-stripped match key used for dissolve / matching.
    Format: '{fips5}-{normalized_name}' (e.g. '16003-NEW MEADOWS')."""
    f = fips5(fips_v)
    n = strip_ballot_suffix(norm_pname(raw))
    if not f or not n:
        return ""
    return f"{f}{MATCH_KEY_SEPARATOR}{n}"


# ---------- composite host helpers ----------

def composite_tail_segments(name):
    """Normalized TAIL segments of a composite name: every dash-
    separated segment after the first, in canonical and _nosuffix /
    _clean forms. The head is excluded because the primary auto-match
    already fires there."""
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
    """Normalized lookup variants for a polygon's own PNAME. Includes
    the whole name + its _nosuffix / _clean variants, and if the name
    is a composite, every segment with the same variants."""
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


# ---------- prior-hint helpers ----------

_PAREN_RE = re.compile(r"\s*\([^)]*\)")


def _is_prior_placeholder(raw) -> bool:
    if raw is None:
        return False
    s = str(raw).strip()
    if not s:
        return False
    return any(s.startswith(p) for p in _PRIOR_PLACEHOLDER_PREFIXES)


def _clean_prior_pname(raw) -> str:
    """Strip parentheticals and trailing sub-precinct suffixes from a
    prior-election PNAME before building PRIOR_NAME_KEY."""
    if _is_blank(raw):
        return ""
    s = str(raw)
    s = _PAREN_RE.sub("", s).strip()
    s = _SUBPRECINCT_SUFFIX_RE.sub("", s).strip()
    return s


# ---------- classification ----------

def classify_status(key, poly_count, res_count):
    """Map (polygon-count, result-count) under a MATCH key to a status."""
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
    shared keys. See PrecinctMatching.pyt for the full description."""
    base = classify_status(key, poly_count, res_count)
    if base == "CONFLICT_DUP_POLY" and poly_dissolve and res_count >= 1:
        return "MATCHED_MERGED"
    if base == "CONFLICT_DUP_RESULT" and res_aggregate and poly_count >= 1:
        return "MATCHED_MERGED"
    if base == "CONFLICT_AMBIGUOUS" and poly_dissolve and res_aggregate:
        return "MATCHED_MERGED"
    return base


def is_clean_status(status):
    """A status that should NOT trip COUNTY_HAS_ISSUES."""
    return status in ("MATCHED", "MATCHED_MERGED")


# ---------- race detection ----------

def detect_races(result_cols, election):
    """Inspect detected result columns and figure out which races are
    represented. Returns {race_letter: {'all': [...], 'rv': col,
    'dv': col, 'prefix': PRES/SEN/...}}."""
    elec_up = election.upper()
    yy_match = re.match(r"^G(\d{2})$", elec_up)
    if not yy_match:
        return {}
    yy = yy_match.group(1)

    races = {}
    for col in result_cols:
        c = col.lower()
        m = re.match(rf"^g{yy}([a-z@])_([a-z0-9]+)v$", c)
        if not m:
            continue
        race_letter = m.group(1)
        party_suffix = m.group(2) + "v"
        race = races.setdefault(race_letter, {"all": [], "rv": None, "dv": None,
                                              "prefix": RACE_PREFIXES.get(race_letter)})
        race["all"].append(col)
        if party_suffix == "rv":
            race["rv"] = col
        elif party_suffix == "dv":
            race["dv"] = col
    return races


def race_summary_columns(races):
    """Given the detect_races dict, return a list of (TOTAL_name,
    MARGIN_name, all_result_cols, rv_col, dv_col)."""
    out = []
    for info in races.values():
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


def race_margin_from_cols(result_cols):
    """Map race MARGIN_col -> (TOTAL_col, RV_col, DV_col). Infers the
    election year from column prefixes."""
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


# ---------- bipartite matching ----------

def _edge_strength(poly_src, csv_src):
    """Rank an edge between a polygon candidate and a result candidate.
    Higher wins in augmenting-path order."""
    poly_primary = poly_src in _PRIMARY_SOURCE_LABELS
    csv_primary = csv_src in _PRIMARY_SOURCE_LABELS
    if poly_primary and csv_primary:
        if poly_src == csv_src or {poly_src, csv_src} == {"pname", "tname"}:
            return 10
        return 8
    if poly_primary or csv_primary:
        return 5
    return 2


def _is_risky_source(src_label):
    return any(src_label.endswith(s) for s in RISKY_SOURCE_SUFFIXES)


def max_bipartite_match_weighted(poly_rows, agg_rows, log=None):
    """Max-cardinality bipartite match between polygons and aggregated
    result rows.

    poly_rows: list of dicts, each with keys 'oid', 'candidates' (list
        of (key, source_label) tuples), 'fallback_key'.
    agg_rows:  iterable of (idx, mapping) where mapping has 'CANDIDATES'
        (list of (key, source_label)) and 'MATCH' (string fallback key).
        Pass `list(agg_df.iterrows())` when driving from pandas.
    log: optional callable(str) for status messages (arcpy.AddMessage
        when driven by the Pro toolbox, print for CLI testing, or None
        to suppress).

    Returns (poly_key, res_key, match_pairs, poly_source, res_source).
    """
    agg_rows = list(agg_rows)  # may be iterated twice
    csv_by_key = defaultdict(list)
    for idx, row in agg_rows:
        for k, src in (row.get("CANDIDATES") or []):
            if k:
                csv_by_key[k].append((idx, src))

    # Safety: drop risky stripped-variant edges shared by multiple polys.
    poly_risky_users = defaultdict(set)
    for p in poly_rows:
        for k, src in (p.get("candidates") or []):
            if _is_risky_source(src):
                poly_risky_users[k].add(p["oid"])
    dangerous_keys = {k for k, oids in poly_risky_users.items() if len(oids) > 1}
    dropped_edges = 0
    if dangerous_keys:
        for p in poly_rows:
            kept = []
            for k, src in (p.get("candidates") or []):
                if k in dangerous_keys and _is_risky_source(src):
                    dropped_edges += 1
                    continue
                kept.append((k, src))
            p["candidates"] = kept

    poly_adj = {}
    for p in poly_rows:
        oid = p["oid"]
        neighbors = {}
        for poly_k, poly_src in (p.get("candidates") or []):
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

    # --- Strength improvement pass ---
    edge_info = {}
    for oid, edges in poly_adj.items():
        for (agg_idx, strength, key_used, poly_src, csv_src) in edges:
            edge_info[(oid, agg_idx)] = (strength, key_used, poly_src, csv_src)
    res_adj_sorted = defaultdict(list)
    for oid, edges in poly_adj.items():
        for (agg_idx, strength, key_used, poly_src, csv_src) in edges:
            res_adj_sorted[agg_idx].append((strength, oid, key_used, poly_src, csv_src))
    for lst in res_adj_sorted.values():
        lst.sort(key=lambda t: -t[0])

    def _add_swap_tag(src):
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

        # Op 2: steal via unmatched polygon
        for agg_idx in list(match_c2p.keys()):
            curr_oid = match_c2p[agg_idx]
            curr_s = edge_info[(curr_oid, agg_idx)][0]
            for (cand_s, cand_oid, cand_key, cand_ps, cand_cs) in res_adj_sorted[agg_idx]:
                if cand_s <= curr_s:
                    break
                if cand_oid == curr_oid or cand_oid in match_p2c:
                    continue
                match_p2c[cand_oid] = (
                    agg_idx, cand_key,
                    _add_swap_tag(cand_ps), _add_swap_tag(cand_cs),
                )
                match_c2p[agg_idx] = cand_oid
                del match_p2c[curr_oid]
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
    for idx, row in agg_rows:
        if idx in match_c2p:
            info = match_p2c[match_c2p[idx]]
            res_key[idx] = info[1]
            res_source[idx] = info[3]
        else:
            res_key[idx] = row["MATCH"]
            res_source[idx] = ""

    simple_pairs = {oid: info[0] for oid, info in match_p2c.items()}
    if dropped_edges and log:
        log(
            f"Safety: dropped {dropped_edges} risky stripped-variant edge(s) "
            f"shared by multiple polygons."
        )
    if (swap_pair_count or swap_steal_count) and log:
        log(
            f"Strength improvement pass: {swap_pair_count} pair-swap(s), "
            f"{swap_steal_count} stronger-edge steal(s). "
            f"Affected rows carry '+swap' in MATCH_SOURCE."
        )
    return poly_key, res_key, simple_pairs, poly_source, res_source
