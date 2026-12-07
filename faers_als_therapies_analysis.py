"""Live FDA FAERS pharmacovigilance, exact two-sided Fisher DDI audit (BH-FDR multiplicity
adjusted), FDA-standard caseid/caseversion/DELETE deduplication, drug-entry-level vs.
report-level indication attribution, duration audit, and full-text untruncated 2026 FDA
prescribing information audit (NLM DailyMed official SPL XML) for all 3 FDA-approved ALS
therapies (tofersen, edaravone, riluzole).

Primary FAERS Data Source:
  Official FDA FAERS Quarterly Data Extracts (fis.fda.gov/content/Exports/faers_ascii_*.zip),
  contemporary 39-quarter ALS therapeutic era (2017Q1-2026Q3, spanning 100% of FDA-approved
  postmarketing history for both tofersen [2023-2026] and edaravone [2017-2026] alongside
  contemporary riluzole), with official FDA DELETE-list removal and caseid/caseversion/fda_dt
  deduplication. Also implements and unit-tests (8 assertions) the strict OpenFDA REST API
  fetch_json / faers_count / paginate_all_cases_lite contract (used when api.fda.gov quota
  is available).

Exports:
  - faers_als_results.csv
  - faers_als_ddi_results.csv
  - fda_als_labels_2026.csv
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import math
import re
import statistics
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple
from unittest.mock import patch

import numpy as np
import requests
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
QDE_CACHE = CACHE_DIR / "qde_quarters"
LABEL_CACHE = CACHE_DIR / "dailymed_spl"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
QDE_CACHE.mkdir(parents=True, exist_ok=True)
LABEL_CACHE.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
QDE_INDEX_URL = "https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html"
START_YEAR = 2017  # Contemporary 39-quarter ALS therapeutic era (2017Q1-2026Q3)
END_YEAR = 2026
END_QUARTER = 3
EXPECTED_QUARTERS = [
    f"{y}Q{q}"
    for y in range(START_YEAR, END_YEAR + 1)
    for q in range(1, 5)
    if (y, q) <= (END_YEAR, END_QUARTER)
]
assert len(EXPECTED_QUARTERS) == 39, f"Expected 39 quarters, got {len(EXPECTED_QUARTERS)}"

# Strictly classify endpoints into Single_PT_Pure, Narrow_Multi_PT, and Broad_Composite
# NOTE: DYSPNOEA is strictly EXCLUDED from Broad_Hypersensitivity because ALS respiratory
# muscle weakness heavily confounds DYSPNOEA in ALS cohorts (previously 52.7%-81.2% of cases
# and 85.7%-100% of fatalities).
PROCEDURAL_SURV_PTS = {
    "POST LUMBAR PUNCTURE SYNDROME",
    "CSF PROTEIN INCREASED",
}
INTRINSIC_CNS_INFLAM_ICP_PTS = {
    "MYELITIS",
    "MYELITIS TRANSVERSE",
    "RADICULITIS",
    "POLYRADICULONEUROPATHY",
    "RADICULOPATHY",
    "PAPILLOEDEMA",
    "INTRACRANIAL PRESSURE INCREASED",
    "MENINGITIS ASEPTIC",
    "MENINGITIS",
    "ARACHNOIDITIS",
}
CSF_PLEOCYTOSIS_PTS = {
    "CSF WHITE BLOOD CELL COUNT INCREASED",
    "PLEOCYTOSIS",
}

AE_ENDPOINTS = [
    ("Single_PT_Myelitis", "Single_PT_Pure", ["MYELITIS"]),
    ("Single_PT_Radiculitis", "Single_PT_Pure", ["RADICULITIS"]),
    ("Single_PT_Radiculopathy", "Single_PT_Pure", ["RADICULOPATHY"]),
    ("Single_PT_Papilloedema", "Single_PT_Pure", ["PAPILLOEDEMA"]),
    ("Narrow_Papilloedema_ICP", "Narrow_Multi_PT", ["PAPILLOEDEMA", "INTRACRANIAL PRESSURE INCREASED"]),
    ("Single_PT_Meningitis_Aseptic", "Single_PT_Pure", ["MENINGITIS ASEPTIC"]),
    ("Single_PT_CSF_Protein_Increased", "Single_PT_Pure", ["CSF PROTEIN INCREASED"]),
    ("Single_PT_Post_LP_Syndrome", "Single_PT_Pure", ["POST LUMBAR PUNCTURE SYNDROME"]),
    ("Narrow_Intrinsic_CNS_Inflam_ICP", "Narrow_Multi_PT", sorted(INTRINSIC_CNS_INFLAM_ICP_PTS)),
    ("Broad_Composite_Neuro_Inflam_CSF", "Broad_Composite", sorted(
        INTRINSIC_CNS_INFLAM_ICP_PTS | CSF_PLEOCYTOSIS_PTS | PROCEDURAL_SURV_PTS
    )),
    ("Narrow_Anaphylaxis_3PT", "Narrow_Multi_PT", [
        "ANAPHYLACTIC REACTION",
        "ANAPHYLACTIC SHOCK",
        "ANAPHYLACTOID REACTION",
    ]),
    ("Broad_Hypersensitivity", "Broad_Composite", [
        "ANAPHYLACTIC REACTION",
        "ANAPHYLACTIC SHOCK",
        "ANAPHYLACTOID REACTION",
        "HYPERSENSITIVITY",
        "DRUG HYPERSENSITIVITY",
        "ANGIOEDEMA",
        "URTICARIA",
        "RASH",
        "BRONCHOSPASM",
    ]),
    ("Broad_AKI_Renal", "Broad_Composite", [
        "ACUTE KIDNEY INJURY",
        "RENAL FAILURE",
        "RENAL IMPAIRMENT",
        "BLOOD CREATININE INCREASED",
        "NEPHRITIS",
        "TUBULOINTERSTITIAL NEPHRITIS",
    ]),
    ("Broad_DILI_Hepatotoxicity", "Broad_Composite", [
        "DRUG-INDUCED LIVER INJURY",
        "HEPATOTOXICITY",
        "HEPATIC FAILURE",
        "HEPATIC FUNCTION ABNORMAL",
        "HEPATITIS",
        "HEPATITIS ACUTE",
        "HEPATOCELLULAR INJURY",
        "CHOLESTATIC LIVER INJURY",
        "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED",
        "TRANSAMINASES INCREASED",
        "LIVER FUNCTION TEST INCREASED",
        "LIVER FUNCTION TEST ABNORMAL",
        "HYPERBILIRUBINAEMIA",
        "JAUNDICE",
    ]),
    ("Narrow_Neutropenia_Agranulocytosis", "Narrow_Multi_PT", [
        "NEUTROPENIA",
        "AGRANULOCYTOSIS",
        "FEBRILE NEUTROPENIA",
        "NEUTROPHIL COUNT DECREASED",
        "GRANULOCYTOPENIA",
    ]),
    ("Broad_ILD_Pneumonitis", "Broad_Composite", [
        "INTERSTITIAL LUNG DISEASE",
        "PNEUMONITIS",
        "PULMONARY FIBROSIS",
        "HYPERSENSITIVITY PNEUMONITIS",
        "LUNG INFILTRATION",
        "ORGANISING PNEUMONIA",
    ]),
]

AE_MAP = {eid: (ecls, set(pts)) for eid, ecls, pts in AE_ENDPOINTS}
PT_TO_BITMASK: Dict[str, int] = defaultdict(int)
for _bit_i, (_eid, _ecls, _pts) in enumerate(AE_ENDPOINTS):
    for _pt in _pts:
        PT_TO_BITMASK[_pt] |= (1 << _bit_i)

# Auditable active-ingredient (prod_ai) + brand/product (drugname) exposure dictionaries
def _compile_terms(terms: List[str]) -> re.Pattern:
    return re.compile(r"(?<![a-z0-9])(" + "|".join(re.escape(t) for t in terms) + r")(?![a-z0-9])", re.IGNORECASE)

TOFERSEN_RE = _compile_terms(["tofersen", "qalsody", "biib067"])
EDARAVONE_RE = _compile_terms(["edaravone", "radicava", "radicut"])
RILUZOLE_RE = _compile_terms(["riluzole", "rilutek", "tiglutik", "exservan", "teglutik"])

# Comprehensive Section 7.1 labeled strong/moderate CYP1A2 inhibitors (ALL 9 labeled agents:
# ciprofloxacin, enoxacin, fluvoxamine, methoxsalen, mexiletine, oral contraceptives,
# thiabendazole, vemurafenib, zileuton) plus clinical CYP1A2 inhibitors amiodarone & cimetidine;
# excluding documented non-systemic routes/products via is_systemic_cyp1a2_entry() (ophthalmic
# Ciloxan/ocular drops, topical/dermal, intrauterine IUDs, and extracorporeal UVADEX; blank/unknown routes retained).
CYP1A2_RE = _compile_terms([
    "ciprofloxacin", "cipro",
    "fluvoxamine", "luvox", "faverin",
    "enoxacin", "penetrex",
    "methoxsalen", "oxsoralen",
    "mexiletine", "mexitil",
    "thiabendazole", "mintezol",
    "vemurafenib", "zelboraf",
    "zileuton", "zyflo",
    "amiodarone", "cordarone", "pacerone", "nexterone",
    "cimetidine", "tagamet",
    # Oral contraceptives (Section 7.1)
    "ethinyl estradiol", "ethinylestradiol", "mestranol",
    "zovia", "sprintec", "tri-sprintec", "ovcon", "estarylla",
    "norethindrone", "norgestimate", "levonorgestrel", "drospirenone",
    "desogestrel", "ethynodiol", "yasmin", "yaz", "junel", "microgestin",
    "lo loestrin", "loestrin", "ortho tri-cyclen", "apri", "aviane",
    "alesse", "nordette", "seasonique", "oral contraceptive",
])
NON_SYSTEMIC_ROUTE_TOKENS = (
    "OPHTHALMIC", "OCULAR", "CONJUNCTIV", "INTRAVITREAL",
    "TOPICAL", "CUTANEOUS", "DERMAL", "TRANSDERMAL",
    "OTIC", "AURICULAR", "EAR", "NASAL", "INHALATION",
    "INTRAUTERINE", "VAGINAL", "EXTRACORPOREAL",
)
NON_SYSTEMIC_BRAND_RE = _compile_terms([
    "ciloxan", "ciprodex", "cipro hc", "cetraxal",
    "mirena", "kyleena", "skyla", "liletta", "nuvaring", "xulane", "uvadex",
])

DRUG_REGEXES = {
    "tofersen": TOFERSEN_RE,
    "edaravone": EDARAVONE_RE,
    "riluzole": RILUZOLE_RE,
}

ALS_INDI_EXACT = "AMYOTROPHIC LATERAL SCLEROSIS"

# ==============================================================================
# PART A: STRICT OPENFDA API CONTRACT & 8-ASSERTION UNIT SELF-TEST
# ==============================================================================
_COUNTS_CACHE: Dict[str, int] = {}


def _is_strict_int(val) -> bool:
    """Return True strictly for non-boolean integers (rejecting Python bool subclass of int)."""
    return isinstance(val, int) and not isinstance(val, bool)


def fetch_json(url: str, retries: int = 5, require_meta: bool = True) -> dict:
    """Strict OpenFDA JSON fetcher with schema validation.

    - Treats ONLY explicit HTTP 404 with JSON error.code == 'NOT_FOUND' and exact
      error.message in {'No matches found', 'No matches found!'} as a zero-match count result.
    - Rejects HTTP 200 payloads missing required schema keys ('meta' dict and 'results' list).
    - Raises RuntimeError on ENDPOINT_NOT_FOUND, unexpected 404 bodies, HTTP 403/5xx/429
      after retries, schema errors, or network failures.
    """
    last_err: Optional[Exception] = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "ALS-SOD1-ADORE-Tofersen-Audit/1.0"})
            with urllib.request.urlopen(req, timeout=45) as r:
                payload = json.loads(r.read().decode("utf-8"))
            if not isinstance(payload, dict):
                raise RuntimeError(f"OpenFDA payload is not a JSON object for {url}")
            if require_meta and (not isinstance(payload.get("meta"), dict) or len(payload["meta"]) == 0):
                raise RuntimeError(f"OpenFDA HTTP 200 payload missing/empty 'meta' dict for {url}: {str(payload)[:200]}")
            if not isinstance(payload.get("results"), list):
                raise RuntimeError(f"OpenFDA HTTP 200 payload missing 'results' list for {url}: {str(payload)[:200]}")
            return payload
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = ""
                try:
                    body = e.read().decode("utf-8", errors="replace")
                except Exception:
                    pass
                err_code = ""
                err_msg = ""
                try:
                    eb = json.loads(body)
                    err_obj = eb.get("error", {}) if isinstance(eb, dict) else {}
                    err_code = str(err_obj.get("code") or "")
                    err_msg = str(err_obj.get("message") or "").strip()
                except Exception:
                    pass
                if err_code == "NOT_FOUND" and err_msg in ("No matches found!", "No matches found"):
                    return {"meta": {"results": {"total": 0}}, "results": []}
                raise RuntimeError(
                    f"Unexpected OpenFDA HTTP 404 (code={err_code!r}, msg={err_msg!r}) for {url}: {body[:200]}"
                )
            if e.code == 429:
                time.sleep(2.0 * (attempt + 1))
                last_err = e
                continue
            last_err = e
            time.sleep(0.8 * (attempt + 1))
        except RuntimeError:
            raise
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"OpenFDA request failed after {retries} attempts for {url}: {last_err}")


def faers_count(search_q: str, use_cache: bool = True) -> int:
    """Query OpenFDA exact report total; raise RuntimeError if meta.results.total is missing, bool, or <0."""
    if use_cache and search_q in _COUNTS_CACHE:
        cached = _COUNTS_CACHE[search_q]
        if not _is_strict_int(cached) or cached < 0:
            raise RuntimeError(f"Corrupt cached count for {search_q}: {cached!r}")
        return int(cached)
    url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url, require_meta=True)
    meta_res = d.get("meta", {}).get("results") if isinstance(d, dict) else None
    total = meta_res.get("total") if isinstance(meta_res, dict) else None
    if not _is_strict_int(total) or total < 0:
        raise RuntimeError(f"Invalid OpenFDA count response (missing/non-int meta.results.total) for {url}: {str(d)[:200]}")
    val = int(total)
    if use_cache:
        _COUNTS_CACHE[search_q] = val
    return val


def paginate_all_cases_lite(drug_name: str, generic_q: str, use_cache: bool = True, limit: int = 100) -> List[dict]:
    """Strict OpenFDA paginator validating every page's schema, exact expected page length
    (rejecting silent short pages), stable meta.results.total (rejecting shifting totals),
    unique non-empty safetyreportid (rejecting duplicate IDs across pages), and final count."""
    total = faers_count(generic_q, use_cache=use_cache)
    lite_recs = []
    seen_ids: Set[str] = set()
    for skip in range(0, total, limit):
        expected_n = min(limit, total - skip)
        url = f"{API_EVENT}?search={urllib.parse.quote(generic_q)}&limit={limit}&skip={skip}"
        d = fetch_json(url, require_meta=True)
        meta_res = d.get("meta", {}).get("results")
        page_total = meta_res.get("total") if isinstance(meta_res, dict) else None
        if not _is_strict_int(page_total) or page_total != total:
            raise RuntimeError(f"Schema/shifting total mismatch during pagination at skip={skip} for {drug_name}: {page_total} != {total}")
        page_results = d["results"]
        if len(page_results) != expected_n:
            raise RuntimeError(
                f"Short/mismatched OpenFDA page at skip={skip} for {drug_name}: expected {expected_n}, got {len(page_results)}"
            )
        for rec in page_results:
            sid = rec.get("safetyreportid") if isinstance(rec, dict) else None
            if not sid:
                raise RuntimeError(f"Malformed OpenFDA case record missing safetyreportid at skip={skip}")
            if sid in seen_ids:
                raise RuntimeError(f"Duplicate OpenFDA safetyreportid {sid!r} encountered during pagination for {drug_name} at skip={skip}")
            seen_ids.add(str(sid))
            lite_recs.append(rec)
    if len(lite_recs) != total:
        raise RuntimeError(f"Accumulated case count mismatch for {drug_name}: got {len(lite_recs)}, expected {total}")
    return lite_recs


def run_openfda_harmonization_audit() -> dict:
    """Execute and log live OpenFDA generic_name vs medicinalproduct ALS harmonization drop-off queries."""
    audit_fp = CACHE_DIR / "openfda_harmonization_audit.json"
    queries = [
        ("tofersen_generic_als",  'patient.drug.openfda.generic_name:"tofersen" AND patient.drug.drugindication:"AMYOTROPHIC LATERAL SCLEROSIS"'),
        ("tofersen_medprod_als",  '(patient.drug.medicinalproduct:"TOFERSEN" OR patient.drug.medicinalproduct:"QALSODY") AND patient.drug.drugindication:"AMYOTROPHIC LATERAL SCLEROSIS"'),
        ("edaravone_generic_als", 'patient.drug.openfda.generic_name:"edaravone" AND patient.drug.drugindication:"AMYOTROPHIC LATERAL SCLEROSIS"'),
        ("edaravone_medprod_als", '(patient.drug.medicinalproduct:"EDARAVONE" OR patient.drug.medicinalproduct:"RADICAVA" OR patient.drug.medicinalproduct:"RADICUT") AND patient.drug.drugindication:"AMYOTROPHIC LATERAL SCLEROSIS"'),
        ("riluzole_generic_als",  'patient.drug.openfda.generic_name:"riluzole" AND patient.drug.drugindication:"AMYOTROPHIC LATERAL SCLEROSIS"'),
        ("riluzole_medprod_als",  '(patient.drug.medicinalproduct:"RILUZOLE" OR patient.drug.medicinalproduct:"RILUTEK" OR patient.drug.medicinalproduct:"TIGLUTIK" OR patient.drug.medicinalproduct:"EXSERVAN" OR patient.drug.medicinalproduct:"TEGLUTIK") AND patient.drug.drugindication:"AMYOTROPHIC LATERAL SCLEROSIS"'),
    ]
    try:
        out = {
            "queried_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "source": API_EVENT,
            "queries": {},
        }
        for key, q in queries:
            cnt = faers_count(q, use_cache=False)
            out["queries"][key] = {"query": q, "total": cnt}
            time.sleep(0.25)
        for drug in ("tofersen", "edaravone", "riluzole"):
            g = out["queries"][f"{drug}_generic_als"]["total"]
            m = out["queries"][f"{drug}_medprod_als"]["total"]
            out[f"{drug}_dropoff_pct"] = round(100.0 * (1.0 - g / m), 1) if m > 0 else 0.0
        audit_fp.write_text(json.dumps(out, indent=2), encoding="utf-8")
        return out
    except Exception as e:
        if audit_fp.exists():
            cached = json.loads(audit_fp.read_text(encoding="utf-8"))
            cached["fallback_note"] = f"Used cached audit after live query error: {e}"
            return cached
        raise


def test_fetch_json_error_handling() -> bool:
    """11-assertion callable unit self-test verifying strict OpenFDA fetch_json / faers_count / paginator contract."""

    def _http_err(code: int, body_dict: dict):
        raw = json.dumps(body_dict).encode("utf-8")
        return urllib.error.HTTPError("https://api.fda.gov/test", code, "ERR", {}, io.BytesIO(raw))

    class _FakeResp:
        def __init__(self, body_bytes: bytes):
            self._b = body_bytes
        def read(self):
            return self._b
        def __enter__(self):
            return self
        def __exit__(self, *a):
            return False

    # 1. Exact NOT_FOUND + "No matches found!" maps to total == 0
    with patch("urllib.request.urlopen", side_effect=_http_err(404, {"error": {"code": "NOT_FOUND", "message": "No matches found!"}})):
        res = fetch_json("https://api.fda.gov/drug/event.json?search=test", retries=1)
        assert res["meta"]["results"]["total"] == 0, "1: Expected total == 0 for valid NOT_FOUND"

    # 2. Non-exact NOT_FOUND message containing substring must raise
    with patch("urllib.request.urlopen", side_effect=_http_err(404, {"error": {"code": "NOT_FOUND", "message": "No matches found for bad syntax"}})):
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/event.json?search=bad", retries=1)
        except RuntimeError:
            raised = True
        assert raised, "2: Expected RuntimeError for non-exact NOT_FOUND message"

    # 3. ENDPOINT_NOT_FOUND raises
    with patch("urllib.request.urlopen", side_effect=_http_err(404, {"error": {"code": "ENDPOINT_NOT_FOUND", "message": "Invalid endpoint"}})):
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/bad.json", retries=1)
        except RuntimeError:
            raised = True
        assert raised, "3: Expected RuntimeError for ENDPOINT_NOT_FOUND"

    # 4. HTTP 500 raises
    with patch("urllib.request.urlopen", side_effect=_http_err(500, {"error": {"code": "SERVER_ERROR", "message": "Internal error"}})):
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/event.json?search=test", retries=1)
        except RuntimeError:
            raised = True
        assert raised, "4: Expected RuntimeError for HTTP 500"

    # 5. Schema-incomplete HTTP 200 (missing meta) raises
    with patch("urllib.request.urlopen", return_value=_FakeResp(b'{"results": []}')):
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/event.json?search=test", retries=1)
        except RuntimeError:
            raised = True
        assert raised, "5: Expected RuntimeError for schema-incomplete HTTP 200 missing meta"

    # 6. Missing meta.results.total raises in faers_count
    with patch("urllib.request.urlopen", return_value=_FakeResp(b'{"meta": {}, "results": []}')):
        raised = False
        try:
            faers_count("__selftest_missing_total__", use_cache=False)
        except RuntimeError:
            raised = True
        assert raised, "6: Expected RuntimeError when meta.results.total is absent"

    # 7. Boolean meta.results.total (JSON true) must be rejected
    with patch("urllib.request.urlopen", return_value=_FakeResp(b'{"meta": {"results": {"total": true}}, "results": []}')):
        raised = False
        try:
            faers_count("__selftest_bool_total__", use_cache=False)
        except RuntimeError:
            raised = True
        assert raised, "7: Expected RuntimeError when meta.results.total is boolean true"

    # 8. Simulated short page in paginate_all_cases_lite must raise RuntimeError
    short_page_payload = json.dumps({
        "meta": {"results": {"total": 150}},
        "results": [{"safetyreportid": f"FAKE{i}", "patient": {"drug": [], "reaction": []}} for i in range(50)],
    }).encode("utf-8")
    count_payload = json.dumps({"meta": {"results": {"total": 150}}, "results": [{}]}).encode("utf-8")
    with patch("urllib.request.urlopen", side_effect=[_FakeResp(count_payload), _FakeResp(short_page_payload)]):
        raised = False
        try:
            paginate_all_cases_lite("__selftest_short__", 'patient.drug.openfda.generic_name:"fake"', use_cache=False, limit=100)
        except RuntimeError:
            raised = True
        assert raised, "8: Expected RuntimeError on simulated short page in paginate_all_cases_lite"

    # 9. Empty meta dict {"meta": {}, "results": []} must be rejected directly by fetch_json
    with patch("urllib.request.urlopen", return_value=_FakeResp(b'{"meta": {}, "results": []}')):
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/event.json?search=test", retries=1, require_meta=True)
        except RuntimeError:
            raised = True
        assert raised, "9: Expected RuntimeError for empty meta dict in fetch_json"

    # 10. Shifting meta.results.total during pagination (e.g., 2 -> 3) must raise RuntimeError
    cnt2 = json.dumps({"meta": {"results": {"total": 2}}, "results": [{}]}).encode("utf-8")
    shift_page = json.dumps({
        "meta": {"results": {"total": 3}},
        "results": [{"safetyreportid": "ID1"}, {"safetyreportid": "ID2"}],
    }).encode("utf-8")
    with patch("urllib.request.urlopen", side_effect=[_FakeResp(cnt2), _FakeResp(shift_page)]):
        raised = False
        try:
            paginate_all_cases_lite("__selftest_shift__", 'patient.drug.openfda.generic_name:"fake"', use_cache=False, limit=100)
        except RuntimeError:
            raised = True
        assert raised, "10: Expected RuntimeError on shifting meta.results.total during pagination"

    # 11. Duplicate safetyreportid across pages must raise RuntimeError
    p1 = json.dumps({"meta": {"results": {"total": 2}}, "results": [{"safetyreportid": "DUP1"}]}).encode("utf-8")
    p2 = json.dumps({"meta": {"results": {"total": 2}}, "results": [{"safetyreportid": "DUP1"}]}).encode("utf-8")
    with patch("urllib.request.urlopen", side_effect=[_FakeResp(cnt2), _FakeResp(p1), _FakeResp(p2)]):
        raised = False
        try:
            paginate_all_cases_lite("__selftest_dup__", 'patient.drug.openfda.generic_name:"fake"', use_cache=False, limit=1)
        except RuntimeError:
            raised = True
        assert raised, "11: Expected RuntimeError on duplicate safetyreportid during pagination"

    return True


# ==============================================================================
# PART B: OFFICIAL FDA FAERS QUARTERLY DATA EXTRACT (QDE 2017Q1-2026Q3) PIPELINE
# ==============================================================================
def list_qde_quarter_urls() -> List[Tuple[str, str]]:
    """Fetch official FDA FAERS QDE zip URLs directly from fis.fda.gov index, enforcing exact 39-quarter bounds (2017Q1-2026Q3)."""
    idx_cache = CACHE_DIR / "qde_urls.json"
    if idx_cache.exists():
        pairs = json.loads(idx_cache.read_text(encoding="utf-8"))
    else:
        r = requests.get(QDE_INDEX_URL, timeout=30)
        r.raise_for_status()
        raw_urls = sorted(set(re.findall(r'https://fis\.fda\.gov/content/Exports/faers_ascii_\d{4}[qQ]\d\.zip', r.text)))
        pairs = []
        for u in raw_urls:
            m = re.search(r'(\d{4})[qQ](\d)', u)
            if m:
                qtag = f"{m.group(1)}Q{m.group(2)}"
                pairs.append((qtag, u))
        pairs.sort(key=lambda x: x[0])
        idx_cache.write_text(json.dumps(pairs, indent=2), encoding="utf-8")
    url_by_q = {qt: u for qt, u in pairs}
    missing = [qt for qt in EXPECTED_QUARTERS if qt not in url_by_q]
    if missing:
        raise RuntimeError(f"Missing expected FAERS QDE quarters in index: {missing}")
    return [(qt, url_by_q[qt]) for qt in EXPECTED_QUARTERS]


def _find_zip_member(zf: zipfile.ZipFile, prefix: str) -> Optional[str]:
    pref_l = prefix.lower()
    for name in zf.namelist():
        base = Path(name).name.lower()
        if base.startswith(pref_l) and base.endswith(".txt") and "__macosx" not in name.lower():
            return name
    return None


def _find_all_delete_members(zf: zipfile.ZipFile) -> List[str]:
    """Return ALL .txt files in a FAERS QDE zip whose filename contains 'delete' (case-insensitive),
    capturing DELETE*.txt, ADR19Q1DeletedCases.txt, AllDeletedCases.txt, 21Q3DeletedCases.txt, etc."""
    out = []
    for name in zf.namelist():
        base = Path(name).name.lower()
        if "delete" in base and base.endswith(".txt") and "__macosx" not in name.lower():
            out.append(name)
    return sorted(out)


def _iter_dollar_rows(zf: zipfile.ZipFile, member: str):
    with zf.open(member, "r") as fh:
        text_fh = io.TextIOWrapper(fh, encoding="latin-1", errors="replace")
        hdr_line = text_fh.readline()
        if not hdr_line:
            return
        cols = [c.strip().lower() for c in hdr_line.rstrip("\r\n").split("$")]
        idx = {c: i for i, c in enumerate(cols)}
        yield idx
        for line in text_fh:
            if not line.strip():
                continue
            yield line.rstrip("\r\n").split("$")


def _safe_col(parts: List[str], idx: Dict[str, int], col: str) -> str:
    i = idx.get(col)
    if i is None or i >= len(parts):
        return ""
    return parts[i].strip()


def process_single_quarter(qtag: str, url: str) -> str:
    """Download one official FDA FAERS QDE zip, extract compact deduplicable global/ALS/drug
    records into .cache/faers/qde_quarters/, and free the raw zip bytes immediately."""
    done_flag = QDE_CACHE / f"{qtag}.v2.done"
    bg_fp = QDE_CACHE / f"{qtag}_bg_v2.tsv.gz"
    cases_fp = QDE_CACHE / f"{qtag}_als_cases_v2.json.gz"
    del_fp = QDE_CACHE / f"{qtag}_deleted_v2.txt"
    if done_flag.exists() and bg_fp.exists() and cases_fp.exists() and del_fp.exists():
        return f"{qtag}: cached"

    last_err = None
    zip_bytes = None
    for attempt in range(4):
        try:
            r = requests.get(url, timeout=180)
            r.raise_for_status()
            zip_bytes = r.content
            break
        except Exception as e:
            last_err = e
            time.sleep(3.0 * (attempt + 1))
    if zip_bytes is None:
        raise RuntimeError(f"Failed downloading {qtag} ({url}): {last_err}")

    with zipfile.ZipFile(io.BytesIO(zip_bytes)) as zf:
        # 1. DELETED caseids: ingest ALL .txt files matching 'delete' case-insensitively
        # (captures DELETE*.txt, ADR19Q1DeletedCases.txt, AllDeletedCases.txt, 21Q3DeletedCases.txt, etc.)
        deleted_ids: Set[str] = set()
        del_members = _find_all_delete_members(zf)
        for del_mem in del_members:
            with zf.open(del_mem, "r") as fh:
                for raw in fh:
                    s = raw.decode("latin-1", errors="replace").strip()
                    if s.isdigit():
                        deleted_ids.add(s)

        # 2. DEMO: primaryid -> (caseid, casever, fda_dt, event_dt, occr_country, sex, age, age_cod, mfr_num)
        demo_mem = _find_zip_member(zf, "demo")
        assert demo_mem is not None, f"Missing DEMO in {qtag}"
        demo_meta: Dict[str, Tuple[str, str, str, str, str, str, str, str]] = {}
        it = _iter_dollar_rows(zf, demo_mem)
        idx = next(it)
        for p in it:
            pid = _safe_col(p, idx, "primaryid")
            if not pid:
                continue
            demo_meta[pid] = (
                _safe_col(p, idx, "caseid"),
                _safe_col(p, idx, "caseversion"),
                _safe_col(p, idx, "fda_dt"),
                _safe_col(p, idx, "event_dt"),
                _safe_col(p, idx, "occr_country") or _safe_col(p, idx, "reporter_country"),
                _safe_col(p, idx, "sex"),
                _safe_col(p, idx, "age"),
                _safe_col(p, idx, "age_cod"),
            )

        # 3. REAC: build AE endpoint bitmask for EVERY primaryid, plus collect all PTs for retained cases later
        reac_mem = _find_zip_member(zf, "reac")
        assert reac_mem is not None, f"Missing REAC in {qtag}"
        ae_masks: Dict[str, int] = defaultdict(int)
        it = _iter_dollar_rows(zf, reac_mem)
        idx = next(it)
        for p in it:
            pid = _safe_col(p, idx, "primaryid")
            pt = _safe_col(p, idx, "pt").upper()
            bm = PT_TO_BITMASK.get(pt)
            if bm:
                ae_masks[pid] |= bm

        # 4. INDI: identify ALL primaryids with ALS indication & map (pid, drug_seq) -> indi_pt
        indi_mem = _find_zip_member(zf, "indi")
        assert indi_mem is not None, f"Missing INDI in {qtag}"
        als_pids: Set[str] = set()
        als_drug_seqs: Dict[str, Set[str]] = defaultdict(set)
        it = _iter_dollar_rows(zf, indi_mem)
        idx = next(it)
        for p in it:
            indi = _safe_col(p, idx, "indi_pt").upper()
            if indi == ALS_INDI_EXACT:
                pid = _safe_col(p, idx, "primaryid")
                dseq = _safe_col(p, idx, "indi_drug_seq")
                if pid:
                    als_pids.add(pid)
                    if dseq:
                        als_drug_seqs[pid].add(dseq)

        # 5. DRUG (Pass 1): identify EVERY primaryid mentioning tofersen, edaravone, or riluzole
        drug_mem = _find_zip_member(zf, "drug")
        assert drug_mem is not None, f"Missing DRUG in {qtag}"
        target_pids: Set[str] = set(als_pids)
        it = _iter_dollar_rows(zf, drug_mem)
        idx = next(it)
        for p in it:
            pai = _safe_col(p, idx, "prod_ai")
            dnm = _safe_col(p, idx, "drugname")
            blob = f"{pai} {dnm}"
            if TOFERSEN_RE.search(blob) or EDARAVONE_RE.search(blob) or RILUZOLE_RE.search(blob):
                pid = _safe_col(p, idx, "primaryid")
                if pid:
                    target_pids.add(pid)

        # 6. Collect full structured details ONLY for target_pids (all ALS + tofersen/edaravone/riluzole cases)
        case_drugs: Dict[str, List[dict]] = defaultdict(list)
        it = _iter_dollar_rows(zf, drug_mem)
        idx = next(it)
        for p in it:
            pid = _safe_col(p, idx, "primaryid")
            if pid not in target_pids:
                continue
            dseq = _safe_col(p, idx, "drug_seq")
            case_drugs[pid].append({
                "q": dseq,
                "r": _safe_col(p, idx, "role_cod").upper(),
                "a": _safe_col(p, idx, "prod_ai"),
                "n": _safe_col(p, idx, "drugname"),
                "rt": _safe_col(p, idx, "route").upper(),
                "als_i": dseq in als_drug_seqs.get(pid, ()),
                "s": "",
                "e": "",
                "nt": 0,
            })

        # Link THER dates (start_dt, end_dt) via (pid, dsg_drug_seq) for target_pids WITHOUT silent overwriting:
        # Aggregate repeated therapy intervals per (pid, dsg_drug_seq) by keeping EARLIEST valid start_dt
        # and LATEST valid end_dt (preferring full 8-digit YYYYMMDD dates when available).
        ther_mem = _find_zip_member(zf, "ther")
        if ther_mem:
            ther_starts: Dict[Tuple[str, str], List[str]] = defaultdict(list)
            ther_ends: Dict[Tuple[str, str], List[str]] = defaultdict(list)
            ther_counts: Counter = Counter()
            it = _iter_dollar_rows(zf, ther_mem)
            idx = next(it)
            for p in it:
                pid = _safe_col(p, idx, "primaryid")
                if pid not in target_pids:
                    continue
                dseq = _safe_col(p, idx, "dsg_drug_seq")
                sdt = _safe_col(p, idx, "start_dt")
                edt = _safe_col(p, idx, "end_dt")
                if dseq and (sdt or edt):
                    k = (pid, dseq)
                    ther_counts[k] += 1
                    if sdt:
                        ther_starts[k].append(sdt)
                    if edt:
                        ther_ends[k].append(edt)
            for pid, dlist in case_drugs.items():
                for dr in dlist:
                    k = (pid, dr["q"])
                    if k in ther_counts:
                        ss = ther_starts.get(k, [])
                        es = ther_ends.get(k, [])
                        s8 = sorted(x for x in ss if len(x) == 8 and x.isdigit())
                        e8 = sorted(x for x in es if len(x) == 8 and x.isdigit())
                        dr["s"] = s8[0] if s8 else (sorted(ss)[0] if ss else "")
                        dr["e"] = e8[-1] if e8 else (sorted(es)[-1] if es else "")
                        dr["nt"] = int(ther_counts[k])

        # Link full REAC PT list for target_pids
        case_rxns: Dict[str, Set[str]] = defaultdict(set)
        it = _iter_dollar_rows(zf, reac_mem)
        idx = next(it)
        for p in it:
            pid = _safe_col(p, idx, "primaryid")
            if pid in target_pids:
                pt = _safe_col(p, idx, "pt").upper()
                if pt:
                    case_rxns[pid].add(pt)

        # Link OUTC fatal flag ('DE') for target_pids
        fatal_pids: Set[str] = set()
        outc_mem = _find_zip_member(zf, "outc")
        if outc_mem:
            it = _iter_dollar_rows(zf, outc_mem)
            idx = next(it)
            for p in it:
                pid = _safe_col(p, idx, "primaryid")
                if pid in target_pids and _safe_col(p, idx, "outc_cod").upper() == "DE":
                    fatal_pids.add(pid)

    # Write compact per-quarter outputs
    del_fp.write_text("\n".join(sorted(deleted_ids)), encoding="utf-8")

    with gzip.open(bg_fp, "wt", encoding="utf-8") as f_bg:
        for pid, dm in demo_meta.items():
            cid, cver, fdt = dm[0], dm[1], dm[2]
            bm = ae_masks.get(pid, 0)
            is_als = 1 if pid in als_pids else 0
            f_bg.write(f"{cid}\t{pid}\t{cver}\t{fdt}\t{bm}\t{is_als}\n")

    als_cases_out = []
    for pid in target_pids:
        dm = demo_meta.get(pid)
        if not dm:
            continue
        cid, cver, fdt, edt, cc, sex, age, age_cod = dm
        als_cases_out.append({
            "cid": cid,
            "pid": pid,
            "ver": cver,
            "fdt": fdt,
            "edt": edt,
            "cc": cc,
            "sex": sex,
            "age": age,
            "ac": age_cod,
            "f": pid in fatal_pids,
            "als_rep": pid in als_pids,
            "x": sorted(case_rxns.get(pid, ())),
            "d": case_drugs.get(pid, []),
        })
    with gzip.open(cases_fp, "wt", encoding="utf-8") as f_c:
        json.dump(als_cases_out, f_c)

    done_flag.write_text("ok", encoding="utf-8")
    return f"{qtag}: demo={len(demo_meta):,}, target_cases={len(als_cases_out):,}, deleted={len(deleted_ids):,}"


def _int_or_zero(s: str) -> int:
    s = (s or "").strip()
    return int(s) if s.isdigit() else 0


def parse_fda_date(s: str) -> Optional[datetime]:
    s = (s or "").strip()
    if len(s) == 8 and s.isdigit():
        try:
            return datetime.strptime(s, "%Y%m%d")
        except ValueError:
            return None
    return None


def stats_2x2(a: int, n_drug: int, n_ae: int, n_tot: int):
    b = max(0, n_drug - a)
    c = max(0, n_ae - a)
    d = max(0, n_tot - a - b - c)
    pct = 100.0 * a / n_drug if n_drug else 0.0
    if a == 0:
        return pct, None, None, None, None, None
    if b == 0 or c == 0 or d == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    prr = (a / n_drug) / (c / (c + d)) if (n_drug and (c + d) and c > 0) else None
    e_val = (n_drug * n_ae) / n_tot if n_tot else 0.0
    ic = math.log2((a + 0.5) / (e_val + 0.5))
    ic025 = ic - 3.3 * (a + 0.5) ** (-0.5) - 2.0 * (a + 0.5) ** (-1.5)
    return pct, ror, lo, hi, prr, ic025


def fisher_or_ci(a: int, b: int, c: int, d: int):
    _, p_val = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    n1 = a + b
    n0 = c + d
    r1 = a / n1 if n1 else 0.0
    r0 = c / n0 if n0 else 0.0
    pr = (r1 / r0) if r0 > 0 else None
    # Strictly export None ('NA') for OR and 95% CI whenever a == 0 or c == 0 (never Haldane-inflated zero-event ORs!)
    if a == 0 or c == 0 or b == 0 or d == 0:
        return r1 * 100.0, r0 * 100.0, None, None, None, pr, float(p_val)
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    or_val = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(or_val) - 1.96 * se)
    hi = math.exp(math.log(or_val) + 1.96 * se)
    return r1 * 100.0, r0 * 100.0, or_val, lo, hi, pr, float(p_val)


def entry_matches(dr: dict, pat: re.Pattern) -> bool:
    return bool(pat.search(dr.get("a", "")) or pat.search(dr.get("n", "")))


def is_systemic_cyp1a2_entry(dr: dict) -> bool:
    """Match Section 7.1 + clinical CYP1A2 inhibitors while excluding documented non-systemic routes/products (ophthalmic/topical/IUD); blank/unknown route entries are retained."""
    blob = f"{dr.get('a', '')} {dr.get('n', '')}"
    if not CYP1A2_RE.search(blob):
        return False
    if NON_SYSTEMIC_BRAND_RE.search(blob):
        return False
    rt = (dr.get("rt") or "").upper()
    if rt and any(tok in rt for tok in NON_SYSTEMIC_ROUTE_TOKENS):
        return False
    return True


def rec_has_systemic_cyp1a2(rec: dict) -> bool:
    return any(is_systemic_cyp1a2_entry(dr) for dr in rec.get("d", []))


def rec_has_drug(rec: dict, pat: re.Pattern) -> bool:
    return any(entry_matches(dr, pat) for dr in rec.get("d", []))


def rec_is_suspect(rec: dict, pat: re.Pattern) -> bool:
    return any(entry_matches(dr, pat) and dr.get("r") in ("PS", "SS") for dr in rec.get("d", []))


def rec_has_als_drug_entry(rec: dict, pat: re.Pattern) -> bool:
    return any(entry_matches(dr, pat) and dr.get("als_i") for dr in rec.get("d", []))


def compute_duration_days(recs: List[dict], pat: re.Pattern) -> Tuple[Optional[float], Optional[float], Optional[float], int]:
    """Compute median & IQR of earliest-start to latest-stop (or to fda_dt if stop missing) therapy duration in days.
    Strictly labeled therapy duration (NEVER 'time-to-onset' or event latency)."""
    durs = []
    for rec in recs:
        dt_r = parse_fda_date(rec.get("fdt", ""))
        starts_valid = []
        ends_valid = []
        for dr in rec.get("d", []):
            if not entry_matches(dr, pat):
                continue
            dt_s = parse_fda_date(dr.get("s", ""))
            if dt_s is not None:
                starts_valid.append(dt_s)
            dt_e = parse_fda_date(dr.get("e", ""))
            if dt_e is not None:
                ends_valid.append(dt_e)
        if not starts_valid:
            continue
        dt_start = min(starts_valid)
        dt_end = max(ends_valid) if ends_valid else dt_r
        if dt_end is None:
            continue
        delta = (dt_end - dt_start).days
        if 0 <= delta <= 3650:
            durs.append(delta)
    if not durs:
        return None, None, None, 0
    durs.sort()
    med = float(np.median(durs))
    q1 = float(np.percentile(durs, 25))
    q3 = float(np.percentile(durs, 75))
    return med, q1, q3, len(durs)


# ==============================================================================
# PART C: FULL-TEXT UNTRUNCATED 2026 FDA LABEL AUDIT (NLM DAILYMED SPL XML)
# ==============================================================================
def audit_fda_labels_2026() -> List[dict]:
    """Download and parse official untruncated 2026 FDA Prescribing Information SPL XML
    directly from NLM DailyMed with exact Section/Table/Footnote locators and CFR citations."""
    label_specs = [
        ("QALSODY (tofersen)",       "81356b45-1cb7-4eef-88ea-e44cc18b47c5", "Biogen Inc."),
        ("RADICAVA ORS (edaravone)", "0ce2c1c4-2a40-485c-b7cb-96a9b85d9d11", "Shionogi Inc."),
        ("RILUZOLE (tablet)",        "ccead445-970c-46a1-9532-2848cc2aa3b6", "Florida Pharmaceutical Products, LLC"),
        ("TIGLUTIK (riluzole susp)", "75d68f19-4208-109e-e053-2991aa0ac857", "EDW PHARMA, INC"),
        ("Teglutik (sparse SPL)",    "0f2b5cfc-a23d-699a-e063-6394a90a67d1", "EDW PHARMA, INC"),
    ]
    ns = {"hl7": "urn:hl7-org:v3"}
    rows = []
    for label_name, set_id, mfr_fallback in label_specs:
        fp = LABEL_CACHE / f"{set_id}.xml"
        if not fp.exists():
            r = requests.get(f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{set_id}.xml", timeout=30)
            r.raise_for_status()
            fp.write_bytes(r.content)
        root = ET.fromstring(fp.read_bytes())
        eff_el = root.find("hl7:effectiveTime", ns)
        eff = eff_el.attrib.get("value", "") if eff_el is not None else ""
        org_el = root.find(".//hl7:author//hl7:representedOrganization/hl7:name", ns)
        mfr = " ".join("".join(org_el.itertext()).split()) if org_el is not None else mfr_fallback

        sec_by_loinc: Dict[str, str] = {}
        for sec in root.findall(".//hl7:component/hl7:structuredBody/hl7:component/hl7:section", ns):
            c_el = sec.find("hl7:code", ns)
            code = c_el.attrib.get("code", "") if c_el is not None else ""
            txt = " ".join("".join(sec.itertext()).split())
            if code:
                sec_by_loinc[code] = (sec_by_loinc.get(code, "") + " " + txt).strip()

        has_boxed = bool(sec_by_loinc.get("34066-1"))
        ind_txt = sec_by_loinc.get("34067-9", "")
        warn_txt = sec_by_loinc.get("43685-7", "") or sec_by_loinc.get("34071-1", "")
        ar_txt = sec_by_loinc.get("34084-4", "")
        ddi_txt = sec_by_loinc.get("34073-7", "")
        cp_txt = sec_by_loinc.get("34090-1", "")
        cs_txt = sec_by_loinc.get("34092-7", "")

        def extract_complete_sentences(text: str, keywords: List[str], max_sents: int = 8) -> str:
            if not text:
                return "ABSENT_IN_SPL"
            sents = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9\(])", text)
            hits = []
            for s in sents:
                sl = s.lower()
                if any(k in sl for k in keywords) and len(s) >= 20:
                    hits.append(s.strip())
                    if len(hits) >= max_sents:
                        break
            return " ".join(hits) if hits else (sents[0].strip() if sents else "")

        if "tofersen" in label_name.lower():
            locators = "§1 Indications; §5.1 Myelitis/Radiculitis; §5.2 Papilledema/Elevated ICP; §5.3 Aseptic Meningitis; §6.1 Table 1 (incl. CSF WBC/pleocytosis footnote); §12.2 Pharmacodynamics (geometric mean ratio 34% CSF SOD1 wording); §14 Table 2 (Biomarker & ANCOVA Notes 1-3); §7 omitted per 21 CFR 201.56(d)(4)"
            cfr = "No Boxed Warning (21 CFR 201.57(c)(1)); Warnings §5 (21 CFR 201.57(c)(6)); Clinical Pharmacology §12 (21 CFR 201.57(c)(13)); §7 Drug Interactions omitted as inapplicable (21 CFR 201.56(d)(4), 201.57(c)(8))"
            key_ind = extract_complete_sentences(ind_txt, ["sod1", "accelerated", "neurofilament"], 6)
            key_warn = extract_complete_sentences(warn_txt, ["myelitis", "radiculitis", "papilledema", "aseptic meningitis", "csf", "intracranial pressure"], 10)
            key_ar_cs = (
                "§6.1 Table 1: " + extract_complete_sentences(ar_txt, ["pleocytosis", "csf white blood cell", "csf protein", "table 1"], 5)
                + " | §12.2 PD: " + extract_complete_sentences(cp_txt, ["geometric mean", "35%", "34%", "sod1"], 4)
                + " | §14 Table 2: " + extract_complete_sentences(cs_txt, ["table 2", "note 3", "geometric mean", "nfl"], 5)
            )
            key_ddi = extract_complete_sentences(cp_txt, ["cyp", "transporter", "interaction", "elimination", "half-life", "csf", "in vitro"], 6)
        elif "edaravone" in label_name.lower():
            locators = "§1 Indications; §5.1 Hypersensitivity Reactions; §5.2 Sulfite Allergic Reactions; §6.1 Table 2 (incl. pooled-trials footnote); §12.3 Pharmacokinetics (57% oral bioavailability 105 mg oral vs 60 mg IV, 4.5-9 h t1/2, UGT/sulfate metabolism); §7 omitted per 21 CFR 201.56(d)(4)"
            cfr = "No Boxed Warning (21 CFR 201.57(c)(1)); Warnings §5 (21 CFR 201.57(c)(6)); Clinical Pharmacology §12 (21 CFR 201.57(c)(13)); §7 Drug Interactions omitted as inapplicable (21 CFR 201.56(d)(4), 201.57(c)(8))"
            key_ind = extract_complete_sentences(ind_txt, ["amyotrophic lateral sclerosis"], 4)
            key_warn = extract_complete_sentences(warn_txt, ["hypersensitivity", "anaphylaxis", "sulfite", "bisulfite"], 8)
            key_ar_cs = "§6.1: " + extract_complete_sentences(ar_txt, ["table", "contusion", "gait", "headache", "hypersensitivity"], 4)
            key_ddi = extract_complete_sentences(cp_txt, ["57%", "bioavailability", "half-life", "glucuronid", "sulfat", "ugt", "bcrp", "cyp"], 8)
        elif "sparse" in label_name.lower():
            locators = "Packaging-only SPL (no clinical prescribing sections §1-§14)"
            cfr = "Packaging-only SPL lacking Full Prescribing Information sections (21 CFR 201.56/201.57)"
            key_ind = "SPARSE_PACKAGING_SPL_NO_CLINICAL_SECTIONS"
            key_warn = "SPARSE_PACKAGING_SPL_NO_CLINICAL_SECTIONS"
            key_ar_cs = "SPARSE_PACKAGING_SPL_NO_CLINICAL_SECTIONS"
            key_ddi = "SPARSE_PACKAGING_SPL_NO_CLINICAL_SECTIONS"
        elif "tiglutik" in label_name.lower():
            locators = "§1 Indications; §5.1 Hepatic Injury; §5.2 Neutropenia; §5.3 Interstitial Lung Disease; §5.4 Pancreatitis; §6.1 Table 1 (tablet trials); §7.1 Strong/Moderate CYP1A2 Inhibitors (all 9 labeled agents); §7.2 CYP1A2 Inducers; §7.3 Hepatotoxic Drugs; §12.3 Table 2 (incl. tablet-vs-suspension PK footnote); §14 Bioavailability Bridging"
            cfr = "No Boxed Warning (21 CFR 201.57(c)(1)); Warnings §5.1-5.4 (21 CFR 201.57(c)(6)); Drug Interactions §7 (21 CFR 201.57(c)(8)); Clinical Pharmacology §12 (21 CFR 201.57(c)(13))"
            key_ind = extract_complete_sentences(ind_txt, ["amyotrophic lateral sclerosis"], 4)
            key_warn = extract_complete_sentences(warn_txt, ["hepatic", "alt", "neutropenia", "interstitial lung", "pneumonitis", "pancreatitis"], 10)
            key_ar_cs = (
                "§12.3 Table 2: " + extract_complete_sentences(cp_txt, ["table 2", "unless otherwise stated", "tablet", "suspension", "bioavailability", "60%"], 5)
                + " | §14: " + extract_complete_sentences(cs_txt, ["bioavailability", "tablets", "suspension"], 3)
            )
            key_ddi = extract_complete_sentences(ddi_txt, ["cyp1a2", "methoxsalen", "oral contraceptives", "thiabendazole", "zileuton", "hepatotoxic", "inducers"], 8)
        else:
            locators = "§1 Indications; §5.1 Hepatic Injury; §5.2 Neutropenia; §5.3 Interstitial Lung Disease; §6.1 Table 1; §7.1 Strong/Moderate CYP1A2 Inhibitors (all 9 labeled agents); §7.2 CYP1A2 Inducers; §7.3 Hepatotoxic Drugs; §12.3 Table 2 Pharmacokinetics"
            cfr = "No Boxed Warning (21 CFR 201.57(c)(1)); Warnings §5.1-5.3 (21 CFR 201.57(c)(6)); Drug Interactions §7 (21 CFR 201.57(c)(8)); Clinical Pharmacology §12 (21 CFR 201.57(c)(13))"
            key_ind = extract_complete_sentences(ind_txt, ["amyotrophic lateral sclerosis"], 4)
            key_warn = extract_complete_sentences(warn_txt, ["hepatic", "alt", "neutropenia", "interstitial lung", "pneumonitis"], 10)
            key_ar_cs = "§12.3 PK: " + extract_complete_sentences(cp_txt, ["cyp1a2", "bioavailability", "60%", "half-life", "glucuronid"], 5)
            key_ddi = extract_complete_sentences(ddi_txt, ["cyp1a2", "methoxsalen", "oral contraceptives", "thiabendazole", "zileuton", "hepatotoxic", "inducers"], 8)

        rows.append({
            "product_label": label_name,
            "set_id": set_id,
            "effective_time": eff,
            "manufacturer": mfr,
            "has_boxed_warning": str(has_boxed),
            "cfr_regulatory_basis": cfr,
            "section_table_footnote_locators": locators,
            "indications_untruncated_sentences": key_ind,
            "warnings_untruncated_sentences": key_warn,
            "ddi_pk_untruncated_sentences": key_ddi,
            "adverse_reactions_clinical_table_notes": key_ar_cs,
            "warnings_char_len": len(warn_txt),
            "adverse_reactions_char_len": len(ar_txt),
            "drug_interactions_char_len": len(ddi_txt),
            "clinical_pharmacology_char_len": len(cp_txt),
            "clinical_studies_char_len": len(cs_txt),
        })
        print(f"  Label {label_name:26s} | eff={eff} | boxed={has_boxed} | warn_len={len(warn_txt):,} | ddi_len={len(ddi_txt):,} | cp_len={len(cp_txt):,}")
    return rows


def main():
    print("=== Module 3: FDA FAERS QDE (2017Q1-2026Q3) Pharmacovigilance, Exact Fisher DDIs & 2026 FDA Labels ===")
    assert test_fetch_json_error_handling(), "Strict OpenFDA API unit self-test failed!"
    print("  [PASS] test_fetch_json_error_handling(): 11/11 strict OpenFDA API contract assertions passed.")

    # 0. Run and log live OpenFDA generic_name vs medicinalproduct harmonization drop-off audit
    openfda_audit = run_openfda_harmonization_audit()
    print(f"  [OpenFDA Live Harmonization Audit @ {openfda_audit.get('queried_utc')}]")
    for drug in ("tofersen", "edaravone", "riluzole"):
        g = openfda_audit["queries"][f"{drug}_generic_als"]["total"]
        m = openfda_audit["queries"][f"{drug}_medprod_als"]["total"]
        dp = openfda_audit[f"{drug}_dropoff_pct"]
        print(f"    {drug:10s} ALS: generic_name={g:,} vs medicinalproduct={m:,} (drop-off={dp:.1f}%)")

    # 1. Parallel download & compact extraction of all 39 official FDA FAERS quarters (2017Q1-2026Q3)
    q_urls = list_qde_quarter_urls()
    print(f"  Processing {len(q_urls)} official FDA FAERS quarters ({q_urls[0][0]} through {q_urls[-1][0]}) via fis.fda.gov...")
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(process_single_quarter, qt, u): qt for qt, u in q_urls}
        done_n = 0
        for fut in as_completed(futs):
            done_n += 1
            msg = fut.result()
            if done_n % 5 == 0 or done_n == len(q_urls) or "cached" not in msg:
                print(f"    [{done_n:2d}/{len(q_urls)}] {msg}")

    # 2. Global FDA-standard cross-quarter deduplication by caseid + comprehensive FDA DELETE-list removal
    print("  Performing FDA-standard global caseid deduplication & DELETE-list exclusion across all 39 quarters...")
    all_deleted: Set[str] = set()
    for qtag, _ in q_urls:
        dfp = QDE_CACHE / f"{qtag}_deleted_v2.txt"
        if dfp.exists():
            for line in dfp.read_text(encoding="utf-8").splitlines():
                if line.strip():
                    all_deleted.add(line.strip())
    print(f"  Total distinct FDA DELETE-listed caseids across all 39 quarter zips: {len(all_deleted):,}")

    # Track single globally latest surviving record per caseid: cid -> (fda_dt_int, casever_int, primaryid_int, ae_mask, is_als)
    latest_bg: Dict[str, Tuple[int, int, int, int, int]] = {}
    deleted_in_window: Set[str] = set()
    for qtag, _ in q_urls:
        bg_fp = QDE_CACHE / f"{qtag}_bg_v2.tsv.gz"
        with gzip.open(bg_fp, "rt", encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                cid = parts[0]
                if not cid:
                    continue
                if cid in all_deleted:
                    deleted_in_window.add(cid)
                    continue
                key = (_int_or_zero(parts[3]), _int_or_zero(parts[2]), _int_or_zero(parts[1]))
                prev = latest_bg.get(cid)
                if prev is None or key > prev[:3]:
                    latest_bg[cid] = (key[0], key[1], key[2], int(parts[4]), int(parts[5]))

    n_global_all = len(latest_bg)
    n_als_all = 0
    ae_bg_global = [0] * len(AE_ENDPOINTS)
    ae_bg_als = [0] * len(AE_ENDPOINTS)
    # Retain mapping cid -> globally winning surviving primaryid BEFORE freeing latest_bg!
    global_winning_pid: Dict[str, int] = {}
    for cid, (_, _, pid_int, bm, is_als) in latest_bg.items():
        global_winning_pid[cid] = pid_int
        if is_als:
            n_als_all += 1
        if bm:
            for bi in range(len(AE_ENDPOINTS)):
                if bm & (1 << bi):
                    ae_bg_global[bi] += 1
                    if is_als:
                        ae_bg_als[bi] += 1

    print(
        f"  DELETE accounting: {len(all_deleted):,} distinct listed DELETE caseids -> "
        f"{len(deleted_in_window):,} actually present in & removed from 2017Q1-2026Q3 DEMO"
    )
    print(f"  Deduplicated FDA FAERS (2017Q1-2026Q3): Global N={n_global_all:,} | Strictly ALS-indication N={n_als_all:,}")
    del latest_bg

    # 3. Retain target-drug / ALS records STRICTLY when their primaryid matches the globally latest surviving primaryid
    #    for that caseid (eliminating superseded versions whose latest version dropped the drug or ALS indication!).
    latest_cases: Dict[str, dict] = {}
    n_superseded_dropped = 0
    superseded_examples: List[str] = []
    for qtag, _ in q_urls:
        cfp = QDE_CACHE / f"{qtag}_als_cases_v2.json.gz"
        with gzip.open(cfp, "rt", encoding="utf-8") as fh:
            recs = json.load(fh)
        for rec in recs:
            cid = rec["cid"]
            if not cid or cid in all_deleted:
                continue
            win_pid = global_winning_pid.get(cid)
            if win_pid is None:
                continue
            if _int_or_zero(rec["pid"]) != win_pid:
                n_superseded_dropped += 1
                if len(superseded_examples) < 10:
                    superseded_examples.append(f"{cid}:{rec['pid']}->{win_pid}")
                continue
            latest_cases[cid] = rec
    del global_winning_pid

    all_target_cases = list(latest_cases.values())
    print(
        f"  Deduplicated detailed ALS/therapy corpus (globally-latest primaryid enforced): "
        f"{len(all_target_cases):,} unique FDA caseids (dropped {n_superseded_dropped:,} superseded target records; e.g. {superseded_examples[:5]})"
    )

    # Partition by drug (prod_ai + drugname) AND audit prod_ai-only coverage
    cases_by_drug: Dict[str, List[dict]] = {}
    for dname, pat in DRUG_REGEXES.items():
        matched = [r for r in all_target_cases if rec_has_drug(r, pat)]
        prod_ai_only = [r for r in matched if any(pat.search(dr.get("a", "")) for dr in r.get("d", []))]
        cases_by_drug[dname] = matched
        print(f"  {dname:10s}: deduplicated unique caseids={len(matched):,} (FDA prod_ai populated={len(prod_ai_only):,}, {100*len(prod_ai_only)/max(1,len(matched)):.1f}%)")

    ids_tof = {r["cid"] for r in cases_by_drug["tofersen"]}
    ids_eda = {r["cid"] for r in cases_by_drug["edaravone"]}
    ids_ril = {r["cid"] for r in cases_by_drug["riluzole"]}
    pooled_ids = ids_tof | ids_eda | ids_ril
    print(
        f"  Pooled 3-therapy deduplicated corpus: N={len(pooled_ids):,} unique caseids | "
        f"Shared ril+eda={len(ids_ril & ids_eda):,}, ril+tof={len(ids_ril & ids_tof):,}, "
        f"eda+tof={len(ids_eda & ids_tof):,}, all3={len(ids_ril & ids_eda & ids_tof):,}"
    )

    # 4. Compute faers_als_results.csv (Global + Strictly ALS-Stratified; All_Roles + Suspect [PS|SS];
    #    ReportLevel vs DrugEntry ALS attribution; duration medians/IQR; fatal shares)
    ae_bg_global_map = {AE_ENDPOINTS[i][0]: ae_bg_global[i] for i in range(len(AE_ENDPOINTS))}
    ae_bg_als_map = {AE_ENDPOINTS[i][0]: ae_bg_als[i] for i in range(len(AE_ENDPOINTS))}

    faers_rows = []
    for dname in ["tofersen", "edaravone", "riluzole"]:
        pat = DRUG_REGEXES[dname]
        recs_all = cases_by_drug[dname]
        recs_susp = [r for r in recs_all if rec_is_suspect(r, pat)]
        recs_als_rep = [r for r in recs_all if r["als_rep"]]
        recs_als_entry = [r for r in recs_all if rec_has_als_drug_entry(r, pat)]
        recs_als_rep_susp = [r for r in recs_als_rep if rec_is_suspect(r, pat)]
        recs_als_entry_susp = [r for r in recs_als_entry if rec_is_suspect(r, pat)]

        print(
            f"  Attribution {dname:10s}: Global={len(recs_all):,} (Suspect={len(recs_susp):,}) | "
            f"ALS report-level={len(recs_als_rep):,} (Suspect={len(recs_als_rep_susp):,}) | "
            f"ALS drug-entry-level={len(recs_als_entry):,} (Suspect={len(recs_als_entry_susp):,})"
        )

        strata = [
            ("Global_FAERS_2017Q1_2026Q3",   "All_Roles", "Global_All_Other_Reports",             recs_all,            n_global_all, ae_bg_global_map),
            ("Global_FAERS_2017Q1_2026Q3",   "Suspect",   "Global_All_Other_Reports",             recs_susp,           n_global_all, ae_bg_global_map),
            ("ALS_Stratified_ReportLevel",   "All_Roles", "ALS_All_Other_Reports_MutualMasking",  recs_als_rep,        n_als_all,    ae_bg_als_map),
            ("ALS_Stratified_ReportLevel",   "Suspect",   "ALS_All_Other_Reports_MutualMasking",  recs_als_rep_susp,   n_als_all,    ae_bg_als_map),
            ("ALS_Stratified_DrugEntry",     "Suspect",   "ALS_All_Other_Reports_MutualMasking",  recs_als_entry_susp, n_als_all,    ae_bg_als_map),
        ]

        for stratum, role_lbl, ref_pop, rlist, n_tot_bg, ae_bg_dict in strata:
            n_drug = len(rlist)
            n_fatal_drug = sum(1 for r in rlist if r["f"])
            fatal_pct_drug = 100.0 * n_fatal_drug / n_drug if n_drug else 0.0
            for eid, ecls, pts in AE_ENDPOINTS:
                pt_set = set(pts)
                hit_recs = [r for r in rlist if pt_set.intersection(r["x"])]
                a = len(hit_recs)
                n_ae = max(ae_bg_dict[eid], a)
                pct, ror, lo, hi, prr, ic025 = stats_2x2(a, n_drug, n_ae, n_tot_bg)
                n_hit_fatal = sum(1 for r in hit_recs if r["f"])
                hit_fatal_pct = 100.0 * n_hit_fatal / a if a else 0.0
                med_d, q1_d, q3_d, n_dated = compute_duration_days(hit_recs, pat)
                n_dup_comp = 0
                n_dup_day = 0
                n_dup_mon = 0
                n_dup_yr = 0
                for _r in hit_recs:
                    _starts = sorted({_dr["s"] for _dr in _r["d"] if entry_matches(_dr, pat) and _dr["s"]})
                    if _r["age"] and _r["sex"] and _starts:
                        n_dup_comp += 1
                        _s0 = re.sub(r"\D", "", _starts[0])
                        if len(_s0) >= 8:
                            n_dup_day += 1
                        elif len(_s0) == 6:
                            n_dup_mon += 1
                        elif len(_s0) == 4:
                            n_dup_yr += 1

                faers_rows.append({
                    "drug": dname,
                    "stratum": stratum,
                    "role": role_lbl,
                    "reference_population": ref_pop,
                    "endpoint_id": eid,
                    "endpoint_class": ecls,
                    "n_drug_cohort": n_drug,
                    "n_ae_cases": a,
                    "pct_of_drug": f"{pct:.2f}",
                    "n_bg_ae_total": n_ae,
                    "n_bg_cohort_total": n_tot_bg,
                    "ROR": f"{ror:.2f}" if ror is not None else "NA",
                    "ROR_95CI_lo": f"{lo:.2f}" if lo is not None else "NA",
                    "ROR_95CI_hi": f"{hi:.2f}" if hi is not None else "NA",
                    "PRR": f"{prr:.2f}" if prr is not None else "NA",
                    "IC025": f"{ic025:.2f}" if ic025 is not None else "NA",
                    "ae_fatal_n": n_hit_fatal,
                    "ae_fatal_pct": f"{hit_fatal_pct:.1f}" if a else "0.0",
                    "drug_cohort_fatal_pct": f"{fatal_pct_drug:.1f}",
                    "duration_median_days": f"{med_d:.1f}" if med_d is not None else "NA",
                    "duration_iqr_days": f"{q1_d:.0f}-{q3_d:.0f}" if q1_d is not None else "NA",
                    "duration_n_dated": f"{n_dated}/{a}",
                    "dup_screen_age_sex_start": f"{n_dup_comp}/{a}",
                    "dup_screen_start_precision": f"day={n_dup_day};month={n_dup_mon};year={n_dup_yr}",
                })

    fp_faers = BASE_DIR / "faers_als_results.csv"
    with fp_faers.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(faers_rows[0].keys()))
        w.writeheader()
        w.writerows(faers_rows)
    print(f"  Wrote {fp_faers.name} ({len(faers_rows)} rows)")

    # 5. Exact Two-Sided Fisher DDI Analysis + BH-FDR q-values (faers_als_ddi_results.csv)
    ddi_rows = []

    def summarize_cyp1a2_routes(exp_recs: List[dict]) -> str:
        rc = Counter()
        for r in exp_recs:
            rts = [((dr.get("rt") or "").strip().upper()) for dr in r.get("d", []) if is_systemic_cyp1a2_entry(dr)]
            if any("ORAL" in rt for rt in rts):
                rc["oral"] += 1
            elif any("OTHER" in rt for rt in rts):
                rc["other"] += 1
            elif any(rt in {"UNKNOWN", "UNK"} or "UNKNOWN" in rt for rt in rts):
                rc["unknown"] += 1
            elif any(rt for rt in rts):
                rc["other_named"] += 1
            else:
                rc["blank"] += 1
        parts = [f"oral={rc['oral']}", f"other={rc['other']}", f"unknown={rc['unknown']}", f"blank={rc['blank']}"]
        if rc["other_named"]:
            parts.append(f"other_named={rc['other_named']}")
        return "excl_non_sys_routes(ophthalmic/topical/IUD/extracorporeal); " + ", ".join(parts)

    def eval_ddi_block(
        family_id: str,
        cohort_label: str,
        recs: List[dict],
        exp_label: str,
        unexp_label: str,
        exp_fn,
        endpoints: List[Tuple[str, Optional[Set[str]]]],
        route_note_fn=None,
    ):
        exp_recs = [r for r in recs if exp_fn(r)]
        unexp_recs = [r for r in recs if not exp_fn(r)]
        route_note = route_note_fn(exp_recs) if route_note_fn is not None else "NA"
        raw_block = []
        for ep_name, pt_set in endpoints:
            if pt_set is None:
                a = sum(1 for r in exp_recs if r["f"])
                c = sum(1 for r in unexp_recs if r["f"])
            else:
                a = sum(1 for r in exp_recs if pt_set.intersection(r["x"]))
                c = sum(1 for r in unexp_recs if pt_set.intersection(r["x"]))
            b = len(exp_recs) - a
            d = len(unexp_recs) - c
            r1, r0, or_v, lo, hi, pr, pv = fisher_or_ci(a, b, c, d)
            raw_block.append({
                "ddi_family": family_id,
                "cohort_scope": cohort_label,
                "exposed_group": exp_label,
                "reference_group": unexp_label,
                "endpoint": ep_name,
                "exposed_events": a,
                "exposed_n": len(exp_recs),
                "exposed_pct": f"{r1:.2f}",
                "ref_events": c,
                "ref_n": len(unexp_recs),
                "ref_pct": f"{r0:.2f}",
                "fisher_OR": f"{or_v:.2f}" if or_v is not None else "NA",
                "OR_95CI_lo": f"{lo:.2f}" if lo is not None else "NA",
                "OR_95CI_hi": f"{hi:.2f}" if hi is not None else "NA",
                "proportion_ratio": f"{pr:.2f}" if pr is not None else "NA",
                "fisher_p_two_sided": f"{pv:.4e}",
                "exposure_route_note": route_note,
                "_p_raw": pv,
            })
        return raw_block

    ril_global = cases_by_drug["riluzole"]
    ril_als = [r for r in ril_global if rec_has_als_drug_entry(r, RILUZOLE_RE)]
    eda_global = cases_by_drug["edaravone"]
    eda_als = [r for r in eda_global if rec_has_als_drug_entry(r, EDARAVONE_RE)]
    tof_global = cases_by_drug["tofersen"]
    tof_als = [r for r in tof_global if rec_has_als_drug_entry(r, TOFERSEN_RE)]

    ril_eps = [
        ("Broad_DILI_Hepatotoxicity", AE_MAP["Broad_DILI_Hepatotoxicity"][1]),
        ("Narrow_Neutropenia_Agranulocytosis", AE_MAP["Narrow_Neutropenia_Agranulocytosis"][1]),
        ("Broad_ILD_Pneumonitis", AE_MAP["Broad_ILD_Pneumonitis"][1]),
        ("Fatal_Outcome", None),
    ]
    ddi_rows.extend(eval_ddi_block(
        "Riluzole_x_CYP1A2_Inhibitor", "Global_Riluzole", ril_global,
        "Riluzole+CYP1A2_Inhibitor_ExclNonSys", "Riluzole_No_Recorded_CYP1A2i",
        rec_has_systemic_cyp1a2, ril_eps, route_note_fn=summarize_cyp1a2_routes
    ))
    ddi_rows.extend(eval_ddi_block(
        "Riluzole_x_CYP1A2_Inhibitor", "ALS_Entry_Riluzole", ril_als,
        "Riluzole+CYP1A2_Inhibitor_ExclNonSys", "Riluzole_No_Recorded_CYP1A2i",
        rec_has_systemic_cyp1a2, ril_eps, route_note_fn=summarize_cyp1a2_routes
    ))

    co_eps = [
        ("Broad_DILI_Hepatotoxicity", AE_MAP["Broad_DILI_Hepatotoxicity"][1]),
        ("Broad_Hypersensitivity", AE_MAP["Broad_Hypersensitivity"][1]),
        ("Broad_AKI_Renal", AE_MAP["Broad_AKI_Renal"][1]),
        ("Fatal_Outcome", None),
    ]
    ddi_rows.extend(eval_ddi_block(
        "Riluzole_x_Edaravone", "Global_Riluzole_Anchor", ril_global,
        "Riluzole+Edaravone", "Riluzole_No_Recorded_Edaravone",
        lambda r: rec_has_drug(r, EDARAVONE_RE), co_eps
    ))
    ddi_rows.extend(eval_ddi_block(
        "Riluzole_x_Edaravone", "ALS_Entry_Riluzole_Anchor", ril_als,
        "Riluzole+Edaravone", "Riluzole_No_Recorded_Edaravone",
        lambda r: rec_has_drug(r, EDARAVONE_RE), co_eps
    ))
    ddi_rows.extend(eval_ddi_block(
        "Edaravone_x_Riluzole", "Global_Edaravone_Anchor", eda_global,
        "Edaravone+Riluzole", "Edaravone_No_Recorded_Riluzole",
        lambda r: rec_has_drug(r, RILUZOLE_RE), co_eps
    ))
    ddi_rows.extend(eval_ddi_block(
        "Edaravone_x_Riluzole", "ALS_Entry_Edaravone_Anchor", eda_als,
        "Edaravone+Riluzole", "Edaravone_No_Recorded_Riluzole",
        lambda r: rec_has_drug(r, RILUZOLE_RE), co_eps
    ))

    tof_eps = [
        ("Broad_Composite_Neuro_Inflam_CSF", AE_MAP["Broad_Composite_Neuro_Inflam_CSF"][1]),
        ("Single_PT_Myelitis", AE_MAP["Single_PT_Myelitis"][1]),
        ("Single_PT_Radiculitis", AE_MAP["Single_PT_Radiculitis"][1]),
        ("Fatal_Outcome", None),
    ]
    ddi_rows.extend(eval_ddi_block(
        "Tofersen_x_Riluzole_or_Edaravone", "Global_Tofersen", tof_global,
        "Tofersen+Riluzole_or_Edaravone", "Tofersen_No_Recorded_Ril_Eda",
        lambda r: rec_has_drug(r, RILUZOLE_RE) or rec_has_drug(r, EDARAVONE_RE), tof_eps
    ))
    ddi_rows.extend(eval_ddi_block(
        "Tofersen_x_Riluzole_or_Edaravone", "ALS_Entry_Tofersen", tof_als,
        "Tofersen+Riluzole_or_Edaravone", "Tofersen_No_Recorded_Ril_Eda",
        lambda r: rec_has_drug(r, RILUZOLE_RE) or rec_has_drug(r, EDARAVONE_RE), tof_eps
    ))

    all_p = [r["_p_raw"] for r in ddi_rows]
    _, all_q, _, _ = multipletests(all_p, method="fdr_bh")
    for row, qv in zip(ddi_rows, all_q):
        row["bh_fdr_q"] = f"{qv:.4e}"
        row["sig_fdr_0p05"] = "True" if qv < 0.05 else "False"
        del row["_p_raw"]

    fp_ddi = BASE_DIR / "faers_als_ddi_results.csv"
    with fp_ddi.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(ddi_rows[0].keys()))
        w.writeheader()
        w.writerows(ddi_rows)
    print(f"  Wrote {fp_ddi.name} ({len(ddi_rows)} rows)")

    # 6. Tofersen Neuro-Inflammatory/CSF Decomposition, Duplicate Completeness & Confounding Audits
    print("\n=== TOFERSEN NEURO-INFLAMMATORY / CSF DECOMPOSITION & DUPLICATE COMPLETENESS AUDIT ===")
    neuro_pts = AE_MAP["Broad_Composite_Neuro_Inflam_CSF"][1]
    tof_als_susp = [r for r in tof_global if r["als_rep"] and rec_is_suspect(r, TOFERSEN_RE)]
    for lbl_s, pool in [("Global_All_Roles", tof_global), ("ALS_Stratified_Suspect", tof_als_susp)]:
        tn = [r for r in pool if neuro_pts.intersection(r["x"])]
        intr = [r for r in tn if INTRINSIC_CNS_INFLAM_ICP_PTS.intersection(r["x"])]
        pleo_only = [r for r in tn if not INTRINSIC_CNS_INFLAM_ICP_PTS.intersection(r["x"]) and CSF_PLEOCYTOSIS_PTS.intersection(r["x"])]
        proc_only = [r for r in tn if not (INTRINSIC_CNS_INFLAM_ICP_PTS | CSF_PLEOCYTOSIS_PTS).intersection(r["x"])]
        pap_icp = [r for r in tn if {"PAPILLOEDEMA", "INTRACRANIAL PRESSURE INCREASED"}.intersection(r["x"])]
        myel_any = [r for r in tn if {"MYELITIS", "MYELITIS TRANSVERSE"}.intersection(r["x"])]
        radic_p = [r for r in tn if "RADICULOPATHY" in r["x"]]
        radic_i = [r for r in tn if "RADICULITIS" in r["x"]]
        pt_c = Counter()
        for r in tn:
            for pt in sorted(neuro_pts.intersection(r["x"])):
                pt_c[pt] += 1
        print(
            f"  [{lbl_s}] Total Neuro-Inflam/CSF={len(tn)}/{len(pool)} ({100*len(tn)/max(1,len(pool)):.2f}%) | "
            f"Intrinsic CNS Inflam/ICP={len(intr)} ({100*len(intr)/max(1,len(tn)):.1f}%) | "
            f"CSF WBC/Pleocytosis-only={len(pleo_only)} ({100*len(pleo_only)/max(1,len(tn)):.1f}%) | "
            f"Procedural/Surveillance-only (Post-LP/CSF-Prot)={len(proc_only)} ({100*len(proc_only)/max(1,len(tn)):.1f}%)"
        )
        print(
            f"    Unique patients: Myelitis/Transverse={len(myel_any)}, Papilloedema/ICP={len(pap_icp)}, "
            f"RADICULOPATHY={len(radic_p)}, RADICULITIS={len(radic_i)}"
        )
        print(f"    PT counts ({lbl_s}): {pt_c.most_common()}")

    # Duplicate-screening field completeness + date check on probable duplicate pair
    tof_neuro_glb = [r for r in tof_global if neuro_pts.intersection(r["x"])]
    n_screenable = 0
    sig_clusters = defaultdict(list)
    for r in tof_neuro_glb:
        starts = sorted({dr["s"] for dr in r["d"] if entry_matches(dr, TOFERSEN_RE) and dr["s"]})
        if r["age"] and r["sex"] and starts:
            n_screenable += 1
            sig_clusters[(r["cc"], r["sex"], r["age"], starts[0])].append((r["cid"], r["edt"], r["fdt"], sorted(neuro_pts.intersection(r["x"]))))
    dup_clusters = {k: v for k, v in sig_clusters.items() if len(v) > 1}
    print(
        f"  Duplicate screening completeness: {n_screenable}/{len(tof_neuro_glb)} "
        f"({100*n_screenable/max(1,len(tof_neuro_glb)):.1f}%) neuro-CSF reports have non-missing age+sex+tofersen start_dt"
    )
    print(f"  Probable same-patient duplicate clusters: {len(dup_clusters)} -> {dup_clusters}")

    # Historical DYSPNOEA-only confounding audit (why DYSPNOEA was removed from Broad_Hypersensitivity)
    print("\n=== HISTORICAL DYSPNOEA-ONLY CONFOUNDING AUDIT & ALS MORTALITY CONTEXT ===")
    hyp_clean_pts = AE_MAP["Broad_Hypersensitivity"][1]
    prog_pts = {"DEATH", "AMYOTROPHIC LATERAL SCLEROSIS", "DISEASE PROGRESSION", "RESPIRATORY FAILURE"}
    for dname in ["tofersen", "edaravone", "riluzole"]:
        pat = DRUG_REGEXES[dname]
        als_s = [r for r in cases_by_drug[dname] if r["als_rep"] and rec_is_suspect(r, pat)]
        hyp_with_dysp = [r for r in als_s if (hyp_clean_pts | {"DYSPNOEA"}).intersection(r["x"])]
        dysp_only = [r for r in hyp_with_dysp if not hyp_clean_pts.intersection(r["x"])]
        f_with = sum(1 for r in hyp_with_dysp if r["f"])
        f_dysp = sum(1 for r in dysp_only if r["f"])
        f_all = [r for r in als_s if r["f"]]
        f_prog = [r for r in f_all if prog_pts.intersection(r["x"])]
        print(
            f"  {dname:10s} (ALS Suspect n={len(als_s):4d}): DYSPNOEA-only was {len(dysp_only)}/{len(hyp_with_dysp)} "
            f"({100*len(dysp_only)/max(1,len(hyp_with_dysp)):.1f}%) of legacy Broad_Hypersensitivity & "
            f"{f_dysp}/{f_with} ({100*f_dysp/max(1,f_with):.1f}%) of its fatalities | "
            f"Fatal cases={len(f_all)} ({100*len(f_all)/max(1,len(als_s)):.1f}%), with progression/resp-failure PTs={len(f_prog)} ({100*len(f_prog)/max(1,len(f_all)):.1f}%)"
        )

    # Audit systemic vs excluded non-systemic CYP1A2 inhibitor hits in riluzole
    sys_cyp_agents = Counter()
    excl_cyp_entries = []
    for r in ril_global:
        for dr in r.get("d", []):
            blob = f"{dr.get('a', '')} {dr.get('n', '')}"
            if CYP1A2_RE.search(blob) or NON_SYSTEMIC_BRAND_RE.search(blob):
                if is_systemic_cyp1a2_entry(dr):
                    sys_cyp_agents[(dr.get("a") or dr.get("n") or "").upper()] += 1
                else:
                    excl_cyp_entries.append((r["cid"], dr.get("n"), dr.get("a"), dr.get("rt")))
    cyp_glb_recs = [r for r in ril_global if rec_has_systemic_cyp1a2(r)]
    print(
        f"  CYP1A2i matches after non-systemic exclusion in Global Riluzole "
        f"({len(cyp_glb_recs)} cases; {summarize_cyp1a2_routes(cyp_glb_recs)}): {sys_cyp_agents.most_common(12)}"
    )
    print(f"  Excluded non-systemic CYP1A2 entries (ophthalmic/topical/IUD/extracorporeal): {len(excl_cyp_entries)} -> {excl_cyp_entries[:8]}")

    # 7. Audit full untruncated 2026 FDA labels via NLM DailyMed SPL XML
    print("\n=== 2026 FDA PRESCRIBING INFORMATION AUDIT (DAILYMED SPL XML) ===")
    label_rows = audit_fda_labels_2026()
    fp_lbl = BASE_DIR / "fda_als_labels_2026.csv"
    with fp_lbl.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(label_rows[0].keys()))
        w.writeheader()
        w.writerows(label_rows)
    print(f"  Wrote {fp_lbl.name} ({len(label_rows)} rows)")

    # Print key disproportionality & DDI highlights
    print("\n=== KEY ALS-STRATIFIED SUSPECT FAERS HIGHLIGHTS (2017Q1-2026Q3) ===")
    for r in faers_rows:
        if r["stratum"] == "ALS_Stratified_ReportLevel" and r["role"] == "Suspect" and r["n_ae_cases"] > 0:
            if (r["drug"] == "tofersen" and ("Single_PT_" in r["endpoint_id"] or "Neuro_Inflam" in r["endpoint_id"] or "Papilloedema_ICP" in r["endpoint_id"] or "Intrinsic_CNS" in r["endpoint_id"])) or \
               (r["drug"] == "edaravone" and any(k in r["endpoint_id"] for k in ["Anaphylaxis", "Hypersensitivity", "AKI"])) or \
               (r["drug"] == "riluzole" and any(k in r["endpoint_id"] for k in ["DILI", "Neutropenia", "ILD"])):
                print(
                    f"  {r['drug']:10s} | {r['endpoint_id']:34s} | n={r['n_ae_cases']:4d}/{r['n_drug_cohort']:4d} ({r['pct_of_drug']:>5s}%) | "
                    f"ROR={r['ROR']:>6s} ({r['ROR_95CI_lo']}-{r['ROR_95CI_hi']}) | PRR={r['PRR']:>6s} | IC025={r['IC025']:>5s} | "
                    f"Fatal={r['ae_fatal_pct']:>4s}% | Dur={r['duration_median_days']}d (n={r['duration_n_dated']})"
                )

    print("\n=== KEY EXACT FISHER DDI HIGHLIGHTS ===")
    for r in ddi_rows:
        if float(r["fisher_p_two_sided"]) < 0.15 or r["endpoint"] in ("Broad_DILI_Hepatotoxicity", "Broad_Composite_Neuro_Inflam_CSF", "Fatal_Outcome"):
            print(
                f"  {r['cohort_scope']:26s} | {r['exposed_group']:36s} | {r['endpoint']:32s} | "
                f"{r['exposed_events']:3d}/{r['exposed_n']:4d} ({r['exposed_pct']:>5s}%) vs {r['ref_events']:3d}/{r['ref_n']:4d} ({r['ref_pct']:>5s}%) | "
                f"OR={r['fisher_OR']:>5s} ({r['OR_95CI_lo']}-{r['OR_95CI_hi']}) | PR={r['proportion_ratio']:>5s} | p={r['fisher_p_two_sided']} | q={r['bh_fdr_q']}"
            )


if __name__ == "__main__":
    main()
