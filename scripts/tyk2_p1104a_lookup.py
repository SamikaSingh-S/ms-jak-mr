"""Point (b): pin down the published MS effect of TYK2 P1104A (rs34536443).

rs34536443 is absent from ieu-b-18, so the TYK2 positive control cannot be run
through the MR pipeline. The claim it carries - that a partial loss-of-function
TYK2 allele is protective for MS, opposite in direction to the TYK2 cis-eQTL MR
- therefore has to be sourced from the published GWAS record.

Uses the GWAS Catalog REST API v2 (v1 was retired and now answers HTTP 410).
Pulls every rs34536443 association, fetches the study record of each multiple
sclerosis hit, and writes the result so the paper can quote an effect size with
a study attached. Also lists the other traits the variant hits (shared
autoimmunity). Raw API responses are saved in data/ so every value can be checked.
The v1 version of this script is kept as tyk2_p1104a_lookup.v1_backup.py.
"""

import csv
import json
import os
import ssl
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW_ASSOC = HERE / "data" / "rs34536443_gwascatalog_v2_associations.json"
RAW_STUDY = HERE / "data" / "rs34536443_gwascatalog_v2_ms_studies.json"
OUT = HERE / "results" / "tyk2_p1104a_gwascatalog.csv"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
RSID = "rs34536443"

# Certificate verification stays ON: corporate bundle / CURL_CA_BUNDLE if present,
# else certifi, else system defaults.
CA = os.environ.get("CURL_CA_BUNDLE") or str(Path.home() / ".certs" / "corp-ca-bundle.pem")
if Path(CA).is_file():
    CTX = ssl.create_default_context(cafile=CA)
else:
    try:
        import certifi
        CTX = ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        CTX = ssl.create_default_context()


def get_json(url):
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, context=CTX, timeout=60) as r:
        return json.load(r)


def records(doc):
    """The list of records inside a v2 HAL page, whatever the _embedded key is called."""
    emb = doc.get("_embedded", {})
    for v in emb.values():
        if isinstance(v, list):
            return v
    return []


def pick(d, *keys):
    """First non-empty value among candidate field names (v2 names first)."""
    for k in keys:
        v = d.get(k) if isinstance(d, dict) else None
        if v not in (None, "", [], "-"):
            return v
    return None


MISSING = set()


def need(label, value):
    if value in (None, "", []):
        MISSING.add(label)
        return ""
    return value


def as_text(v):
    if isinstance(v, list):
        return "; ".join(as_text(x) for x in v)
    if isinstance(v, dict):
        return as_text(pick(v, "efo_trait", "trait", "name", "fullname", "value"))
    return "" if v is None else str(v)


# ---- 1. all associations for the variant (follow every page)
pages, page = [], 0
while True:
    doc = get_json(f"{API}/associations?rs_id={RSID}&size=200&page={page}")
    pages.append(doc)
    info = doc.get("page", {})
    total_pages = info.get("totalPages", 1)
    page += 1
    if page >= total_pages or not records(doc):
        break
    time.sleep(0.2)
RAW_ASSOC.parent.mkdir(exist_ok=True)
RAW_ASSOC.write_text(json.dumps(pages, indent=1), encoding="utf-8")
assocs = [a for p in pages for a in records(p)]
reported_total = pages[0].get("page", {}).get("totalElements")
print(f"{len(assocs)} associations retrieved for {RSID}"
      + (f" (API reports {reported_total})" if reported_total is not None else ""))
if reported_total is not None and reported_total != len(assocs):
    raise SystemExit("ERROR: retrieved fewer associations than the API reports - not writing results.")
if not assocs:
    raise SystemExit("ERROR: no associations returned - check the raw file " + str(RAW_ASSOC))
print("fields in an association record:", ", ".join(sorted(assocs[0].keys())))


def traits_of(a):
    return as_text(pick(a, "efo_traits", "efoTraits")) or as_text(pick(a, "reported_trait", "reportedTrait"))


ms = [a for a in assocs if "sclerosis" in traits_of(a).lower()
      or "sclerosis" in as_text(pick(a, "reported_trait", "reportedTrait")).lower()]
print(f"{len(ms)} of them are multiple sclerosis\n")

# ---- 2. study record for each MS hit
studies = {}
for a in ms:
    acc = pick(a, "accession_id", "study_accession", "accessionId")
    if acc and acc not in studies:
        studies[acc] = get_json(f"{API}/studies/{acc}")
        time.sleep(0.2)
RAW_STUDY.write_text(json.dumps(studies, indent=1), encoding="utf-8")
if studies:
    print("fields in a study record:", ", ".join(sorted(next(iter(studies.values())).keys())), "\n")

rows = []
for a in ms:
    acc = pick(a, "accession_id", "study_accession", "accessionId") or ""
    st = studies.get(acc, {})
    pub = pick(st, "publication_info", "publicationInfo") or {}
    p = pick(a, "p_value", "pvalue")
    if p is None and pick(a, "pvalue_mantissa") is not None:
        p = float(a["pvalue_mantissa"]) * 10 ** int(a["pvalue_exponent"])
    orv = pick(a, "or_per_copy_num", "or_value", "orPerCopyNum")
    rows.append({
        "accession": need("accession", acc),
        "pubmed": need("pubmed", pick(a, "pubmed_id") or pick(st, "pubmed_id") or pick(pub, "pubmed_id", "pubmedId")),
        "first_author": need("first_author", as_text(pick(a, "first_author") or pick(st, "first_author") or pick(pub, "first_author", "author"))),
        "year": need("year", str(pick(a, "publication_date") or pick(st, "publication_date") or pick(pub, "publication_date", "publicationDate") or "")[:4]),
        "journal": need("journal", pick(st, "journal", "publication") or pick(pub, "journal", "publication") or pick(a, "journal")),
        "risk_allele": need("risk_allele", as_text(pick(a, "snp_effect_allele", "risk_allele", "strongest_risk_allele"))),
        "risk_allele_freq": need("risk_allele_freq", pick(a, "risk_frequency", "riskFrequency")),
        "OR_per_copy": need("OR_per_copy", float(orv) if orv is not None else None),
        "CI": need("CI", as_text(pick(a, "ci", "range", "ci_text", "confidence_interval"))),
        "pvalue": need("pvalue", float(p) if p is not None else None),
        "initial_sample": need("initial_sample", as_text(pick(st, "initial_sample_size", "initialSampleSize"))[:200]),
        "replication_sample": as_text(pick(st, "replication_sample_size", "replicationSampleSize"))[:200],
    })

if not rows:
    raise SystemExit("ERROR: no multiple sclerosis association found - nothing written.")

rows.sort(key=lambda r: r["pvalue"] if r["pvalue"] != "" else 1)
for r in rows:
    prot = 1 / r["OR_per_copy"] if r["OR_per_copy"] not in ("", 0) else float("nan")
    pv = f"{r['pvalue']:.3g}" if r["pvalue"] != "" else "NA"
    print(f"  {r['accession']}  {r['first_author']} {r['year']} ({r['journal']})  PMID {r['pubmed']}")
    print(f"      risk allele {r['risk_allele']}  freq {r['risk_allele_freq']}  "
          f"OR {r['OR_per_copy']} ({r['CI']})  p = {pv}")
    print(f"      -> other allele OR = {prot:.3f}")
    print(f"      initial: {r['initial_sample']}")

OUT.parent.mkdir(exist_ok=True)
with OUT.open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print(f"\nwrote {OUT}")
if MISSING:
    print("WARNING - fields not found in the v2 records (left blank, check raw JSON in data/):",
          ", ".join(sorted(MISSING)))

other = sorted({traits_of(a) for a in assocs if a not in ms})
print(f"\nother traits at {RSID} ({len(other)}):")
for t in other:
    print("   ", t)
