"""Are MetaBrain, GTEx and eQTLGen JAK1 effect sizes on the same scale?

A brain-vs-blood comparison of MR estimates is only meaningful if the exposure
effects (eQTL betas) are in the same units. For every JAK1 variant present in
two datasets, the effect is aligned to the same allele and one dataset's beta
is regressed on the other's with no intercept. A slope of 1 means same scale.

Inputs (all local, no network):
  data/metabrain/regions/jak1_cortex-EUR.tsv  full MetaBrain Cortex-EUR region (GRCh38)
  data/jak1_blood_eqtls.csv                   eQTLGen JAK1 (OpenGWAS eqtl-a-ENSG00000162434)
  data/jak1_brain_eqtls.csv                   GTEx v8 JAK1 brain eQTLs (NES for the ALT allele)
Output: results/metabrain_scale_calibration.csv
"""
import csv, math
from pathlib import Path
HERE = Path(__file__).resolve().parent
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def ols0(x, y):
    sxx = sum(a * a for a in x); k = sum(a * b for a, b in zip(x, y)) / sxx
    res = [b - k * a for a, b in zip(x, y)]; n = len(x)
    se = math.sqrt(sum(r * r for r in res) / (n - 1) / sxx)
    sst = sum(b * b for b in y); r2 = 1 - sum(r * r for r in res) / sst
    return k, se, r2, n

mb = {}
with open(HERE / "data/metabrain/regions/jak1_cortex-EUR.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        rsid = r["SNP"].split(":")[2]
        a1, a2 = r["SNPAlleles"].split("/")
        ea = r["SNPEffectAllele"]; oa = a2 if ea == a1 else a1
        mb[rsid] = (ea, oa, float(r["MetaBeta"]), float(r["MetaSE"]), float(r["MetaP"]))

def align(ea, oa, b, ref_ea, ref_oa):
    """beta of (ea,oa) expressed for ref_ea; None if alleles don't match or palindromic."""
    if {ea, oa} in ({"A", "T"}, {"C", "G"}): return None
    if ea == ref_ea and oa == ref_oa: return b
    if ea == ref_oa and oa == ref_ea: return -b
    return None

rows = []
# --- eQTLGen vs MetaBrain cortex
x, y = [], []
for r in csv.DictReader(open(HERE / "data/jak1_blood_eqtls.csv")):
    m = mb.get(r["rsid"])
    if not m: continue
    bb = align(r["ea"], r["nea"], float(r["beta"]), m[0], m[1])
    if bb is None: continue
    x.append(bb); y.append(m[2])
k, se, r2, n = ols0(x, y)
disc = sum(1 for a, b in zip(x, y) if a * b < 0)
rows.append(dict(comparison="MetaBrain cortex beta ~ eQTLGen beta", n_variants=n, slope=k, slope_se=se, r2=r2, sign_discordant=disc))
# --- GTEx (each tissue) vs MetaBrain cortex.  GTEx variantId = chr_pos_REF_ALT_b38, NES is for ALT.
gt = {}
for r in csv.DictReader(open(HERE / "data/jak1_brain_eqtls.csv")):
    _, _, ref, alt, _ = r["variantId"].split("_")
    gt.setdefault(r["tissueSiteDetailId"], []).append((r["snpId"], alt, ref, float(r["nes"])))
for tissue, lst in sorted(gt.items()):
    x, y = [], []
    for rsid, alt, ref, nes in lst:
        m = mb.get(rsid)
        if not m: continue
        bm = align(m[0], m[1], m[2], alt, ref)   # MetaBrain beta for the GTEx ALT allele
        if bm is None: continue
        x.append(bm); y.append(nes)
    if len(x) < 10: continue
    k, se, r2, n = ols0(x, y)
    disc = sum(1 for a, b in zip(x, y) if a * b < 0)
    rows.append(dict(comparison=f"GTEx {tissue} NES ~ MetaBrain cortex beta", n_variants=n, slope=k, slope_se=se, r2=r2, sign_discordant=disc))

out = HERE / "results/metabrain_scale_calibration.csv"
with out.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows:
    print(f"{r['comparison']:<70} n={r['n_variants']:>3}  slope={r['slope']:.3f} (SE {r['slope_se']:.3f})  R2={r['r2']:.2f}  sign-discordant={r['sign_discordant']}")
print("wrote", out)
