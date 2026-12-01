"""Brain-vs-blood JAK1 comparison on a common scale.

Brain (GTEx, MetaBrain) and blood (eQTLGen) eQTL effects are in different units.
Because a Wald ratio is beta_outcome / beta_exposure, an exposure measured k
times larger gives an MR estimate k times smaller. The blood MR estimate is put
on each brain dataset's scale by dividing it by k, and its SE combines the blood
SE with the uncertainty in k (delta method).

Scale factors
  GTEx      k = 5.9835 (SE 0.4242): notebook cell 99, lm(beta.gtex ~ 0 + beta.blood), 260 variants
  MetaBrain k from results/metabrain_scale_calibration.csv (metabrain_scale.py)

Inputs : results/mr_blood_jak1.csv, results/mr_jak1_brain_wald.csv,
         results/metabrain_vs_gtex_jak1.csv, results/jak1_ingene_meta.csv,
         results/metabrain_scale_calibration.csv
Output : results/brain_vs_blood_calibrated.csv
"""
import csv, math
from pathlib import Path
HERE = Path(__file__).resolve().parent
R = HERE / "results"

def p2(z): return math.erfc(abs(z) / math.sqrt(2))
def rescale(b, s, k, k_se): return b / k, math.sqrt((s / k) ** 2 + (b * k_se / k ** 2) ** 2)

blood = next(csv.DictReader(open(R / "mr_blood_jak1.csv")))
bb, sb = float(blood["b"]), float(blood["se"])
scales = {"GTEx": (5.9835, 0.4242)}
for r in csv.DictReader(open(R / "metabrain_scale_calibration.csv")):
    if r["comparison"].startswith("MetaBrain cortex beta ~ eQTLGen"):
        scales["MetaBrain"] = (float(r["slope"]), float(r["slope_se"]))

brain = [("GTEx", r["tissue"], float(r["b"]), float(r["se"]))
         for r in csv.DictReader(open(R / "mr_jak1_brain_wald.csv"))]
want = {"MetaBrain cortex, lead SNP alone (rs2230588)", "MetaBrain cortex, weighted median",
        "MetaBrain cortex, IVW (all independent signals)", "MetaBrain cerebellum"}
brain += [("MetaBrain", r["source"], float(r["beta"]), float(r["se"]))
          for r in csv.DictReader(open(R / "metabrain_vs_gtex_jak1.csv")) if r["source"] in want]
ig = next(csv.DictReader(open(R / "jak1_ingene_meta.csv")))
brain.append(("MetaBrain", "MetaBrain in-gene meta (rs2230588 cortex + rs1390956 cerebellum)",
              float(ig["beta"]), float(ig["se"])))

rows = []
for src, label, b, s in brain:
    k, kse = scales[src]
    bc, sc = rescale(bb, sb, k, kse)
    z = (b - bc) / math.sqrt(s * s + sc * sc)
    rows.append(dict(source=src, brain_arm=label, beta_brain=b, se_brain=s, scale_factor=k,
                     beta_blood_rescaled=bc, se_blood_rescaled=sc, z=z, p=p2(z),
                     z_uncalibrated_for_reference=(b - bb) / math.sqrt(s * s + sb * sb)))
with (R / "brain_vs_blood_calibrated.csv").open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows:
    print(f"{r['source']:<9} {r['brain_arm'][:58]:<58} brain {r['beta_brain']:7.3f}  blood(rescaled) {r['beta_blood_rescaled']:7.3f}  z = {r['z']:5.2f}  p = {r['p']:.3f}")
print("wrote", R / "brain_vs_blood_calibrated.csv")
