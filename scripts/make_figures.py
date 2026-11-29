"""make_figures.py -- builds the three manuscript figures from files in results/ and data/.

Figure 1  Forest plot of every JAK1 -> MS estimate, on two expression scales (MetaBrain, GTEx).
Figure 2  JAK1 locus: MetaBrain cortex eQTL and MS GWAS association, with colocalization posteriors.
Figure 3  TYK2 direction check: expression-MR estimates vs. the protective loss-of-function allele P1104A.

Run from the project folder:  python3 make_figures.py   ->  figures/Figure{1,2,3}.{png,pdf}
"""
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

R, D, OUT = "results", "data", "figures"
os.makedirs(OUT, exist_ok=True)

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK, "axes.linewidth": 0.8, "savefig.dpi": 300,
})


def ci(b, se):
    return math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def forest(ax, rows, title, xlab, xlim):
    """rows: list of (label, b, se, kind) or ('#', group heading). kind: primary|replication|blood|other"""
    colors = {"primary": BLUE, "replication": ORANGE, "blood": AQUA, "other": INK2}
    y = 0
    ticks, labels = [], []
    for r in rows:
        if r[0] == "#":
            y -= 0.35
            ax.text(xlim[0], y, r[1], ha="left", va="center", fontsize=8.5, fontweight="bold", color=INK,
                    transform=ax.get_yaxis_transform() if False else ax.transData)
            y -= 0.85
            continue
        lab, b, se, kind = r
        o, lo, hi = ci(b, se)
        c = colors[kind]
        ax.plot([lo, hi], [y, y], color=c, lw=1.6, solid_capstyle="round")
        ax.plot(o, y, marker="D" if kind == "primary" else "o", ms=6.5 if kind == "primary" else 5.5,
                color=c, mec="white", mew=1.2, zorder=3)
        ax.text(xlim[1] * 1.005, y, f"{o:.3f} ({lo:.3f}–{hi:.3f})", va="center", ha="left",
                fontsize=7.5, color=INK, clip_on=False)
        ticks.append(y); labels.append(lab)
        y -= 1
    ax.axvline(1, color=INK2, lw=0.8, ls=(0, (3, 3)), zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.set_ylim(y + 0.3, 0.6)
    ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=8)
    ax.tick_params(axis="y", length=0)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xticks([t for t in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2) if xlim[0] <= t <= xlim[1]])
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel(xlab, color=INK)
    ax.set_title(title, loc="left", fontsize=9.5, fontweight="bold", color=INK)


# ------------------------------------------------------------------ Figure 1
ing = pd.read_csv(f"{R}/jak1_ingene_meta.csv").iloc[0]
mvg = pd.read_csv(f"{R}/metabrain_vs_gtex_jak1.csv").set_index("source")
rep = pd.read_csv(f"{R}/followup_h1_replication.csv").set_index("outcome")
cal = pd.read_csv(f"{R}/brain_vs_blood_calibrated.csv")
gtx = pd.read_csv(f"{R}/mr_jak1_brain_wald.csv").set_index("tissue")
meta_row = [i for i in rep.index if i.startswith("META")][0]


def mv(key):
    r = mvg.loc[key]; return float(r["beta"]), float(r["se"])


mb_blood = cal[cal["source"] == "MetaBrain"].iloc[0]
gt_blood = cal[cal["source"] == "GTEx"].iloc[0]
rowsA = [
    ("#", "Primary (IMSGC 2019, 47,429 cases)"),
    ("In-gene signals combined (rs2230588 + rs1390956)", ing["beta"], ing["se"], "primary"),
    ("rs2230588 alone (cortex)", *mv("MetaBrain cortex, lead SNP alone (rs2230588)"), "other"),
    ("rs1390956 alone (cerebellum)", *mv("MetaBrain cerebellum"), "other"),
    ("#", "Sensitivity: all four cortex signals (incl. LEPR/LEPROT variants)"),
    ("IVW", *mv("MetaBrain cortex, IVW (all independent signals)"), "other"),
    ("Weighted median", *mv("MetaBrain cortex, weighted median"), "other"),
    ("MR-Egger", *mv("MetaBrain cortex, MR-Egger"), "other"),
    ("#", "Independent replication (in-gene signals)"),
    ("FinnGen R13 (3,002 cases)", rep.loc["finngen_DF13", "b"], rep.loc["finngen_DF13", "se"], "replication"),
    ("UK Biobank (1,679 cases)", rep.loc["ukb-b-17670", "b"], rep.loc["ukb-b-17670", "se"], "replication"),
    ("FinnGen + UK Biobank combined", rep.loc[meta_row, "b"], rep.loc[meta_row, "se"], "replication"),
    ("#", "Blood (eQTLGen), rescaled to the MetaBrain scale"),
    ("Blood JAK1, IMSGC 2019", mb_blood["beta_blood_rescaled"], mb_blood["se_blood_rescaled"], "blood"),
]
nice = {"Brain_Nucleus_accumbens_basal_ganglia": "Nucleus accumbens", "Brain_Cortex": "Cortex",
        "Brain_Caudate_basal_ganglia": "Caudate", "Brain_Cerebellar_Hemisphere": "Cerebellar hemisphere",
        "Brain_Frontal_Cortex_BA9": "Frontal cortex BA9", "Brain_Cerebellum": "Cerebellum"}
rowsB = [("#", "GTEx v8 brain (one lead SNP each; 4 SNPs in high LD)")]
for t in ["Brain_Nucleus_accumbens_basal_ganglia", "Brain_Caudate_basal_ganglia", "Brain_Frontal_Cortex_BA9",
          "Brain_Cortex", "Brain_Cerebellar_Hemisphere", "Brain_Cerebellum"]:
    rowsB.append((nice[t], gtx.loc[t, "b"], gtx.loc[t, "se"], "other"))
rowsB += [("#", "Blood (eQTLGen), rescaled to the GTEx scale"),
          ("Blood JAK1, IMSGC 2019", gt_blood["beta_blood_rescaled"], gt_blood["se_blood_rescaled"], "blood")]

fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.2, 8.6), gridspec_kw={"height_ratios": [len(rowsA) + 3, len(rowsB) + 2]})
forest(a1, rowsA, "A  MetaBrain expression scale", "Odds ratio for MS per SD higher JAK1 expression (log scale)", (0.6, 1.2))
forest(a2, rowsB, "B  GTEx expression scale", "Odds ratio for MS per unit higher JAK1 expression (GTEx NES; log scale)", (0.5, 1.2))
fig.text(0.99, 0.995, "OR (95% CI)", ha="right", va="top", fontsize=8, color=INK2)
fig.tight_layout(h_pad=2.2)
save(fig, "Figure1_JAK1_forest")

# ------------------------------------------------------------------ Figure 2
mb = pd.read_csv(f"{D}/metabrain/regions/jak1_cortex-EUR.tsv", sep="\t")
mb["rsid"] = mb["SNP"].str.split(":").str[2]
mb = mb[mb["MetaPN"] >= 0.5 * mb["MetaPN"].max()].drop_duplicates("rsid")
ms = pd.read_csv(f"{D}/ms_gwas_metabrain_regions.csv").drop_duplicates("rsid")
reg = mb.merge(ms[["rsid", "p"]], on="rsid", how="inner")
reg["mb"] = reg["SNPPos"] / 1e6
col = pd.read_csv(f"{R}/metabrain_coloc.csv")
cc = col[(col["gene_tissue"] == "JAK1 cortex") & (col["window"] == "1 Mb window")].iloc[0]

fig, (t, b) = plt.subplots(2, 1, figsize=(7.2, 5.4), sharex=True)
for ax, y, name, c in ((t, -np.log10(reg["MetaP"]), "JAK1 expression, MetaBrain cortex (n ≈ 2,680)", BLUE),
                       (b, -np.log10(reg["p"]), "MS risk, IMSGC 2019 (47,429 cases)", ORANGE)):
    ax.scatter(reg["mb"], y, s=7, color=c, alpha=0.55, lw=0)
    ax.set_ylabel("−log₁₀ p", color=INK)
    ax.set_title(name, loc="left", fontsize=9.5, fontweight="bold", color=INK)
    ax.grid(axis="y", color=GRID, lw=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    marks = (("rs2230588", "rs2230588"), ("rs1390956", "rs1390956")) if ax is t else \
            (("rs2230588", "rs2230588"), ("rs1390956", "rs1390956"), ("rs72922276", "rs72922276 (MS lead in region)"))
    for rs, lab in marks:
        hit = reg[reg["rsid"] == rs]
        if len(hit):
            yy = float((-np.log10(hit["MetaP"] if ax is t else hit["p"])).iloc[0])
            ax.scatter(hit["mb"], [yy], s=46, marker="D", color=c, edgecolor=INK, lw=0.9, zorder=4)
            ax.annotate(lab, (float(hit["mb"].iloc[0]), yy), xytext=(6, 4), textcoords="offset points", fontsize=7.5, color=INK)
b.axhline(-np.log10(5e-8), color=INK2, lw=0.7, ls=(0, (3, 3)))
b.text(reg["mb"].max(), -np.log10(5e-8), "genome-wide significance", ha="right", va="bottom", fontsize=7, color=INK2)
b.set_ylim(0, max(8.2, float(-np.log10(reg["p"]).max()) + 1))
# JAK1 gene body, GRCh38 (Ensembl ENSG00000162434: chr1:64,833,229-64,966,866)
for ax in (t, b):
    ax.axvspan(64.8332, 64.9669, color=GRID, alpha=0.6, lw=0, zorder=0)
b.annotate("", xy=(64.8332, 6.7), xytext=(64.9669, 6.7), arrowprops=dict(arrowstyle="->", color=INK, lw=1.4))
b.text((64.8332 + 64.9669) / 2, 6.9, "JAK1 (minus strand)", ha="center", va="bottom", fontsize=7.5, fontstyle="italic", color=INK)
b.set_xlabel("Chromosome 1 position (Mb, GRCh38)", color=INK)
t.text(0.99, 0.95, f"Colocalization, full 1 Mb window ({int(cc['nsnps']):,} variants):\nPP shared variant (H4) = {cc['PP.H4']:.2f}   "
       f"PP distinct variants (H3) = {cc['PP.H3']:.2f}", transform=t.transAxes, ha="right", va="top", fontsize=7.8, color=INK)
fig.tight_layout()
save(fig, "Figure2_JAK1_locus")

# ------------------------------------------------------------------ Figure 3
tb = pd.read_csv(f"{R}/mr_tyk2_brain.csv").set_index("tissue")
tbl = pd.read_csv(f"{R}/mr_tyk2_blood.csv").iloc[0]
iso = pd.read_csv(f"{R}/mr_metabrain_isoforms.csv")
iso = iso[iso["gene"] == "TYK2"].set_index("region")
cat = pd.read_csv(f"{R}/tyk2_p1104a_gwascatalog.csv")
bee = cat[cat["first_author"].str.startswith("Beecham")].iloc[0]
lnor = math.log(float(bee["OR_per_copy"]))           # OR for the common C allele (risk)
# z from the two-sided p without scipy: invert erfc by bisection
def isf2(p):
    lo, hi = 0.0, 40.0
    for _ in range(200):
        mid = (lo + hi) / 2
        (lo, hi) = (mid, hi) if math.erfc(mid / math.sqrt(2)) > p else (lo, mid)
    return (lo + hi) / 2
zz = isf2(float(bee["pvalue"]))
se_lof = lnor / zz
# Plot everything as "effect of LOWER TYK2 function": expression MR -> -beta per SD lower expression;
# P1104A -> per copy of the lower-activity G (alanine) allele = -ln(OR_C)
rows3 = [("#", "Expression MR: per SD lower TYK2 expression")]
for lab, (b_, s_) in [("GTEx cortex", (tb.loc["Brain_Cortex", "b"], tb.loc["Brain_Cortex", "se"])),
                      ("GTEx cerebellar hemisphere", (tb.loc["Brain_Cerebellar_Hemisphere", "b"], tb.loc["Brain_Cerebellar_Hemisphere", "se"])),
                      ("GTEx cerebellum", (tb.loc["Brain_Cerebellum", "b"], tb.loc["Brain_Cerebellum", "se"])),
                      ("MetaBrain cortex", (iso.loc["Cortex-EUR", "beta"], iso.loc["Cortex-EUR", "se"])),
                      ("MetaBrain cerebellum", (iso.loc["Cerebellum-EUR", "beta"], iso.loc["Cerebellum-EUR", "se"])),
                      ("eQTLGen blood", (tbl["b"], tbl["se"]))]:
    rows3.append((lab, -float(b_), float(s_), "other"))
rows3 += [("#", "Loss-of-function variant: per copy of P1104A (rs34536443-G)"),
          ("Beecham et al. 2013 (GWAS Catalog)", -lnor, se_lof, "primary"),
          ("#", "For comparison: JAK1, per SD lower expression (this study)"),
          ("JAK1 in-gene signals, IMSGC 2019", -float(ing["beta"]), float(ing["se"]), "blood")]
fig, ax = plt.subplots(figsize=(7.2, 4.6))
forest(ax, rows3, "TYK2 direction check", "Odds ratio for MS (log scale); < 1 means lower TYK2/JAK1 is protective", (0.6, 1.75))
ax.set_xticks([0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5])
fig.tight_layout()
save(fig, "Figure3_TYK2_direction")
print("figures written to", OUT, "| P1104A z from p:", round(zz, 2), "se", round(se_lof, 4))
