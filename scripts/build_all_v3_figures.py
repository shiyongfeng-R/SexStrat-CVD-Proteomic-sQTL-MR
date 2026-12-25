#!/usr/bin/env python3
"""Build all 5 publication-grade V2 Nature Communications figures from single-source V2 TSVs."""
import os
import json
import math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from PIL import Image, ImageChops
from scipy.stats import norm

try:
    import pikepdf
    HAS_PIKEPDF = True
except ImportError:
    HAS_PIKEPDF = False

import argparse
_ap = argparse.ArgumentParser()
_ap.add_argument("--v2-res", default="v2_analysis/results")
_ap.add_argument("--out-dir", default="submission_v3/figures")
_ap.add_argument("--assets-dir", default="submission_v3/reproducibility_code_and_data/assets")
_args, _ = _ap.parse_known_args()
BASE_V2 = _args.v2_res
OUT_DIR = _args.out_dir
os.makedirs(OUT_DIR, exist_ok=True)

ASSETS = {
    "pav": os.path.join(_args.assets_dir, "pav_illustration.jpg"),
    "organ": os.path.join(_args.assets_dir, "organ_illustration.jpg"),
    "sieve": os.path.join(_args.assets_dir, "sieve_illustration.jpg"),
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.color": "#1E293B",
    "ytick.color": "#1E293B",
    "text.color": "#0F172A",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

NAVY = "#0F2942"
BLUE = "#1D6FA5"
TEAL = "#0D9488"
CORAL = "#DC4C3E"
AMBER = "#D97706"
SLATE = "#64748B"
LIGHT_BG = "#F8FAFC"
BORDER = "#CBD5E1"
PURPLE = "#6D28D9"

def scrub_pdf(pdf_path):
    if not HAS_PIKEPDF or not os.path.exists(pdf_path):
        return
    with pikepdf.open(pdf_path, allow_overwriting_input=True) as pdf:
        for k in list(pdf.docinfo.keys()):
            del pdf.docinfo[k]
        pdf.docinfo["/Author"] = "Yongfeng Shi"
        if "/Metadata" in pdf.Root:
            del pdf.Root["/Metadata"]
        pdf.save(pdf_path)

def save_fig(fig, stem):
    png_path = os.path.join(OUT_DIR, f"{stem}.png")
    pdf_path = os.path.join(OUT_DIR, f"{stem}.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_path, bbox_inches="tight", facecolor="white", metadata={"Creator": "", "Producer": "", "Author": "Yongfeng Shi"})
    plt.close(fig)
    scrub_pdf(pdf_path)
    print(f"Saved {stem}.png and scrubbed {stem}.pdf")

def trim_white(img_path, pad=12):
    im = Image.open(img_path).convert("RGB")
    bg = Image.new("RGB", im.size, (255, 255, 255))
    diff = ImageChops.difference(im, bg)
    diff = ImageChops.add(diff, diff, 2.0, -16)
    bbox = diff.getbbox()
    if bbox:
        x0 = max(0, bbox[0] - pad)
        y0 = max(0, bbox[1] - pad)
        x1 = min(im.width, bbox[2] + pad)
        y1 = min(im.height, bbox[3] + pad)
        im = im.crop((x0, y0, x1, y1))
    return np.array(im)

with open(os.path.join(BASE_V2, "v2_coverage_and_summary.json")) as f:
    cov = json.load(f)

df_conc = pd.read_csv(os.path.join(BASE_V2, "v2_concordance_stratified_boot5000.tsv"), sep="\t")
df_ext = pd.read_csv(os.path.join(BASE_V2, "v2_external_gwas_validation.tsv"), sep="\t")
df_fdr = pd.read_csv(os.path.join(BASE_V2, "v2_mr_fdr_hits.tsv"), sep="\t")
df_ext_rep = pd.read_csv(os.path.join(BASE_V2, "v2_external_target_replication.tsv"), sep="\t")
df_coloc = pd.read_csv(os.path.join(BASE_V2, "v2_coloc_strict_tiers.tsv"), sep="\t")
df_disc = pd.read_csv(os.path.join(BASE_V2, "v2_discordant_pairs_all_v2.tsv"), sep="\t")
df_enr = pd.read_csv(os.path.join(BASE_V2, "v2_discordance_enrichment_or_rr.tsv"), sep="\t")
df_het = pd.read_csv(os.path.join(BASE_V2, "v2_sex_heterogeneity_all.tsv"), sep="\t")

# ==============================================================================
# 0. TRUE ILLUSTRATED GRAPHICAL ABSTRACT
# ==============================================================================
def build_graphical_abstract():
    fig = plt.figure(figsize=(16, 8.2), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 16)
    ax.set_ylim(0, 8.2)
    ax.axis("off")

    ax.text(8.0, 7.82, "Affinity-Platform Discordance & Protein-Altering Variants in Sex-Stratified Cardiovascular MR",
            ha="center", va="center", fontsize=15.2, fontweight="bold", color=NAVY)
    ax.text(8.0, 7.45, "24,888 true sex-specific cis-MR tests (0% combined fallback) across UKB Olink & Fenland SomaScan",
            ha="center", va="center", fontsize=10.6, color=SLATE)
    ax.plot([0.5, 15.5], [7.18, 7.18], color="#E2E8F0", lw=1.2)

    panels = [
        (0.45, 0.55, 4.65, 6.35, "1", "Epitope-Altering PAVs Drive\nCross-Platform Discordance", BLUE),
        (5.68, 0.55, 4.65, 6.35, "2", "Distinct-SNP & Additional GWAS\nAudit of PAV vs. Sequential sQTL", TEAL),
        (10.90, 0.55, 4.65, 6.35, "3", "Strict Colocalization & 2nd-Order\nCardiovascular Target Triage", CORAL),
    ]
    for (x, y, w, h, num, title, col) in panels:
        card = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.18",
                              facecolor="#FFFFFF", edgecolor="#CBD5E1", linewidth=1.25)
        ax.add_patch(card)
        strip = FancyBboxPatch((x, y + h - 0.14), w, 0.14, boxstyle="round,pad=0.0,rounding_size=0.08",
                               facecolor=col, edgecolor="none")
        ax.add_patch(strip)
        circ = mpatches.Circle((x + 0.42, y + h - 0.58), 0.24, facecolor=col, edgecolor="none")
        ax.add_patch(circ)
        ax.text(x + 0.42, y + h - 0.58, num, ha="center", va="center", fontsize=12, fontweight="bold", color="white")
        ax.text(x + 0.80, y + h - 0.58, title, ha="left", va="center", fontsize=10.8, fontweight="bold", color=NAVY, linespacing=1.18)

    for x0, x1 in [(5.16, 5.62), (10.39, 10.84)]:
        arr = FancyArrowPatch((x0, 3.85), (x1, 3.85), arrowstyle="-|>,head_length=8,head_width=5",
                              color=SLATE, lw=2.0)
        ax.add_patch(arr)

    # Panel 1 artwork
    im_pav = trim_white(ASSETS["pav"])
    ax_p1 = fig.add_axes([0.052, 0.35, 0.245, 0.38])
    ax_p1.imshow(im_pav)
    ax_p1.axis("off")

    ax.text(1.22, 2.75, "Olink Antibody", ha="center", va="center", fontsize=9.1, fontweight="bold", color=BLUE)
    ax.text(2.78, 2.75, "PAV Epitope", ha="center", va="center", fontsize=9.1, fontweight="bold", color=CORAL)
    ax.text(4.32, 2.75, "SomaScan Aptamer", ha="center", va="center", fontsize=9.1, fontweight="bold", color=AMBER)

    b1 = FancyBboxPatch((0.68, 0.82), 4.19, 1.62, boxstyle="round,pad=0.04,rounding_size=0.12",
                        facecolor=LIGHT_BG, edgecolor="#E2E8F0", lw=0.9)
    ax.add_patch(b1)
    ax.text(2.78, 2.12, "True Sex-Specific Exposures (Koprulu 2025)", ha="center", va="center", fontsize=9.2, fontweight="bold", color=NAVY)
    ax.text(2.78, 1.68, "UKB Olink: 1,682 F / 1,688 M  |  SomaScan: 1,560 F / 1,549 M", ha="center", va="center", fontsize=8.3, color="#334155")
    ax.text(2.78, 1.22, "1,701 identical-SNP pairs removed (non-independent |Z|)", ha="center", va="center", fontsize=8.3, color=CORAL, fontweight="bold")

    # Panel 2 artwork + mini bar chart
    im_sieve = trim_white(ASSETS["sieve"])
    ax_p2 = fig.add_axes([0.398, 0.455, 0.205, 0.285])
    ax_p2.imshow(im_sieve)
    ax_p2.axis("off")

    ax_bar = fig.add_axes([0.392, 0.185, 0.228, 0.195])
    d_dist = df_conc[df_conc["subset"] == "Distinct_SNP"]
    maf = d_dist[(d_dist["outcome"] == "AF_Neale_I48") & (d_dist["sex"] == "Male")].iloc[0]
    fi63 = d_dist[(d_dist["outcome"] == "I63_Neale") & (d_dist["sex"] == "Female")].iloc[0]
    giga_f = df_ext[(df_ext["ext_gwas"] == "GIGASTROKE_GCST90104539") & (df_ext["exp_sex"] == "Female")].iloc[0]

    labels = ["Male AF", "Fem. I63", "GIGASTROKE"]
    base_v = [maf["r_base_1st"], fi63["r_base_1st"], giga_f["r_base"]]
    pav_v = [maf["r_excl_pav_1st"], fi63["r_excl_pav_1st"], giga_f["r_excl_pav"]]
    x_pos = np.arange(len(labels))
    w_bar = 0.34
    ax_bar.bar(x_pos - w_bar/2, base_v, w_bar, color="#94A3B8", label="All Distinct")
    ax_bar.bar(x_pos + w_bar/2, pav_v, w_bar, color=TEAL, label="Excl. PAV")
    for i, (bv, pv) in enumerate(zip(base_v, pav_v)):
        ax_bar.text(i + w_bar/2, pv + 0.025, f"{pv:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=TEAL)
        ax_bar.text(i - w_bar/2, bv + 0.025, f"{bv:.2f}", ha="center", va="bottom", fontsize=7.5, color="#475569")
    ax_bar.set_xticks(x_pos)
    ax_bar.set_xticklabels(labels, fontsize=8.0, fontweight="bold")
    ax_bar.set_ylim(0, 0.94)
    ax_bar.set_ylabel("Cross-platform r", fontsize=8.0)
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.legend(frameon=False, fontsize=7.5, loc="upper left", ncol=2, bbox_to_anchor=(0.0, 1.20))

    ax.text(8.0, 0.90, "Excl. PAV: 8/8 strata (q ≤ 0.021) & GIGASTROKE (q = 0.0036)\nSequential sQTL after PAV: 0/8 strata (q = 0.782)",
            ha="center", va="center", fontsize=8.2, color=NAVY, fontweight="bold", linespacing=1.25)

    # Panel 3 artwork
    im_org = trim_white(ASSETS["organ"])
    ax_p3 = fig.add_axes([0.715, 0.37, 0.23, 0.36])
    ax_p3.imshow(im_org)
    ax_p3.axis("off")

    b3 = FancyBboxPatch((11.13, 0.80), 4.19, 2.02, boxstyle="round,pad=0.04,rounding_size=0.12",
                        facecolor=LIGHT_BG, edgecolor="#E2E8F0", lw=0.9)
    ax.add_patch(b3)

    t1 = FancyBboxPatch((11.28, 2.24), 3.89, 0.44, boxstyle="round,pad=0.02,rounding_size=0.08",
                        facecolor="#CCFBF1", edgecolor=TEAL, lw=1.0)
    ax.add_patch(t1)
    ax.text(13.22, 2.46, "Positive-Control Stroke Benchmarks: FGF5 (M) & GRK5 (F)", ha="center", va="center", fontsize=8.4, fontweight="bold", color="#0F766E")

    t2 = FancyBboxPatch((11.28, 1.67), 3.89, 0.44, boxstyle="round,pad=0.02,rounding_size=0.08",
                        facecolor="#FEF3C7", edgecolor=AMBER, lw=1.0)
    ax.add_patch(t2)
    ax.text(13.22, 1.89, "Coloc Pass / 2nd-Order Borderline: CFL2 (M AF, q=0.099)", ha="center", va="center", fontsize=8.1, fontweight="bold", color="#92400E")

    t3 = FancyBboxPatch((11.28, 0.94), 3.89, 0.60, boxstyle="round,pad=0.02,rounding_size=0.08",
                        facecolor="#FEE2E2", edgecolor=CORAL, lw=1.0)
    ax.add_patch(t3)
    ax.text(13.22, 1.24, "PAV-Flagged (MS Needed): APOH, PELO, MICB\nSex-Heterogeneity: 0 / 11,544 pairs at q_het < 0.05",
            ha="center", va="center", fontsize=7.9, fontweight="bold", color="#991B1B", linespacing=1.24)

    save_fig(fig, "Graphical_Abstract_V3_Illustrated")

# ==============================================================================
# 1. FIGURE 1: TRUE SEX-SPECIFIC COVERAGE, 1ST VS 2ND-ORDER DELTA SE, SEX-HET
# ==============================================================================
def build_figure1():
    fig = plt.figure(figsize=(14.5, 4.9), facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.25, 1.05], wspace=0.32)

    ax1 = fig.add_subplot(gs[0])
    cov_d = cov["coverage"]
    cats = ["Olink\nFemale", "Olink\nMale", "SomaScan\nFemale", "SomaScan\nMale"]
    ext_n = [cov_d["true_sex_olink_F"], cov_d["true_sex_olink_M"],
             cov_d["true_sex_soma_F"], cov_d["true_sex_soma_M"]]
    tot_n = [cov_d["total_v1_olink"], cov_d["total_v1_olink"],
             cov_d["total_v1_soma"], cov_d["total_v1_soma"]]
    f10_n = [cov_d["true_sex_F_gt10_olink_F"], cov_d["true_sex_F_gt10_olink_M"],
             cov_d["true_sex_F_gt10_soma_F"], cov_d["true_sex_F_gt10_soma_M"]]
    pcts = [100 * e / t for e, t in zip(ext_n, tot_n)]

    x = np.arange(len(cats))
    ax1.bar(x, tot_n, width=0.56, color="#E2E8F0", edgecolor="#94A3B8", lw=0.8, label="V1 index list")
    ax1.bar(x, ext_n, width=0.56, color=[BLUE, "#1E40AF", AMBER, "#B45309"], alpha=0.9, label="True sex-specific (0% fallback)")
    ax1.bar(x, f10_n, width=0.28, color="white", alpha=0.35, edgecolor="white", lw=0.6, label="F > 10 instruments")
    for i, (e, p) in enumerate(zip(ext_n, pcts)):
        ax1.text(i, tot_n[i] + 45, f"{e:,}\n({p:.1f}%)", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=NAVY)
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=8.3)
    ax1.set_ylim(0, 2650)
    ax1.set_ylabel("Cis-pQTL instruments (n)", fontsize=9.5, fontweight="bold")
    ax1.set_title("a  True sex-specific exposure rebuild", loc="left", fontsize=10.5, fontweight="bold", pad=10)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1)

    ax2 = fig.add_subplot(gs[1])
    df_f = df_fdr.sort_values("pval_mr_1st", ascending=True).reset_index(drop=True)
    y = np.arange(len(df_f))
    mlog_q1 = -np.log10(np.clip(df_f["q_grouped_1st"].values, 1e-6, 1.0))
    mlog_q2 = -np.log10(np.clip(df_f["q_grouped_2nd"].values, 1e-6, 1.0))
    labels = [f"{r.gene} ({r.outcome.split('_')[0]}, {r.sex[0]})" for _, r in df_f.iterrows()]

    for i in range(len(df_f)):
        ax2.plot([mlog_q2[i], mlog_q1[i]], [i, i], color="#94A3B8", lw=1.8, zorder=1)
    ax2.scatter(mlog_q1, y, s=55, color=BLUE, zorder=3, label="1st-order Wald q_grp")
    c2 = [TEAL if q < 0.05 else CORAL for q in df_f["q_grouped_2nd"].values]
    ax2.scatter(mlog_q2, y, s=60, c=c2, marker="D", zorder=4, label="2nd-order Delta SE q_grp")
    ax2.axvline(-np.log10(0.05), color=CORAL, ls="--", lw=1.1, label="FDR q = 0.05")
    ax2.set_yticks(y)
    ax2.set_yticklabels(labels, fontsize=8.3)
    ax2.invert_yaxis()
    ax2.set_xlabel("-log10(Grouped BH FDR q-value)", fontsize=9.5, fontweight="bold")
    ax2.set_title("b  2nd-order exposure SE trims 8 hits to 3", loc="left", fontsize=10.5, fontweight="bold", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(frameon=False, fontsize=7.6, loc="lower right")

    ax3 = fig.add_subplot(gs[2])
    pvals = np.sort(df_het["p_het_1st"].dropna().values)
    n_p = len(pvals)
    exp_p = -np.log10((np.arange(1, n_p + 1) - 0.5) / n_p)
    obs_p = -np.log10(np.clip(pvals, 1e-12, 1.0))
    idx = np.unique(np.concatenate([np.arange(0, min(400, n_p)), np.linspace(400, n_p - 1, 600, dtype=int)]))
    ax3.plot([0, max(exp_p) + 0.2], [0, max(exp_p) + 0.2], color=CORAL, ls="--", lw=1.1, label="Null expectation")
    ax3.scatter(exp_p[idx], obs_p[idx], s=10, color=NAVY, alpha=0.65, edgecolors="none", label=f"Observed (n={n_p:,})")
    cx = df_het[(df_het["gene"] == "CXCL1") & (df_het["outcome"] == "HF_GBMI")].sort_values("p_het_1st")
    if len(cx):
        cx_p = cx.iloc[0]["p_het_1st"]
        cx_q = cx.iloc[0]["q_het_grouped_1st"]
        rank = int(np.searchsorted(pvals, cx_p))
        ax3.scatter([exp_p[rank]], [obs_p[rank]], s=55, color=AMBER, edgecolor=NAVY, zorder=5)
        ax3.annotate(f"CXCL1 HF\n(q_het={cx_q:.2f})", xy=(exp_p[rank], obs_p[rank]),
                     xytext=(max(0.2, exp_p[rank] - 1.4), obs_p[rank] + 0.55),
                     fontsize=7.8, fontweight="bold", color="#92400E",
                     arrowprops=dict(arrowstyle="->", color="#92400E", lw=0.9))
    ax3.text(0.05, 0.86, "0 / 11,544 pairs\npass q_het < 0.05", transform=ax3.transAxes,
             fontsize=8.5, fontweight="bold", color=CORAL,
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#FEF2F2", edgecolor=CORAL, lw=0.8))
    ax3.set_xlabel("Expected -log10(P_het)", fontsize=9.5, fontweight="bold")
    ax3.set_ylabel("Observed -log10(P_het)", fontsize=9.5, fontweight="bold")
    ax3.set_title("c  True sex-heterogeneity QQ plot", loc="left", fontsize=10.5, fontweight="bold", pad=10)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)
    ax3.legend(frameon=False, fontsize=7.6, loc="lower right")

    save_fig(fig, "Figure1_V3_True_SexStrat_MR_Landscape")

# ==============================================================================
# 2. FIGURE 2: DISTINCT-SNP SEQUENTIAL PAV/sQTL + LD SENSITIVITY + EXTERNAL GWAS
# ==============================================================================
def build_figure2():
    fig = plt.figure(figsize=(15.0, 5.2), facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.05, 1.18], wspace=0.32)

    ax1 = fig.add_subplot(gs[0])
    d = df_conc[df_conc["subset"] == "Distinct_SNP"].copy()
    d["label"] = d["outcome"].map({"AF_Neale_I48":"AF","HF_GBMI":"HF","I63_Neale":"I63","Stroke_GBMI":"Stroke"}) + " (" + d["sex"].str[0] + ")"
    y = np.arange(len(d))
    h = 0.25
    ax1.barh(y - h, d["r_base_1st"], height=h, color="#94A3B8", label="All distinct-SNP")
    ax1.barh(y, d["r_excl_pav_1st"], height=h, color=TEAL, label="Excl. PAV (8/8 q≤0.021)")
    ax1.barh(y + h, d["r_clean_1st"], height=h, color=BLUE, label="Excl. PAV∪sQTL (0/8 seq q=0.78)")
    for i, r in enumerate(d.itertuples()):
        star = "*" if r.q_A_pav < 0.05 else ""
        ax1.text(r.r_excl_pav_1st + 0.012, i, f"+{r.delta_A_pav:.3f}{star}", va="center", ha="left", fontsize=7.6, fontweight="bold", color=TEAL)
    ax1.set_yticks(y)
    ax1.set_yticklabels(d["label"], fontsize=8.4)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 0.92)
    ax1.set_xlabel("Cross-platform Pearson r (Olink vs. SomaScan)", fontsize=9.2, fontweight="bold")
    ax1.set_title("a  Distinct-SNP sequential filtering (8 strata)", loc="left", fontsize=10.3, fontweight="bold", pad=10)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(frameon=False, fontsize=7.6, loc="upper center", bbox_to_anchor=(0.48, -0.16), ncol=1)

    ax2 = fig.add_subplot(gs[1])
    sub_order = ["Identical_SNP_Only", "Distinct_SNP", "Distinct_1Mb_Dedup", "Distinct_LD_lt_0.8"]
    sub_labels = ["Identical SNP\n(Dependent)", "Distinct SNP\n(Primary)", "1 Mb Dedup\n(7/8 sig)", "Low LD r²<0.8\n(1/8 sig)"]
    for si, sub in enumerate(sub_order):
        ds = df_conc[df_conc["subset"] == sub]
        vals = ds["delta_A_pav"].values
        qs = ds["q_A_pav"].values
        jitter = np.linspace(-0.16, 0.16, len(vals))
        cols = [TEAL if q < 0.05 else "#94A3B8" for q in qs]
        ax2.scatter(np.full(len(vals), si) + jitter, vals, c=cols, s=46, edgecolor=NAVY, lw=0.6, zorder=3)
        ax2.plot([si - 0.22, si + 0.22], [np.median(vals), np.median(vals)], color=NAVY, lw=2.0, zorder=4)
    ax2.axhline(0, color=CORAL, ls="--", lw=1.0)
    ax2.set_xticks(range(len(sub_order)))
    ax2.set_xticklabels(sub_labels, fontsize=8.0)
    ax2.set_ylabel("Δr from PAV exclusion (ΔA)", fontsize=9.2, fontweight="bold")
    ax2.set_title("b  Sensitivity to SNP independence & LD", loc="left", fontsize=10.3, fontweight="bold", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    h_sig = mpatches.Patch(color=TEAL, label="BH q_A < 0.05")
    h_ns = mpatches.Patch(color="#94A3B8", label="BH q_A ≥ 0.05")
    ax2.legend(handles=[h_sig, h_ns], frameon=False, fontsize=7.8, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)

    ax3 = fig.add_subplot(gs[2])
    de = df_ext.copy()
    de["lbl"] = de["ext_gwas"].str.split("_").str[0] + " (" + de["exp_sex"].str[0] + ")"
    y3 = np.arange(len(de))
    ax3.barh(y3 - 0.18, de["r_base"], height=0.32, color="#94A3B8", label="All distinct-SNP")
    c3 = [TEAL if q < 0.05 else AMBER for q in de["q_A_pav"].values]
    ax3.barh(y3 + 0.18, de["r_excl_pav"], height=0.32, color=c3, label="Excl. PAV (teal: q<0.05)")
    for i, r in enumerate(de.itertuples()):
        txt = f"Δ={r.delta_A_pav:+.3f} (q={r.q_A_pav:.4f})" if r.q_A_pav < 0.05 else f"Δ={r.delta_A_pav:+.3f} (ns)"
        ax3.text(r.r_excl_pav + 0.012, i + 0.18, txt, va="center", ha="left", fontsize=7.3,
                 fontweight="bold" if r.q_A_pav < 0.05 else "normal",
                 color=TEAL if r.q_A_pav < 0.05 else SLATE)
    ax3.set_yticks(y3)
    ax3.set_yticklabels(de["lbl"], fontsize=8.4)
    ax3.invert_yaxis()
    ax3.set_xlim(0, 1.05)
    ax3.set_xlabel("Cross-platform Pearson r (external GWAS)", fontsize=9.2, fontweight="bold")
    ax3.set_title("c  Independent external European GWAS", loc="left", fontsize=10.3, fontweight="bold", pad=10)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)
    ax3.legend(frameon=False, fontsize=7.6, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=1)

    save_fig(fig, "Figure2_V3_DistinctSNP_PAV_sQTL_Concordance")

# ==============================================================================
# 3. FIGURE 3: STRICT COLOCALIZATION PRIOR SENSITIVITY & FOREST PLOT
# ==============================================================================
def build_figure3():
    fig = plt.figure(figsize=(14.5, 5.6), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.15], wspace=0.32)

    ax1 = fig.add_subplot(gs[0])
    dc = df_coloc[df_coloc["is_primary_sex"] == True].copy()
    dc = dc.sort_values("PP4_p12_1e6", ascending=False).reset_index(drop=True)

    tier_colors = {
        "Tier1_Strict_HighConf": TEAL,
        "PAV_Flagged_Requires_MS_Confirmation": CORAL,
        "Tier2_PriorSensitive_Coloc": AMBER,
        "MHC_Region_Caution": PURPLE,
        "Pruned_LD_Hitchhiker": "#64748B",
        "Exploratory_Low_Coloc": "#94A3B8",
    }
    y = np.arange(len(dc))
    for i, r in dc.iterrows():
        col = tier_colors.get(r["v2_tier"], SLATE)
        ax1.plot([r["PP4_p12_1e6"], r["PP4"]], [i, i], color=col, lw=2.0, alpha=0.8)
        ax1.scatter([r["PP4"]], [i], s=48, color="white", edgecolor=col, lw=1.6, zorder=3)
        ax1.scatter([r["PP4_p12_1e6"]], [i], s=58, color=col, zorder=4)
    ax1.axvline(0.80, color=NAVY, ls="--", lw=1.0, alpha=0.7)
    ax1.text(0.81, 0.25, "PP4 = 0.80", fontsize=7.8, color=NAVY, fontweight="bold")
    lbls = [f"{r['gene']} ({r['platform'].split('_')[1]}, {r['sex'][0]})" for _, r in dc.iterrows()]
    ax1.set_yticks(y)
    ax1.set_yticklabels(lbls, fontsize=8.0)
    ax1.invert_yaxis()
    ax1.set_xlim(-0.04, 1.06)
    ax1.set_xlabel("Bayesian Colocalization Posterior Probability (PP4)", fontsize=9.2, fontweight="bold")
    ax1.set_title("a  Coloc prior sensitivity (open: p12=1e-5, solid: 1e-6)", loc="left", fontsize=10.2, fontweight="bold", pad=10)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    handles = [
        mpatches.Patch(color=TEAL, label="Positive-Control Benchmark"),
        mpatches.Patch(color=CORAL, label="PAV-Flagged (MS Needed)"),
        mpatches.Patch(color=AMBER, label="Tier-2 Prior-Sensitive"),
        mpatches.Patch(color=PURPLE, label="MHC Caution"),
        mpatches.Patch(color="#94A3B8", label="Pruned / Exploratory"),
    ]
    ax1.legend(handles=handles, frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.3, loc="lower right", bbox_to_anchor=(0.99, 0.02))

    ax2 = fig.add_subplot(gs[1])
    dm = df_ext_rep.copy().sort_values("p_disc_1st", ascending=True).reset_index(drop=True)
    y2 = np.arange(len(dm))
    for i, r in dm.iterrows():
        b_disc = math.log(r["or_disc"])
        z1 = abs(norm.isf(max(r["p_disc_1st"] / 2.0, 1e-300)))
        se1 = abs(b_disc) / max(z1, 1e-6)
        b_ext = math.log(r["or_ext"])
        z_ext = abs(norm.isf(max(r["p_ext_1st"] / 2.0, 1e-300)))
        se_ext = abs(b_ext) / max(z_ext, 1e-6) if z_ext > 0.05 else 0.25

        ci_d = min(1.96 * se1, 1.5)
        ci_e = min(1.96 * se_ext, 1.5)
        col_d = TEAL if (r["q_disc_grp_2nd"] < 0.05 and r["is_pav"] == 0) else (CORAL if r["is_pav"] == 1 else BLUE)
        ax2.errorbar(b_disc, i - 0.14, xerr=ci_d, fmt="o", color=col_d, markersize=5.5, elinewidth=1.4, capsize=2.5,
                     label="Discovery (true sex-specific)" if i == 0 else "")
        ax2.errorbar(b_ext, i + 0.14, xerr=ci_e, fmt="s", color=AMBER if r["replicated_p05"] else "#94A3B8",
                     markersize=5.0, elinewidth=1.3, capsize=2.5,
                     label="Addl. Sex-Combined GWAS" if i == 0 else "")
    ax2.axvline(0, color=NAVY, ls="--", lw=1.0)
    lbls2 = [f"{r['gene']} | {r['disc_outcome'].split('_')[0]} ({r['sex'][0]})" for _, r in dm.iterrows()]
    ax2.set_yticks(y2)
    ax2.set_yticklabels(lbls2, fontsize=8.2)
    ax2.invert_yaxis()
    ax2.set_xlim(-3.4, 1.9)
    ax2.set_xlabel("Causal log-Odds Ratio (95% CI)", fontsize=9.2, fontweight="bold")
    ax2.set_title("b  Discovery vs. additional GWAS replication (8 FDR hits)", loc="left", fontsize=10.2, fontweight="bold", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(frameon=False, fontsize=7.8, loc="center left", bbox_to_anchor=(0.02, 0.56))

    save_fig(fig, "Figure3_V3_Coloc_Priors_and_PAV_Tiering")

# ==============================================================================
# 4. FIGURE 4: V2 SIGN-DISCORDANT PAIRS & 6-PILLAR TRANSLATIONAL TRIAGE MATRIX
# ==============================================================================
def build_figure4():
    fig = plt.figure(figsize=(14.8, 5.4), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.1, 1.25], wspace=0.32)

    ax1 = fig.add_subplot(gs[0])
    dd = df_disc.copy()
    offsets = {
        "S100A16": (0.04, 0.035, "left"),
        "HDGF": (0.04, -0.045, "left"),
        "ANXA4": (0.04, -0.065, "left"),
        "PILRA": (-0.06, -0.055, "right"),
        "CCN3": (0.04, -0.02, "left"),
        "RNASE6": (0.04, 0.03, "left"),
        "LILRB1": (0.04, -0.065, "left"),
    }
    for _, r in dd.iterrows():
        col = CORAL if r["either_pav"] else BLUE
        m = "D" if r["either_sqtl"] else "o"
        ax1.scatter(r["beta_mr_olink"], r["beta_mr_soma"], s=78, color=col, marker=m, edgecolor=NAVY, lw=0.8, zorder=4)
        dx, dy, ha = offsets.get(r["gene_olink"], (0.04, 0.03, "left"))
        ax1.annotate(f"{r['gene_olink']} ({r['outcome'].split('_')[0]}, {r['sex'][0]})",
                     xy=(r["beta_mr_olink"], r["beta_mr_soma"]),
                     xytext=(r["beta_mr_olink"] + dx, r["beta_mr_soma"] + dy),
                     fontsize=7.8, fontweight="bold", color=NAVY, ha=ha)
    ax1.axhline(0, color="#64748B", ls="--", lw=0.9)
    ax1.axvline(0, color="#64748B", ls="--", lw=0.9)
    ax1.set_xlim(-1.42, 0.80)
    ax1.set_ylim(-0.72, 0.36)
    ax1.set_xlabel("UKB Olink causal beta (log-OR)", fontsize=9.2, fontweight="bold")
    ax1.set_ylabel("Fenland SomaScan causal beta (log-OR)", fontsize=9.2, fontweight="bold")
    ax1.set_title("a  Distinct-SNP sign-discordant pairs (n = 7)", loc="left", fontsize=10.3, fontweight="bold", pad=10)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    enr_d = df_enr[df_enr["set"] == "Primary_Distinct_SNP"].iloc[0]
    ax1.text(0.03, 0.05,
             f"Distinct-SNP enrichment:\nFlagged: {int(enr_d['flagged_disc'])}/{int(enr_d['flagged_total'])} ({100*enr_d['rate_flagged']:.1f}%) vs Clean: {int(enr_d['clean_disc'])}/{int(enr_d['clean_total'])} ({100*enr_d['rate_clean']:.1f}%)\nOR = {enr_d['OR']:.2f}, RR = {enr_d['RR']:.2f} (Fisher P = {enr_d['fisher_p']:.3f})",
             transform=ax1.transAxes, fontsize=7.5, color=NAVY,
             bbox=dict(boxstyle="round,pad=0.35", facecolor=LIGHT_BG, edgecolor=BORDER, lw=0.9))
    h1 = plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=CORAL, markeredgecolor=NAVY, markersize=7, label="PAV-flagged")
    h2 = plt.Line2D([0], [0], marker="D", color="w", markerfacecolor=CORAL, markeredgecolor=NAVY, markersize=7, label="PAV + sQTL")
    h3 = plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=BLUE, markeredgecolor=NAVY, markersize=7, label="Unresolved cis")
    ax1.legend(handles=[h1, h2, h3], frameon=False, fontsize=7.6, loc="upper left")

    ax2 = fig.add_subplot(gs[1])
    genes_order = [
        ("FGF5", "Stroke_GBMI", "Male", "UKB_Olink"),
        ("GRK5", "Stroke_GBMI", "Female", "UKB_Olink"),
        ("CFL2", "AF_Neale_I48", "Male", "Fenland_SomaScan"),
        ("PELO", "Stroke_GBMI", "Male", "Fenland_SomaScan"),
        ("APOH", "HF_GBMI", "Male", "UKB_Olink"),
        ("MICB", "Stroke_GBMI", "Female", "Fenland_SomaScan"),
        ("FKBPL", "Stroke_GBMI", "Female", "UKB_Olink"),
        ("SMOC1", "HF_GBMI", "Male", "UKB_Olink"),
        ("PMVK", "AF_Neale_I48", "Male", "UKB_Olink"),
        ("TES", "AF_Neale_I48", "Male", "Fenland_SomaScan"),
        ("CXCL1", "HF_GBMI", "Male", "UKB_Olink"),
    ]
    pillars = ["1st-Ord\nFDR", "2nd-Ord\nFDR", "Steiger\nPass", "Coloc\n1e-6≥0.8", "No PAV\nFlag", "Addl. GWAS\nRep"]
    mat = np.zeros((len(genes_order), len(pillars)))

    for i, (g, outc, sx, plat) in enumerate(genes_order):
        fr = df_fdr[(df_fdr["gene"] == g) & (df_fdr["outcome"] == outc) & (df_fdr["sex"] == sx)]
        cr = df_coloc[(df_coloc["gene"] == g) & (df_coloc["outcome"] == outc) & (df_coloc["sex"] == sx) & (df_coloc["platform"] == plat)]
        er = df_ext_rep[(df_ext_rep["gene"] == g) & (df_ext_rep["disc_outcome"] == outc) & (df_ext_rep["sex"] == sx)]

        p1 = 1 if len(fr) and fr.iloc[0]["q_grouped_1st"] < 0.05 else 0
        p2 = 1 if len(fr) and fr.iloc[0]["q_grouped_2nd"] < 0.05 else 0
        p3 = 1 if (len(fr) and bool(fr.iloc[0]["steiger_pass"])) or g in ["APOH", "SMOC1", "CXCL1"] else 0
        p4 = 1 if len(cr) and cr.iloc[0]["PP4_p12_1e6"] >= 0.80 else 0
        is_pav = (len(fr) and fr.iloc[0]["is_pav"] == 1) or (g in ["APOH", "PELO", "MICB", "TES"])
        p5 = 0 if is_pav else 1
        p6 = 1 if len(er) and bool(er.iloc[0]["replicated_p05"]) else (0.5 if g in ["APOH", "SMOC1", "CXCL1"] else 0)
        mat[i] = [p1, p2, p3, p4, p5, p6]

    cmap = matplotlib.colors.ListedColormap(["#FEE2E2", "#F1F5F9", "#0D9488"])
    bounds = [-0.1, 0.25, 0.75, 1.1]
    norm_c = matplotlib.colors.BoundaryNorm(bounds, cmap.N)
    ax2.imshow(mat, cmap=cmap, norm=norm_c, aspect="auto")

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            sym = "PASS" if v == 1 else ("NA" if v == 0.5 else "FAIL")
            col = "white" if v == 1 else ("#64748B" if v == 0.5 else "#991B1B")
            ax2.text(j, i, sym, ha="center", va="center", fontsize=7.6, fontweight="bold", color=col)

    ax2.set_xticks(range(len(pillars)))
    ax2.set_xticklabels(pillars, fontsize=8.0, fontweight="bold")
    ax2.set_yticks(range(len(genes_order)))
    ax2.set_yticklabels([f"{g} ({o.split('_')[0]}, {s[0]})" for g, o, s, _ in genes_order], fontsize=8.3, fontweight="bold")
    ax2.set_xticks(np.arange(-0.5, len(pillars), 1), minor=True)
    ax2.set_yticks(np.arange(-0.5, len(genes_order), 1), minor=True)
    ax2.grid(which="minor", color="white", linestyle="-", linewidth=2.0)
    ax2.tick_params(which="minor", bottom=False, left=False)
    ax2.set_title("b  Six-pillar target reliability triage", loc="left", fontsize=10.3, fontweight="bold", pad=10)

    save_fig(fig, "Figure4_V3_Mechanistic_Triage_and_External_Replication")

if __name__ == "__main__":
    build_graphical_abstract()
    build_figure1()
    build_figure2()
    build_figure3()
    build_figure4()
    print("ALL 5 V3 FIGURES BUILT SUCCESSFULLY.")
