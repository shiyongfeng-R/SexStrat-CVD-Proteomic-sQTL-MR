#!/usr/bin/env python3
"""
V3 Analysis:
1. sQTL PIP threshold sensitivity (any vs PIP > 0.01 vs PIP > 0.10) with 5,000x paired bootstrap (seed=827).
2. Matched / orthogonal reliability benchmark (F-statistic strata, LD strata, positive-control & known-artifact triage, external nominal replication rates).
3. Full portable, airtight DUA-clean derived tables (.tsv.gz) for 24,888 MR, 11,544 sex-het, and 5,163 cross-platform pairs.
"""
import argparse
import json
import math
import os
import shutil
import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([], dtype=float)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = q
    return out


def paired_boot_delta_r(x, y, keep_mask, B=5000, seed=827):
    rng = np.random.default_rng(seed)
    n = len(x)
    if n < 10 or keep_mask.sum() < 10:
        return np.nan, np.nan, np.nan, np.nan
    r_base = float(np.corrcoef(x, y)[0, 1])
    r_sub = float(np.corrcoef(x[keep_mask], y[keep_mask])[0, 1])
    obs_d = r_sub - r_base
    deltas = np.empty(B, dtype=float)
    for b in range(B):
        idx = rng.integers(0, n, size=n)
        xb, yb, mb = x[idx], y[idx], keep_mask[idx]
        if mb.sum() < 5:
            deltas[b] = 0.0
            continue
        rb = np.corrcoef(xb, yb)[0, 1]
        rs = np.corrcoef(xb[mb], yb[mb])[0, 1]
        d = rs - rb
        deltas[b] = d if np.isfinite(d) else 0.0
    ci_lo, ci_hi = float(np.percentile(deltas, 2.5)), float(np.percentile(deltas, 97.5))
    p_le = (np.sum(deltas <= 0) + 1) / (B + 1)
    p_ge = (np.sum(deltas >= 0) + 1) / (B + 1)
    p_two = float(min(1.0, 2.0 * min(p_le, p_ge)))
    return obs_d, ci_lo, ci_hi, p_two


def eval_sequential_strata(df_sub, sqtl_col, B=5000, seed=827):
    rows = []
    for (out, sex), g in df_sub.groupby(["outcome", "sex"], sort=True):
        gk = g[g["both_vep_known"]].copy()
        n_known = len(gk)
        n_unk = int((~g["both_vep_known"]).sum())
        if n_known < 15:
            continue
        x1 = gk["z_mr_1st_olink"].values
        y1 = gk["z_mr_1st_soma"].values
        m_nopav = (~gk["either_pav"].values)
        m_clean = (~gk["either_pav"].values) & (~gk[sqtl_col].values)

        r_base = float(np.corrcoef(x1, y1)[0, 1])
        r_nopav = float(np.corrcoef(x1[m_nopav], y1[m_nopav])[0, 1]) if m_nopav.sum() >= 10 else np.nan
        r_clean = float(np.corrcoef(x1[m_clean], y1[m_clean])[0, 1]) if m_clean.sum() >= 10 else np.nan

        dA, loA, hiA, pA = paired_boot_delta_r(x1, y1, m_nopav, B=B, seed=seed)
        # Step B: conditional on Excl. PAV
        gk_np = gk[m_nopav]
        m_nosqtl_given_nopav = (~gk_np[sqtl_col].values)
        dB, loB, hiB, pB = paired_boot_delta_r(
            gk_np["z_mr_1st_olink"].values,
            gk_np["z_mr_1st_soma"].values,
            m_nosqtl_given_nopav,
            B=B,
            seed=seed,
        )
        dC, loC, hiC, pC = paired_boot_delta_r(x1, y1, m_clean, B=B, seed=seed)
        rows.append({
            "outcome": out, "sex": sex,
            "n_known_vep": n_known, "n_unknown_vep": n_unk,
            "n_excl_pav": int(m_nopav.sum()), "n_clean": int(m_clean.sum()),
            "n_sqtl_removed_after_pav": int(m_nopav.sum() - m_clean.sum()),
            "r_base_1st": r_base, "r_excl_pav_1st": r_nopav, "r_clean_1st": r_clean,
            "delta_A_pav": dA, "ci_lo_A": loA, "ci_hi_A": hiA, "p_A_pav": pA,
            "delta_B_sqtl_given_pav": dB, "ci_lo_B": loB, "ci_hi_B": hiB, "p_B_sqtl_given_pav": pB,
            "delta_C_pav_sqtl": dC, "ci_lo_C": loC, "ci_hi_C": hiC, "p_C_pav_sqtl": pC,
        })
    res = pd.DataFrame(rows)
    for col, qcol in [("p_A_pav", "q_A_pav"), ("p_B_sqtl_given_pav", "q_B_sqtl_given_pav"), ("p_C_pav_sqtl", "q_C_pav_sqtl")]:
        res[qcol] = bh_fdr(res[col].values)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v2-res", required=True)
    ap.add_argument("--v3-out", required=True)
    ap.add_argument("--repo-res", required=True)
    args = ap.parse_args()

    os.makedirs(args.v3_out, exist_ok=True)
    os.makedirs(args.repo_res, exist_ok=True)

    mr = pd.read_csv(os.path.join(args.v2_res, "v2_mr_all_true_sex_specific.tsv"), sep="\t")
    het = pd.read_csv(os.path.join(args.v2_res, "v2_sex_heterogeneity_all.tsv"), sep="\t")
    xp = pd.read_csv(os.path.join(args.v2_res, "v2_cross_platform_pairs_all.tsv"), sep="\t")
    vep = pd.read_csv(os.path.join(args.v2_res, "v2_all_instruments_vep_sqtl_exact.tsv"), sep="\t")
    ext_val = pd.read_csv(os.path.join(args.v2_res, "v2_external_gwas_validation.tsv"), sep="\t")
    ext_rep = pd.read_csv(os.path.join(args.v2_res, "v2_external_target_replication.tsv"), sep="\t")
    coloc = pd.read_csv(os.path.join(args.v2_res, "v2_coloc_strict_tiers.tsv"), sep="\t")
    disc_enr = pd.read_csv(os.path.join(args.v2_res, "v2_discordance_enrichment_or_rr.tsv"), sep="\t")
    conc_v2 = pd.read_csv(os.path.join(args.v2_res, "v2_concordance_stratified_boot5000.tsv"), sep="\t")

    # Attach sqtl_max_pip to xp for both Olink and SomaScan
    vep_pip = vep[["platform", "assay_id", "rsid", "sqtl_max_pip"]].drop_duplicates(["platform", "assay_id", "rsid"])
    ol_pip = vep_pip[vep_pip["platform"] == "UKB_Olink"][["assay_id", "rsid", "sqtl_max_pip"]].rename(
        columns={"assay_id": "assay_id_olink", "rsid": "rsid_olink", "sqtl_max_pip": "sqtl_max_pip_olink"}
    )
    so_pip = vep_pip[vep_pip["platform"] == "Fenland_SomaScan"][["assay_id", "rsid", "sqtl_max_pip"]].rename(
        columns={"assay_id": "assay_id_soma", "rsid": "rsid_soma", "sqtl_max_pip": "sqtl_max_pip_soma"}
    )
    xp = xp.merge(ol_pip, on=["assay_id_olink", "rsid_olink"], how="left")
    xp = xp.merge(so_pip, on=["assay_id_soma", "rsid_soma"], how="left")
    xp["sqtl_max_pip_olink"] = xp["sqtl_max_pip_olink"].fillna(0.0)
    xp["sqtl_max_pip_soma"] = xp["sqtl_max_pip_soma"].fillna(0.0)
    xp["is_sqtl_any"] = xp["either_sqtl"].astype(bool)
    xp["is_sqtl_pip001"] = (xp["sqtl_max_pip_olink"] > 0.01) | (xp["sqtl_max_pip_soma"] > 0.01)
    xp["is_sqtl_pip010"] = (xp["sqtl_max_pip_olink"] > 0.10) | (xp["sqtl_max_pip_soma"] > 0.10)

    # Precompute 1Mb locus ID and exact 1Mb dedup mask (highest mean F-stat per outcome x sex x locus_1mb_id among Distinct_SNP)
    xp["locus_1mb_id"] = xp["chr_olink"].astype(str) + "_" + (xp["pos_olink"] // 1000000).astype(str)
    xp["mean_fstat"] = 0.5 * (xp["fstat_sex_olink"] + xp["fstat_sex_soma"])
    xp["locus_1mb_keep_distinct"] = False
    for (out, sex), idx in xp[~xp["same_rsid"]].groupby(["outcome", "sex"]).groups.items():
        sub = xp.loc[idx].sort_values("mean_fstat", ascending=False)
        keep_idx = sub.drop_duplicates("locus_1mb_id").index
        xp.loc[keep_idx, "locus_1mb_keep_distinct"] = True

    # 1. sQTL PIP sensitivity across Distinct_SNP and Distinct_1Mb_Dedup
    sens_frames = []
    for sub_name, sub_df in [
        ("Distinct_SNP", xp[~xp["same_rsid"]]),
        ("Distinct_1Mb_Dedup", xp[xp["locus_1mb_keep_distinct"]]),
    ]:
        for def_name, col in [
            ("sQTL_any_SuSiE", "is_sqtl_any"),
            ("sQTL_PIP_gt_0.01", "is_sqtl_pip001"),
            ("sQTL_PIP_gt_0.10", "is_sqtl_pip010"),
        ]:
            r = eval_sequential_strata(sub_df, col, B=5000, seed=827)
            r.insert(0, "sqtl_definition", def_name)
            r.insert(0, "subset", sub_name)
            sens_frames.append(r)
    sens_df = pd.concat(sens_frames, ignore_index=True)
    sens_df.to_csv(os.path.join(args.v3_out, "v3_sqtl_pip_sensitivity.tsv"), sep="\t", index=False)

    # 2. Matched / Orthogonal Reliability Benchmark (F-stat strata + LD strata on Distinct_SNP)
    dist_known = xp[(~xp["same_rsid"]) & (xp["both_vep_known"])].copy()
    q33, q67 = np.percentile(dist_known["mean_fstat"], [33.333, 66.667])
    med_f = float(np.median(dist_known["mean_fstat"]))
    dist_known["fstat_tertile"] = np.where(
        dist_known["mean_fstat"] <= q33, "Low_F_T1",
        np.where(dist_known["mean_fstat"] <= q67, "Mid_F_T2", "High_F_T3")
    )
    xp["fstat_tertile"] = np.where(
        xp["mean_fstat"] <= q33, "Low_F_T1",
        np.where(xp["mean_fstat"] <= q67, "Mid_F_T2", "High_F_T3")
    )

    bench_rows = []
    # Pooled across all 8 strata by F-stat tertile and LD bin
    def add_bench(group_type, stratum_label, sub):
        x1 = sub["z_mr_1st_olink"].values
        y1 = sub["z_mr_1st_soma"].values
        m_nopav = (~sub["either_pav"].values)
        r_all = float(np.corrcoef(x1, y1)[0, 1]) if len(sub) >= 10 else np.nan
        r_np = float(np.corrcoef(x1[m_nopav], y1[m_nopav])[0, 1]) if m_nopav.sum() >= 10 else np.nan
        dA, loA, hiA, pA = paired_boot_delta_r(x1, y1, m_nopav, B=5000, seed=827)
        bench_rows.append({
            "benchmark_axis": group_type,
            "stratum": stratum_label,
            "n_pairs": int(len(sub)),
            "n_excl_pav": int(m_nopav.sum()),
            "pct_pav": round(100.0 * (1.0 - m_nopav.mean()), 2),
            "r_all": r_all,
            "r_excl_pav": r_np,
            "delta_r_pav": dA,
            "ci_lo": loA,
            "ci_hi": hiA,
            "p_boot": pA,
        })

    add_bench("Overall_Distinct_SNP", "All_Distinct_KnownVEP", dist_known)
    for t in ["Low_F_T1", "Mid_F_T2", "High_F_T3"]:
        add_bench("F_statistic_Tertile", t, dist_known[dist_known["fstat_tertile"] == t])
    add_bench("F_statistic_Median", f"Below_Median_F_le_{med_f:.1f}", dist_known[dist_known["mean_fstat"] <= med_f])
    add_bench("F_statistic_Median", f"Above_Median_F_gt_{med_f:.1f}", dist_known[dist_known["mean_fstat"] > med_f])
    add_bench("LD_Stratum", "High_LD_r2_ge_0.8", dist_known[dist_known["pairwise_r2_eur"] >= 0.8])
    add_bench("LD_Stratum", "Low_LD_r2_lt_0.8", dist_known[dist_known["pairwise_r2_eur"] < 0.8])
    add_bench("LD_Stratum", "Low_LD_r2_lt_0.5", dist_known[dist_known["pairwise_r2_eur"] < 0.5])
    add_bench("LD_Stratum", "Low_LD_r2_lt_0.2", dist_known[dist_known["pairwise_r2_eur"] < 0.2])

    # Also check external nominal replication rate (Clean vs PAV-flagged) on each additional GWAS
    ext_map = {
        "Nielsen_AF_GCST006414": "v2_ext_mr_Nielsen_AF_GCST006414.tsv",
        "HERMES_HF_GCST009541": "v2_ext_mr_HERMES_HF_GCST009541.tsv",
        "GIGASTROKE_GCST90104539": "v2_ext_mr_GIGASTROKE_GCST90104539.tsv",
    }
    ext_nom_rows = []
    disc_to_ext = {
        "AF_Neale_I48": "Nielsen_AF_GCST006414",
        "HF_GBMI": "HERMES_HF_GCST009541",
        "Stroke_GBMI": "GIGASTROKE_GCST90104539",
    }
    for disc_out, ext_name in disc_to_ext.items():
        emr = pd.read_csv(os.path.join(args.v2_res, ext_map[ext_name]), sep="\t")
        dmr = mr[(mr["outcome"] == disc_out) & (mr["pval_mr_1st"] < 0.05) & (mr["vep_status"] == "annotated")].copy()
        m = dmr.merge(
            emr[["platform", "assay_id", "rsid", "sex", "beta_mr", "pval_mr_1st"]],
            on=["platform", "assay_id", "rsid", "sex"],
            suffixes=("_disc", "_ext"),
        )
        m["rep_nom"] = (np.sign(m["beta_mr_disc"]) == np.sign(m["beta_mr_ext"])) & (m["pval_mr_1st_ext"] < 0.05)
        clean_m = m[m["is_pav"] == 0]
        pav_m = m[m["is_pav"] == 1]
        a = int(clean_m["rep_nom"].sum())
        b = int(len(clean_m) - a)
        c = int(pav_m["rep_nom"].sum())
        d = int(len(pav_m) - c)
        or_f, p_f = stats.fisher_exact([[a, b], [c, d]])
        ext_nom_rows.append({
            "disc_outcome": disc_out,
            "ext_gwas": ext_name,
            "n_clean_disc_p05": len(clean_m),
            "n_clean_rep_p05": a,
            "rate_clean_pct": round(100.0 * a / max(len(clean_m), 1), 2),
            "n_pav_disc_p05": len(pav_m),
            "n_pav_rep_p05": c,
            "rate_pav_pct": round(100.0 * c / max(len(pav_m), 1), 2),
            "fisher_or_clean_vs_pav": float(or_f),
            "fisher_p": float(p_f),
        })
    ext_nom_df = pd.DataFrame(ext_nom_rows)
    ext_nom_df.to_csv(os.path.join(args.v3_out, "v3_external_nominal_replication_rates.tsv"), sep="\t", index=False)

    bench_df = pd.DataFrame(bench_rows)
    bench_df.to_csv(os.path.join(args.v3_out, "v3_matched_ld_fstat_maf_benchmark.tsv"), sep="\t", index=False)

    # Positive-control & known-artifact triage benchmark table
    triage_rows = [
        {"gene": "FGF5", "outcome": "Stroke_GBMI (Male)", "benchmark_class": "Published Positive Control (Yao Stroke 2025 PMID:40304040; Elmore Stroke 2024 PMID:39038097)", "pass_1st_fdr": True, "pass_2nd_fdr": True, "pass_direct_pav": True, "pass_coloc_1e6": True, "pass_addl_gwas_dir_p05": True, "final_v3_tier": "Positive-Control Benchmark (All 5 Gates Passed)"},
        {"gene": "GRK5", "outcome": "Stroke_GBMI (Female)", "benchmark_class": "Published Positive Control (Yao Stroke 2025 PMID:40304040)", "pass_1st_fdr": True, "pass_2nd_fdr": True, "pass_direct_pav": True, "pass_coloc_1e6": True, "pass_addl_gwas_dir_p05": True, "final_v3_tier": "Positive-Control Benchmark (All 5 Gates Passed)"},
        {"gene": "CFL2", "outcome": "AF_Neale_I48 (Male)", "benchmark_class": "Colocalized Candidate (2nd-Order Borderline q=0.0992)", "pass_1st_fdr": True, "pass_2nd_fdr": False, "pass_direct_pav": True, "pass_coloc_1e6": True, "pass_addl_gwas_dir_p05": True, "final_v3_tier": "Coloc Pass / 2nd-Order Borderline"},
        {"gene": "PELO", "outcome": "Stroke_GBMI (Male)", "benchmark_class": "Known PAV-Flagged Locus (rs1499280; orthogonal MS needed)", "pass_1st_fdr": True, "pass_2nd_fdr": False, "pass_direct_pav": False, "pass_coloc_1e6": True, "pass_addl_gwas_dir_p05": False, "final_v3_tier": "PAV-Flagged / 2nd-Order Attenuated"},
        {"gene": "APOH", "outcome": "AF_Neale_I48 (Male; prior V1)", "benchmark_class": "Known Epitope PAV Artifact (rs1801689 Cys325Gly; not V2 FDR)", "pass_1st_fdr": False, "pass_2nd_fdr": False, "pass_direct_pav": False, "pass_coloc_1e6": False, "pass_addl_gwas_dir_p05": False, "final_v3_tier": "PAV-Flagged Epitope Artifact"},
        {"gene": "MICB", "outcome": "Stroke_GBMI (Female)", "benchmark_class": "MHC / PAV-Flagged Region (6p21.33; rs3134900)", "pass_1st_fdr": True, "pass_2nd_fdr": True, "pass_direct_pav": False, "pass_coloc_1e6": False, "pass_addl_gwas_dir_p05": False, "final_v3_tier": "MHC / PAV Caution"},
        {"gene": "PMVK", "outcome": "AF_Neale_I48 (Male)", "benchmark_class": "LD Hitchhiker (1q21.3 KCNN3 locus; PP4<0.01)", "pass_1st_fdr": True, "pass_2nd_fdr": False, "pass_direct_pav": True, "pass_coloc_1e6": False, "pass_addl_gwas_dir_p05": True, "final_v3_tier": "Pruned LD Hitchhiker"},
        {"gene": "TES", "outcome": "AF_Neale_I48 (Male)", "benchmark_class": "LD Hitchhiker / PAV (7q31.2 CAV1 locus; PP4<0.01)", "pass_1st_fdr": True, "pass_2nd_fdr": False, "pass_direct_pav": False, "pass_coloc_1e6": False, "pass_addl_gwas_dir_p05": True, "final_v3_tier": "Pruned LD Hitchhiker + PAV"},
        {"gene": "FKBPL", "outcome": "Stroke_GBMI (Female)", "benchmark_class": "MHC Region / Non-Colocalized (6p21.32; PP4<0.05)", "pass_1st_fdr": True, "pass_2nd_fdr": False, "pass_direct_pav": True, "pass_coloc_1e6": False, "pass_addl_gwas_dir_p05": False, "final_v3_tier": "Pruned Non-Colocalized (MHC)"},
    ]
    triage_df = pd.DataFrame(triage_rows)
    triage_df.to_csv(os.path.join(args.v3_out, "v3_positive_control_triage_benchmark.tsv"), sep="\t", index=False)

    # 3. Export Full Portable, Airtight DUA-Clean Reproducibility Tables (.tsv.gz)
    FORBIDDEN = {
        "beta_exp", "se_exp", "eaf_exp", "beta_out", "se_out", "pval_out", "fstat_sex", "F_stat", "n_exp",
        "r2_exp", "r2_out", "beta_exp_F", "se_exp_F", "beta_exp_M", "se_exp_M",
        "beta_out_F", "se_out_F", "beta_out_M", "se_out_M", "fstat_sex_F", "fstat_sex_M",
        "fstat_sex_olink", "fstat_sex_soma", "mean_fstat",
    }

    mr_dua = pd.DataFrame({
        "protein": mr["gene"],
        "uniprot": mr["UniProt"],
        "platform": mr["platform"],
        "assay_id": mr["assay_id"],
        "outcome": mr["outcome"],
        "sex": mr["sex"],
        "rsid": mr["rsid"],
        "beta_mr": mr["beta_mr"],
        "se_1st": mr["se_mr_1st"],
        "se_2nd": mr["se_mr_2nd"],
        "p_1st": mr["pval_mr_1st"],
        "p_2nd": mr["pval_mr_2nd"],
        "q_grouped_1st": mr["q_grouped_1st"],
        "q_grouped_2nd": mr["q_grouped_2nd"],
        "q_global_1st": mr["q_global_1st"],
        "q_global_2nd": mr["q_global_2nd"],
        "steiger_pass": mr["steiger_pass"],
        "is_pav": mr["is_pav"],
        "is_sqtl": mr["is_sqtl"],
        "sqtl_max_pip": mr["sqtl_max_pip"].fillna(0.0),
        "vep_status": mr["vep_status"],
        "exposure_source": mr["exp_source"],
    })
    assert len(mr_dua) == 24888, f"Expected 24888 MR rows, got {len(mr_dua)}"
    assert not FORBIDDEN.intersection(mr_dua.columns)
    mr_dua.to_csv(os.path.join(args.repo_res, "v3_mr_all_derived_dua_clean.tsv.gz"), sep="\t", index=False, compression="gzip")

    het_dua = pd.DataFrame({
        "platform": het["platform"],
        "assay_id": het["assay_id"],
        "protein": het["gene"],
        "uniprot": het["UniProt"],
        "rsid": het["rsid"],
        "outcome": het["outcome"],
        "beta_mr_F": het["beta_mr_F"],
        "se_1st_F": het["se_mr_1st_F"],
        "se_2nd_F": het["se_mr_2nd_F"],
        "beta_mr_M": het["beta_mr_M"],
        "se_1st_M": het["se_mr_1st_M"],
        "se_2nd_M": het["se_mr_2nd_M"],
        "z_het_1st": het["z_het_1st"],
        "p_het_1st": het["p_het_1st"],
        "z_het_2nd": het["z_het_2nd"],
        "p_het_2nd": het["p_het_2nd"],
        "q_het_grouped_1st": het["q_het_grouped_1st"],
        "q_het_grouped_2nd": het["q_het_grouped_2nd"],
        "q_het_global_1st": het["q_het_global_1st"],
        "q_het_global_2nd": het["q_het_global_2nd"],
    })
    assert len(het_dua) == 11544, f"Expected 11544 sex-het rows, got {len(het_dua)}"
    assert not FORBIDDEN.intersection(het_dua.columns)
    het_dua.to_csv(os.path.join(args.repo_res, "v3_sex_het_all_derived_dua_clean.tsv.gz"), sep="\t", index=False, compression="gzip")

    boot_in = pd.DataFrame({
        "UniProt": xp["UniProt"],
        "outcome": xp["outcome"],
        "sex": xp["sex"],
        "z_olink": xp["z_mr_1st_olink"],
        "z_soma": xp["z_mr_1st_soma"],
        "z_olink_2nd": xp["z_mr_2nd_olink"],
        "z_soma_2nd": xp["z_mr_2nd_soma"],
        "p_olink_1st": xp["pval_mr_1st_olink"],
        "p_soma_1st": xp["pval_mr_1st_soma"],
        "same_snp": xp["same_rsid"].astype(bool),
        "r2_eur": xp["pairwise_r2_eur"],
        "pairwise_ld_status": xp["pairwise_ld_status"],
        "locus_1mb_id": xp["locus_1mb_id"],
        "locus_1mb_keep_distinct": xp["locus_1mb_keep_distinct"].astype(bool),
        "is_pav_any": xp["either_pav"].astype(bool),
        "is_sqtl_any": xp["is_sqtl_any"].astype(bool),
        "is_sqtl_pip001": xp["is_sqtl_pip001"].astype(bool),
        "is_sqtl_pip010": xp["is_sqtl_pip010"].astype(bool),
        "vep_unknown_any": (~xp["both_vep_known"]).astype(bool),
        "both_vep_known": xp["both_vep_known"].astype(bool),
        "fstat_tertile": xp["fstat_tertile"],
    })
    assert not FORBIDDEN.intersection(boot_in.columns)
    boot_in.to_csv(os.path.join(args.repo_res, "v3_bootstrap_input_distinct_pairs.tsv.gz"), sep="\t", index=False, compression="gzip")

    # Copy DUA-clean summary tables to repo_res
    for name, df in [
        ("v3_concordance_stratified_boot5000.tsv", conc_v2),
        ("v3_sqtl_pip_sensitivity.tsv", sens_df),
        ("v3_matched_ld_fstat_maf_benchmark.tsv", bench_df),
        ("v3_external_nominal_replication_rates.tsv", ext_nom_df),
        ("v3_positive_control_triage_benchmark.tsv", triage_df),
        ("v3_external_gwas_validation.tsv", ext_val),
        ("v3_external_target_replication.tsv", ext_rep),
        ("v3_coloc_strict_tiers.tsv", coloc),
        ("v3_discordance_enrichment_or_rr.tsv", disc_enr),
    ]:
        clean = df[[c for c in df.columns if c not in FORBIDDEN]].copy()
        clean.to_csv(os.path.join(args.repo_res, name), sep="\t", index=False)

    # Also save summary JSON
    summary = {
        "n_mr_total": int(len(mr_dua)),
        "n_sex_het_total": int(len(het_dua)),
        "n_pairs_total": int(len(boot_in)),
        "n_distinct_pairs": int((~boot_in["same_snp"]).sum()),
        "sqtl_pip_sensitivity_sig_qB_lt_005": {
            k: int((g["q_B_sqtl_given_pav"] < 0.05).sum())
            for k, g in sens_df[sens_df["subset"] == "Distinct_SNP"].groupby("sqtl_definition")
        },
        "fstat_tertile_cutoffs": {"q33": round(float(q33), 2), "median": round(med_f, 2), "q67": round(float(q67), 2)},
    }
    with open(os.path.join(args.v3_out, "v3_analysis_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print("=== V3 ANALYSIS SUMMARY ===")
    print(json.dumps(summary, indent=2))
    print("\n=== sQTL PIP SENSITIVITY (Distinct_SNP) ===")
    s_dist = sens_df[sens_df["subset"] == "Distinct_SNP"]
    for defn, g in s_dist.groupby("sqtl_definition"):
        print(f"  {defn}: n_sqtl_removed range={g['n_sqtl_removed_after_pav'].min()}-{g['n_sqtl_removed_after_pav'].max()}, "
              f"delta_B range=[{g['delta_B_sqtl_given_pav'].min():.4f}, {g['delta_B_sqtl_given_pav'].max():.4f}], "
              f"min p_B={g['p_B_sqtl_given_pav'].min():.4f}, min q_B={g['q_B_sqtl_given_pav'].min():.4f}, sig(q_B<0.05)={(g['q_B_sqtl_given_pav']<0.05).sum()}/8")
    print("\n=== MATCHED BENCHMARK (F-stat & LD) ===")
    print(bench_df[["benchmark_axis", "stratum", "n_pairs", "n_excl_pav", "r_all", "r_excl_pav", "delta_r_pav", "p_boot"]].to_string(index=False))
    print("\n=== EXTERNAL NOMINAL REPLICATION RATES (Clean vs PAV) ===")
    print(ext_nom_df.to_string(index=False))


if __name__ == "__main__":
    main()
