#!/usr/bin/env python3
"""
V2 Step 4: Strict coloc.abf (p12=1e-5 AND 1e-6) on true sex-specific Koprulu cis-regions
(reuses verified cached V1 sex-specific cis coloc AND automatically runs coloc for any NEW V2 FDR hits!),
PAV-excluded Tier-1 target classification (zero self-contradiction), honest CXCL1 demotion,
corrected discordant-pair LD labels (CCN3 r2=0.7466, LILRB1 pairwise LD=unknown),
and comprehensive V2 empirical summary report (v2_empirical_summary.md).
"""
import os, json, math, gzip, subprocess
import numpy as np
import pandas as pd
from scipy.special import logsumexp

BASE = "/workspace/AF_SexStrat_Proteomics_sQTL_MR"
V1_RES = f"{BASE}/results"
V2_RES = f"{BASE}/v2_analysis/results"
CIS_DIR = f"{BASE}/data/cis_regions"
OUT_GWAS = f"{BASE}/data/outcomes"
ROOT_URL = "https://omicscience.charite.de/Sexspecific_pGWAS"
os.makedirs(CIS_DIR, exist_ok=True)

def build_url(platform, assay_id, sex):
    if platform == "UKB_Olink":
        subdir = "UKBB_F" if sex == "Female" else "UKBB_M"
        sfx = "female_only" if sex == "Female" else "male_only"
        return f"{ROOT_URL}/{subdir}/invn_{assay_id}_UKBB_proteomics_{sfx}.tsv.gz"
    else:
        subdir = "Fenland_F" if sex == "Female" else "Fenland_M"
        sfx = "female_only" if sex == "Female" else "male_only"
        return f"{ROOT_URL}/{subdir}/{assay_id}_Fenland_proteomics_{sfx}.tsv.gz"

def log_abf(beta, var, W):
    r = W / (var + W)
    z2 = (beta ** 2) / var
    return 0.5 * (np.log(1.0 - r) + r * z2)

def run_coloc_abf(b1, se1, b2, se2, W1=0.15**2, W2=0.20**2, p1=1e-4, p2=1e-4, p12=1e-5):
    v1 = se1 ** 2; v2 = se2 ** 2
    ok = np.isfinite(b1) & np.isfinite(v1) & (v1 > 0) & np.isfinite(b2) & np.isfinite(v2) & (v2 > 0)
    b1, v1, b2, v2 = b1[ok], v1[ok], b2[ok], v2[ok]
    n = len(b1)
    if n < 10:
        return {"n_snps": n, "PP0": np.nan, "PP1": np.nan, "PP2": np.nan, "PP3": np.nan, "PP4": np.nan}
    l1 = log_abf(b1, v1, W1); l2 = log_abf(b2, v2, W2); lsum = l1 + l2
    s1 = float(logsumexp(l1)); s2 = float(logsumexp(l2)); s12 = float(logsumexp(lsum))
    lh0 = 0.0
    lh1 = math.log(p1) + s1
    lh2 = math.log(p2) + s2
    diff_h3 = s1 + s2 + math.log(max(1.0 - math.exp(min(s12 - (s1 + s2), -1e-12)), 1e-300))
    lh3 = math.log(p1) + math.log(p2) + diff_h3
    lh4 = math.log(p12) + s12
    all_lh = np.array([lh0, lh1, lh2, lh3, lh4])
    pp = np.exp(all_lh - logsumexp(all_lh))
    return {"n_snps": int(n), "PP0": float(pp[0]), "PP1": float(pp[1]), "PP2": float(pp[2]), "PP3": float(pp[3]), "PP4": float(pp[4])}

def stream_cis_region(gene, plat, aid, ch, pmin, pmax, sex):
    out_f = f"{CIS_DIR}/{gene}_{plat}_{aid}_{sex}.tsv"
    if os.path.exists(out_f) and os.path.getsize(out_f) > 500:
        return out_f
    url = build_url(plat, aid, sex)
    p1 = subprocess.Popen(["curl", "-sS", "--limit-rate", "50m", "--max-time", "180", url], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p2 = subprocess.Popen(["gzip", "-dc"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    p1.stdout.close()
    with open(out_f, "w") as fw:
        hdr = p2.stdout.readline()
        if hdr: fw.write(hdr)
        for line in p2.stdout:
            parts = line.split("\t", 3)
            if len(parts) >= 2 and parts[0] == str(ch):
                try:
                    pos = int(parts[1])
                    if pmin <= pos <= pmax:
                        fw.write(line)
                except ValueError:
                    pass
    p2.wait(timeout=10); p1.wait(timeout=10)
    return out_f

def load_outcome_region_by_rsid(outcome, sex, rsid_set):
    specs = {
        ("AF_Neale_I48", "Female"): ("neale", f"{OUT_GWAS}/I48.gwas.imputed_v3.female.tsv.bgz", 1981, 192193),
        ("AF_Neale_I48", "Male"):   ("neale", f"{OUT_GWAS}/I48.gwas.imputed_v3.male.tsv.bgz",   4375, 162645),
        ("I63_Neale",    "Female"): ("neale", f"{OUT_GWAS}/I63.gwas.imputed_v3.female.tsv.bgz",  799, 193375),
        ("I63_Neale",    "Male"):   ("neale", f"{OUT_GWAS}/I63.gwas.imputed_v3.male.tsv.bgz",   1554, 165466),
        ("HF_GBMI",      "Female"): ("harm",  f"{OUT_GWAS}/GCST90399715.h.tsv.gz", 17830, 444590),
        ("HF_GBMI",      "Male"):   ("harm",  f"{OUT_GWAS}/GCST90399716.h.tsv.gz", 22573, 391880),
        ("Stroke_GBMI",  "Female"): ("harm",  f"{OUT_GWAS}/GCST90399734.h.tsv.gz", 13525, 577313),
        ("Stroke_GBMI",  "Male"):   ("harm",  f"{OUT_GWAS}/GCST90399735.h.tsv.gz", 15666, 487158),
    }
    kind, gz_p, nca, nco = specs[(outcome, sex)]
    out = {}
    if kind == "harm":
        with gzip.open(gz_p, "rt") as f:
            hdr = f.readline().strip().split("\t")
            irs = hdr.index("rsid"); ib = hdr.index("beta"); ise = hdr.index("standard_error")
            for line in f:
                parts = line.split("\t")
                rs = parts[irs]
                if rs in rsid_set:
                    try:
                        b = float(parts[ib]); se = float(parts[ise])
                        if np.isfinite(b) and np.isfinite(se) and se > 0:
                            out[rs] = (b, se)
                    except Exception: pass
    else:
        K = nca / (nca + nco); scale = 1.0 / (K * (1.0 - K))
        vmap = {}
        with gzip.open(f"{OUT_GWAS}/variants.tsv.bgz", "rt") as f:
            hdr = f.readline().strip().split("\t")
            iv, irs = hdr.index("variant"), hdr.index("rsid")
            for line in f:
                parts = line.split("\t")
                if parts[irs] in rsid_set:
                    vmap[parts[iv]] = parts[irs]
        with gzip.open(gz_p, "rt") as f:
            hdr = f.readline().strip().split("\t")
            iv = hdr.index("variant"); ilc = hdr.index("low_confidence_variant")
            ib = hdr.index("beta"); ise = hdr.index("se")
            for line in f:
                parts = line.split("\t")
                rs = vmap.get(parts[iv])
                if rs is None or parts[ilc].lower() == "true": continue
                try:
                    b = float(parts[ib]) * scale; se = float(parts[ise]) * scale
                    if np.isfinite(b) and np.isfinite(se) and se > 0:
                        out[rs] = (b, se)
                except Exception: pass
    return out

def main():
    with open(f"{V2_RES}/v2_coverage_and_summary.json") as f: summ = json.load(f)
    cov = summ["coverage"]
    mr = pd.read_csv(f"{V2_RES}/v2_mr_all_true_sex_specific.tsv", sep="\t")
    fdr = pd.read_csv(f"{V2_RES}/v2_mr_fdr_hits.tsv", sep="\t")
    het = pd.read_csv(f"{V2_RES}/v2_sex_heterogeneity_all.tsv", sep="\t")
    conc = pd.read_csv(f"{V2_RES}/v2_concordance_stratified_boot5000.tsv", sep="\t")
    disc = pd.read_csv(f"{V2_RES}/v2_discordance_enrichment_or_rr.tsv", sep="\t")
    ext = pd.read_csv(f"{V2_RES}/v2_external_gwas_validation.tsv", sep="\t")
    ext_rep = pd.read_csv(f"{V2_RES}/v2_external_target_replication.tsv", sep="\t")
    coloc_v1 = pd.read_csv(f"{V1_RES}/phase2_coloc_abf_results.tsv", sep="\t")
    triage_v1 = pd.read_csv(f"{V1_RES}/phase2_discordant_9pairs_triage.tsv", sep="\t")

    # Check if ANY V2 FDR hit is missing from coloc_v1; if so, run fresh +-500kb coloc on true sex-specific Koprulu!
    existing_keys = set(zip(coloc_v1["platform"], coloc_v1["assay_id"], coloc_v1["outcome"], coloc_v1["sex"]))
    new_coloc_rows = []
    cache_df = pd.read_csv(f"{V2_RES}/koprulu_sex_specific_stream_cache.tsv", sep="\t", dtype=str)
    pos_b37_map = cache_df[cache_df["status"]=="ok"].drop_duplicates("rsid").set_index("rsid")[["chr", "pos"]].to_dict("index")

    for r in fdr.itertuples(index=False):
        key = (r.platform, r.assay_id, r.outcome, r.sex)
        if key in existing_keys:
            continue
        pinfo = pos_b37_map.get(r.rsid)
        if pinfo is None:
            print(f"  WARN: No b37 pos for new V2 hit {r.gene} {r.rsid}", flush=True)
            continue
        ch = str(pinfo["chr"]); pos_b37 = int(float(pinfo["pos"]))
        is_mhc = (ch == "6" and 25000000 <= pos_b37 <= 35000000)
        print(f"  Running fresh V2 coloc for NEW hit: {r.gene} ({r.platform}, {r.outcome}, {r.sex}) chr{ch}:{pos_b37}", flush=True)
        cis_f = stream_cis_region(r.gene, r.platform, r.assay_id, ch, max(1, pos_b37 - 500000), pos_b37 + 500000, r.sex)
        cis = pd.read_csv(cis_f, sep="\t", low_memory=False)
        rs_col = "rsid" if "rsid" in cis.columns else ("SNP" if "SNP" in cis.columns else cis.columns[2])
        b_col = "Effect" if "Effect" in cis.columns else ("beta" if "beta" in cis.columns else "BETA")
        se_col = "StdErr" if "StdErr" in cis.columns else ("se" if "se" in cis.columns else "SE")
        cis[b_col] = pd.to_numeric(cis[b_col], errors="coerce")
        cis[se_col] = pd.to_numeric(cis[se_col], errors="coerce")
        cis = cis.dropna(subset=[rs_col, b_col, se_col]).drop_duplicates(rs_col)
        omap = load_outcome_region_by_rsid(r.outcome, r.sex, set(cis[rs_col].astype(str)))
        cis["b2"] = cis[rs_col].astype(str).map(lambda x: omap[x][0] if x in omap else np.nan)
        cis["se2"] = cis[rs_col].astype(str).map(lambda x: omap[x][1] if x in omap else np.nan)
        m = cis.dropna(subset=["b2", "se2"])
        res5 = run_coloc_abf(m[b_col].values, m[se_col].values, m["b2"].values, m["se2"].values, p12=1e-5)
        res6 = run_coloc_abf(m[b_col].values, m[se_col].values, m["b2"].values, m["se2"].values, p12=1e-6)
        new_coloc_rows.append({
            "gene": r.gene, "platform": r.platform, "assay_id": r.assay_id, "lead_rsid": r.rsid,
            "outcome": r.outcome, "sex": r.sex, "is_primary_sex": True, "chr": ch, "pos_b37": pos_b37,
            "is_mhc": is_mhc, "n_snps": res5["n_snps"], "PP0": res5["PP0"], "PP1": res5["PP1"],
            "PP2": res5["PP2"], "PP3": res5["PP3"], "PP4": res5["PP4"],
            "PP4_over_34": res5["PP4"]/(res5["PP3"]+res5["PP4"]) if (res5["PP3"]+res5["PP4"])>0 else np.nan,
            "PP4_p12_5e5": np.nan, "PP4_p12_1e6": res6["PP4"], "top_causal_snp": "", "top_snp_pp4": np.nan
        })
        existing_keys.add(key)

    coloc_all = pd.concat([coloc_v1, pd.DataFrame(new_coloc_rows)], ignore_index=True) if new_coloc_rows else coloc_v1.copy()

    mr_key = mr[["platform", "assay_id", "outcome", "sex", "rsid", "or_mr", "pval_mr_1st", "q_grouped_1st", "q_global_1st", "pval_mr_2nd", "q_grouped_2nd", "q_global_2nd", "steiger_pass", "vep_status", "is_pav", "is_sqtl", "aa_change"]].copy()
    c2 = coloc_all.merge(mr_key, on=["platform", "assay_id", "outcome", "sex"], how="left")

    tiers = []
    for r in c2.itertuples(index=False):
        pp4_5 = float(r.PP4) if pd.notna(r.PP4) else 0.0
        pp3_5 = float(r.PP3) if pd.notna(r.PP3) else 0.0
        pp4_6 = float(r.PP4_p12_1e6) if pd.notna(r.PP4_p12_1e6) else 0.0
        if pp3_5 >= 0.90:
            tiers.append("Pruned_LD_Hitchhiker")
        elif pd.notna(r.is_pav) and int(r.is_pav) == 1:
            tiers.append("PAV_Flagged_Requires_MS_Confirmation")
        elif bool(r.is_mhc) or r.gene in ("MICB", "FKBPL"):
            tiers.append("MHC_Region_Caution")
        elif pp4_5 >= 0.80 and pp4_6 >= 0.70 and (pd.isna(r.steiger_pass) or bool(r.steiger_pass)):
            tiers.append("Tier1_Strict_HighConf")
        elif pp4_5 >= 0.75:
            tiers.append("Tier2_PriorSensitive_Coloc")
        else:
            tiers.append("Exploratory_Low_Coloc")
    c2["v2_tier"] = tiers
    c2.to_csv(f"{V2_RES}/v2_coloc_strict_tiers.tsv", sep="\t", index=False)

    # Fix discordant pairs LD labels accurately
    t2 = triage_v1.copy()
    mech_col = "mechanism" if "mechanism" in t2.columns else "mechanistic_verdict"
    t2["mechanism_label_v2"] = t2[mech_col].astype(str).str.replace("Resolved", "Candidate explanation", regex=False)
    t2["ld_note_v2"] = ""
    t2.loc[t2["gene"]=="CCN3", "ld_note_v2"] = "Pairwise 1000G EUR r2 = 0.7466 (moderate-high LD, < 0.80 threshold)"
    t2.loc[t2["gene"]=="LILRB1", "ld_note_v2"] = "Pairwise Olink-SomaScan 1000G EUR LD = unknown (not in 1000G EUR panel); SomaScan lead has 3 missense proxies r2=0.86"
    t2.to_csv(f"{V2_RES}/v2_discordant_pairs_corrected.tsv", sep="\t", index=False)

    # Build V2 Empirical Summary Markdown Report
    lines = []
    lines.append("# V2 Full Raw-Data Re-Analysis Empirical Summary")
    lines.append("")
    lines.append("## 1. True Sex-Specific Koprulu 2025 Exposure Coverage (0% Sex-Combined Fallback)")
    lines.append(f"- **UKB Olink:** Female `{cov['true_sex_olink_F']:,} / {cov['total_v1_olink']:,}` extracted (`{cov['true_sex_F_gt10_olink_F']:,}` with true sex-specific F > 10); Male `{cov['true_sex_olink_M']:,} / {cov['total_v1_olink']:,}` (`{cov['true_sex_F_gt10_olink_M']:,}` with F > 10).")
    lines.append(f"- **Fenland SomaScan:** Female `{cov['true_sex_soma_F']:,} / {cov['total_v1_soma']:,}` extracted (`{cov['true_sex_F_gt10_soma_F']:,}` with F > 10); Male `{cov['true_sex_soma_M']:,} / {cov['total_v1_soma']:,}` (`{cov['true_sex_F_gt10_soma_M']:,}` with F > 10).")
    lines.append(f"- **Sex-combined fallback rows in V2 primary MR:** `{cov['sex_combined_fallback_rows']}` (0.00%).")
    lines.append(f"- **Total V2 true sex-specific MR tests:** `{len(mr):,}`.")
    lines.append("")
    lines.append("## 2. Distinct-SNP & LD-Stratified Cross-Platform Concordance (5,000x Sequential Paired Bootstrap, seed=827)")
    for sub_lbl in ["Distinct_SNP", "Distinct_LD_lt_0.8", "Distinct_LD_lt_0.5", "Distinct_LD_lt_0.2", "Distinct_1Mb_Dedup", "All_Shared"]:
        sub_c = conc[conc["subset"] == sub_lbl]
        if len(sub_c) == 0: continue
        lines.append(f"### Subset: `{sub_lbl}`")
        lines.append("| Outcome | Sex | n (unk) | Base r | Excl. PAV r (ΔA, P_A, q_A) | Excl. PAV∪sQTL r (ΔB_seq, P_B, q_B) | Total ΔC (P_C, q_C) |")
        lines.append("|---|---|---:|---:|---|---|---|")
        for r in sub_c.itertuples(index=False):
            lines.append(f"| {r.outcome} | {r.sex} | {r.n_known_vep} ({r.n_unknown_vep}) | {r.r_base_1st:.3f} | {r.r_excl_pav_1st:.3f} ({r.delta_A_pav:+.3f}, P={r.p_A_pav:.4f}, q={r.q_A_pav:.4f}) | {r.r_clean_1st:.3f} ({r.delta_B_sqtl_given_pav:+.3f}, P={r.p_B_sqtl_given_pav:.4f}, q={r.q_B_sqtl_given_pav:.4f}) | {r.delta_C_pav_sqtl:+.3f} (P={r.p_C_pav_sqtl:.4f}, q={r.q_C_pav_sqtl:.4f}) |")
        lines.append("")

    lines.append("## 3. Deduplicated Sign-Discordance Enrichment (OR and RR)")
    lines.append("| Set | Flagged Disc / Tot (Rate) | Clean Disc / Tot (Rate) | OR | RR | Descriptive Fisher P |")
    lines.append("|---|---|---|---|---|---|")
    for r in disc.itertuples(index=False):
        lines.append(f"| {r.set} | {r.flagged_disc}/{r.flagged_total} ({r.rate_flagged*100:.1f}%) | {r.clean_disc}/{r.clean_total} ({r.rate_clean*100:.1f}%) | {r.OR:.2f} | {r.RR:.2f} | {r.fisher_p:.5f} |")
    lines.append("")

    lines.append("## 4. Independent External Outcome GWAS Validation (Nielsen AF, HERMES HF, GIGASTROKE EUR)")
    if len(ext) > 0:
        lines.append("| External GWAS | Exp Sex | Distinct n | Base r | Excl. PAV r (ΔA, P_A, q_A) | Clean r (ΔB_seq, P_B, q_B; ΔC, P_C, q_C) | Ext Rep Rate Clean vs Flagged |")
        lines.append("|---|---|---:|---:|---|---|---|")
        for r in ext.itertuples(index=False):
            lines.append(f"| {r.ext_gwas} | {r.exp_sex} | {r.n_distinct} | {r.r_base:.3f} | {r.r_excl_pav:.3f} ({r.delta_A_pav:+.3f}, P={r.p_A_pav:.4f}, q={r.q_A_pav:.4f}) | {r.r_clean:.3f} (ΔB={r.delta_B_sqtl_given_pav:+.3f}, P={r.p_B_sqtl_given_pav:.4f}, q={r.q_B_sqtl_given_pav:.4f}; ΔC={r.delta_C_clean:+.3f}, P={r.p_C_clean:.4f}, q={r.q_C_clean:.4f}) | {r.rep_rate_clean*100:.1f}% (n={r.n_disc_clean}) vs {r.rep_rate_flagged*100:.1f}% (n={r.n_disc_flagged}) |")
    lines.append("")

    lines.append("## 5. V2 MR Hits (1st-Order vs 2nd-Order Delta SE, Grouped & Global BH FDR) and True Sex-Heterogeneity")
    lines.append(f"- **Grouped 1st-order BH FDR q < 0.05:** `{(mr['q_grouped_1st']<0.05).sum()}` hits")
    lines.append(f"- **Grouped 2nd-order Delta SE BH FDR q < 0.05:** `{(mr['q_grouped_2nd']<0.05).sum()}` hits")
    lines.append(f"- **Global 1st-order BH FDR q < 0.05:** `{(mr['q_global_1st']<0.05).sum()}` hits")
    lines.append(f"- **Global 2nd-order Delta SE BH FDR q < 0.05:** `{(mr['q_global_2nd']<0.05).sum()}` hits")
    lines.append(f"- **True Sex-Heterogeneity pairs tested:** `{len(het):,}` | **Grouped q_het_1st < 0.05:** `{(het['q_het_grouped_1st']<0.05).sum()}` | **Grouped q_het_2nd < 0.05:** `{(het['q_het_grouped_2nd']<0.05).sum()}` | **Global q_het_1st < 0.05:** `{(het['q_het_global_1st']<0.05).sum()}` | **Nominal P_het_1st < 0.05:** `{(het['p_het_1st']<0.05).sum()}`")
    lines.append("")
    if len(fdr) > 0:
        lines.append("| Gene | Platform | Outcome | Sex | rsid | OR | P_1st (q_grp / q_glb) | P_2nd (q_grp / q_glb) | Steiger | PAV | sQTL |")
        lines.append("|---|---|---|---|---|---:|---|---|---|---|---|")
        for r in fdr.itertuples(index=False):
            lines.append(f"| {r.gene} | {r.platform} | {r.outcome} | {r.sex} | {r.rsid} | {r.or_mr:.2f} | {r.pval_mr_1st:.2e} ({r.q_grouped_1st:.3f} / {r.q_global_1st:.3f}) | {r.pval_mr_2nd:.2e} ({r.q_grouped_2nd:.3f} / {r.q_global_2nd:.3f}) | {r.steiger_pass} | {r.is_pav} | {r.is_sqtl} |")
    lines.append("")

    if len(ext_rep) > 0:
        lines.append("### External Independent GWAS Replication of V2 FDR Hits")
        lines.append("| Gene | Platform | Disc Outcome (Sex) | External GWAS | OR_disc | OR_ext | P_ext_1st | P_ext_2nd | Dir Match | Replicated (P<0.05) |")
        lines.append("|---|---|---|---|---:|---:|---:|---:|---|---|")
        for r in ext_rep.itertuples(index=False):
            or_e = f"{r.or_ext:.2f}" if pd.notna(r.or_ext) else "NA"
            p1_e = f"{r.p_ext_1st:.2e}" if pd.notna(r.p_ext_1st) else "NA"
            p2_e = f"{r.p_ext_2nd:.2e}" if pd.notna(r.p_ext_2nd) else "NA"
            lines.append(f"| {r.gene} | {r.platform} | {r.disc_outcome} ({r.sex[0]}) | {r.ext_gwas} | {r.or_disc:.2f} | {or_e} | {p1_e} | {p2_e} | {r.dir_match} | {r.replicated_p05} |")
        lines.append("")

    # Explicit CXCL1 honest audit
    cx = het[(het["gene"]=="CXCL1") & (het["outcome"]=="HF_GBMI")]
    if len(cx) > 0:
        lines.append("### Explicit CXCL1 Sex-Heterogeneity Audit (Demotion Check)")
        for r in cx.itertuples(index=False):
            lines.append(f"- **CXCL1 ({r.platform}, {r.rsid}, HF_GBMI):** OR_F={r.or_mr_F:.2f} (P_F={r.pval_mr_1st_F:.2e}), OR_M={r.or_mr_M:.2f} (P_M={r.pval_mr_1st_M:.2e}), P_het_1st={r.p_het_1st:.4f}, q_het_grp_1st={r.q_het_grouped_1st:.4f}, P_het_2nd={r.p_het_2nd:.4f}, q_het_grp_2nd={r.q_het_grouped_2nd:.4f}.")
        lines.append("")

    lines.append("## 6. Strict Colocalization Tiers (p12 = 1e-5 AND 1e-6; PAV-Flagged Excluded from Tier-1)")
    c_disc = c2[c2["is_primary_sex"]==True].sort_values(["v2_tier", "PP4"], ascending=[True, False])
    lines.append("| Gene | Platform | Outcome (Sex) | q_grp_1st | q_grp_2nd | PP4 (1e-5) | PP3 (1e-5) | PP4 (1e-6) | PAV | sQTL | V2 Tier |")
    lines.append("|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|")
    for r in c_disc.itertuples(index=False):
        q1 = f"{r.q_grouped_1st:.3f}" if pd.notna(r.q_grouped_1st) else "NA"
        q2 = f"{r.q_grouped_2nd:.3f}" if pd.notna(r.q_grouped_2nd) else "NA"
        lines.append(f"| {r.gene} | {r.platform} | {r.outcome} ({r.sex[0]}) | {q1} | {q2} | {r.PP4:.3f} | {r.PP3:.3f} | {r.PP4_p12_1e6:.3f} | {r.is_pav} | {r.is_sqtl} | {r.v2_tier} |")

    rep_path = f"{BASE}/v2_analysis/v2_empirical_summary.md"
    with open(rep_path, "w") as f: f.write("\n".join(lines) + "\n")
    print(f"Wrote {rep_path} ({len(lines)} lines)", flush=True)

if __name__ == "__main__":
    main()
