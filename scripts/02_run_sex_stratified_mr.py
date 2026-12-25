#!/usr/bin/env python3
"""
Step 2 of Phase 1: Proteome-wide sex-stratified two-sample MR (Wald ratio + Steiger directionality),
sex-heterogeneity testing (Z_het, P_het, BH q_het), and cross-platform concordance
(UKB Olink vs Fenland SomaScan on shared UniProt IDs).
"""
import os, json
import numpy as np
import pandas as pd
from scipy.stats import norm, pearsonr, spearmanr

BASE = "."
EXP_DIR = f"{BASE}/data/exposures"
OUT_DIR = f"{BASE}/data/outcomes"
RES_DIR = f"{BASE}/results"
os.makedirs(RES_DIR, exist_ok=True)

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def is_palindromic(a1, a2):
    return {a1, a2} in ({"A", "T"}, {"C", "G"})

def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = q
    return out

def harmonize_pair(exp_ea, exp_oa, exp_eaf, out_ea, out_oa, out_eaf):
    """Returns (flip_sign, status): flip_sign in {+1, -1} or None if excluded."""
    if not (exp_ea in COMP and exp_oa in COMP and out_ea in COMP and out_oa in COMP):
        # Indels: only allow exact direct or swapped match
        if exp_ea == out_ea and exp_oa == out_oa:
            return 1, "indel_direct"
        if exp_ea == out_oa and exp_oa == out_ea:
            return -1, "indel_swapped"
        return None, "indel_mismatch"

    pal = is_palindromic(exp_ea, exp_oa)
    if pal:
        if not (np.isfinite(exp_eaf) and np.isfinite(out_eaf)):
            return None, "palindromic_missing_eaf"
        if (0.42 < exp_eaf < 0.58) or (0.42 < out_eaf < 0.58):
            return None, "palindromic_ambiguous_eaf"
        # Check strand via EAF
        if exp_ea == out_ea and exp_oa == out_oa:
            if abs(exp_eaf - out_eaf) <= 0.15:
                return 1, "palindromic_direct"
            elif abs(exp_eaf - (1.0 - out_eaf)) <= 0.15:
                return -1, "palindromic_strand_flip"
            return None, "palindromic_eaf_discordant"
        elif exp_ea == out_oa and exp_oa == out_ea:
            if abs(exp_eaf - (1.0 - out_eaf)) <= 0.15:
                return -1, "palindromic_swapped"
            elif abs(exp_eaf - out_eaf) <= 0.15:
                return 1, "palindromic_swapped_strand_flip"
            return None, "palindromic_eaf_discordant"
        return None, "palindromic_allele_mismatch"
    else:
        if exp_ea == out_ea and exp_oa == out_oa:
            return 1, "direct"
        if exp_ea == out_oa and exp_oa == out_ea:
            return -1, "swapped"
        cea, coa = COMP[exp_ea], COMP[exp_oa]
        if cea == out_ea and coa == out_oa:
            return 1, "complement_direct"
        if cea == out_oa and coa == out_ea:
            return -1, "complement_swapped"
        return None, "allele_mismatch"

def main():
    inst = pd.read_csv(f"{EXP_DIR}/unified_cis_pqtl_instruments.tsv", sep="\t", dtype={"chr": str, "probe_chr": str})
    out = pd.read_csv(f"{OUT_DIR}/extracted_outcomes_for_instruments.tsv", sep="\t", dtype={"chr": str})
    # Drop low_conf variants in Neale Lab? Keep flag and exclude low_conf=True for clean QC
    n_lowconf = int(out["low_conf"].sum())
    out = out[~out["low_conf"]].copy()
    # Deduplicate outcome by (outcome, sex, rsid) keeping highest n_case + n_ctrl (or first biallelic match)
    out = out.drop_duplicates(subset=["outcome", "sex", "rsid"], keep="first")
    print(f"Loaded {len(inst)} instruments, {len(out)} clean outcome-variant rows (dropped {n_lowconf} low_conf)")

    # Build fast lookup: (outcome, sex, rsid) -> row dict
    out_lookup = {}
    for row in out.itertuples(index=False):
        out_lookup[(row.outcome, row.sex, row.rsid)] = row

    outcomes = ["AF_Neale_I48", "HF_GBMI", "Stroke_GBMI", "I63_Neale"]
    harm_stats = {}
    mr_rows = []

    for outcome in outcomes:
        for sex in ["Female", "Male"]:
            for platform, p_df in inst.groupby("platform"):
                key = f"{platform}|{outcome}|{sex}"
                counts = {"total": len(p_df), "matched_rsid": 0, "harmonized": 0, "excluded": 0, "reasons": {}}
                for row in p_df.itertuples(index=False):
                    o = out_lookup.get((outcome, sex, row.rsid))
                    if o is None:
                        continue
                    counts["matched_rsid"] += 1
                    flip, reason = harmonize_pair(
                        str(row.ea).upper(), str(row.oa).upper(), float(row.eaf) if pd.notna(row.eaf) else np.nan,
                        str(o.ea).upper(), str(o.oa).upper(), float(o.eaf) if pd.notna(o.eaf) else np.nan
                    )
                    if flip is None:
                        counts["excluded"] += 1
                        counts["reasons"][reason] = counts["reasons"].get(reason, 0) + 1
                        continue
                    b_exp = float(row.beta_F if sex == "Female" else row.beta_M)
                    se_exp = float(row.se_F if sex == "Female" else row.se_M)
                    n_exp = int(row.n_F if sex == "Female" else row.n_M)
                    if se_exp <= 0 or b_exp == 0 or not np.isfinite(b_exp) or not np.isfinite(se_exp):
                        continue
                    f_sex = (b_exp / se_exp) ** 2
                    if f_sex <= 10.0:
                        counts["excluded"] += 1
                        counts["reasons"]["weak_F_in_sex"] = counts["reasons"].get("weak_F_in_sex", 0) + 1
                        continue

                    b_out = flip * float(o.beta)
                    se_out = float(o.se)
                    b_mr = b_out / b_exp
                    se_mr = abs(se_out / b_exp)
                    se_mr_2nd = np.sqrt((se_out / b_exp) ** 2 + (b_out ** 2 * se_exp ** 2) / (b_exp ** 4))
                    z_mr = b_mr / se_mr
                    p_mr = float(2.0 * norm.sf(abs(z_mr)))

                    # Steiger R^2 check
                    z_exp = b_exp / se_exp
                    z_out = b_out / se_out
                    n_eff_out = 4.0 / (1.0 / o.n_case + 1.0 / o.n_ctrl)
                    r2_exp = (z_exp ** 2) / (z_exp ** 2 + max(n_exp - 2, 1))
                    r2_out = (z_out ** 2) / (z_out ** 2 + max(n_eff_out - 2, 1))
                    steiger_pass = bool(r2_exp > r2_out)

                    counts["harmonized"] += 1
                    mr_rows.append({
                        "platform": platform,
                        "outcome": outcome,
                        "sex": sex,
                        "assay_id": row.assay_id,
                        "gene": row.gene,
                        "Target": row.Target,
                        "UniProt": row.UniProt,
                        "rsid": row.rsid,
                        "chr": row.chr,
                        "pos": row.pos,
                        "ea": row.ea,
                        "oa": row.oa,
                        "eaf_exp": row.eaf,
                        "eaf_out": o.eaf,
                        "harm_status": reason,
                        "beta_exp": b_exp,
                        "se_exp": se_exp,
                        "fstat_sex": f_sex,
                        "beta_out": b_out,
                        "se_out": se_out,
                        "pval_out": o.pval,
                        "beta_mr": b_mr,
                        "se_mr": se_mr,
                        "se_mr_2nd": se_mr_2nd,
                        "z_mr": z_mr,
                        "pval_mr": p_mr,
                        "or_mr": float(np.exp(np.clip(b_mr, -10, 10))),
                        "r2_exp": r2_exp,
                        "r2_out": r2_out,
                        "steiger_pass": steiger_pass,
                        "exp_source": row.exp_source,
                        "is_koprulu_sdpqtl": bool(row.is_koprulu_sdpqtl)
                    })
                harm_stats[key] = counts

    mr_df = pd.DataFrame(mr_rows)

    # Compute BH FDR within each (platform x sex x outcome) family
    mr_df["qval_mr"] = np.nan
    for (plat, outc, sex), grp in mr_df.groupby(["platform", "outcome", "sex"]):
        mr_df.loc[grp.index, "qval_mr"] = bh_fdr(grp["pval_mr"].values)

    mr_df.to_csv(f"{RES_DIR}/phase1_mr_all_results.tsv", sep="\t", index=False)

    fdr_hits = mr_df[mr_df["qval_mr"] < 0.05].sort_values(["outcome", "platform", "sex", "pval_mr"])
    fdr_hits.to_csv(f"{RES_DIR}/phase1_mr_fdr_hits.tsv", sep="\t", index=False)

    # Sex-heterogeneity table: pivot Female and Male per (platform, outcome, assay_id)
    f_sub = mr_df[mr_df["sex"] == "Female"].set_index(["platform", "outcome", "assay_id"])
    m_sub = mr_df[mr_df["sex"] == "Male"].set_index(["platform", "outcome", "assay_id"])
    common_idx = f_sub.index.intersection(m_sub.index)

    het_rows = []
    for idx in common_idx:
        rf = f_sub.loc[idx]
        rm = m_sub.loc[idx]
        b_diff = rm["beta_mr"] - rf["beta_mr"]
        se_diff = np.sqrt(rm["se_mr"] ** 2 + rf["se_mr"] ** 2)
        z_het = b_diff / se_diff
        p_het = float(2.0 * norm.sf(abs(z_het)))
        # Direction classification
        pf, pm = rf["pval_mr"], rm["pval_mr"]
        bf, bm = rf["beta_mr"], rm["beta_mr"]
        if p_het < 0.05 and (pf < 0.05 or pm < 0.05):
            if pf < 0.05 and pm < 0.05 and np.sign(bf) != np.sign(bm):
                dclass = "Opposite-direction"
            elif pf < 0.05 and (pm >= 0.05 or abs(bf) > abs(bm)):
                dclass = "Female-specific"
            else:
                dclass = "Male-specific"
        elif pf < 0.05 and pm < 0.05 and np.sign(bf) == np.sign(bm):
            dclass = "Sex-shared"
        else:
            dclass = "Null_or_Weak"

        het_rows.append({
            "platform": idx[0], "outcome": idx[1], "assay_id": idx[2],
            "gene": rf["gene"], "Target": rf["Target"], "UniProt": rf["UniProt"],
            "rsid": rf["rsid"], "is_koprulu_sdpqtl": rf["is_koprulu_sdpqtl"],
            "exp_source": rf["exp_source"],
            "beta_F": bf, "se_F": rf["se_mr"], "z_F": rf["z_mr"], "p_F": pf, "q_F": rf["qval_mr"], "steiger_F": rf["steiger_pass"],
            "beta_M": bm, "se_M": rm["se_mr"], "z_M": rm["z_mr"], "p_M": pm, "q_M": rm["qval_mr"], "steiger_M": rm["steiger_pass"],
            "beta_diff_M_minus_F": b_diff, "se_diff": se_diff, "z_het": z_het, "p_het": p_het,
            "direction_class": dclass
        })

    het_df = pd.DataFrame(het_rows)
    het_df["q_het"] = np.nan
    for (plat, outc), grp in het_df.groupby(["platform", "outcome"]):
        het_df.loc[grp.index, "q_het"] = bh_fdr(grp["p_het"].values)

    het_df.to_csv(f"{RES_DIR}/phase1_sex_heterogeneity_all.tsv", sep="\t", index=False)
    het_hits = het_df[(het_df["p_het"] < 0.05) & ((het_df["p_F"] < 0.05) | (het_df["p_M"] < 0.05))].sort_values("p_het")
    het_hits.to_csv(f"{RES_DIR}/phase1_sex_heterogeneity_hits.tsv", sep="\t", index=False)

    # Cross-platform concordance on shared UniProt IDs within each (outcome x sex)
    xp_rows = []
    xp_summary = {}
    valid_u = mr_df[mr_df["UniProt"].notna() & (mr_df["UniProt"] != "") & (mr_df["UniProt"] != "NA")].copy()
    # Keep 1 strongest cis-pQTL assay per (platform, outcome, sex, UniProt)
    valid_u = valid_u.sort_values("fstat_sex", ascending=False).drop_duplicates(
        subset=["platform", "outcome", "sex", "UniProt"], keep="first"
    )

    for outcome in outcomes:
        for sex in ["Female", "Male"]:
            sub = valid_u[(valid_u["outcome"] == outcome) & (valid_u["sex"] == sex)]
            ol = sub[sub["platform"] == "UKB_Olink"].set_index("UniProt")
            so = sub[sub["platform"] == "Fenland_SomaScan"].set_index("UniProt")
            shared = ol.index.intersection(so.index)
            if len(shared) < 5:
                continue
            zo = ol.loc[shared, "z_mr"].values
            zs = so.loc[shared, "z_mr"].values
            pr, pp = pearsonr(zo, zs)
            sr, sp = spearmanr(zo, zs)

            n_tier1 = 0
            n_sign_disc = 0
            n_plat_spec = 0
            n_same_snp = 0
            for u in shared:
                ro = ol.loc[u]
                rs_row = so.loc[u]
                same_snp = (ro["rsid"] == rs_row["rsid"])
                if same_snp:
                    n_same_snp += 1
                po, ps = ro["pval_mr"], rs_row["pval_mr"]
                qo, qs = ro["qval_mr"], rs_row["qval_mr"]
                bo, bs = ro["beta_mr"], rs_row["beta_mr"]
                same_dir = (np.sign(bo) == np.sign(bs))

                if ((qo < 0.05 and ps < 0.05 and same_dir) or (qs < 0.05 and po < 0.05 and same_dir)):
                    cls = "Tier1_Concordant"
                    n_tier1 += 1
                elif (po < 0.05 and ps < 0.05 and not same_dir):
                    cls = "Sign_Discordant"
                    n_sign_disc += 1
                elif ((qo < 0.05 and (ps >= 0.05 or not same_dir)) or (qs < 0.05 and (po >= 0.05 or not same_dir))):
                    cls = "Platform_Specific"
                    n_plat_spec += 1
                elif (po < 0.05 and ps < 0.05 and same_dir):
                    cls = "Concordant_Nominal"
                else:
                    cls = "Null"

                xp_rows.append({
                    "outcome": outcome, "sex": sex, "UniProt": u,
                    "gene_olink": ro["gene"], "gene_soma": rs_row["gene"],
                    "assay_olink": ro["assay_id"], "assay_soma": rs_row["assay_id"],
                    "rsid_olink": ro["rsid"], "rsid_soma": rs_row["rsid"], "same_rsid": same_snp,
                    "beta_olink": bo, "se_olink": ro["se_mr"], "z_olink": ro["z_mr"], "p_olink": po, "q_olink": qo,
                    "beta_soma": bs, "se_soma": rs_row["se_mr"], "z_soma": rs_row["z_mr"], "p_soma": ps, "q_soma": qs,
                    "same_direction": same_dir, "xp_class": cls
                })

            xp_summary[f"{outcome}|{sex}"] = {
                "n_shared_uniprot": int(len(shared)),
                "n_same_lead_rsid": int(n_same_snp),
                "pearson_r_z": round(float(pr), 4),
                "pearson_p": float(pp),
                "spearman_rho_z": round(float(sr), 4),
                "spearman_p": float(sp),
                "n_tier1_concordant": int(n_tier1),
                "n_sign_discordant": int(n_sign_disc),
                "n_platform_specific": int(n_plat_spec)
            }

    xp_df = pd.DataFrame(xp_rows)
    xp_df.to_csv(f"{RES_DIR}/phase1_cross_platform_concordance.tsv", sep="\t", index=False)

    with open(f"{RES_DIR}/phase1_summary_metrics.json", "w") as f:
        json.dump({
            "harmonization_stats": harm_stats,
            "fdr_hit_counts": {f"{k[0]}|{k[1]}|{k[2]}": int(v) for k, v in fdr_hits.groupby(["platform", "outcome", "sex"]).size().items()},
            "sex_het_p05_counts": {f"{k[0]}|{k[1]}": int(v) for k, v in het_hits.groupby(["platform", "outcome"]).size().items()},
            "sex_het_q05_counts": {f"{k[0]}|{k[1]}": int(v) for k, v in het_df[het_df["q_het"] < 0.05].groupby(["platform", "outcome"]).size().items()},
            "cross_platform_summary": xp_summary
        }, f, indent=2)

    print("=== PHASE 1 MR COMPLETE ===")
    print("Total MR tests:", len(mr_df), "| FDR q<0.05 hits:", len(fdr_hits))
    print("FDR hits by (platform, outcome, sex):")
    print(fdr_hits.groupby(["platform", "outcome", "sex"]).size())
    print("\nSex-het (P_het<0.05 & min(P_F,P_M)<0.05):", len(het_hits), "| q_het<0.05:", int((het_df["q_het"] < 0.05).sum()))
    print("\nCross-platform summary:")
    for k, v in xp_summary.items():
        print(f"  {k}: n={v['n_shared_uniprot']}, r={v['pearson_r_z']} (rho={v['spearman_rho_z']}), Tier1={v['n_tier1_concordant']}, SignDisc={v['n_sign_discordant']}, PlatSpec={v['n_platform_specific']}")

if __name__ == "__main__":
    main()
