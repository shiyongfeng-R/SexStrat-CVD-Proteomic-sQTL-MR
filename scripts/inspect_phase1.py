import pandas as pd, json
RES = "./results"

fdr = pd.read_csv(f"{RES}/phase1_mr_fdr_hits.tsv", sep="\t")
all_mr = pd.read_csv(f"{RES}/phase1_mr_all_results.tsv", sep="\t")
het = pd.read_csv(f"{RES}/phase1_sex_heterogeneity_hits.tsv", sep="\t")
xp = pd.read_csv(f"{RES}/phase1_cross_platform_concordance.tsv", sep="\t")

print("=== 1. ALL FDR q < 0.05 HITS (n=" + str(len(fdr)) + ") ===")
cols = ["platform", "outcome", "sex", "gene", "UniProt", "assay_id", "rsid", "beta_mr", "se_mr", "or_mr", "pval_mr", "qval_mr", "fstat_sex", "steiger_pass", "is_koprulu_sdpqtl"]
print(fdr[cols].to_string(index=False))

print("\n=== 2. TOP 10 HF_GBMI HITS (lowest P) ===")
hf_top = all_mr[all_mr["outcome"] == "HF_GBMI"].sort_values("pval_mr").head(10)
print(hf_top[cols].to_string(index=False))

print("\n=== 3. TOP 15 SEX-HETEROGENEOUS HITS (P_het < 0.05 & min(P_F,P_M) < 0.05, primary outcomes) ===")
het_prim = het[het["outcome"].isin(["AF_Neale_I48", "HF_GBMI", "Stroke_GBMI"])].head(15)
hcols = ["platform", "outcome", "gene", "UniProt", "rsid", "beta_F", "p_F", "q_F", "beta_M", "p_M", "q_M", "z_het", "p_het", "q_het", "direction_class", "is_koprulu_sdpqtl"]
print(het_prim[hcols].to_string(index=False))

print("\n=== 4. ALL SIGN-DISCORDANT & PLATFORM-SPECIFIC CROSS-PLATFORM HITS ===")
xp_disc = xp[xp["xp_class"].isin(["Sign_Discordant", "Platform_Specific", "Tier1_Concordant"])].sort_values(["xp_class", "outcome", "sex"])
xcols = ["xp_class", "outcome", "sex", "UniProt", "gene_olink", "rsid_olink", "rsid_soma", "same_rsid", "beta_olink", "p_olink", "q_olink", "beta_soma", "p_soma", "q_soma"]
print(xp_disc[xcols].to_string(index=False))

print("\n=== 5. ALSO CHECK FDR HITS THAT ARE IN SHARED UNIPROT ===")
shared_u = set(xp["UniProt"])
fdr_shared = fdr[fdr["UniProt"].isin(shared_u)]
print(f"FDR hits in shared UniProt: {len(fdr_shared)} / {len(fdr)}")
for _, r in fdr_shared.iterrows():
    sub = xp[(xp["outcome"] == r["outcome"]) & (xp["sex"] == r["sex"]) & (xp["UniProt"] == r["UniProt"])]
    if len(sub):
        print(sub[xcols].to_string(index=False))
