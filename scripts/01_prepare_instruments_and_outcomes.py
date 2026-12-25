#!/usr/bin/env python3
"""
Step 1 of Phase 1: Prepare unified cis-pQTL instrument tables (UKB Olink & Fenland SomaScan,
incorporating Koprulu 2025 S. Data 3 & 4 exact sex-specific sd-pQTLs) and extract matching
variants from all 8 sex-stratified outcome GWAS files (4 GBMI GRCh38 + 4 Neale UKB GRCh37).
"""
import os, gzip, json
import numpy as np
import pandas as pd
import openpyxl

BASE = "."
EXP_DIR = f"{BASE}/data/exposures"
OUT_DIR = f"{BASE}/data/outcomes"
RES_DIR = f"{BASE}/results"
os.makedirs(RES_DIR, exist_ok=True)

# 1. Load UniProt mappings from Koprulu 2025
olink_map = pd.read_csv(f"{EXP_DIR}/UKBB_Olink_OlinkID_UniProt_mapping.txt", sep="\t")
# Columns: OlinkID, Target, UniProt
olink_map["OlinkID_clean"] = olink_map["OlinkID"].str.replace("^invn_", "", regex=True)

soma_map = pd.read_csv(f"{EXP_DIR}/Fenland_SL_SeqId_UniProt_mapping.txt", sep="\t")
# Columns: SeqId (e.g. 10000-28), Target, TargetFullName, UniProt
soma_map["SeqId_clean"] = "SeqId_" + soma_map["SeqId"].str.replace("-", "_", regex=False)

# 2. Load Koprulu 2025 S. Data 3 (Fenland sd-pQTLs) & S. Data 4 (UKB Olink sd-pQTLs)
wb = openpyxl.load_workbook(f"{EXP_DIR}/41467_2025_59034_MOESM3_ESM.xlsx", read_only=True, data_only=True)

def read_sdata(sheet_name):
    ws = wb[sheet_name]
    rows = list(ws.iter_rows(values_only=True))
    hdr = list(rows[1])
    data = [r for r in rows[2:] if r[0] is not None]
    return pd.DataFrame(data, columns=hdr)

sd_soma = read_sdata("S. Data 3")
sd_olink = read_sdata("S. Data 4")
print(f"Koprulu S. Data 3 (Fenland sd-pQTLs): {len(sd_soma)} rows, cols={list(sd_soma.columns[:22])}")
print(f"Koprulu S. Data 4 (UKB Olink sd-pQTLs): {len(sd_olink)} rows, cols={list(sd_olink.columns[:22])}")

# Check cis/trans column if present
for name, df in [("Fenland sd", sd_soma), ("Olink sd", sd_olink)]:
    cis_cols = [c for c in df.columns if c and ("cis" in str(c).lower() or "type" in str(c).lower() or "het" in str(c).lower() or "diff" in str(c).lower())]
    print(f"  {name} special cols:", cis_cols)
    if cis_cols:
        for c in cis_cols[:3]:
            print(f"    {c} sample:", df[c].value_counts().head(5).to_dict() if df[c].dtype == object else df[c].head(3).tolist())

# 3. Load autosomal lead cis-pQTL tables extracted from UKB_PPP and Pietzner_4979
ukb_cis = pd.read_csv(f"{EXP_DIR}/ukb_ppp_lead_cis_pqtl.tsv", sep="\t", dtype={"chr": str, "probe_chr": str})
ukb_cis["platform"] = "UKB_Olink"
ukb_cis = ukb_cis.merge(olink_map[["OlinkID_clean", "Target", "UniProt"]], left_on="assay_id", right_on="OlinkID_clean", how="left")
ukb_cis["UniProt"] = ukb_cis["UniProt"].fillna("")
ukb_cis["Target"] = ukb_cis["Target"].fillna(ukb_cis["gene"])

fen_cis = pd.read_csv(f"{EXP_DIR}/fenland_pietzner_lead_cis_pqtl.tsv", sep="\t", dtype={"chr": str, "probe_chr": str})
fen_cis["platform"] = "Fenland_SomaScan"
fen_cis = fen_cis.merge(soma_map[["SeqId_clean", "Target", "UniProt"]], left_on="assay_id", right_on="SeqId_clean", how="left")
fen_cis["UniProt"] = fen_cis["UniProt"].fillna("")
fen_cis["Target"] = fen_cis["Target"].fillna(fen_cis["gene"])

# Initialize sex-specific exposure columns (default = combined cis-pQTL; overwritten for Koprulu sd-pQTLs & Phase 1b streamed hits)
for df, n_f, n_m in [(ukb_cis, 24861, 21226), (fen_cis, 4403, 3945)]:
    df["beta_F"] = df["beta"].astype(float)
    df["se_F"] = df["se"].astype(float)
    df["pval_F"] = df["pval"].astype(float)
    df["n_F"] = n_f
    df["beta_M"] = df["beta"].astype(float)
    df["se_M"] = df["se"].astype(float)
    df["pval_M"] = df["pval"].astype(float)
    df["n_M"] = n_m
    df["exp_source"] = "cis_index_combined"
    df["is_koprulu_sdpqtl"] = False

# Merge exact Koprulu sex-specific stats for cis sd-pQTLs
def apply_koprulu_sd(cis_df, sd_df, id_col_sd, platform_name):
    sd_df = sd_df.copy()
    sd_df["clean_id"] = sd_df[id_col_sd].astype(str).str.replace("^invn_", "", regex=True)
    # Keep cis sd-pQTLs (if cis_or_trans column exists, filter to cis; else check chr == probe_chr)
    cis_col = [c for c in sd_df.columns if c and "cis" in str(c).lower()]
    if cis_col:
        sd_cis = sd_df[sd_df[cis_col[0]].astype(str).str.lower().str.contains("cis")].copy()
    else:
        sd_cis = sd_df.copy()
    print(f"{platform_name}: {len(sd_cis)} cis sd-pQTL rows in Koprulu S. Data")
    updated = 0
    added = 0
    existing_ids = set(cis_df["assay_id"])
    new_rows = []
    for _, r in sd_cis.iterrows():
        aid = r["clean_id"]
        rsid = str(r["rsid"]).strip()
        if not rsid.startswith("rs"):
            continue
        bf = float(r["Effect.females"])
        sef = float(r["SE.females"])
        pf = float(r["Pval.females"])
        nf = int(float(r["SampleSize.females"]))
        bm = float(r["Effect.males"])
        sem = float(r["SE.males"])
        pm = float(r["Pval.males"])
        nm = int(float(r["SampleSize.males"]))
        ea = str(r["EA"]).strip().upper()
        oa = str(r["OA"]).strip().upper()
        eaf_raw = r["EAF"].iloc[0] if isinstance(r["EAF"], pd.Series) else r["EAF"]
        eaf = float(eaf_raw) if eaf_raw is not None and str(eaf_raw) not in ("NA", "nan", "") else np.nan
        ch = str(r["chr"]).strip()
        pos = int(float(r["pos"]))
        f_f = (bf / sef) ** 2 if sef > 0 else 0
        f_m = (bm / sem) ** 2 if sem > 0 else 0
        if max(f_f, f_m) <= 10:
            continue
        if aid in existing_ids:
            # Update the matching assay row to use the exact Koprulu sd-pQTL instrument
            idx = cis_df.index[cis_df["assay_id"] == aid][0]
            cis_df.loc[idx, ["rsid", "chr", "pos", "ea", "oa", "eaf"]] = [rsid, ch, pos, ea, oa, eaf]
            cis_df.loc[idx, ["beta_F", "se_F", "pval_F", "n_F"]] = [bf, sef, pf, nf]
            cis_df.loc[idx, ["beta_M", "se_M", "pval_M", "n_M"]] = [bm, sem, pm, nm]
            cis_df.loc[idx, "fstat"] = max(f_f, f_m)
            cis_df.loc[idx, "exp_source"] = "Koprulu2025_sd_pQTL"
            cis_df.loc[idx, "is_koprulu_sdpqtl"] = True
            updated += 1
        else:
            new_rows.append({
                "assay_id": aid, "gene": str(r["Target"]), "probe_chr": ch, "probe_pos": pos,
                "rsid": rsid, "chr": ch, "pos": pos, "ea": ea, "oa": oa, "eaf": eaf,
                "beta": 0.5 * (bf + bm), "se": 0.5 * np.sqrt(sef**2 + sem**2),
                "pval": min(pf, pm), "fstat": max(f_f, f_m), "n_cis_sig": 1,
                "platform": platform_name, "Target": str(r["Target"]), "UniProt": str(r["UniProt"]),
                "beta_F": bf, "se_F": sef, "pval_F": pf, "n_F": nf,
                "beta_M": bm, "se_M": sem, "pval_M": pm, "n_M": nm,
                "exp_source": "Koprulu2025_sd_pQTL", "is_koprulu_sdpqtl": True
            })
            added += 1
    if new_rows:
        cis_df = pd.concat([cis_df, pd.DataFrame(new_rows)], ignore_index=True)
    print(f"  -> updated={updated}, added={added}, total={len(cis_df)}")
    return cis_df

ukb_cis = apply_koprulu_sd(ukb_cis, sd_olink, "OlinkID", "UKB_Olink")
fen_cis = apply_koprulu_sd(fen_cis, sd_soma, "SeqId", "Fenland_SomaScan")

# Drop extra merge columns
keep_cols = [
    "platform", "assay_id", "gene", "Target", "UniProt", "probe_chr", "probe_pos",
    "rsid", "chr", "pos", "ea", "oa", "eaf",
    "beta_F", "se_F", "pval_F", "n_F", "beta_M", "se_M", "pval_M", "n_M",
    "fstat", "n_cis_sig", "exp_source", "is_koprulu_sdpqtl"
]
inst = pd.concat([ukb_cis[keep_cols], fen_cis[keep_cols]], ignore_index=True)
inst.to_csv(f"{EXP_DIR}/unified_cis_pqtl_instruments.tsv", sep="\t", index=False)

# Cross-platform overlap stats
ukb_u = set(ukb_cis["UniProt"].dropna()) - {"", "NA"}
fen_u = set(fen_cis["UniProt"].dropna()) - {"", "NA"}
shared_u = ukb_u & fen_u
ukb_g = set(ukb_cis["gene"].dropna()) - {"", "NA"}
fen_g = set(fen_cis["gene"].dropna()) - {"", "NA"}
shared_g = ukb_g & fen_g
print(f"Instruments saved: UKB_Olink={len(ukb_cis)} ({len(ukb_u)} UniProt), Fenland_SomaScan={len(fen_cis)} ({len(fen_u)} UniProt)")
print(f"Shared Olink ∩ SomaScan: {len(shared_u)} UniProt IDs, {len(shared_g)} gene symbols")

target_rsids = set(inst["rsid"].astype(str))
print(f"Unique target rsIDs to extract from outcomes: {len(target_rsids)}")

# 4. Extract Neale Lab variant -> rsid mapping for target rsIDs
print("Scanning Neale variants.tsv.bgz...")
var_to_info = {}
rsid_to_vars = {}
with gzip.open(f"{OUT_DIR}/variants.tsv.bgz", "rt") as f:
    hdr = f.readline().strip().split("\t")
    idx_var = hdr.index("variant")
    idx_chr = hdr.index("chr")
    idx_pos = hdr.index("pos")
    idx_ref = hdr.index("ref")
    idx_alt = hdr.index("alt")
    idx_rs = hdr.index("rsid")
    idx_af = hdr.index("AF")
    idx_info = hdr.index("info")
    for line in f:
        parts = line.split("\t")
        rs = parts[idx_rs]
        if rs in target_rsids:
            v = parts[idx_var]
            var_to_info[v] = (rs, parts[idx_chr], parts[idx_pos], parts[idx_alt].upper(), parts[idx_ref].upper(), parts[idx_af], parts[idx_info])
            rsid_to_vars.setdefault(rs, []).append(v)

print(f"Matched {len(rsid_to_vars)} / {len(target_rsids)} rsIDs in Neale variants.tsv.bgz ({len(var_to_info)} variant rows)")

out_rows = []

# 5. Extract Neale Lab I48 & I63 (convert linear beta/SE to log-OR via 1/(K*(1-K)))
neale_specs = [
    ("AF_Neale_I48", "Female", "I48.gwas.imputed_v3.female.tsv.bgz", 1981, 192193),
    ("AF_Neale_I48", "Male",   "I48.gwas.imputed_v3.male.tsv.bgz",   4375, 162645),
    ("I63_Neale",    "Female", "I63.gwas.imputed_v3.female.tsv.bgz",  799, 193375),
    ("I63_Neale",    "Male",   "I63.gwas.imputed_v3.male.tsv.bgz",   1554, 165466),
]

for outcome, sex, fname, n_case, n_ctrl in neale_specs:
    n_tot = n_case + n_ctrl
    K = n_case / n_tot
    scale = 1.0 / (K * (1.0 - K))
    matched = 0
    with gzip.open(f"{OUT_DIR}/{fname}", "rt") as f:
        hdr = f.readline().strip().split("\t")
        iv = hdr.index("variant")
        ib = hdr.index("beta")
        ise = hdr.index("se")
        ip = hdr.index("pval")
        ilc = hdr.index("low_confidence_variant")
        for line in f:
            parts = line.split("\t")
            v = parts[iv]
            if v in var_to_info:
                rs, ch, pos, ea, oa, eaf_s, info_s = var_to_info[v]
                b_s, se_s, p_s = parts[ib], parts[ise], parts[ip].strip()
                if b_s in ("NaN", "NA", "") or se_s in ("NaN", "NA", ""):
                    continue
                b_lin = float(b_s)
                se_lin = float(se_s)
                if se_lin <= 0 or not np.isfinite(b_lin) or not np.isfinite(se_lin):
                    continue
                out_rows.append((
                    outcome, sex, rs, ch, pos, ea, oa,
                    float(eaf_s) if eaf_s not in ("NA", "NaN", "") else np.nan,
                    b_lin * scale, se_lin * scale, float(p_s),
                    n_case, n_ctrl, parts[ilc] == "true"
                ))
                matched += 1
    print(f"  Extracted {outcome} ({sex}): {matched} variant rows (K={K:.5f}, logOR_scale={scale:.2f})")

# 6. Extract GBMI EUR HF & All-Stroke (GRCh38 harmonised)
gbmi_specs = [
    ("HF_GBMI",     "Female", "GCST90399715.h.tsv.gz", 17830, 451277),
    ("HF_GBMI",     "Male",   "GCST90399716.h.tsv.gz", 22573, 360965),
    ("Stroke_GBMI", "Female", "GCST90399734.h.tsv.gz", 13525, 473538),
    ("Stroke_GBMI", "Male",   "GCST90399735.h.tsv.gz", 15666, 366632),
]

for outcome, sex, fname, n_case_default, n_ctrl_default in gbmi_specs:
    matched = 0
    with gzip.open(f"{OUT_DIR}/{fname}", "rt") as f:
        hdr = f.readline().strip().split("\t")
        ic = hdr.index("chromosome")
        ip_pos = hdr.index("base_pair_location")
        iea = hdr.index("effect_allele")
        ioa = hdr.index("other_allele")
        ib = hdr.index("beta")
        ise = hdr.index("standard_error")
        ieaf = hdr.index("effect_allele_frequency")
        ipval = hdr.index("p_value")
        irs = hdr.index("rsid")
        inc = hdr.index("N_case") if "N_case" in hdr else -1
        inct = hdr.index("N_ctrl") if "N_ctrl" in hdr else -1
        for line in f:
            parts = line.split("\t")
            rs = parts[irs]
            if rs in target_rsids:
                b_s, se_s, p_s = parts[ib], parts[ise], parts[ipval]
                if b_s in ("NA", "NaN", "") or se_s in ("NA", "NaN", ""):
                    continue
                b = float(b_s)
                se = float(se_s)
                if se <= 0 or not np.isfinite(b) or not np.isfinite(se):
                    continue
                eaf_v = float(parts[ieaf]) if parts[ieaf] not in ("NA", "NaN", "") else np.nan
                nc = int(float(parts[inc])) if inc >= 0 and parts[inc] not in ("NA", "") else n_case_default
                nct = int(float(parts[inct])) if inct >= 0 and parts[inct] not in ("NA", "") else n_ctrl_default
                out_rows.append((
                    outcome, sex, rs, parts[ic], parts[ip_pos],
                    parts[iea].upper(), parts[ioa].upper(), eaf_v,
                    b, se, float(p_s), nc, nct, False
                ))
                matched += 1
    print(f"  Extracted {outcome} ({sex}): {matched} variant rows")

out_df = pd.DataFrame(out_rows, columns=[
    "outcome", "sex", "rsid", "chr", "pos", "ea", "oa", "eaf",
    "beta", "se", "pval", "n_case", "n_ctrl", "low_conf"
])
out_df.to_csv(f"{OUT_DIR}/extracted_outcomes_for_instruments.tsv", sep="\t", index=False)
print(f"Saved {len(out_df)} total outcome-variant rows to {OUT_DIR}/extracted_outcomes_for_instruments.tsv")

summary_meta = {
    "ukb_olink_instruments": int(len(ukb_cis)),
    "ukb_olink_uniprot": int(len(ukb_u)),
    "fenland_somascan_instruments": int(len(fen_cis)),
    "fenland_somascan_uniprot": int(len(fen_u)),
    "shared_uniprot": int(len(shared_u)),
    "shared_gene": int(len(shared_g)),
    "unique_target_rsids": int(len(target_rsids)),
    "neale_matched_rsids": int(len(rsid_to_vars)),
    "outcome_row_counts": out_df.groupby(["outcome", "sex"]).size().to_dict()
}
# Convert tuple keys to strings for JSON
summary_meta["outcome_row_counts"] = {f"{k[0]}_{k[1]}": int(v) for k, v in summary_meta["outcome_row_counts"].items()}
with open(f"{RES_DIR}/step1_preparation_meta.json", "w") as f:
    json.dump(summary_meta, f, indent=2)
print("META:", json.dumps(summary_meta, indent=2))
