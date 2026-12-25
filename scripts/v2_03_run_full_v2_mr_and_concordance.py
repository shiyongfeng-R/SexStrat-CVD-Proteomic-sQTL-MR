#!/usr/bin/env python3
"""
V2 Step 3: 100% True Sex-Specific Proteome-Wide MR (0% sex-combined fallback),
1st-order + 2nd-order Delta SE, Grouped + Global BH FDR, True Sex-Heterogeneity,
Distinct-SNP & LD-stratified Cross-Platform Concordance with 5,000x Sequential Paired Bootstrap
(seed=827, finite-sample +1 P, BH FDR across 8 strata), Deduplicated OR & RR Discordance Enrichment,
and Independent External Outcome GWAS Validation (Nielsen AF, HERMES HF, GIGASTROKE EUR).
"""
import os, json, gzip, math
import numpy as np
import pandas as pd
from scipy import stats

BASE = "/workspace/AF_SexStrat_Proteomics_sQTL_MR"
INST_PATH = f"{BASE}/data/exposures/unified_cis_pqtl_instruments.tsv"
OUT_GWAS_DIR = f"{BASE}/data/outcomes"
EXT_GWAS_DIR = f"{BASE}/v2_analysis/external_gwas"
V2_RES = f"{BASE}/v2_analysis/results"
CKPT_PATH = f"{V2_RES}/koprulu_sex_specific_stream_cache.tsv"
ANN_PATH = f"{V2_RES}/v2_all_instruments_vep_sqtl_exact.tsv"
SP_PATH = f"{V2_RES}/v2_shared_pairs_vep_sqtl_ld.tsv"

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
PAL = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0: return np.array([])
    order = np.argsort(p)
    ranked = p[order]
    q = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = min(prev, ranked[i] * n / (i + 1))
        q[order[i]] = val
        prev = val
    return q

def align_alleles(ea_exp, oa_exp, ea_out, oa_out, eaf_out=None):
    ea_e, oa_e = str(ea_exp).upper(), str(oa_exp).upper()
    ea_o, oa_o = str(ea_out).upper(), str(oa_out).upper()
    if (ea_e, oa_e) in PAL:
        if eaf_out is None or np.isnan(eaf_out) or (0.42 < eaf_out < 0.58):
            return 0, "palindromic_ambiguous"
    if ea_e == ea_o and oa_e == oa_o: return 1, "direct"
    if ea_e == oa_o and oa_e == ea_o: return -1, "flipped"
    if COMP.get(ea_e) == ea_o and COMP.get(oa_e) == oa_o: return 1, "strand_direct"
    if COMP.get(ea_e) == oa_o and COMP.get(oa_e) == ea_o: return -1, "strand_flipped"
    return 0, "allele_mismatch"

def build_true_sex_instruments():
    inst = pd.read_csv(INST_PATH, sep="\t")
    cache = pd.read_csv(CKPT_PATH, sep="\t", dtype=str)
    ok = cache[cache["status"] == "ok"].drop_duplicates(subset=["platform", "assay_id", "rsid", "sex"], keep="last").copy()
    for col in ["beta", "se", "eaf", "pval", "n"]:
        ok[col] = pd.to_numeric(ok[col], errors="coerce")
    ok = ok.dropna(subset=["beta", "se", "n"])
    ok = ok[(ok["se"] > 0) & (ok["n"] > 0)].copy()

    rows = []
    ok_map = {(r.platform, str(r.assay_id), str(r.rsid), r.sex): r for r in ok.itertuples(index=False)}
    for r in inst.itertuples(index=False):
        for sx in ("Female", "Male"):
            rec = ok_map.get((r.platform, str(r.assay_id), str(r.rsid), sx))
            if rec is None: continue
            sgn, reason = align_alleles(r.ea, r.oa, rec.ea, rec.oa, rec.eaf if pd.notna(rec.eaf) else None)
            if sgn == 0: continue
            b = sgn * float(rec.beta)
            se = float(rec.se)
            fstat = (b / se) ** 2
            rows.append({
                "platform": r.platform, "assay_id": str(r.assay_id), "gene": r.gene, "Target": r.Target,
                "UniProt": r.UniProt, "chr": str(r.chr), "pos": int(r.pos), "rsid": str(r.rsid),
                "ea": str(r.ea).upper(), "oa": str(r.oa).upper(), "sex": sx,
                "beta_exp": b, "se_exp": se, "eaf_exp": float(rec.eaf) if pd.notna(rec.eaf) else np.nan,
                "pval_exp": float(rec.pval), "n_exp": int(round(float(rec.n))), "fstat_sex": fstat,
                "exp_source": "Koprulu_2025_true_sex_specific"
            })
    df = pd.DataFrame(rows)
    assert (df["exp_source"] == "Koprulu_2025_true_sex_specific").all(), "Sex-combined fallback detected!"
    df.to_csv(f"{V2_RES}/v2_true_sex_specific_instruments.tsv", sep="\t", index=False)
    return inst, df

def load_neale_subset(gz_path, rsid_set, n_case, n_ctrl):
    K = n_case / (n_case + n_ctrl)
    scale = 1.0 / (K * (1.0 - K))
    neff = 4.0 / (1.0 / n_case + 1.0 / n_ctrl)
    vmap = {}
    vpath = f"{OUT_GWAS_DIR}/neale_variants_rsid_map.tsv"
    if not os.path.exists(vpath):
        with gzip.open(f"{OUT_GWAS_DIR}/variants.tsv.bgz", "rt") as f:
            hdr = f.readline().strip().split("\t")
            iv, irs, iref, ialt = hdr.index("variant"), hdr.index("rsid"), hdr.index("ref"), hdr.index("alt")
            for line in f:
                parts = line.split("\t")
                if parts[irs] in rsid_set:
                    vmap[parts[iv]] = (parts[irs], parts[iref], parts[ialt])
    else:
        for r in pd.read_csv(vpath, sep="\t").itertuples(index=False):
            vmap[r.variant] = (r.rsid, r.ref, r.alt)
    out = {}
    with gzip.open(gz_path, "rt") as f:
        hdr = f.readline().strip().split("\t")
        iv = hdr.index("variant"); ilc = hdr.index("low_confidence_variant")
        ib = hdr.index("beta"); ise = hdr.index("se"); ip = hdr.index("pval")
        imaf = hdr.index("minor_AF"); ima = hdr.index("minor_allele")
        for line in f:
            parts = line.split("\t")
            info = vmap.get(parts[iv])
            if info is None: continue
            if parts[ilc].lower() == "true": continue
            try:
                b = float(parts[ib]) * scale; se = float(parts[ise]) * scale; pv = float(parts[ip])
                maf = float(parts[imaf])
            except Exception: continue
            if not (np.isfinite(b) and np.isfinite(se) and se > 0): continue
            rs, ref, alt = info
            eaf = maf if parts[ima].upper() == alt.upper() else (1.0 - maf)
            out[rs] = (alt.upper(), ref.upper(), b, se, pv, eaf, neff)
    return out

def load_harmonised_subset(gz_path, rsid_set, neff):
    out = {}
    with gzip.open(gz_path, "rt") as f:
        hdr = f.readline().strip().split("\t")
        irs = hdr.index("hm_rsid") if "hm_rsid" in hdr else hdr.index("rsid")
        iea = hdr.index("hm_effect_allele") if "hm_effect_allele" in hdr else hdr.index("effect_allele")
        ioa = hdr.index("hm_other_allele") if "hm_other_allele" in hdr else hdr.index("other_allele")
        ib = hdr.index("hm_beta") if "hm_beta" in hdr else hdr.index("beta")
        ise = hdr.index("standard_error")
        ip = hdr.index("p_value")
        ieaf = hdr.index("hm_effect_allele_frequency") if "hm_effect_allele_frequency" in hdr else (hdr.index("effect_allele_frequency") if "effect_allele_frequency" in hdr else -1)
        for line in f:
            parts = line.split("\t")
            rs = parts[irs].strip()
            if rs not in rsid_set: continue
            try:
                b = float(parts[ib]); se = float(parts[ise]); pv = float(parts[ip])
                eaf = float(parts[ieaf]) if (ieaf >= 0 and parts[ieaf] not in ("", "NA", "nan")) else np.nan
            except Exception: continue
            if not (np.isfinite(b) and np.isfinite(se) and se > 0): continue
            out[rs] = (parts[iea].upper(), parts[ioa].upper(), b, se, pv, eaf, neff)
    return out

def run_mr_against_outcome(exp_df, out_map, outcome_name, sex_filter=None):
    sub = exp_df[exp_df["sex"] == sex_filter] if sex_filter else exp_df
    rows = []
    for r in sub.itertuples(index=False):
        if r.fstat_sex <= 10.0: continue
        orec = out_map.get(r.rsid)
        if orec is None: continue
        ea_o, oa_o, b_o, se_o, p_o, eaf_o, neff = orec
        sgn, reason = align_alleles(r.ea, r.oa, ea_o, oa_o, eaf_o)
        if sgn == 0: continue
        b_out = sgn * b_o
        b_mr = b_out / r.beta_exp
        se_1st = abs(se_o / r.beta_exp)
        se_2nd = math.sqrt((se_o / r.beta_exp) ** 2 + ((b_out * r.se_exp) / (r.beta_exp ** 2)) ** 2)
        z_1st = b_mr / se_1st
        z_2nd = b_mr / se_2nd
        p_1st = float(2.0 * stats.norm.sf(abs(z_1st)))
        p_2nd = float(2.0 * stats.norm.sf(abs(z_2nd)))
        z_exp = r.beta_exp / r.se_exp
        z_out = b_out / se_o
        r2_exp = (z_exp ** 2) / (z_exp ** 2 + r.n_exp - 2)
        r2_out = (z_out ** 2) / (z_out ** 2 + neff - 2)
        rows.append({
            "platform": r.platform, "assay_id": r.assay_id, "gene": r.gene, "UniProt": r.UniProt,
            "chr": r.chr, "pos": r.pos, "rsid": r.rsid, "outcome": outcome_name, "sex": r.sex,
            "beta_exp": r.beta_exp, "se_exp": r.se_exp, "n_exp": r.n_exp, "fstat_sex": r.fstat_sex,
            "beta_out": b_out, "se_out": se_o, "pval_out": p_o,
            "beta_mr": b_mr, "or_mr": math.exp(min(max(b_mr, -10), 10)),
            "se_mr_1st": se_1st, "z_mr_1st": z_1st, "pval_mr_1st": p_1st,
            "se_mr_2nd": se_2nd, "z_mr_2nd": z_2nd, "pval_mr_2nd": p_2nd,
            "r2_exp": r2_exp, "r2_out": r2_out, "steiger_pass": bool(r2_exp > r2_out),
            "exp_source": r.exp_source
        })
    return pd.DataFrame(rows)

def paired_boot_delta_r(x, y, keep_mask, B=5000, seed=827):
    """Paired bootstrap comparing Pearson r(x[keep], y[keep]) vs r(x, y) on identical resamples with finite-sample +1 P."""
    rng = np.random.default_rng(seed)
    n = len(x)
    if n < 10 or keep_mask.sum() < 10: return np.nan, np.nan, np.nan, np.nan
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

def locus_dedup(df):
    """Keep 1 shared UniProt pair per 1 Mb window (highest mean F-stat)."""
    d = df.copy()
    d["loc_bin"] = d["chr_olink"].astype(str) + "_" + (d["pos_olink"] // 1000000).astype(str)
    d["mean_f"] = 0.5 * (d["fstat_sex_olink"] + d["fstat_sex_soma"])
    return d.sort_values("mean_f", ascending=False).drop_duplicates("loc_bin").copy()

def main():
    inst_v1, exp_df = build_true_sex_instruments()
    cov = {
        "total_v1_olink": int((inst_v1["platform"]=="UKB_Olink").sum()),
        "total_v1_soma": int((inst_v1["platform"]=="Fenland_SomaScan").sum()),
        "true_sex_olink_F": int(((exp_df["platform"]=="UKB_Olink") & (exp_df["sex"]=="Female")).sum()),
        "true_sex_olink_M": int(((exp_df["platform"]=="UKB_Olink") & (exp_df["sex"]=="Male")).sum()),
        "true_sex_soma_F": int(((exp_df["platform"]=="Fenland_SomaScan") & (exp_df["sex"]=="Female")).sum()),
        "true_sex_soma_M": int(((exp_df["platform"]=="Fenland_SomaScan") & (exp_df["sex"]=="Male")).sum()),
        "true_sex_F_gt10_olink_F": int(((exp_df["platform"]=="UKB_Olink") & (exp_df["sex"]=="Female") & (exp_df["fstat_sex"]>10)).sum()),
        "true_sex_F_gt10_olink_M": int(((exp_df["platform"]=="UKB_Olink") & (exp_df["sex"]=="Male") & (exp_df["fstat_sex"]>10)).sum()),
        "true_sex_F_gt10_soma_F": int(((exp_df["platform"]=="Fenland_SomaScan") & (exp_df["sex"]=="Female") & (exp_df["fstat_sex"]>10)).sum()),
        "true_sex_F_gt10_soma_M": int(((exp_df["platform"]=="Fenland_SomaScan") & (exp_df["sex"]=="Male") & (exp_df["fstat_sex"]>10)).sum()),
        "sex_combined_fallback_rows": 0
    }
    print("TRUE SEX-SPECIFIC COVERAGE:", json.dumps(cov, indent=2), flush=True)

    rsid_set = set(exp_df["rsid"].unique())
    out_specs = [
        ("AF_Neale_I48", "Female", "neale", f"{OUT_GWAS_DIR}/I48.gwas.imputed_v3.female.tsv.bgz", 1981, 192193),
        ("AF_Neale_I48", "Male",   "neale", f"{OUT_GWAS_DIR}/I48.gwas.imputed_v3.male.tsv.bgz",   4375, 162645),
        ("I63_Neale",    "Female", "neale", f"{OUT_GWAS_DIR}/I63.gwas.imputed_v3.female.tsv.bgz",  799, 193375),
        ("I63_Neale",    "Male",   "neale", f"{OUT_GWAS_DIR}/I63.gwas.imputed_v3.male.tsv.bgz",   1554, 165466),
        ("HF_GBMI",      "Female", "harm",  f"{OUT_GWAS_DIR}/GCST90399715.h.tsv.gz", 17830, 444590),
        ("HF_GBMI",      "Male",   "harm",  f"{OUT_GWAS_DIR}/GCST90399716.h.tsv.gz", 22573, 391880),
        ("Stroke_GBMI",  "Female", "harm",  f"{OUT_GWAS_DIR}/GCST90399734.h.tsv.gz", 13525, 577313),
        ("Stroke_GBMI",  "Male",   "harm",  f"{OUT_GWAS_DIR}/GCST90399735.h.tsv.gz", 15666, 487158),
    ]
    mr_parts = []
    for out_name, sx, kind, path, nca, nco in out_specs:
        neff = 4.0 / (1.0 / nca + 1.0 / nco)
        omap = load_neale_subset(path, rsid_set, nca, nco) if kind == "neale" else load_harmonised_subset(path, rsid_set, neff)
        part = run_mr_against_outcome(exp_df, omap, out_name, sex_filter=sx)
        mr_parts.append(part)
        print(f"  MR {out_name} {sx}: {len(part)} harmonized tests", flush=True)

    mr = pd.concat(mr_parts, ignore_index=True)
    mr["q_grouped_1st"] = mr.groupby(["platform", "outcome", "sex"])["pval_mr_1st"].transform(bh_fdr)
    mr["q_grouped_2nd"] = mr.groupby(["platform", "outcome", "sex"])["pval_mr_2nd"].transform(bh_fdr)
    mr["q_global_1st"] = bh_fdr(mr["pval_mr_1st"].values)
    mr["q_global_2nd"] = bh_fdr(mr["pval_mr_2nd"].values)

    ann = pd.read_csv(ANN_PATH, sep="\t")
    mr = mr.merge(ann[["platform", "assay_id", "rsid", "vep_status", "vep_target_csq", "aa_change", "is_pav", "is_sqtl", "sqtl_max_pip", "sqtl_tissues"]], on=["platform", "assay_id", "rsid"], how="left")
    mr["vep_status"] = mr["vep_status"].fillna("unknown")
    mr.to_csv(f"{V2_RES}/v2_mr_all_true_sex_specific.tsv", sep="\t", index=False)
    mr_fdr = mr[(mr["q_grouped_1st"] < 0.05) | (mr["q_grouped_2nd"] < 0.05)].sort_values("pval_mr_1st")
    mr_fdr.to_csv(f"{V2_RES}/v2_mr_fdr_hits.tsv", sep="\t", index=False)
    print(f"V2 TOTAL MR TESTS: {len(mr)} | Grouped 1st-order q<0.05: {(mr['q_grouped_1st']<0.05).sum()} | Grouped 2nd-order q<0.05: {(mr['q_grouped_2nd']<0.05).sum()} | Global 1st q<0.05: {(mr['q_global_1st']<0.05).sum()} | Global 2nd q<0.05: {(mr['q_global_2nd']<0.05).sum()}", flush=True)

    # True Sex-Heterogeneity (only pairs with BOTH true Female & true Male MR)
    mf = mr[mr["sex"]=="Female"].merge(mr[mr["sex"]=="Male"], on=["platform", "assay_id", "gene", "UniProt", "rsid", "outcome"], suffixes=("_F", "_M"))
    mf["z_het_1st"] = (mf["beta_mr_M"] - mf["beta_mr_F"]) / np.sqrt(mf["se_mr_1st_M"]**2 + mf["se_mr_1st_F"]**2)
    mf["p_het_1st"] = 2.0 * stats.norm.sf(np.abs(mf["z_het_1st"]))
    mf["z_het_2nd"] = (mf["beta_mr_M"] - mf["beta_mr_F"]) / np.sqrt(mf["se_mr_2nd_M"]**2 + mf["se_mr_2nd_F"]**2)
    mf["p_het_2nd"] = 2.0 * stats.norm.sf(np.abs(mf["z_het_2nd"]))
    mf["q_het_grouped_1st"] = mf.groupby(["platform", "outcome"])["p_het_1st"].transform(bh_fdr)
    mf["q_het_grouped_2nd"] = mf.groupby(["platform", "outcome"])["p_het_2nd"].transform(bh_fdr)
    mf["q_het_global_1st"] = bh_fdr(mf["p_het_1st"].values)
    mf["q_het_global_2nd"] = bh_fdr(mf["p_het_2nd"].values)
    mf.to_csv(f"{V2_RES}/v2_sex_heterogeneity_all.tsv", sep="\t", index=False)
    print(f"TRUE SEX-HET PAIRS: {len(mf)} | q_het_grouped_1st<0.05: {(mf['q_het_grouped_1st']<0.05).sum()} | q_het_grouped_2nd<0.05: {(mf['q_het_grouped_2nd']<0.05).sum()} | nominal P_het<0.05: {(mf['p_het_1st']<0.05).sum()}", flush=True)

    # Cross-platform concordance stratified by Distinct SNP / LD (<0.8, <0.5, <0.2) / 1Mb Locus-dedup / All / Identical SNP
    sp = pd.read_csv(SP_PATH, sep="\t")
    mr_keep = ["UniProt", "assay_id", "rsid", "gene", "chr", "pos", "outcome", "sex", "fstat_sex", "beta_mr", "or_mr", "se_mr_1st", "z_mr_1st", "pval_mr_1st", "se_mr_2nd", "z_mr_2nd", "pval_mr_2nd", "steiger_pass"]
    ol_mr = mr[mr["platform"]=="UKB_Olink"][mr_keep].copy().rename(columns={c: f"{c}_olink" for c in mr_keep if c not in ("UniProt", "outcome", "sex")})
    so_mr = mr[mr["platform"]=="Fenland_SomaScan"][mr_keep].copy().rename(columns={c: f"{c}_soma" for c in mr_keep if c not in ("UniProt", "outcome", "sex")})
    xp_base = sp[["UniProt", "assay_id_olink", "rsid_olink", "assay_id_soma", "rsid_soma", "same_rsid", "pairwise_r2_eur", "pairwise_ld_status", "vep_status_olink", "vep_status_soma", "is_pav_olink", "is_pav_soma", "is_sqtl_olink", "is_sqtl_soma"]].copy()
    xp = xp_base.merge(ol_mr, on=["UniProt", "assay_id_olink", "rsid_olink"])
    xp = xp.merge(so_mr, on=["UniProt", "assay_id_soma", "rsid_soma", "outcome", "sex"])
    xp["both_vep_known"] = (xp["vep_status_olink"]=="annotated") & (xp["vep_status_soma"]=="annotated")
    xp["either_pav"] = (xp["is_pav_olink"]==1) | (xp["is_pav_soma"]==1)
    xp["either_sqtl"] = (xp["is_sqtl_olink"]==1) | (xp["is_sqtl_soma"]==1)
    xp["either_pav_or_sqtl"] = xp["either_pav"] | xp["either_sqtl"]
    xp.to_csv(f"{V2_RES}/v2_cross_platform_pairs_all.tsv", sep="\t", index=False)

    strata_subsets = [
        ("Distinct_SNP", lambda d: d[~d["same_rsid"]]),
        ("Distinct_LD_lt_0.8", lambda d: d[(~d["same_rsid"]) & (d["pairwise_r2_eur"] < 0.8)]),
        ("Distinct_LD_lt_0.5", lambda d: d[(~d["same_rsid"]) & (d["pairwise_r2_eur"] < 0.5)]),
        ("Distinct_LD_lt_0.2", lambda d: d[(~d["same_rsid"]) & (d["pairwise_r2_eur"] < 0.2)]),
        ("Distinct_1Mb_Dedup", lambda d: locus_dedup(d[~d["same_rsid"]])),
        ("All_Shared", lambda d: d),
        ("Identical_SNP_Only", lambda d: d[d["same_rsid"]]),
    ]
    conc_rows = []
    for sub_name, sub_fn in strata_subsets:
        for (outc, sx), grp in xp.groupby(["outcome", "sex"]):
            g0 = sub_fn(grp[grp["both_vep_known"]]).copy()
            n_unk = int((~sub_fn(grp)["both_vep_known"]).sum())
            if len(g0) < 15: continue
            x1, y1 = g0["z_mr_1st_olink"].values, g0["z_mr_1st_soma"].values
            x2, y2 = g0["z_mr_2nd_olink"].values, g0["z_mr_2nd_soma"].values
            m_nopav = (~g0["either_pav"]).values
            m_clean = (~g0["either_pav_or_sqtl"]).values
            dA, loA, hiA, pA = paired_boot_delta_r(x1, y1, m_nopav, B=5000, seed=827)
            x1_np, y1_np = x1[m_nopav], y1[m_nopav]
            m_nosq_given_nopav = (~g0.loc[m_nopav, "either_sqtl"]).values
            dB, loB, hiB, pB = paired_boot_delta_r(x1_np, y1_np, m_nosq_given_nopav, B=5000, seed=827)
            dC, loC, hiC, pC = paired_boot_delta_r(x1, y1, m_clean, B=5000, seed=827)
            r2_base = float(np.corrcoef(x2, y2)[0, 1])
            r2_clean = float(np.corrcoef(x2[m_clean], y2[m_clean])[0, 1]) if m_clean.sum() >= 5 else np.nan
            conc_rows.append({
                "subset": sub_name, "outcome": outc, "sex": sx, "n_known_vep": len(g0), "n_unknown_vep": n_unk,
                "n_excl_pav": int(m_nopav.sum()), "n_clean": int(m_clean.sum()),
                "r_base_1st": float(np.corrcoef(x1, y1)[0, 1]),
                "r_excl_pav_1st": float(np.corrcoef(x1[m_nopav], y1[m_nopav])[0, 1]),
                "r_clean_1st": float(np.corrcoef(x1[m_clean], y1[m_clean])[0, 1]),
                "r_base_2nd": r2_base, "r_clean_2nd": r2_clean,
                "delta_A_pav": dA, "ci_lo_A": loA, "ci_hi_A": hiA, "p_A_pav": pA,
                "delta_B_sqtl_given_pav": dB, "ci_lo_B": loB, "ci_hi_B": hiB, "p_B_sqtl_given_pav": pB,
                "delta_C_pav_sqtl": dC, "ci_lo_C": loC, "ci_hi_C": hiC, "p_C_pav_sqtl": pC
            })
    cdf = pd.DataFrame(conc_rows)
    for col_p, col_q in [("p_A_pav", "q_A_pav"), ("p_B_sqtl_given_pav", "q_B_sqtl_given_pav"), ("p_C_pav_sqtl", "q_C_pav_sqtl")]:
        cdf[col_q] = cdf.groupby("subset")[col_p].transform(bh_fdr)
    cdf.to_csv(f"{V2_RES}/v2_concordance_stratified_boot5000.tsv", sep="\t", index=False)
    print("Saved v2_concordance_stratified_boot5000.tsv:", len(cdf), "rows", flush=True)

    # Deduplicated discordance enrichment (OR AND RR explicitly!)
    prim = xp[xp["outcome"].isin(["AF_Neale_I48", "HF_GBMI", "Stroke_GBMI"]) & xp["both_vep_known"]].copy()
    prim["both_p05"] = (prim["pval_mr_1st_olink"] < 0.05) & (prim["pval_mr_1st_soma"] < 0.05)
    prim["sign_disc"] = prim["both_p05"] & (np.sign(prim["z_mr_1st_olink"]) != np.sign(prim["z_mr_1st_soma"]))
    prim[prim["sign_disc"]].to_csv(f"{V2_RES}/v2_discordant_pairs_all_v2.tsv", sep="\t", index=False)
    disc_summary = []
    for lbl, sub_d in [
        ("Primary_All_Pairs", prim[prim["both_p05"]]),
        ("Primary_Distinct_SNP", prim[prim["both_p05"] & (~prim["same_rsid"])]),
        ("Primary_Unique_UniProt", prim[prim["both_p05"]].sort_values("pval_mr_1st_olink").drop_duplicates("UniProt")),
    ]:
        a = int((sub_d["either_pav_or_sqtl"] & sub_d["sign_disc"]).sum())
        b = int((sub_d["either_pav_or_sqtl"] & (~sub_d["sign_disc"])).sum())
        c = int(((~sub_d["either_pav_or_sqtl"]) & sub_d["sign_disc"]).sum())
        d = int(((~sub_d["either_pav_or_sqtl"]) & (~sub_d["sign_disc"])).sum())
        or_v, p_f = stats.fisher_exact([[a, b], [c, d]])
        r1 = a / (a + b) if (a + b) > 0 else np.nan
        r0 = c / (c + d) if (c + d) > 0 else np.nan
        rr_v = (r1 / r0) if (r0 and r0 > 0) else np.inf
        disc_summary.append({"set": lbl, "flagged_disc": a, "flagged_total": a+b, "clean_disc": c, "clean_total": c+d, "rate_flagged": r1, "rate_clean": r0, "OR": float(or_v), "RR": float(rr_v), "fisher_p": float(p_f)})
    pd.DataFrame(disc_summary).to_csv(f"{V2_RES}/v2_discordance_enrichment_or_rr.tsv", sep="\t", index=False)

    # Independent External Outcome GWAS Validation (Nielsen AF, HERMES HF, GIGASTROKE EUR)
    ext_specs = [
        ("Nielsen_AF_GCST006414",    "AF_Neale_I48", f"{EXT_GWAS_DIR}/GCST006414_Nielsen_AF.h.tsv.gz", 60620, 970216),
        ("HERMES_HF_GCST009541",     "HF_GBMI",      f"{EXT_GWAS_DIR}/GCST009541_HERMES_HF.h.tsv.gz", 47309, 930014),
        ("GIGASTROKE_GCST90104539",  "Stroke_GBMI",  f"{EXT_GWAS_DIR}/GCST90104539_GIGASTROKE_EUR.h.tsv.gz", 73652, 1234808),
    ]
    ext_rows = []
    ext_mr_map = {}
    for ext_name, disc_out, gz_p, nca, nco in ext_specs:
        if not os.path.exists(gz_p) or os.path.getsize(gz_p) < 1000000: continue
        neff = 4.0 / (1.0 / nca + 1.0 / nco)
        omap = load_harmonised_subset(gz_p, rsid_set, neff)
        emr = run_mr_against_outcome(exp_df, omap, ext_name, sex_filter=None)
        emr = emr.merge(ann[["platform", "assay_id", "rsid", "vep_status", "is_pav", "is_sqtl"]], on=["platform", "assay_id", "rsid"], how="left")
        emr.to_csv(f"{V2_RES}/v2_ext_mr_{ext_name}.tsv", sep="\t", index=False)
        ext_mr_map[ext_name] = emr
        for sx in ("Female", "Male"):
            emr_keep = ["UniProt", "assay_id", "rsid", "beta_mr", "z_mr_1st", "pval_mr_1st", "z_mr_2nd", "pval_mr_2nd"]
            eol = emr[(emr["platform"]=="UKB_Olink") & (emr["sex"]==sx)][emr_keep].copy().rename(columns={c: f"{c}_olink" for c in emr_keep if c != "UniProt"})
            eso = emr[(emr["platform"]=="Fenland_SomaScan") & (emr["sex"]==sx)][emr_keep].copy().rename(columns={c: f"{c}_soma" for c in emr_keep if c != "UniProt"})
            ex = xp_base.merge(eol, on=["UniProt", "assay_id_olink", "rsid_olink"])
            ex = ex.merge(eso, on=["UniProt", "assay_id_soma", "rsid_soma"])
            ex = ex[(~ex["same_rsid"]) & (ex["vep_status_olink"]=="annotated") & (ex["vep_status_soma"]=="annotated")]
            if len(ex) < 20: continue
            x1, y1 = ex["z_mr_1st_olink"].values, ex["z_mr_1st_soma"].values
            m_nopav = (~((ex["is_pav_olink"]==1) | (ex["is_pav_soma"]==1))).values
            m_clean = (~((ex["is_pav_olink"]==1) | (ex["is_pav_soma"]==1) | (ex["is_sqtl_olink"]==1) | (ex["is_sqtl_soma"]==1))).values
            dA, loA, hiA, pA = paired_boot_delta_r(x1, y1, m_nopav, B=5000, seed=827)
            # Sequential Step 2 on external GWAS: Excl. PAV -> Excl. PAV U sQTL
            m_nosq_given_nopav = (~((ex.loc[m_nopav, "is_sqtl_olink"]==1) | (ex.loc[m_nopav, "is_sqtl_soma"]==1))).values
            dB, loB, hiB, pB = paired_boot_delta_r(x1[m_nopav], y1[m_nopav], m_nosq_given_nopav, B=5000, seed=827)
            dC, loC, hiC, pC = paired_boot_delta_r(x1, y1, m_clean, B=5000, seed=827)
            disc_sub = mr[(mr["outcome"]==disc_out) & (mr["sex"]==sx) & (mr["pval_mr_1st"]<0.05) & (mr["vep_status"]=="annotated")]
            rep = disc_sub.merge(emr[emr["sex"]==sx][["platform", "assay_id", "rsid", "beta_mr", "pval_mr_1st"]], on=["platform", "assay_id", "rsid"], suffixes=("_disc", "_ext"))
            rep["replicated"] = (rep["pval_mr_1st_ext"] < 0.05) & (np.sign(rep["beta_mr_disc"]) == np.sign(rep["beta_mr_ext"]))
            rep["flagged"] = (rep["is_pav"]==1) | (rep["is_sqtl"]==1)
            r_cln = rep[~rep["flagged"]]["replicated"].mean() if (~rep["flagged"]).sum() > 0 else np.nan
            r_flg = rep[rep["flagged"]]["replicated"].mean() if rep["flagged"].sum() > 0 else np.nan
            ext_rows.append({
                "ext_gwas": ext_name, "exp_sex": sx, "n_distinct": len(ex),
                "r_base": float(np.corrcoef(x1, y1)[0, 1]),
                "r_excl_pav": float(np.corrcoef(x1[m_nopav], y1[m_nopav])[0, 1]),
                "r_clean": float(np.corrcoef(x1[m_clean], y1[m_clean])[0, 1]),
                "delta_A_pav": dA, "p_A_pav": pA,
                "delta_B_sqtl_given_pav": dB, "p_B_sqtl_given_pav": pB,
                "delta_C_clean": dC, "p_C_clean": pC,
                "n_disc_clean": int((~rep["flagged"]).sum()), "rep_rate_clean": float(r_cln),
                "n_disc_flagged": int(rep["flagged"].sum()), "rep_rate_flagged": float(r_flg)
            })
    ext_df = pd.DataFrame(ext_rows)
    if len(ext_df) > 0:
        for col_p, col_q in [("p_A_pav", "q_A_pav"), ("p_B_sqtl_given_pav", "q_B_sqtl_given_pav"), ("p_C_clean", "q_C_clean")]:
            ext_df[col_q] = bh_fdr(ext_df[col_p].values)
    ext_df.to_csv(f"{V2_RES}/v2_external_gwas_validation.tsv", sep="\t", index=False)

    # Check external independent GWAS replication for EVERY V2 FDR hit
    out_to_ext = {
        "AF_Neale_I48": "Nielsen_AF_GCST006414",
        "HF_GBMI": "HERMES_HF_GCST009541",
        "Stroke_GBMI": "GIGASTROKE_GCST90104539",
        "I63_Neale": "GIGASTROKE_GCST90104539",
    }
    rep_rows = []
    for r in mr_fdr.itertuples(index=False):
        ename = out_to_ext.get(r.outcome)
        emr = ext_mr_map.get(ename)
        rec = {
            "gene": r.gene, "platform": r.platform, "assay_id": r.assay_id, "rsid": r.rsid,
            "disc_outcome": r.outcome, "sex": r.sex, "or_disc": r.or_mr, "p_disc_1st": r.pval_mr_1st,
            "q_disc_grp_1st": r.q_grouped_1st, "q_disc_grp_2nd": r.q_grouped_2nd,
            "is_pav": r.is_pav, "is_sqtl": r.is_sqtl, "ext_gwas": ename,
            "or_ext": np.nan, "p_ext_1st": np.nan, "p_ext_2nd": np.nan, "dir_match": False, "replicated_p05": False
        }
        if emr is not None:
            m = emr[(emr["platform"]==r.platform) & (emr["assay_id"]==r.assay_id) & (emr["rsid"]==r.rsid) & (emr["sex"]==r.sex)]
            if len(m) > 0:
                m0 = m.iloc[0]
                dm = bool(np.sign(r.beta_mr) == np.sign(m0["beta_mr"]))
                rec.update({
                    "or_ext": float(m0["or_mr"]), "p_ext_1st": float(m0["pval_mr_1st"]),
                    "p_ext_2nd": float(m0["pval_mr_2nd"]), "dir_match": dm,
                    "replicated_p05": bool(dm and float(m0["pval_mr_1st"]) < 0.05)
                })
        rep_rows.append(rec)
    pd.DataFrame(rep_rows).to_csv(f"{V2_RES}/v2_external_target_replication.tsv", sep="\t", index=False)

    with open(f"{V2_RES}/v2_coverage_and_summary.json", "w") as f:
        json.dump({"coverage": cov, "discordance_enrichment": disc_summary, "external_validation": ext_df.to_dict(orient="records")}, f, indent=2)
    print("V2 STEP 3 COMPLETE!", flush=True)

if __name__ == "__main__":
    main()
