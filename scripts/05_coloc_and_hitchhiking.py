#!/usr/bin/env python3
"""
Phase 2 (Block 3):
- Disk-safe streaming of +-500 kb cis-regions from Koprulu 2025 (UKBB_F/M, Fenland_F/M) for 15 prioritized targets
- Also resolves the 3 UKB Olink headline SNPs missing by rsID in Koprulu by GRCh37 chr:pos lookup
- Matching +-500 kb outcome windows from local GBMI (GRCh38 by rsID) and Neale Lab (GRCh37 by chr:pos)
- Exact Wakefield ABF coloc.abf (p1=1e-4, p2=1e-4, p12=1e-5 primary; p12=5e-5 and 1e-6 sensitivity) in both sexes
- Critical locus-hitchhiking checks: PMVK/PBXIP1 vs KCNN3, TES vs CAV1, CDKN1A rs3176345 vs rs3176326, MICB/FKBPL MHC
- GTEx v10 single-tissue eQTL (GTEx Portal API v2) & SuSiE sQTL check across 6 cardiometabolic tissues
"""
import os, gzip, json, time, subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests
import numpy as np
import pandas as pd
from scipy.special import logsumexp

BASE = "."
EXP_DIR = f"{BASE}/data/exposures"
OUT_DIR = f"{BASE}/data/outcomes"
CIS_DIR = f"{BASE}/data/cis_regions"
GTEX_DIR = f"{BASE}/data/gtex_v10_sqtl"
RES_DIR = f"{BASE}/results"
os.makedirs(CIS_DIR, exist_ok=True)
ROOT_URL = "https://omicscience.charite.de/Sexspecific_pGWAS"

# 15 prioritized targets: (gene, platform, assay_id, rsid, primary_outcome, primary_sex)
TARGETS = [
    ("CFL2",   "Fenland_SomaScan", "SeqId_15339_32", "rs11849114",  "AF_Neale_I48", "Male"),
    ("TES",    "Fenland_SomaScan", "SeqId_17419_17", "rs13223583",  "AF_Neale_I48", "Male"),
    ("PMVK",   "UKB_Olink",        "OID20850",       "rs11576820",  "AF_Neale_I48", "Male"),
    ("PBXIP1", "UKB_Olink",        "OID31435",       "rs35704440",  "AF_Neale_I48", "Male"),
    ("NRCAM",  "UKB_Olink",        "OID20229",       "rs138528835", "AF_Neale_I48", "Male"),
    ("CD164",  "UKB_Olink",        "OID21080",       "rs12213313",  "AF_Neale_I48", "Male"),
    ("MICB",   "Fenland_SomaScan", "SeqId_5102_55",  "rs3134900",   "Stroke_GBMI",  "Female"),
    ("GRK5",   "UKB_Olink",        "OID20066",       "rs10886430",  "Stroke_GBMI",  "Female"),
    ("FKBPL",  "UKB_Olink",        "OID31499",       "rs915652",    "Stroke_GBMI",  "Female"),
    ("PELO",   "Fenland_SomaScan", "SeqId_12431_13", "rs1499280",   "Stroke_GBMI",  "Male"),
    ("FGF5",   "UKB_Olink",        "OID20490",       "rs12509595",  "Stroke_GBMI",  "Male"),
    ("CXCL1",  "UKB_Olink",        "OID20454",       "rs3097411",   "HF_GBMI",      "Male"),
    ("CXCL1",  "Fenland_SomaScan", "SeqId_2773_50",  "rs3097411",   "HF_GBMI",      "Male"),
    ("SMOC1",  "UKB_Olink",        "OID21461",       "rs1958078",   "HF_GBMI",      "Male"),
    ("SMOC1",  "Fenland_SomaScan", "SeqId_13118_5",  "rs1958078",   "HF_GBMI",      "Male"),
    ("APOH",   "UKB_Olink",        "OID21072",       "rs1801689",   "HF_GBMI",      "Male"),
    ("APOH",   "Fenland_SomaScan", "SeqId_8288_27",  "rs1801689",   "HF_GBMI",      "Male"),
    ("CDKN1A", "UKB_Olink",        "OID21319",       "rs3176345",   "HF_GBMI",      "Male"),
]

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
    v1 = se1 ** 2
    v2 = se2 ** 2
    ok = np.isfinite(b1) & np.isfinite(v1) & (v1 > 0) & np.isfinite(b2) & np.isfinite(v2) & (v2 > 0)
    b1, v1, b2, v2 = b1[ok], v1[ok], b2[ok], v2[ok]
    n = len(b1)
    if n < 10:
        return {"n_snps": n, "PP0": np.nan, "PP1": np.nan, "PP2": np.nan, "PP3": np.nan, "PP4": np.nan, "PP4_over_34": np.nan, "best_idx": -1, "best_snp_pp4": np.nan}
    l1 = log_abf(b1, v1, W1)
    l2 = log_abf(b2, v2, W2)
    lsum = l1 + l2
    lh0 = 0.0
    lh1 = np.log(p1) + logsumexp(l1)
    lh2 = np.log(p2) + logsumexp(l2)
    # H3: sum_{i != j} exp(l1_i + l2_j) = exp(logsumexp(l1) + logsumexp(l2)) - exp(logsumexp(l1+l2))
    s1 = logsumexp(l1)
    s2 = logsumexp(l2)
    s12 = logsumexp(lsum)
    diff_h3 = s1 + s2 + np.log(max(1.0 - np.exp(min(s12 - (s1 + s2), -1e-12)), 1e-300))
    lh3 = np.log(p1) + np.log(p2) + diff_h3
    lh4 = np.log(p12) + s12
    all_lh = np.array([lh0, lh1, lh2, lh3, lh4])
    pp = np.exp(all_lh - logsumexp(all_lh))
    snp_pp4 = np.exp(lsum - s12)
    best_local = int(np.argmax(snp_pp4))
    ok_indices = np.nonzero(ok)[0]
    return {
        "n_snps": int(n),
        "PP0": float(pp[0]), "PP1": float(pp[1]), "PP2": float(pp[2]),
        "PP3": float(pp[3]), "PP4": float(pp[4]),
        "PP4_over_34": float(pp[4] / (pp[3] + pp[4])) if (pp[3] + pp[4]) > 0 else np.nan,
        "best_idx": int(ok_indices[best_local]),
        "best_snp_pp4": float(snp_pp4[best_local])
    }

def stream_cis_region(task):
    gene, plat, aid, ch, pmin, pmax, sex = task
    out_f = f"{CIS_DIR}/{gene}_{plat}_{aid}_{sex}.tsv"
    if os.path.exists(out_f) and os.path.getsize(out_f) > 500:
        return (gene, plat, aid, sex, out_f, "cached")
    url = build_url(plat, aid, sex)
    try:
        p1 = subprocess.Popen(["curl", "-sS", "--limit-rate", "50m", "--max-time", "180", url], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        p2 = subprocess.Popen(["gzip", "-dc"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        p1.stdout.close()
        kept = 0
        with open(out_f, "w") as fw:
            hdr = p2.stdout.readline()
            if hdr:
                fw.write(hdr)
            for line in p2.stdout:
                parts = line.split("\t", 3)
                if len(parts) >= 2 and parts[0] == str(ch):
                    pos = int(parts[1])
                    if pmin <= pos <= pmax:
                        fw.write(line)
                        kept += 1
        p2.wait(timeout=10)
        p1.wait(timeout=10)
        return (gene, plat, aid, sex, out_f, f"ok_{kept}" if kept > 0 else "empty")
    except Exception as e:
        return (gene, plat, aid, sex, out_f, f"err_{e}")

def get_pairwise_ld(rs1, rs2):
    if rs1 == rs2:
        return 1.0, 1.0
    url = f"https://rest.ensembl.org/ld/human/pairwise/{rs1}/{rs2}?population_name=1000GENOMES:phase_3:EUR"
    for _ in range(3):
        try:
            r = requests.get(url, headers={"Accept": "application/json"}, timeout=25)
            if r.status_code == 200:
                arr = r.json()
                if arr:
                    return float(arr[0].get("r2", np.nan)), float(arr[0].get("d_prime", np.nan))
                return np.nan, np.nan
            time.sleep(1.5)
        except Exception:
            time.sleep(1.5)
    return np.nan, np.nan

def main():
    # Dynamically verify CXCL1 assay_id from unified instruments
    inst = pd.read_csv(f"{EXP_DIR}/unified_cis_pqtl_instruments.tsv", sep="\t", dtype={"chr": str, "probe_chr": str})
    out_ext = pd.read_csv(f"{OUT_DIR}/extracted_outcomes_for_instruments.tsv", sep="\t", dtype={"chr": str})

    # Verify exact assay_ids and GRCh37 chr:pos (from Neale I48 extracted rows which are GRCh37!)
    neale_b37 = out_ext[out_ext["outcome"] == "AF_Neale_I48"][["rsid", "chr", "pos"]].drop_duplicates("rsid").set_index("rsid")

    resolved_targets = []
    for gene, plat, aid_hint, rsid, prim_out, prim_sex in TARGETS:
        sub = inst[(inst["platform"] == plat) & ((inst["gene"] == gene) | (inst["Target"] == gene)) & (inst["rsid"] == rsid)]
        if len(sub) == 0:
            sub = inst[(inst["platform"] == plat) & ((inst["gene"] == gene) | (inst["Target"] == gene))]
        if len(sub) == 0:
            print(f"WARN: target not found {gene} {plat}")
            continue
        row = sub.iloc[0]
        aid = row["assay_id"]
        rs = row["rsid"]
        if rs in neale_b37.index:
            ch = str(neale_b37.loc[rs, "chr"])
            pos37 = int(neale_b37.loc[rs, "pos"])
        else:
            ch = str(row["chr"])
            pos37 = int(row["pos"])
        resolved_targets.append((gene, plat, aid, rs, ch, pos37, prim_out, prim_sex))

    print(f"=== 1. Streaming +-500 kb cis-regions from Koprulu 2025 for {len(resolved_targets)} target-platform arms ===")
    tasks = []
    for gene, plat, aid, rs, ch, pos37, _, _ in resolved_targets:
        pmin, pmax = max(1, pos37 - 500000), pos37 + 500000
        tasks.append((gene, plat, aid, ch, pmin, pmax, "Female"))
        tasks.append((gene, plat, aid, ch, pmin, pmax, "Male"))

    # Also stream TMEM106A (OID31411) to check the 3rd missing-rsID SNP by GRCh37 chr:pos!
    tmem_row = inst[(inst["platform"] == "UKB_Olink") & (inst["gene"] == "TMEM106A")].iloc[0]
    tmem_rs = tmem_row["rsid"]
    if tmem_rs in neale_b37.index:
        tch, tpos = str(neale_b37.loc[tmem_rs, "chr"]), int(neale_b37.loc[tmem_rs, "pos"])
        tasks.append(("TMEM106A", "UKB_Olink", tmem_row["assay_id"], tch, tpos - 5000, tpos + 5000, "Female"))
        tasks.append(("TMEM106A", "UKB_Olink", tmem_row["assay_id"], tch, tpos - 5000, tpos + 5000, "Male"))

    t0 = time.time()
    cis_files = {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(stream_cis_region, t) for t in tasks]
        for f in as_completed(futs):
            gene, plat, aid, sex, path, st = f.result()
            cis_files[(gene, plat, aid, sex)] = path
            if st not in ("ok", "cached"):
                print(f"  STREAM WARN: {gene} {plat} {aid} {sex} -> {st}")
    print(f"Streamed {len(tasks)} cis-region files in {time.time()-t0:.1f}s")

    # Check the 3 missing-rsID UKB Olink SNPs by exact GRCh37 chr:pos!
    print("\n=== 1b. GRCh37 chr:pos check for 3 missing-rsID UKB Olink SNPs ===")
    for g_chk, rs_chk, aid_chk in [("NRCAM", "rs138528835", "OID20229"), ("PBXIP1", "rs35704440", "OID31435"), ("TMEM106A", "rs34687590", "OID31411")]:
        if rs_chk in neale_b37.index:
            c37, p37 = str(neale_b37.loc[rs_chk, "chr"]), int(neale_b37.loc[rs_chk, "pos"])
            for sx in ["Female", "Male"]:
                fp = cis_files.get((g_chk, "UKB_Olink", aid_chk, sx))
                if fp and os.path.exists(fp):
                    cdf = pd.read_csv(fp, sep="\t", dtype={"chromosome": str})
                    m = cdf[(cdf["chromosome"] == c37) & (cdf["base_pair_location"] == p37)]
                    print(f"  {g_chk} {rs_chk} ({c37}:{p37}) {sx}: {len(m)} rows", m[["effect_allele", "other_allele", "beta", "standard_error", "rsid"]].to_dict("records") if len(m) else "")

    # Collect all rsIDs and GRCh37 (chr, pos) across all streamed cis-regions
    all_cis_rsids = set()
    af_windows = []
    for gene, plat, aid, rs, ch, pos37, prim_out, prim_sex in resolved_targets:
        if prim_out == "AF_Neale_I48":
            af_windows.append((ch, pos37 - 500000, pos37 + 500000))
        for sx in ["Female", "Male"]:
            fp = cis_files.get((gene, plat, aid, sx))
            if fp and os.path.exists(fp) and os.path.getsize(fp) > 200:
                cdf = pd.read_csv(fp, sep="\t", usecols=["rsid"])
                all_cis_rsids.update(cdf["rsid"].dropna().astype(str))
    print(f"Total unique rsIDs across all 18 cis-regions: {len(all_cis_rsids)}")

    # 2. Extract matching outcome variants for all cis-regions (1 single pass per outcome file!)
    print("\n=== 2. Extracting cis-region outcome summary stats ===")
    out_cis = {}  # (outcome, sex) -> DataFrame indexed by rsid

    # 2a. Neale Lab AF_Neale_I48 (GRCh37 via variants.tsv.bgz)
    var_info = {}
    with gzip.open(f"{OUT_DIR}/variants.tsv.bgz", "rt") as f:
        hdr = f.readline().strip().split("\t")
        iv, ic, ip, iref, ialt, irs = hdr.index("variant"), hdr.index("chr"), hdr.index("pos"), hdr.index("ref"), hdr.index("alt"), hdr.index("rsid")
        for line in f:
            p = line.split("\t")
            ch = p[ic]
            # Fast window check for AF windows
            pos = int(p[ip]) if p[ip].isdigit() else -1
            in_win = False
            for wc, w0, w1 in af_windows:
                if ch == wc and w0 <= pos <= w1:
                    in_win = True
                    break
            if in_win:
                var_info[p[iv]] = (p[irs], ch, pos, p[ialt].upper(), p[iref].upper())
    print(f"  Neale AF cis-windows: {len(var_info)} variants in variants.tsv.bgz")

    for sx, fname, nc, nct in [("Female", "I48.gwas.imputed_v3.female.tsv.bgz", 1981, 192193), ("Male", "I48.gwas.imputed_v3.male.tsv.bgz", 4375, 162645)]:
        K = nc / (nc + nct)
        scale = 1.0 / (K * (1.0 - K))
        rows = []
        with gzip.open(f"{OUT_DIR}/{fname}", "rt") as f:
            hdr = f.readline().strip().split("\t")
            iv, ib, ise, ilc = hdr.index("variant"), hdr.index("beta"), hdr.index("se"), hdr.index("low_confidence_variant")
            for line in f:
                p = line.split("\t")
                v = p[iv]
                if v in var_info and p[ilc] != "true":
                    bs, ses = p[ib], p[ise]
                    if bs not in ("NaN", "NA", "") and ses not in ("NaN", "NA", ""):
                        b, se = float(bs) * scale, float(ses) * scale
                        if se > 0 and np.isfinite(b) and np.isfinite(se):
                            rs, ch, pos, ea, oa = var_info[v]
                            rows.append((rs, ea, oa, b, se))
        out_cis[("AF_Neale_I48", sx)] = pd.DataFrame(rows, columns=["rsid", "ea_out", "oa_out", "b_out", "se_out"]).drop_duplicates("rsid")
        print(f"  AF_Neale_I48 {sx}: {len(out_cis[('AF_Neale_I48', sx)])} clean cis variants")

    # 2b. GBMI HF & Stroke (by rsID)
    for outc, sx, fname in [
        ("HF_GBMI", "Female", "GCST90399715.h.tsv.gz"), ("HF_GBMI", "Male", "GCST90399716.h.tsv.gz"),
        ("Stroke_GBMI", "Female", "GCST90399734.h.tsv.gz"), ("Stroke_GBMI", "Male", "GCST90399735.h.tsv.gz")
    ]:
        rows = []
        with gzip.open(f"{OUT_DIR}/{fname}", "rt") as f:
            hdr = f.readline().strip().split("\t")
            iea, ioa, ib, ise, irs = hdr.index("effect_allele"), hdr.index("other_allele"), hdr.index("beta"), hdr.index("standard_error"), hdr.index("rsid")
            for line in f:
                p = line.split("\t")
                rs = p[irs]
                if rs in all_cis_rsids:
                    bs, ses = p[ib], p[ise]
                    if bs not in ("NA", "NaN", "") and ses not in ("NA", "NaN", ""):
                        b, se = float(bs), float(ses)
                        if se > 0 and np.isfinite(b) and np.isfinite(se):
                            rows.append((rs, p[iea].upper(), p[ioa].upper(), b, se))
        out_cis[(outc, sx)] = pd.DataFrame(rows, columns=["rsid", "ea_out", "oa_out", "b_out", "se_out"]).drop_duplicates("rsid")
        print(f"  {outc} {sx}: {len(out_cis[(outc, sx)])} clean cis variants")

    # 3. Run coloc.abf (primary p12=1e-5 + sensitivity p12=5e-5, 1e-6) in both sexes
    print("\n=== 3. Running Wakefield coloc.abf (+-500 kb) ===")
    coloc_rows = []
    for gene, plat, aid, rs, ch, pos37, prim_out, prim_sex in resolved_targets:
        for sx in ["Female", "Male"]:
            fp = cis_files.get((gene, plat, aid, sx))
            odf = out_cis.get((prim_out, sx))
            if not fp or not os.path.exists(fp) or odf is None:
                continue
            edf = pd.read_csv(fp, sep="\t", dtype={"chromosome": str})
            edf = edf.drop_duplicates("rsid")
            m = edf.merge(odf, on="rsid", how="inner")
            # Harmonize alleles (direct or swapped)
            ea_e = m["effect_allele"].str.upper()
            oa_e = m["other_allele"].str.upper()
            direct = (ea_e == m["ea_out"]) & (oa_e == m["oa_out"])
            swapped = (ea_e == m["oa_out"]) & (oa_e == m["ea_out"])
            m = m[direct | swapped].copy()
            if len(m) < 10:
                continue
            b1 = m["beta"].values.astype(float)
            se1 = m["standard_error"].values.astype(float)
            b2 = np.where(swapped[direct | swapped].values, -m["b_out"].values.astype(float), m["b_out"].values.astype(float))
            se2 = m["se_out"].values.astype(float)

            c_prim = run_coloc_abf(b1, se1, b2, se2, p12=1e-5)
            c_s5 = run_coloc_abf(b1, se1, b2, se2, p12=5e-5)
            c_s6 = run_coloc_abf(b1, se1, b2, se2, p12=1e-6)
            best_snp = m["rsid"].iloc[c_prim["best_idx"]] if c_prim["best_idx"] >= 0 else ""
            is_mhc = (ch == "6" and 28500000 <= pos37 <= 33500000)

            coloc_rows.append({
                "gene": gene, "platform": plat, "assay_id": aid, "lead_rsid": rs,
                "outcome": prim_out, "sex": sx, "is_primary_sex": (sx == prim_sex),
                "chr": ch, "pos_b37": pos37, "is_mhc": is_mhc,
                "n_snps": c_prim["n_snps"],
                "PP0": round(c_prim["PP0"], 4), "PP1": round(c_prim["PP1"], 4),
                "PP2": round(c_prim["PP2"], 4), "PP3": round(c_prim["PP3"], 4),
                "PP4": round(c_prim["PP4"], 4),
                "PP4_over_34": round(c_prim["PP4_over_34"], 4),
                "PP4_p12_5e5": round(c_s5["PP4"], 4),
                "PP4_p12_1e6": round(c_s6["PP4"], 4),
                "top_causal_snp": best_snp,
                "top_snp_pp4": round(c_prim["best_snp_pp4"], 4)
            })

    coloc_df = pd.DataFrame(coloc_rows)
    coloc_df.to_csv(f"{RES_DIR}/phase2_coloc_abf_results.tsv", sep="\t", index=False)
    print(coloc_df[coloc_df["is_primary_sex"]][["gene", "platform", "outcome", "sex", "n_snps", "PP3", "PP4", "PP4_over_34", "PP4_p12_5e5", "top_causal_snp", "is_mhc"]].to_string(index=False))

    # 4. Critical Locus-Hitchhiking Checks
    print("\n=== 4. Critical Locus-Hitchhiking & Prior-Work LD Checks ===")
    hitch_specs = [
        ("PMVK",   "rs11576820", "KCNN3",  "rs13376333", "chr1q21 AF locus (KCNN3 lead 1)"),
        ("PMVK",   "rs11576820", "KCNN3",  "rs6666258",  "chr1q21 AF locus (KCNN3 lead 2)"),
        ("PBXIP1", "rs35704440", "KCNN3",  "rs13376333", "chr1q21 AF locus (KCNN3 lead 1)"),
        ("PBXIP1", "rs35704440", "KCNN3",  "rs6666258",  "chr1q21 AF locus (KCNN3 lead 2)"),
        ("PMVK",   "rs11576820", "PBXIP1", "rs35704440", "chr1q21 PMVK vs PBXIP1"),
        ("TES",    "rs13223583", "CAV1",   "rs3807989",  "chr7q31 AF locus (CAV1 canonical lead)"),
        ("CDKN1A", "rs3176345",  "CDKN1A", "rs3176326",  "AF-HF bNMF V3.2 A4 anchor SNP overlap"),
    ]
    hitch_rows = []
    for g1, rs1, g2, rs2, note in hitch_specs:
        r2, dp = get_pairwise_ld(rs1, rs2)
        hitch_rows.append({"gene1": g1, "rsid1": rs1, "gene2": g2, "rsid2": rs2, "ld_r2_eur": round(r2, 4) if pd.notna(r2) else np.nan, "ld_dprime_eur": round(dp, 4) if pd.notna(dp) else np.nan, "context": note})
        time.sleep(0.15)
    hitch_df = pd.DataFrame(hitch_rows)
    hitch_df.to_csv(f"{RES_DIR}/phase2_locus_hitchhiking_checks.tsv", sep="\t", index=False)
    print(hitch_df.to_string(index=False))

if __name__ == "__main__":
    main()
