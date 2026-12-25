#!/usr/bin/env python3
"""
Step 3 of Phase 1: Stream exact sex-specific female-only and male-only cis-pQTL summary statistics
from Koprulu 2025 (https://omicscience.charite.de/Sexspecific_pGWAS/) for all Phase 1 headline hits
(FDR q<0.05, top HF_GBMI, top sex-heterogeneous, and all cross-platform sign-discordant/platform-specific pairs),
update unified_cis_pqtl_instruments.tsv, and re-run 02_run_sex_stratified_mr.py for 100% single-source consistency.
"""
import os, subprocess, time
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd

BASE = "."
EXP_DIR = f"{BASE}/data/exposures"
RES_DIR = f"{BASE}/results"
ROOT_URL = "https://omicscience.charite.de/Sexspecific_pGWAS"

def build_url(platform, assay_id, sex):
    if platform == "UKB_Olink":
        subdir = "UKBB_F" if sex == "Female" else "UKBB_M"
        sfx = "female_only" if sex == "Female" else "male_only"
        return f"{ROOT_URL}/{subdir}/invn_{assay_id}_UKBB_proteomics_{sfx}.tsv.gz"
    else:
        subdir = "Fenland_F" if sex == "Female" else "Fenland_M"
        sfx = "female_only" if sex == "Female" else "male_only"
        return f"{ROOT_URL}/{subdir}/{assay_id}_Fenland_proteomics_{sfx}.tsv.gz"

def fetch_one(task):
    platform, assay_id, rsid, sex = task
    url = build_url(platform, assay_id, sex)
    cmd = f'curl -sS --limit-rate 50m --max-time 90 "{url}" | zgrep -m 1 -w "{rsid}"'
    try:
        proc = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=95)
        line = proc.stdout.strip().split("\n")[0] if proc.stdout.strip() else ""
        if not line:
            return (platform, assay_id, rsid, sex, None, "not_found")
        parts = line.split("\t")
        if len(parts) < 11:
            return (platform, assay_id, rsid, sex, None, f"bad_cols_{len(parts)}")
        # chromosome, base_pair_location, effect_allele, other_allele, beta, standard_error, effect_allele_frequency, p_value, MarkerName, rsid, n
        rec = {
            "chr": parts[0], "pos": int(parts[1]),
            "ea": parts[2].upper(), "oa": parts[3].upper(),
            "beta": float(parts[4]), "se": float(parts[5]),
            "eaf": float(parts[6]), "pval": float(parts[7]),
            "rsid": parts[9], "n": int(float(parts[10]))
        }
        return (platform, assay_id, rsid, sex, rec, "ok")
    except Exception as e:
        return (platform, assay_id, rsid, sex, None, f"err_{e}")

def main():
    fdr = pd.read_csv(f"{RES_DIR}/phase1_mr_fdr_hits.tsv", sep="\t")
    all_mr = pd.read_csv(f"{RES_DIR}/phase1_mr_all_results.tsv", sep="\t")
    het = pd.read_csv(f"{RES_DIR}/phase1_sex_heterogeneity_hits.tsv", sep="\t")
    xp = pd.read_csv(f"{RES_DIR}/phase1_cross_platform_concordance.tsv", sep="\t")

    targets = set()
    # 1. All FDR hits
    for r in fdr.itertuples(index=False):
        targets.add((r.platform, r.assay_id, r.rsid))
    # 2. Top 10 HF_GBMI hits
    for r in all_mr[all_mr["outcome"] == "HF_GBMI"].sort_values("pval_mr").head(10).itertuples(index=False):
        targets.add((r.platform, r.assay_id, r.rsid))
    # 3. Top 15 primary-outcome sex-heterogeneous hits
    for r in het[het["outcome"].isin(["AF_Neale_I48", "HF_GBMI", "Stroke_GBMI"])].head(15).itertuples(index=False):
        targets.add((r.platform, r.assay_id, r.rsid))
    # 4. All Sign_Discordant & Platform_Specific cross-platform pairs (both platforms)
    for r in xp[xp["xp_class"].isin(["Sign_Discordant", "Platform_Specific", "Tier1_Concordant"])].itertuples(index=False):
        targets.add(("UKB_Olink", r.assay_olink, r.rsid_olink))
        targets.add(("Fenland_SomaScan", r.assay_soma, r.rsid_soma))

    print(f"Unique (platform, assay_id, rsid) targets to verify in Koprulu 2025: {len(targets)}")
    tasks = []
    for plat, aid, rsid in sorted(targets):
        tasks.append((plat, aid, rsid, "Female"))
        tasks.append((plat, aid, rsid, "Male"))

    t0 = time.time()
    results = {}
    ok_cnt = 0
    fail_cnt = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch_one, t) for t in tasks]
        for f in as_completed(futs):
            plat, aid, rsid, sex, rec, status = f.result()
            if status == "ok":
                ok_cnt += 1
                results[(plat, aid, rsid, sex)] = rec
            else:
                fail_cnt += 1
                print(f"  MISS: {plat} {aid} {rsid} {sex} -> {status}")

    print(f"Streamed {ok_cnt}/{len(tasks)} sex-specific rows in {time.time()-t0:.1f}s (misses={fail_cnt})")

    # Save streamed rows
    stream_rows = []
    for (plat, aid, rsid, sex), rec in sorted(results.items()):
        stream_rows.append({"platform": plat, "assay_id": aid, "rsid": rsid, "sex": sex, **rec})
    s_df = pd.DataFrame(stream_rows)
    s_df.to_csv(f"{EXP_DIR}/koprulu_streamed_sex_specific_hits.tsv", sep="\t", index=False)

    # Update unified_cis_pqtl_instruments.tsv with exact sex-specific beta/SE/pval/n (aligned to instrument EA/OA!)
    inst = pd.read_csv(f"{EXP_DIR}/unified_cis_pqtl_instruments.tsv", sep="\t", dtype={"chr": str, "probe_chr": str})
    updated = 0
    for idx, row in inst.iterrows():
        key_f = (row["platform"], row["assay_id"], row["rsid"], "Female")
        key_m = (row["platform"], row["assay_id"], row["rsid"], "Male")
        if key_f in results and key_m in results:
            rf = results[key_f]
            rm = results[key_m]
            ea, oa = str(row["ea"]).upper(), str(row["oa"]).upper()
            # Align Koprulu female & male betas to instrument EA/OA
            def align(rec):
                if rec["ea"] == ea and rec["oa"] == oa:
                    return rec["beta"], rec["se"], rec["pval"], rec["n"]
                elif rec["ea"] == oa and rec["oa"] == ea:
                    return -rec["beta"], rec["se"], rec["pval"], rec["n"]
                return None
            af = align(rf)
            am = align(rm)
            if af and am:
                inst.loc[idx, ["beta_F", "se_F", "pval_F", "n_F"]] = list(af)
                inst.loc[idx, ["beta_M", "se_M", "pval_M", "n_M"]] = list(am)
                inst.loc[idx, "exp_source"] = "Koprulu2025_streamed_exact"
                updated += 1
            else:
                print(f"  ALLELE MISMATCH on {row['assay_id']} {row['rsid']}: inst={ea}/{oa}, F={rf['ea']}/{rf['oa']}, M={rm['ea']}/{rm['oa']}")

    inst.to_csv(f"{EXP_DIR}/unified_cis_pqtl_instruments.tsv", sep="\t", index=False)
    print(f"Updated {updated} / {len(targets)} headline instruments with exact Koprulu 2025 sex-specific beta_F/SE_F and beta_M/SE_M.")

if __name__ == "__main__":
    main()
