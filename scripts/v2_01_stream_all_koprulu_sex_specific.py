#!/usr/bin/env python3
"""
V2 Step 1: Stream 100% TRUE female-only and male-only cis-pQTL summary statistics
from Koprulu 2025 (https://omicscience.charite.de/Sexspecific_pGWAS/) for ALL
UKB Olink (1,995) and Fenland SomaScan (1,743) lead cis-pQTL instruments.
Resumable checkpointed streaming with zero sex-combined fallback.
"""
import os, sys, time, subprocess, csv
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd

BASE = "/workspace/AF_SexStrat_Proteomics_sQTL_MR"
INST_PATH = f"{BASE}/data/exposures/unified_cis_pqtl_instruments.tsv"
OUT_DIR = f"{BASE}/v2_analysis/results"
CKPT_PATH = f"{OUT_DIR}/koprulu_sex_specific_stream_cache.tsv"
OUT_INST = f"{OUT_DIR}/v2_true_sex_specific_instruments.tsv"
ROOT_URL = "https://omicscience.charite.de/Sexspecific_pGWAS"
os.makedirs(OUT_DIR, exist_ok=True)

FIELDS = ["platform", "assay_id", "rsid", "sex", "status", "chr", "pos", "ea", "oa", "beta", "se", "eaf", "pval", "n"]

def build_url(platform, assay_id, sex):
    if platform == "UKB_Olink":
        sub = "UKBB_F" if sex == "Female" else "UKBB_M"
        sfx = "female_only" if sex == "Female" else "male_only"
        return f"{ROOT_URL}/{sub}/invn_{assay_id}_UKBB_proteomics_{sfx}.tsv.gz"
    else:
        sub = "Fenland_F" if sex == "Female" else "Fenland_M"
        sfx = "female_only" if sex == "Female" else "male_only"
        return f"{ROOT_URL}/{sub}/{assay_id}_Fenland_proteomics_{sfx}.tsv.gz"

def fetch_one(task):
    platform, assay_id, rsid, sex = task
    url = build_url(platform, assay_id, sex)
    pat = f"\t{rsid}\t"
    for attempt in range(2):
        try:
            p1 = subprocess.Popen(["curl", "-sS", "--max-time", "90", url], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            p2 = subprocess.Popen(["gzip", "-dc"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            p3 = subprocess.Popen(["rg", "-F", "-m", "1", pat], stdin=p2.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
            p1.stdout.close(); p2.stdout.close()
            out, _ = p3.communicate(timeout=95)
            p1.terminate(); p2.terminate()
            try: p1.wait(timeout=2); p2.wait(timeout=2)
            except Exception: pass
            line = out.strip().split("\n")[0] if out.strip() else ""
            if not line:
                # Check if HTTP 200 or 404 on miss
                return {"platform": platform, "assay_id": assay_id, "rsid": rsid, "sex": sex, "status": "not_found", "chr": "", "pos": "", "ea": "", "oa": "", "beta": "", "se": "", "eaf": "", "pval": "", "n": ""}
            parts = line.split("\t")
            if len(parts) >= 11:
                return {
                    "platform": platform, "assay_id": assay_id, "rsid": rsid, "sex": sex, "status": "ok",
                    "chr": parts[0], "pos": parts[1], "ea": parts[2].upper(), "oa": parts[3].upper(),
                    "beta": parts[4], "se": parts[5], "eaf": parts[6], "pval": parts[7], "n": parts[10]
                }
        except Exception as e:
            if attempt == 1:
                return {"platform": platform, "assay_id": assay_id, "rsid": rsid, "sex": sex, "status": f"err_{type(e).__name__}", "chr": "", "pos": "", "ea": "", "oa": "", "beta": "", "se": "", "eaf": "", "pval": "", "n": ""}
            time.sleep(1)
    return {"platform": platform, "assay_id": assay_id, "rsid": rsid, "sex": sex, "status": "fail", "chr": "", "pos": "", "ea": "", "oa": "", "beta": "", "se": "", "eaf": "", "pval": "", "n": ""}

def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 28
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    inst = pd.read_csv(INST_PATH, sep="\t")
    # Prioritize shared UniProt proteins first so cross-platform set finishes earliest
    olink_u = set(inst[inst["platform"]=="UKB_Olink"]["UniProt"].dropna())
    soma_u = set(inst[inst["platform"]=="Fenland_SomaScan"]["UniProt"].dropna())
    shared_u = olink_u & soma_u
    inst["is_shared"] = inst["UniProt"].isin(shared_u).astype(int)
    inst = inst.sort_values(["is_shared", "platform", "chr", "pos"], ascending=[False, True, True, True])

    done_keys = set()
    if os.path.exists(CKPT_PATH):
        prev = pd.read_csv(CKPT_PATH, sep="\t", dtype=str)
        for r in prev.itertuples(index=False):
            if r.status in ("ok", "not_found"):
                done_keys.add((r.platform, r.assay_id, r.rsid, r.sex))
    else:
        with open(CKPT_PATH, "w", newline="") as f:
            csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t").writeheader()

    tasks = []
    for r in inst.itertuples(index=False):
        for sx in ("Female", "Male"):
            k = (r.platform, str(r.assay_id), str(r.rsid), sx)
            if k not in done_keys:
                tasks.append(k)
    if limit > 0:
        tasks = tasks[:limit]
    print(f"Tasks remaining: {len(tasks)} (already cached: {len(done_keys)}) | workers={workers}", flush=True)
    if not tasks:
        return

    t0 = time.time()
    ok_n = 0; nf_n = 0; err_n = 0
    with open(CKPT_PATH, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(fetch_one, t) for t in tasks]
            for i, fut in enumerate(as_completed(futs), 1):
                rec = fut.result()
                w.writerow(rec)
                if rec["status"] == "ok": ok_n += 1
                elif rec["status"] == "not_found": nf_n += 1
                else: err_n += 1
                if i % 100 == 0 or i == len(tasks):
                    f.flush()
                    dt = time.time() - t0
                    rate = i / dt
                    eta_min = (len(tasks) - i) / rate / 60 if rate > 0 else 0
                    print(f"Progress: {i}/{len(tasks)} | ok={ok_n} nf={nf_n} err={err_n} | {rate:.2f}/s | ETA {eta_min:.1f} min", flush=True)

if __name__ == "__main__":
    main()
