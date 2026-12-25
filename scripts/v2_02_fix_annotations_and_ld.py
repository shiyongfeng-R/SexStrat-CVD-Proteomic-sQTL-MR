#!/usr/bin/env python3
"""
V2 Step 2: Clean per-(platform, assay_id, rsid) VEP PAV & exact-allele GTEx v10 SuSiE sQTL annotation,
explicit unknown VEP handling (never silently Clean), and 1000G EUR pairwise LD (r2) for all distinct-SNP shared pairs.
"""
import os, glob, time, json, requests
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd

BASE = "/workspace/AF_SexStrat_Proteomics_sQTL_MR"
INST_PATH = f"{BASE}/data/exposures/unified_cis_pqtl_instruments.tsv"
GTEX_DIR = f"{BASE}/data/gtex_v10_sqtl"
OUT_DIR = f"{BASE}/v2_analysis/results"
os.makedirs(OUT_DIR, exist_ok=True)

PAV_TERMS = {
    "missense_variant", "frameshift_variant", "stop_gained", "stop_lost",
    "start_lost", "inframe_insertion", "inframe_deletion", "protein_altering_variant",
    "splice_acceptor_variant", "splice_donor_variant", "splice_region_variant",
    "splice_donor_5th_base_variant", "splice_donor_region_variant", "splice_polypyrimidine_tract_variant"
}
GENE_ALIASES = {"CCN3": {"CCN3", "NOV"}, "NOV": {"CCN3", "NOV"}, "VARS": {"VARS", "VARS1"}, "VARS1": {"VARS", "VARS1"}}

def gene_matches(g1, g2):
    if not g1 or not g2: return False
    u1, u2 = str(g1).upper().strip(), str(g2).upper().strip()
    if u1 == u2: return True
    return bool(GENE_ALIASES.get(u1, {u1}) & GENE_ALIASES.get(u2, {u2}))

def batch_vep(rsids, batch_size=50):
    url = "https://rest.ensembl.org/vep/human/id"
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    rs_list = sorted(set(str(r) for r in rsids if pd.notna(r) and str(r).startswith("rs")))
    chunks = [rs_list[i:i+batch_size] for i in range(0, len(rs_list), batch_size)]
    out = {}
    def do_chunk(ch):
        for att in range(4):
            try:
                r = requests.post(url, headers=headers, json={"ids": ch}, timeout=45)
                if r.status_code == 200: return r.json()
                if r.status_code == 429: time.sleep(float(r.headers.get("Retry-After", 2)))
                else: time.sleep(1.5 * (att + 1))
            except Exception: time.sleep(1.5 * (att + 1))
        return []
    with ThreadPoolExecutor(max_workers=5) as ex:
        for items in ex.map(do_chunk, chunks):
            for it in items:
                rid = it.get("id") or it.get("input")
                if rid: out[rid] = it
    return out

def fetch_pairwise_ld(pairs):
    """Query 1000G EUR pairwise r2 for (rs1, rs2) via Ensembl REST."""
    headers = {"Accept": "application/json"}
    def do_one(pair):
        rs1, rs2 = pair
        url = f"https://rest.ensembl.org/ld/human/pairwise/{rs1}/{rs2}?population_name=1000GENOMES:phase_3:EUR"
        for att in range(3):
            try:
                r = requests.get(url, headers=headers, timeout=20)
                if r.status_code == 200:
                    arr = r.json()
                    if isinstance(arr, list) and len(arr) > 0:
                        return (rs1, rs2, float(arr[0].get("r2", np.nan)), float(arr[0].get("d_prime", np.nan)), "ok")
                    return (rs1, rs2, np.nan, np.nan, "not_in_1kg_or_far")
                if r.status_code == 429: time.sleep(float(r.headers.get("Retry-After", 1.5)))
                elif r.status_code == 400: return (rs1, rs2, np.nan, np.nan, "bad_req")
                else: time.sleep(1.0 * (att + 1))
            except Exception: time.sleep(1.0 * (att + 1))
        return (rs1, rs2, np.nan, np.nan, "err")
    res = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(do_one, p) for p in pairs]
        for i, fut in enumerate(as_completed(futs), 1):
            rs1, rs2, r2, dp, st = fut.result()
            res[(rs1, rs2)] = (r2, dp, st)
            if i % 150 == 0 or i == len(pairs):
                print(f"  LD progress: {i}/{len(pairs)}", flush=True)
    return res

def main():
    inst = pd.read_csv(INST_PATH, sep="\t")
    # Select 1-to-1 shared UniProt (highest combined F per platform when multiple assays exist)
    inst["F_comb"] = inst["fstat"]
    ol = inst[inst["platform"]=="UKB_Olink"].sort_values("F_comb", ascending=False).drop_duplicates("UniProt")
    so = inst[inst["platform"]=="Fenland_SomaScan"].sort_values("F_comb", ascending=False).drop_duplicates("UniProt")
    shared_u = sorted(set(ol["UniProt"].dropna()) & set(so["UniProt"].dropna()))
    ol_s = ol[ol["UniProt"].isin(shared_u)].copy()
    so_s = so[so["UniProt"].isin(shared_u)].copy()
    print(f"Shared UniProt pairs: {len(shared_u)} | Olink assays: {len(ol_s)} | Soma assays: {len(so_s)}", flush=True)

    # Collect all rsids to VEP-annotate: all shared instruments + all V1 FDR/suggestive/top instruments
    all_rs = set(ol_s["rsid"]).union(set(so_s["rsid"]))
    # Also include all 3,738 instruments? Wait: 3,600 unique rsids / 50 = 72 chunks -> ~25 seconds! Do ALL 3,738!
    all_rs = set(inst["rsid"].dropna())
    print(f"Querying Ensembl VEP GRCh38 for ALL {len(all_rs)} unique instrument rsIDs...", flush=True)
    vep_map = batch_vep(all_rs, batch_size=50)
    print(f"VEP returned {len(vep_map)}/{len(all_rs)} rsIDs ({len(all_rs)-len(vep_map)} unknown)", flush=True)

    # Load 6-tissue GTEx v10 SuSiE sQTL indexed by exact (chr, pos, frozenset({ref, alt}))
    sqtl_idx = {}
    for pq in sorted(glob.glob(f"{GTEX_DIR}/*.parquet")):
        tissue = os.path.basename(pq).split(".v10.")[0]
        df = pd.read_parquet(pq, columns=["phenotype_id", "gene_name", "variant_id", "pip"])
        for r in df.itertuples(index=False):
            parts = str(r.variant_id).split("_")
            if len(parts) < 4: continue
            ch = parts[0].replace("chr", "")
            pos = int(parts[1])
            alleles = frozenset([parts[2].upper(), parts[3].upper()])
            key = (ch, pos, alleles)
            sqtl_idx.setdefault(key, []).append((str(r.gene_name), tissue, float(r.pip), str(r.phenotype_id)))
    print(f"Indexed {len(sqtl_idx)} unique exact-allele GTEx v10 sQTL variants across 6 tissues", flush=True)

    # Annotate EVERY instrument keyed strictly by (platform, assay_id, rsid)
    ann_rows = []
    for r in inst.itertuples(index=False):
        rs = str(r.rsid)
        ea = str(r.ea).upper(); oa = str(r.oa).upper()
        it = vep_map.get(rs)
        if it is None:
            vep_status = "unknown"
            ch38, pos38, csq_str, aa_str = "", np.nan, "unknown", ""
            is_pav = np.nan
            is_sqtl = np.nan; sq_pip = np.nan; sq_tis = ""; sq_int = ""
        else:
            vep_status = "annotated"
            ch38 = str(it.get("seq_region_name", ""))
            pos38 = int(it.get("start")) if it.get("start") is not None else np.nan
            tcs = it.get("transcript_consequences", []) or []
            target_csqs = set(); aa_list = []
            for tc in tcs:
                gsym = tc.get("gene_symbol", "")
                if gene_matches(gsym, r.gene) or gene_matches(gsym, r.Target):
                    for t in (tc.get("consequence_terms") or []): target_csqs.add(t)
                    if tc.get("amino_acids") and tc.get("protein_start"):
                        aa_list.append(f"{tc['amino_acids']}@{tc['protein_start']}")
            is_pav = int(bool(target_csqs & PAV_TERMS))
            csq_str = ";".join(sorted(target_csqs)) if target_csqs else "non_target_or_intergenic"
            aa_str = ";".join(sorted(set(aa_list)))[:80]
            # Exact chr:pos:ref:alt (allele-flip tolerant) match against GTEx v10 sQTL
            hits = []
            if ch38 and pd.notna(pos38):
                k_exact = (ch38, int(pos38), frozenset([ea, oa]))
                for gname, tis, pip, pid in sqtl_idx.get(k_exact, []):
                    if gene_matches(gname, r.gene) or gene_matches(gname, r.Target):
                        hits.append((tis, pip, pid))
            is_sqtl = int(len(hits) > 0)
            sq_pip = max((h[1] for h in hits), default=0.0)
            sq_tis = ";".join(sorted(set(h[0] for h in hits)))
            sq_int = hits[0][2] if hits else ""
        ann_rows.append({
            "platform": r.platform, "assay_id": r.assay_id, "UniProt": r.UniProt, "gene": r.gene,
            "rsid": rs, "ea": ea, "oa": oa, "vep_status": vep_status,
            "chr_b38": ch38, "pos_b38": pos38, "vep_target_csq": csq_str, "aa_change": aa_str,
            "is_pav": is_pav, "is_sqtl": is_sqtl, "sqtl_max_pip": sq_pip, "sqtl_tissues": sq_tis, "sqtl_intron": sq_int
        })
    ann_df = pd.DataFrame(ann_rows)
    ann_df.to_csv(f"{OUT_DIR}/v2_all_instruments_vep_sqtl_exact.tsv", sep="\t", index=False)
    print(f"Saved v2_all_instruments_vep_sqtl_exact.tsv ({len(ann_df)} rows; unknown VEP={(ann_df['vep_status']=='unknown').sum()}; PAV={(ann_df['is_pav']==1).sum()}; sQTL={(ann_df['is_sqtl']==1).sum()})", flush=True)

    # Build shared pairs table + query 1000G EUR pairwise LD for all distinct-SNP shared pairs
    ol_a = ann_df[(ann_df["platform"]=="UKB_Olink") & (ann_df["assay_id"].isin(ol_s["assay_id"]))].copy()
    so_a = ann_df[(ann_df["platform"]=="Fenland_SomaScan") & (ann_df["assay_id"].isin(so_s["assay_id"]))].copy()
    sp = ol_a.merge(so_a, on="UniProt", suffixes=("_olink", "_soma"))
    sp["same_rsid"] = (sp["rsid_olink"] == sp["rsid_soma"])
    dist_pairs = sorted(set((r.rsid_olink, r.rsid_soma) for r in sp[~sp["same_rsid"]].itertuples(index=False)))
    print(f"Querying 1000G EUR pairwise LD for {len(dist_pairs)} distinct-SNP shared pairs...", flush=True)
    ld_map = fetch_pairwise_ld(dist_pairs)
    r2_list, dp_list, ld_st_list = [], [], []
    for r in sp.itertuples(index=False):
        if r.same_rsid:
            r2_list.append(1.0); dp_list.append(1.0); ld_st_list.append("identical_snp")
        else:
            r2, dp, st = ld_map.get((r.rsid_olink, r.rsid_soma), (np.nan, np.nan, "missing"))
            r2_list.append(r2); dp_list.append(dp); ld_st_list.append(st)
    sp["pairwise_r2_eur"] = r2_list
    sp["pairwise_dprime_eur"] = dp_list
    sp["pairwise_ld_status"] = ld_st_list
    sp.to_csv(f"{OUT_DIR}/v2_shared_pairs_vep_sqtl_ld.tsv", sep="\t", index=False)
    print("Saved v2_shared_pairs_vep_sqtl_ld.tsv:", len(sp), "pairs | LD ok:", (sp["pairwise_ld_status"]=="ok").sum(), "| identical:", sp["same_rsid"].sum())

if __name__ == "__main__":
    main()
