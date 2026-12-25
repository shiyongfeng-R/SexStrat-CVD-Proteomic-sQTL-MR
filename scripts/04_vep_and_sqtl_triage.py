#!/usr/bin/env python3
"""
Phase 2 (Blocks 1 & 2):
- Batch Ensembl VEP GRCh38 annotation for all shared Olink ∩ SomaScan cis-pQTLs + 15 prioritized targets
- GTEx v10 SuSiE sQTL (6 cardiometabolic tissues) matching by GRCh38 coordinates & target gene
- Ensembl 1000G EUR LD-proxy (r^2 >= 0.8) PAV/sQTL scan & pairwise LD for the 9 discordant pairs + 15 targets
- Before-vs-after cross-platform MR Z-score concordance analysis with 2,000x paired bootstrap P-values
"""
import os, json, time
import requests
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, fisher_exact

BASE = "."
EXP_DIR = f"{BASE}/data/exposures"
OUT_DIR = f"{BASE}/data/outcomes"
GTEX_DIR = f"{BASE}/data/gtex_v10_sqtl"
RES_DIR = f"{BASE}/results"

PAV_TERMS = {
    "missense_variant", "frameshift_variant", "stop_gained", "stop_lost", "start_lost",
    "inframe_insertion", "inframe_deletion", "splice_acceptor_variant", "splice_donor_variant",
    "splice_region_variant", "splice_polypyrimidine_tract_variant",
    "splice_donor_5th_base_variant", "splice_donor_region_variant", "protein_altering_variant"
}

TISSUES = [
    "Heart_Atrial_Appendage", "Heart_Left_Ventricle",
    "Artery_Aorta", "Artery_Coronary", "Liver", "Whole_Blood"
]

# Known HGNC aliases between Olink/SomaScan and Ensembl/GTEx
GENE_ALIASES = {
    "CCN3": {"CCN3", "NOV"}, "NOV": {"CCN3", "NOV"},
    "VARS": {"VARS", "VARS1"}, "VARS1": {"VARS", "VARS1"},
    "CFL2": {"CFL2"}, "TES": {"TES"}, "PMVK": {"PMVK"}, "PBXIP1": {"PBXIP1"},
    "NRCAM": {"NRCAM"}, "CD164": {"CD164"}, "MICB": {"MICB"}, "GRK5": {"GRK5"},
    "FKBPL": {"FKBPL"}, "PELO": {"PELO"}, "FGF5": {"FGF5"}, "CXCL1": {"CXCL1"},
    "SMOC1": {"SMOC1"}, "APOH": {"APOH"}, "CDKN1A": {"CDKN1A"},
    "PILRA": {"PILRA"}, "ANXA4": {"ANXA4"}, "LILRB1": {"LILRB1"},
    "RNASE6": {"RNASE6"}, "S100A16": {"S100A16"}
}

def gene_matches(g1, g2):
    if not g1 or not g2:
        return False
    g1u, g2u = str(g1).upper().strip(), str(g2).upper().strip()
    if g1u == g2u:
        return True
    s1 = GENE_ALIASES.get(g1u, {g1u})
    s2 = GENE_ALIASES.get(g2u, {g2u})
    return bool(s1 & s2)

def batch_vep(rsids, batch_size=50):
    from concurrent.futures import ThreadPoolExecutor, as_completed
    url = "https://rest.ensembl.org/vep/human/id"
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    rs_list = sorted(set(rsids))
    chunks = [rs_list[i:i+batch_size] for i in range(0, len(rs_list), batch_size)]
    out = {}
    def do_chunk(idx_chunk):
        idx, chunk = idx_chunk
        for attempt in range(4):
            try:
                r = requests.post(url, headers=headers, json={"ids": chunk}, timeout=40)
                if r.status_code == 200:
                    return idx, r.json()
                elif r.status_code == 429:
                    time.sleep(float(r.headers.get("Retry-After", 2)))
                else:
                    time.sleep(1.5 * (attempt + 1))
            except Exception:
                time.sleep(1.5 * (attempt + 1))
        return idx, []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(do_chunk, (i, c)) for i, c in enumerate(chunks)]
        done = 0
        for f in as_completed(futs):
            idx, items = f.result()
            done += 1
            for item in items:
                rid = item.get("id") or item.get("input")
                if rid:
                    out[rid] = item
            if done % 6 == 0 or done == len(chunks):
                print(f"  VEP progress: {done}/{len(chunks)} batches (annotated={len(out)}/{len(rs_list)})", flush=True)
    return out

def get_ld_proxies(rsid, r2_min=0.8):
    url = f"https://rest.ensembl.org/ld/human/{rsid}/1000GENOMES:phase_3:EUR?r2={r2_min}&window_size=500"
    headers = {"Accept": "application/json"}
    for attempt in range(3):
        try:
            r = requests.get(url, headers=headers, timeout=30)
            if r.status_code == 200:
                return r.json()
            elif r.status_code == 429:
                time.sleep(float(r.headers.get("Retry-After", 2)))
            else:
                return []
        except Exception:
            time.sleep(1.5)
    return []

def get_pairwise_ld(rs1, rs2):
    if rs1 == rs2:
        return 1.0, 1.0
    url = f"https://rest.ensembl.org/ld/human/pairwise/{rs1}/{rs2}?population_name=1000GENOMES:phase_3:EUR"
    headers = {"Accept": "application/json"}
    for attempt in range(3):
        try:
            r = requests.get(url, headers=headers, timeout=30)
            if r.status_code == 200:
                arr = r.json()
                if arr:
                    return float(arr[0].get("r2", np.nan)), float(arr[0].get("d_prime", np.nan))
                return np.nan, np.nan
            elif r.status_code == 429:
                time.sleep(float(r.headers.get("Retry-After", 2)))
            else:
                return np.nan, np.nan
        except Exception:
            time.sleep(1.5)
    return np.nan, np.nan

def parse_vep_for_gene(item, target_gene):
    if not item:
        return {
            "chr_b38": "", "pos_b38": np.nan, "alleles_b38": "",
            "most_severe_any": "", "target_gene_consequence": "",
            "is_pav_target": False, "is_pav_any": False,
            "aa_change_target": "", "target_ensg": ""
        }
    ch = str(item.get("seq_region_name", ""))
    pos = item.get("start", np.nan)
    alleles = item.get("allele_string", "")
    ms_any = item.get("most_severe_consequence", "")
    txs = item.get("transcript_consequences") or []

    target_terms = set()
    any_terms = set([ms_any]) if ms_any else set()
    aa_changes = []
    ensgs = set()
    for tx in txs:
        gsym = tx.get("gene_symbol", "")
        terms = tx.get("consequence_terms") or []
        any_terms.update(terms)
        if gene_matches(gsym, target_gene):
            target_terms.update(terms)
            if tx.get("gene_id"):
                ensgs.add(tx["gene_id"])
            if tx.get("amino_acids") and tx.get("protein_start"):
                aa_changes.append(f"{tx['amino_acids']}@{tx['protein_start']}")

    pav_target_terms = target_terms & PAV_TERMS
    pav_any_terms = any_terms & PAV_TERMS
    return {
        "chr_b38": ch,
        "pos_b38": int(pos) if pd.notna(pos) else np.nan,
        "alleles_b38": alleles,
        "most_severe_any": ms_any,
        "target_gene_consequence": ";".join(sorted(pav_target_terms)) if pav_target_terms else ";".join(sorted(target_terms))[:80],
        "is_pav_target": len(pav_target_terms) > 0,
        "is_pav_any": len(pav_any_terms) > 0,
        "aa_change_target": ";".join(sorted(set(aa_changes)))[:60],
        "target_ensg": ";".join(sorted(ensgs))
    }

def main():
    print("=== 1. Load Phase 1 tables & GTEx v10 SuSiE sQTL (6 tissues) ===")
    xp = pd.read_csv(f"{RES_DIR}/phase1_cross_platform_concordance.tsv", sep="\t")
    fdr = pd.read_csv(f"{RES_DIR}/phase1_mr_fdr_hits.tsv", sep="\t")
    inst = pd.read_csv(f"{EXP_DIR}/unified_cis_pqtl_instruments.tsv", sep="\t", dtype={"chr": str, "probe_chr": str})
    out_df = pd.read_csv(f"{OUT_DIR}/extracted_outcomes_for_instruments.tsv", sep="\t", dtype={"chr": str})

    # Fallback GRCh38 coords from GBMI outcomes
    gbmi_coords = out_df[out_df["outcome"].isin(["HF_GBMI", "Stroke_GBMI"])][["rsid", "chr", "pos"]].drop_duplicates("rsid").set_index("rsid")

    # Load GTEx v10 SuSiE sQTL across 6 tissues into lookup by (chr_str, pos_int)
    sqtl_by_pos = {}
    total_sqtl_rows = 0
    for tissue in TISSUES:
        df_t = pd.read_parquet(f"{GTEX_DIR}/{tissue}.v10.sQTLs.SuSiE_summary.parquet")
        total_sqtl_rows += len(df_t)
        # variant_id format: chr1_276309_G_A_b38
        parts = df_t["variant_id"].str.split("_", expand=True)
        chrs = parts[0].str.replace("^chr", "", regex=True)
        poss = parts[1].astype(np.int64)
        for ch, ps, gname, gid, pheno, vid, pip, csid in zip(
            chrs, poss, df_t["gene_name"], df_t["gene_id"],
            df_t["phenotype_id"], df_t["variant_id"], df_t["pip"], df_t["cs_id"]
        ):
            sqtl_by_pos.setdefault((ch, int(ps)), []).append((tissue, str(gname), str(gid).split(".")[0], str(pheno), str(vid), float(pip), int(csid)))
    print(f"Loaded {total_sqtl_rows} GTEx v10 SuSiE sQTL rows across 6 tissues ({len(sqtl_by_pos)} unique GRCh38 positions)")

    # Collect unique (rsid, gene) pairs from shared proteins + 15 prioritized targets
    prio_genes = {"CFL2", "TES", "PMVK", "PBXIP1", "NRCAM", "CD164", "MICB", "GRK5", "FKBPL", "PELO", "FGF5", "CXCL1", "SMOC1", "APOH", "CDKN1A", "TMEM106A"}
    shared_rsids = set(xp["rsid_olink"]).union(set(xp["rsid_soma"]))
    prio_inst = inst[inst["gene"].isin(prio_genes) | inst["Target"].isin(prio_genes)]
    all_rsids = shared_rsids.union(set(prio_inst["rsid"])).union(set(fdr["rsid"]))
    print(f"Total unique rsIDs for Ensembl VEP GRCh38 batch annotation: {len(all_rsids)}")

    # 2. Run Ensembl VEP GRCh38 batch POST
    vep_cache_path = f"{RES_DIR}/vep_grch38_cache.json"
    if os.path.exists(vep_cache_path):
        with open(vep_cache_path) as f:
            vep_map = json.load(f)
        missing = [r for r in all_rsids if r not in vep_map]
        if missing:
            vep_map.update(batch_vep(missing))
            with open(vep_cache_path, "w") as f:
                json.dump(vep_map, f)
    else:
        vep_map = batch_vep(all_rsids)
        with open(vep_cache_path, "w") as f:
            json.dump(vep_map, f)
    print(f"VEP annotated {len(vep_map)} / {len(all_rsids)} rsIDs")

    def match_sqtl(ch, pos, target_gene, target_ensg=""):
        if not ch or pd.isna(pos):
            return False, False, 0.0, "", "", 0
        hits = sqtl_by_pos.get((str(ch), int(pos)), [])
        if not hits:
            return False, False, 0.0, "", "", 0
        t_hits = []
        ensg_set = set(target_ensg.split(";")) - {""}
        for h in hits:
            tissue, gname, gid, pheno, vid, pip, csid = h
            if gene_matches(gname, target_gene) or (gid in ensg_set):
                t_hits.append(h)
        if t_hits:
            best = max(t_hits, key=lambda x: x[5])
            tissues_uniq = sorted(set(x[0] for x in t_hits))
            return True, True, best[5], ";".join(tissues_uniq), best[3], len(tissues_uniq)
        else:
            best = max(hits, key=lambda x: x[5])
            return False, True, best[5], best[0], f"{best[1]}:{best[3]}", 0

    # 3. Annotate every unique (UniProt, gene_olink, gene_soma, rsid_olink, rsid_soma) in shared proteins
    shared_pairs = xp[["UniProt", "gene_olink", "gene_soma", "assay_olink", "assay_soma", "rsid_olink", "rsid_soma", "same_rsid"]].drop_duplicates(subset=["UniProt"])
    ann_rows = []
    for r in shared_pairs.itertuples(index=False):
        vo = parse_vep_for_gene(vep_map.get(r.rsid_olink), r.gene_olink)
        vs = parse_vep_for_gene(vep_map.get(r.rsid_soma), r.gene_soma)
        # Fallback coords from GBMI if VEP missed
        if pd.isna(vo["pos_b38"]) and r.rsid_olink in gbmi_coords.index:
            vo["chr_b38"] = str(gbmi_coords.loc[r.rsid_olink, "chr"])
            vo["pos_b38"] = int(gbmi_coords.loc[r.rsid_olink, "pos"])
        if pd.isna(vs["pos_b38"]) and r.rsid_soma in gbmi_coords.index:
            vs["chr_b38"] = str(gbmi_coords.loc[r.rsid_soma, "chr"])
            vs["pos_b38"] = int(gbmi_coords.loc[r.rsid_soma, "pos"])

        so_tgt, so_any, so_pip, so_tis, so_ph, so_nt = match_sqtl(vo["chr_b38"], vo["pos_b38"], r.gene_olink, vo["target_ensg"])
        ss_tgt, ss_any, ss_pip, ss_tis, ss_ph, ss_nt = match_sqtl(vs["chr_b38"], vs["pos_b38"], r.gene_soma, vs["target_ensg"])

        ann_rows.append({
            "UniProt": r.UniProt, "gene_olink": r.gene_olink, "gene_soma": r.gene_soma,
            "rsid_olink": r.rsid_olink, "rsid_soma": r.rsid_soma, "same_rsid": r.same_rsid,
            "chr_b38_olink": vo["chr_b38"], "pos_b38_olink": vo["pos_b38"],
            "vep_olink_target": vo["target_gene_consequence"], "aa_olink": vo["aa_change_target"],
            "pav_olink": vo["is_pav_target"],
            "sqtl_olink": so_tgt, "sqtl_olink_pip": so_pip, "sqtl_olink_tissues": so_tis, "sqtl_olink_intron": so_ph,
            "chr_b38_soma": vs["chr_b38"], "pos_b38_soma": vs["pos_b38"],
            "vep_soma_target": vs["target_gene_consequence"], "aa_soma": vs["aa_change_target"],
            "pav_soma": vs["is_pav_target"],
            "sqtl_soma": ss_tgt, "sqtl_soma_pip": ss_pip, "sqtl_soma_tissues": ss_tis, "sqtl_soma_intron": ss_ph,
            "either_pav": bool(vo["is_pav_target"] or vs["is_pav_target"]),
            "either_sqtl": bool(so_tgt or ss_tgt),
            "either_pav_or_sqtl": bool(vo["is_pav_target"] or vs["is_pav_target"] or so_tgt or ss_tgt)
        })

    ann_df = pd.DataFrame(ann_rows)
    ann_df.to_csv(f"{RES_DIR}/phase2_shared_vep_sqtl_annotations.tsv", sep="\t", index=False)
    print(f"Shared UniProt annotations (n={len(ann_df)}): either_pav={ann_df['either_pav'].sum()}, either_sqtl={ann_df['either_sqtl'].sum()}, either_pav_or_sqtl={ann_df['either_pav_or_sqtl'].sum()}")

    # 4. Before-vs-After Cross-Platform Concordance Analysis (with 2,000x paired bootstrap)
    xp_ann = xp.merge(ann_df[["UniProt", "either_pav", "either_sqtl", "either_pav_or_sqtl", "pav_olink", "pav_soma", "sqtl_olink", "sqtl_soma"]], on="UniProt", how="left")
    rng = np.random.default_rng(20261225)
    N_BOOT = 2000

    conc_rows = []
    for (outcome, sex), grp in xp_ann.groupby(["outcome", "sex"]):
        z_o_all = grp["z_olink"].values
        z_s_all = grp["z_soma"].values
        r_all, p_all = pearsonr(z_o_all, z_s_all)
        rho_all, _ = spearmanr(z_o_all, z_s_all)

        masks = {
            "All_Shared": np.ones(len(grp), dtype=bool),
            "Excl_PAV": ~grp["either_pav"].values,
            "Excl_sQTL": ~grp["either_sqtl"].values,
            "Excl_PAV_and_sQTL": ~grp["either_pav_or_sqtl"].values,
            "Only_PAV": grp["either_pav"].values,
            "Only_sQTL": grp["either_sqtl"].values,
            "Only_PAV_or_sQTL": grp["either_pav_or_sqtl"].values,
            "Same_Lead_SNP": grp["same_rsid"].values,
            "Diff_Lead_SNP": ~grp["same_rsid"].values,
        }

        # Pre-generate bootstrap indices for paired delta-r tests
        n_tot = len(grp)
        boot_idx = rng.integers(0, n_tot, size=(N_BOOT, n_tot))

        for mname, m in masks.items():
            n_m = int(m.sum())
            if n_m < 5:
                continue
            zo, zs = z_o_all[m], z_s_all[m]
            r_m, p_m = pearsonr(zo, zs)
            rho_m, prho_m = spearmanr(zo, zs)
            delta_r = r_m - r_all
            # Paired bootstrap P-value for delta_r vs All_Shared (only for subset filters)
            boot_p = np.nan
            if mname in ("Excl_PAV", "Excl_sQTL", "Excl_PAV_and_sQTL"):
                diffs = []
                for b in range(N_BOOT):
                    bi = boot_idx[b]
                    mb = m[bi]
                    if mb.sum() < 5:
                        continue
                    rb_all = np.corrcoef(z_o_all[bi], z_s_all[bi])[0, 1]
                    rb_sub = np.corrcoef(z_o_all[bi][mb], z_s_all[bi][mb])[0, 1]
                    if np.isfinite(rb_all) and np.isfinite(rb_sub):
                        diffs.append(rb_sub - rb_all)
                diffs = np.array(diffs)
                # Two-sided bootstrap P for H0: delta_r = 0
                boot_p = float(2.0 * min(np.mean(diffs <= 0), np.mean(diffs >= 0))) if len(diffs) else np.nan

            n_sig_both = int(((grp["p_olink"] < 0.05) & (grp["p_soma"] < 0.05) & m).sum())
            n_sign_disc = int(((grp["xp_class"] == "Sign_Discordant") & m).sum())
            conc_rows.append({
                "outcome": outcome, "sex": sex, "filter": mname, "n": n_m,
                "pearson_r": round(float(r_m), 4), "spearman_rho": round(float(rho_m), 4),
                "delta_r_vs_all": round(float(delta_r), 4), "boot_p_delta_r": round(float(boot_p), 4) if pd.notna(boot_p) else np.nan,
                "n_both_p05": n_sig_both, "n_sign_discordant": n_sign_disc,
                "sign_disc_rate_among_both_p05": round(n_sign_disc / n_sig_both, 4) if n_sig_both > 0 else 0.0
            })

    conc_df = pd.DataFrame(conc_rows)
    conc_df.to_csv(f"{RES_DIR}/phase2_concordance_before_after_filter.tsv", sep="\t", index=False)

    # Pooled Fisher's exact test: Sign-Discordant rate among (both P<0.05) in PAV∪sQTL vs Clean across primary outcomes
    prim_both = xp_ann[xp_ann["outcome"].isin(["AF_Neale_I48", "HF_GBMI", "Stroke_GBMI"]) & (xp_ann["p_olink"] < 0.05) & (xp_ann["p_soma"] < 0.05)]
    a = int(((prim_both["either_pav_or_sqtl"]) & (prim_both["xp_class"] == "Sign_Discordant")).sum())
    b = int(((prim_both["either_pav_or_sqtl"]) & (prim_both["xp_class"] != "Sign_Discordant")).sum())
    c = int(((~prim_both["either_pav_or_sqtl"]) & (prim_both["xp_class"] == "Sign_Discordant")).sum())
    d = int(((~prim_both["either_pav_or_sqtl"]) & (prim_both["xp_class"] != "Sign_Discordant")).sum())
    or_disc, p_disc = fisher_exact([[a, b], [c, d]])
    print(f"\nPooled primary-outcome Sign-Discordance in PAV∪sQTL vs Clean (among both P<0.05): [[{a},{b}],[{c},{d}]], OR={or_disc:.2f}, Fisher P={p_disc:.4g}")

    # 5. Block 2: Deep-Dive Mechanistic Triage of the 9 Discordant Pairs (+ LD proxy r^2 >= 0.8 scan!)
    print("\n=== 2. Block 2: Deep-dive LD + VEP + GTEx v10 sQTL triage of the 9 discordant pairs ===")
    disc_df = xp[xp["xp_class"].isin(["Sign_Discordant", "Platform_Specific"])].copy()
    triage_rows = []
    # Collect unique SNPs from the 9 discordant pairs for LD proxy lookup
    disc_snps = sorted(set(disc_df["rsid_olink"]).union(set(disc_df["rsid_soma"])))
    proxy_map = {}
    all_proxy_rsids = set()
    for rs in disc_snps:
        prox = get_ld_proxies(rs, r2_min=0.8)
        proxy_map[rs] = prox
        for p in prox:
            if p.get("variation2"):
                all_proxy_rsids.add(p["variation2"])
        time.sleep(0.15)
    print(f"Fetched 1000G EUR LD proxies (r^2>=0.8) for {len(disc_snps)} discordant SNPs -> {len(all_proxy_rsids)} proxy rsIDs")

    # VEP annotate proxy rsIDs not already in vep_map
    new_prox = [r for r in all_proxy_rsids if r not in vep_map]
    if new_prox:
        vep_map.update(batch_vep(new_prox))
        with open(vep_cache_path, "w") as f:
            json.dump(vep_map, f)

    def scan_direct_and_proxies(rsid, gene):
        v0 = parse_vep_for_gene(vep_map.get(rsid), gene)
        s0 = match_sqtl(v0["chr_b38"], v0["pos_b38"], gene, v0["target_ensg"])
        prox_pavs = []
        prox_sqtls = []
        for p in proxy_map.get(rsid, []):
            prs = p.get("variation2")
            r2 = float(p.get("r2", 0))
            if not prs or prs == rsid:
                continue
            vp = parse_vep_for_gene(vep_map.get(prs), gene)
            if vp["is_pav_target"]:
                prox_pavs.append(f"{prs}(r2={r2:.2f}:{vp['target_gene_consequence']}:{vp['aa_change_target']})")
            sp = match_sqtl(vp["chr_b38"], vp["pos_b38"], gene, vp["target_ensg"])
            if sp[0]:
                prox_sqtls.append(f"{prs}(r2={r2:.2f}:PIP={sp[2]:.2f}:{sp[3]})")
        return v0, s0, prox_pavs, prox_sqtls

    pair_ld_cache = {}
    for r in disc_df.itertuples(index=False):
        pk = (r.rsid_olink, r.rsid_soma)
        if pk not in pair_ld_cache:
            pair_ld_cache[pk] = get_pairwise_ld(r.rsid_olink, r.rsid_soma)
            time.sleep(0.15)
        r2_pair, dp_pair = pair_ld_cache[pk]
        vo, so, op_pav, op_sqtl = scan_direct_and_proxies(r.rsid_olink, r.gene_olink)
        vs, ss, sp_pav, sp_sqtl = scan_direct_and_proxies(r.rsid_soma, r.gene_soma)

        has_pav = vo["is_pav_target"] or vs["is_pav_target"] or bool(op_pav) or bool(sp_pav)
        has_sqtl = so[0] or ss[0] or bool(op_sqtl) or bool(sp_sqtl)

        if r.gene_olink == "PMVK":
            verdict = "Platform-specific LD confounding / Steiger FAIL (chr1q21 KCNN3 locus; SomaScan null)"
        elif has_pav and has_sqtl:
            verdict = "Combined Epitope/PAV + Isoform/sQTL discordance"
        elif has_pav:
            verdict = "Epitope/PAV artifact (direct or r2>=0.8 coding/splice proxy)"
        elif has_sqtl:
            verdict = "Isoform/sQTL discordance (GTEx v10 SuSiE credible set)"
        elif pd.notna(r2_pair) and r2_pair < 0.2:
            verdict = "Distinct independent cis-pQTL signals (low LD r2<0.2)"
        else:
            verdict = "Unresolved cis-discordance (no direct/proxy PAV or 6-tissue sQTL)"

        triage_rows.append({
            "xp_class": r.xp_class, "outcome": r.outcome, "sex": r.sex,
            "UniProt": r.UniProt, "gene": r.gene_olink,
            "rsid_olink": r.rsid_olink, "b38_olink": f"{vo['chr_b38']}:{vo['pos_b38']}",
            "rsid_soma": r.rsid_soma, "b38_soma": f"{vs['chr_b38']}:{vs['pos_b38']}",
            "ld_r2_eur": round(r2_pair, 4) if pd.notna(r2_pair) else np.nan,
            "ld_dprime_eur": round(dp_pair, 4) if pd.notna(dp_pair) else np.nan,
            "beta_olink": round(r.beta_olink, 4), "p_olink": r.p_olink,
            "beta_soma": round(r.beta_soma, 4), "p_soma": r.p_soma,
            "vep_olink": vo["target_gene_consequence"], "aa_olink": vo["aa_change_target"],
            "proxy_pav_olink": "; ".join(op_pav[:3]),
            "sqtl_olink": f"PIP={so[2]:.2f}({so[3]})" if so[0] else "",
            "proxy_sqtl_olink": "; ".join(op_sqtl[:3]),
            "vep_soma": vs["target_gene_consequence"], "aa_soma": vs["aa_change_target"],
            "proxy_pav_soma": "; ".join(sp_pav[:3]),
            "sqtl_soma": f"PIP={ss[2]:.2f}({ss[3]})" if ss[0] else "",
            "proxy_sqtl_soma": "; ".join(sp_sqtl[:3]),
            "mechanistic_verdict": verdict
        })

    triage_df = pd.DataFrame(triage_rows)
    triage_df.to_csv(f"{RES_DIR}/phase2_discordant_9pairs_triage.tsv", sep="\t", index=False)

    print("\n=== BEFORE vs AFTER CONCORDANCE (PRIMARY OUTCOMES) ===")
    prim_c = conc_df[conc_df["outcome"].isin(["AF_Neale_I48", "HF_GBMI", "Stroke_GBMI"]) & conc_df["filter"].isin(["All_Shared", "Excl_PAV", "Excl_sQTL", "Excl_PAV_and_sQTL", "Only_PAV", "Only_sQTL", "Only_PAV_or_sQTL"])]
    print(prim_c.to_string(index=False))

    print("\n=== 9 DISCORDANT PAIRS TRIAGE ===")
    print(triage_df[["outcome", "sex", "gene", "rsid_olink", "rsid_soma", "ld_r2_eur", "vep_olink", "aa_olink", "vep_soma", "aa_soma", "sqtl_olink", "sqtl_soma", "mechanistic_verdict"]].to_string(index=False))

if __name__ == "__main__":
    main()
