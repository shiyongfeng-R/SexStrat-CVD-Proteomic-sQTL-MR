#!/usr/bin/env python3
"""
Phase 2 (Block 4): Open Targets Platform GraphQL v4 (2026 schema) Druggability,
Clinical Candidates, Tractability & Safety Liabilities for 15 prioritized targets.
"""
import os, json, time
import requests
import pandas as pd

BASE = "."
RES_DIR = f"{BASE}/results"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

TARGETS = [
    ("CFL2", "AF_Male_FDR"), ("TES", "AF_Male_FDR"), ("PMVK", "AF_Male_FDR_SteigerFAIL"),
    ("PBXIP1", "AF_Male_FDR"), ("NRCAM", "AF_Male_FDR"), ("CD164", "AF_Male_FDR"),
    ("MICB", "Stroke_Female_FDR"), ("GRK5", "Stroke_Female_FDR"), ("FKBPL", "Stroke_Female_FDR"),
    ("PELO", "Stroke_Male_FDR"), ("FGF5", "Stroke_Male_FDR"),
    ("CXCL1", "HF_SexHet_CrossPlat"),
    ("SMOC1", "HF_Male_CrossPlat_Suggestive"), ("APOH", "HF_Male_CrossPlat_Suggestive"),
    ("CDKN1A", "HF_Male_Suggestive")
]

PRIOR_WORK_OVERLAP = {
    "CDKN1A": "Anchor gene (rs3176326) of A4 axis in AF-HF bNMF V3.2 (Nat Commun submission); cite transparently",
    "TES": "chr7q31 CAV1/CAV2/TES AF locus; check LD hitchhiking with CAV1",
    "PMVK": "chr1q21 KCNN3 AF locus (discarded: Steiger FAIL + SomaScan null)",
    "PBXIP1": "chr1q21 KCNN3 AF locus; check LD hitchhiking with KCNN3"
}

SEARCH_Q = """
query($q: String!) {
  search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 5}) {
    hits { id name }
  }
}
"""

TARGET_Q = """
query($id: String!) {
  target(ensemblId: $id) {
    id
    approvedSymbol
    approvedName
    tractability { label modality value }
    safetyLiabilities {
      event
      datasource
      effects { direction dosing }
    }
    drugAndClinicalCandidates {
      count
      rows {
        id
        maxClinicalStage
        drug { name drugType }
      }
    }
  }
}
"""

def query_ot(query, variables):
    for attempt in range(3):
        try:
            r = requests.post(OT_URL, json={"query": query, "variables": variables}, timeout=25)
            if r.status_code == 200:
                j = r.json()
                if "errors" in j:
                    print("  OT GraphQL errors:", j["errors"][:1])
                return j.get("data", {})
            time.sleep(1.5 * (attempt + 1))
        except Exception as e:
            time.sleep(1.5 * (attempt + 1))
    return {}

def main():
    rows = []
    for sym, tier in TARGETS:
        sd = query_ot(SEARCH_Q, {"q": sym})
        hits = sd.get("search", {}).get("hits", [])
        ensg = None
        for h in hits:
            if str(h.get("name", "")).upper() == sym.upper():
                ensg = h["id"]
                break
        if not ensg and hits:
            ensg = hits[0]["id"]
        if not ensg:
            rows.append({"gene": sym, "tier": tier, "ensembl_id": "", "approved_name": "", "n_clinical_candidates": 0, "max_stage": "", "top_drugs": "", "tractability_sm": "", "tractability_ab": "", "safety_liabilities": "", "prior_work_note": PRIOR_WORK_OVERLAP.get(sym, "")})
            continue

        td = query_ot(TARGET_Q, {"id": ensg}).get("target") or {}
        tract = td.get("tractability") or []
        sm_pos = [t["label"] for t in tract if t.get("modality") == "SM" and t.get("value")]
        ab_pos = [t["label"] for t in tract if t.get("modality") == "AB" and t.get("value")]
        dcc = td.get("drugAndClinicalCandidates") or {}
        n_cand = dcc.get("count", 0) or 0
        drows = dcc.get("rows") or []
        stage_order = {"APPROVAL": 5, "PHASE_4": 4, "PHASE_3": 3, "PHASE_2_3": 2.5, "PHASE_2": 2, "PHASE_1_2": 1.5, "PHASE_1": 1, "PRECLINICAL": 0.5}
        drows_sorted = sorted(drows, key=lambda x: -stage_order.get(str(x.get("maxClinicalStage", "")), 0))
        max_stage = drows_sorted[0].get("maxClinicalStage", "") if drows_sorted else ""
        top_d = []
        for dr in drows_sorted[:5]:
            d = dr.get("drug") or {}
            top_d.append(f"{d.get('name', dr.get('id',''))}({dr.get('maxClinicalStage','')}|{d.get('drugType','')})")

        saf = td.get("safetyLiabilities") or []
        saf_list = []
        for s in saf[:6]:
            ev = s.get("event") or "unspecified"
            eff = ";".join(set(e.get("direction", "") for e in (s.get("effects") or []) if e.get("direction")))
            saf_list.append(f"{ev}({eff})" if eff else ev)

        rows.append({
            "gene": sym, "tier": tier, "ensembl_id": ensg,
            "approved_name": td.get("approvedName", ""),
            "n_clinical_candidates": n_cand, "max_stage": max_stage,
            "top_drugs": "; ".join(top_d),
            "tractability_sm": ";".join(sm_pos[:4]),
            "tractability_ab": ";".join(ab_pos[:4]),
            "safety_liabilities": "; ".join(sorted(set(saf_list)))[:250],
            "prior_work_note": PRIOR_WORK_OVERLAP.get(sym, "")
        })
        time.sleep(0.1)

    df = pd.DataFrame(rows)
    df.to_csv(f"{RES_DIR}/phase2_druggability_safety.tsv", sep="\t", index=False)
    print("=== BLOCK 4: OPEN TARGETS DRUGGABILITY & SAFETY (VERIFIED) ===")
    print(df[["gene", "tier", "n_clinical_candidates", "max_stage", "tractability_sm", "tractability_ab", "top_drugs", "safety_liabilities"]].to_string(index=False))

if __name__ == "__main__":
    main()
