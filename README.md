# Cross-Platform Sex-Stratified Proteomic Mendelian Randomization with PAV and GTEx v10 sQTL Triage

Reproducible analysis code and non-redistributed summary result tables accompanying:

> **Cross-Platform Sex-Stratified Proteomic Mendelian Randomization with Splicing and Protein-Altering Variant Triage Prioritizes Causal Targets for Atrial Fibrillation, Heart Failure, and Stroke**  
> Meijia Liu, MD; Yihang Song, MD; Xin Zheng, MD; Yongfeng Shi, MD, PhD*  
> The Second Hospital of Jilin University, Changchun, China.

## Key Results

- **28,053** sex-stratified cis-pQTL MR tests across UK Biobank Olink (1,995 instruments) and zero-overlap Fenland SomaScan (1,743 instruments; 883 shared UniProt proteins) against European sex-stratified atrial fibrillation (Neale Lab UKB I48), heart failure (GBMI), all-stroke (GBMI), and cerebral infarction (Neale Lab I63).
- **Ensembl VEP PAV + 6-tissue GTEx v10 SuSiE sQTL triage** improves cross-platform MR Z-score concordance across all **8/8** outcome-by-sex strata (Δr = +0.065 to +0.123, all paired bootstrap P ≤ 0.005), reduces opposite-sign discordance **8.36-fold** (Fisher P = 0.00705), and resolves **8/9** discordant protein–outcome pairs.
- **Sex-specific ±500 kb colocalization (coloc.abf)** prioritizes **7 Tier-1 causal targets** (FGF5, GRK5, CFL2, PELO, APOH, NRCAM, SMOC1; PP4 = 0.794–0.998) while pruning **3 LD hitchhikers** (PMVK, TES, CDKN1A; PP3 ≥ 0.994) and flagging opposite-direction CXCL1 risk in HF.

## Data-Use Agreement (DUA) Compliance

In strict compliance with the Koprulu et al. (2025) Data Usage Agreement (https://omicscience.org/data_usage_agreement.php):
1. UK Biobank Olink and Fenland SomaScan summary statistics are **never meta-analyzed together**.
2. **No raw pGWAS or outcome GWAS files are redistributed** in this repository. Download the original public datasets directly from their official repositories:
   - **Koprulu et al. 2025 Sex-Specific pGWAS** (UKB Olink & Fenland SomaScan): https://omicscience.charite.de/Sexspecific_pGWAS/ (Zenodo: 15061672)
   - **GBMI EUR Sex-Stratified HF & All-Stroke** (GWAS Catalog): GCST90399715, GCST90399716, GCST90399734, GCST90399735
   - **Neale Lab UKB Round 2 Sex-Stratified I48 & I63**: https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2/
   - **GTEx v10 SuSiE sQTL 95% Credible Sets**: https://storage.googleapis.com/adult-gtex/bulk-qtl/v10/susie-qtl/GTEx_v10_SuSiE_sQTL.tar

## Repository Structure

- `scripts/`: End-to-end Python pipeline (`01_` through `09_`) for instrument curation, sex-stratified MR, Koprulu streaming, VEP/GTEx v10 sQTL annotation, paired bootstrap concordance, `coloc.abf`, Open Targets tractability, publication figures, and submission pack generation.
- `results/`: Non-redistributed downstream summary result tables (`phase1_*.tsv`, `phase2_*.tsv`, `*.json`).
