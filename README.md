# Affinity-Platform Discordance and Protein-Altering Variants in Sex-Stratified Proteomic MR

Reproducible analysis code and DUA-compliant derived summary tables for:

> **Liu M, Song Y, Zheng X, Shi Y.** *Affinity-platform discordance and protein-altering variants in sex-stratified proteomic Mendelian randomization of atrial fibrillation, heart failure, and stroke.*

## Data-Use Agreement (DUA) Compliance
- In strict compliance with Koprulu et al. (*Nat. Commun.* 16, 4001, 2025; doi:10.1038/s41467-025-59034-4), **raw per-variant pGWAS summary statistics are NOT redistributed**.
- All derived summary TSV files in `results/` have been audited and stripped of raw per-variant exposure columns (`beta_exp`, `se_exp`, `eaf_exp`).

## Reproducible Environment
Install Python 3.11+ dependencies:
```bash
pip install -r requirements.txt
```

## Step-by-Step Full Raw-Data Reproduction
1. **Download Public Input Datasets:**
   - **Koprulu et al. (2025) sex-specific pGWAS** (UKB Olink Explore 3072 & Fenland SomaScan v4, 7,420 files): https://doi.org/10.1038/s41467-025-59034-4
   - **Discovery Outcomes:** UK Biobank Neale Lab sex-stratified ICD-10 `I48` and `I63`; GBMI sex-stratified HF and Stroke (https://www.globalbiobankmeta.org/).
   - **External European Validation GWAS:** Nielsen AF (`GCST006414`), HERMES HF (`GCST009541`), GIGASTROKE EUR (`GCST90104539`) from GWAS Catalog.
   - **Annotations:** Ensembl VEP GRCh38, GTEx v10 SuSiE fine-mapped sQTLs (6 cardiometabolic/vascular tissues), 1000 Genomes Phase 3 EUR LD reference.
2. **Run Pipeline Scripts in Order:**
   ```bash
   python3 scripts/v2_01_stream_all_koprulu_sex_specific.py
   python3 scripts/v2_02_fix_annotations_and_ld.py
   python3 scripts/v2_03_run_full_v2_mr_and_concordance.py
   python3 scripts/v2_04_coloc_and_v2_report.py
   ```

## Key V2 Benchmark Results
- **True sex-specific primary MR:** 24,888 tests (0% sex-combined fallback).
- **Distinct-SNP PAV exclusion:** Significant cross-platform concordance gain in **8/8** outcome-sex strata (`q_A = 0.0011-0.0208`, 5,000x paired bootstrap) and **GIGASTROKE** (`q_A = 0.0036`); sequential sQTL exclusion after PAV is **0/8** (`q_B = 0.7818`).
- **Second-order delta SE & sex-heterogeneity:** 8 grouped 1st-order FDR hits trim to 3 (`FGF5`, `GRK5`, `MICB`); `0 / 11,544` matched sex-heterogeneity pairs pass FDR (`q_het < 0.05`).
- **Strict dual-prior colocalization (`p12 = 1e-6`) + PAV audit:** Clean Tier-1 stroke candidates **FGF5** (`PP4 = 0.998 / 0.984`) and **GRK5** (`PP4 = 0.984 / 0.860`); **CFL2** colocalized (`0.979 / 0.822`) with borderline 2nd-order FDR (`q = 0.0992`); **APOH** (`rs1801689`) and **PELO** (`rs1499280`) flagged for orthogonal mass-spectrometry validation.

## License
MIT License (see `LICENSE`).
