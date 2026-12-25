# Sex-Stratified Proteomic Mendelian Randomization & Affinity-Platform PAV/sQTL Audit (V3)

Reproducibility repository for:
**"Affinity-platform discordance and protein-altering variants in sex-stratified proteomic Mendelian randomization of atrial fibrillation, heart failure, and stroke"**

## Data Use Agreement (DUA) Compliance
Raw per-variant exposure summary statistics from Koprulu et al. (*Nat. Commun.* **16**, 4001, 2025; UK Biobank Olink Explore 3072 and Fenland SomaScan v4) are **NOT** redistributed here. All shipped derived tables strictly omit `beta_exp`, `se_exp`, `eaf_exp`, `beta_out`, `se_out`, and `F_stat` so that raw Koprulu per-variant effects cannot be back-calculated.

## One-Command Clean-Room Reproduction (<15 seconds)
All headline statistics—24,888 grouped/global BH FDRs (1st- and 2nd-order), 11,544 sex-heterogeneity tests, 56 stratified 5,000× paired bootstrap concordances (`seed=827`), 24 sQTL PIP sensitivity tests (`any`, `PIP > 0.01`, `PIP > 0.10`), and 3 Fisher exact OR/RR discordance enrichment tests—can be reproduced directly from the shipped DUA-clean derived tables:

```bash
pip install -r requirements.txt
python3 scripts/reproduce_all_v3_stats.py --data-dir ./results
```

## Shipped Derived Tables (`results/`)
- `v3_mr_all_derived_dua_clean.tsv.gz`: All 24,888 true sex-specific derived MR records (0% sex-combined fallback).
- `v3_sex_het_all_derived_dua_clean.tsv.gz`: All 11,544 derived female-vs-male heterogeneity tests (0 passing FDR).
- `v3_bootstrap_input_distinct_pairs.tsv.gz`: Complete 5,163-pair cross-platform Z-score, LD, 1 Mb locus rank, direct PAV, and sQTL PIP input table for exact 5,000× bootstrap reproduction.
- `v3_concordance_stratified_boot5000.tsv`: 56 stratified 5,000× paired bootstrap concordance summaries.
- `v3_sqtl_pip_sensitivity.tsv`: Sequential sQTL sensitivity across `any SuSiE`, `PIP > 0.01`, and `PIP > 0.10`.
- `v3_matched_ld_fstat_maf_benchmark.tsv`: Matched F-statistic tertile and LD-stratified PAV concordance benchmarks.
- `v3_external_nominal_replication_rates.tsv`: Raw single-platform nominal replication rates (clean vs direct PAV) across Nielsen AF, HERMES HF, and GIGASTROKE.
- `v3_positive_control_triage_benchmark.tsv`: Multi-gate triage benchmark anchored on published positive-control stroke loci (FGF5, GRK5; Yao et al., *Stroke* 2025, PMID: 40304040; Elmore et al., *Stroke* 2024, PMID: 39038097).
- `v3_external_gwas_validation.tsv`, `v3_external_target_replication.tsv`, `v3_coloc_strict_tiers.tsv`, `v3_discordance_enrichment_or_rr.tsv`.

## Scripts (`scripts/`)
All scripts use relative paths / CLI arguments with zero hardcoded absolute paths:
- `reproduce_all_v3_stats.py`: Standalone clean-room verifier (`--data-dir`).
- `v3_01_sensitivity_benchmark_and_dua_tables.py`: Generates sQTL PIP sensitivity, matched F-stat/LD benchmarks, and DUA-clean derived exports from local authorized raw V2 outputs (`--v2-res --v3-out --repo-res`).
- `build_all_v3_figures.py`: Generates Figures 1–4 and the illustrated Graphical Abstract (`--v2-res --out-dir`).
- `build_v3_submission_pack.py`: Generates Manuscript, Cover Letter, SI, and SD1–SD10 XLSX (`--v2-res --v3-res --out-dir`).
