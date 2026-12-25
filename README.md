# Sex-Stratified Cardiovascular Proteomic MR & Cross-Platform Affinity-Bias Audit (V4 — Genome Medicine)

## Overview
This repository contains the portable downstream reproducibility scripts and derived summary tables supporting the V4 *Genome Medicine* manuscript:
> *Cross-platform affinity-bias auditing in sex-stratified cardiovascular proteomic Mendelian randomization: protein-altering variants, splicing QTLs, and multi-gate target triage*

## Scope of Reproducibility & Data-Use Boundary
- **What this archive reproduces:** Running `python3 scripts/reproduce_all_v4_stats.py --data-dir results` reproduces all downstream statistical analyses directly from derived tables:
  1. 24,888 sex-stratified cis-MR P-values and grouped/global Benjamini-Hochberg FDR q-values (1st-order & 2nd-order delta SE).
  2. 11,544 female-versus-male sex-heterogeneity Z, P, and BH FDR q-values.
  3. 5,000-iteration **UniProt-clustered** (518 clusters) and **1 Mb locus-clustered** (400 clusters) paired bootstraps (seed = 827) for pooled, F-statistic tertile, and LD strata plus paired contrasts.
  4. LD-missingness (903/3,458) vs. direct PAV 2x2 Fisher exact test and 3 discordance-enrichment Fisher exact tests.
  5. Complete 12-protein predefined stroke reference audit (Yao et al., *Stroke* 2025 [PMID: 40304040] + Elmore et al., *Stroke* 2024 [PMID: 39038097 / PMC11259242]).
- **What requires authorized source archives:** Raw sex-specific pGWAS extraction (7,476 planned Koprulu et al. tasks: 56 pre-cached + 7,420 streamed; 6,652 extracted, 824 absent, 0 errors), allele harmonization, Ensembl VEP / GTEx v10 SuSiE sQTL annotation, 1000 Genomes EUR LD lookups, Bayesian colocalization, and external GWAS extraction rely on original cohort summary archives (Koprulu et al. 2025, UK Biobank Neale Lab, GBMI, GTEx v10, Nielsen et al., HERMES, GIGASTROKE).
- **Data-use notice:** Raw exposure columns (`beta_exp`, `se_exp`, `eaf_exp`, `beta_out`, `se_out`, `F_stat`) are omitted from derived tables. Because `F = beta_MR^2 / (SE_2nd^2 - SE_1st^2)` is algebraically recoverable from derived MR columns, redistribution of derived tables remains subject to verification of the applicable Koprulu et al. data-use terms.

## Quick Start
```bash
pip install -r requirements.txt
python3 scripts/reproduce_all_v4_stats.py --data-dir results
```
