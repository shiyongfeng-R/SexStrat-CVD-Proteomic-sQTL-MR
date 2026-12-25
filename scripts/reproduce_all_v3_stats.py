#!/usr/bin/env python3
"""
Standalone, portable clean-room reproduction script for V3.
Independently reproduces from the shipped DUA-clean derived tables alone:
  1. All 24,888 MR grouped & global BH FDRs (1st- and 2nd-order)
  2. All 11,544 sex-heterogeneity Z-scores, P-values, and grouped/global BH FDRs
  3. All 56 stratified cross-platform 5,000x paired bootstrap concordances (seed=827)
  4. All 24 Distinct_SNP sQTL PIP sensitivity 5,000x paired bootstraps (any, PIP>0.01, PIP>0.10)
  5. All 3 Fisher exact OR/RR discordance enrichment tests
Zero hardcoded paths; pass --data-dir pointing to the shipped results/ directory.
"""
import argparse
import os
import time
import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([], dtype=float)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = q
    return out


def paired_boot_delta_r_vec(x, y, keep_mask, B=5000, seed=827):
    """Exact draw-for-draw vectorized equivalent of rng.integers(0, n, size=n) loop."""
    rng = np.random.default_rng(seed)
    n = len(x)
    if n < 10 or keep_mask.sum() < 10:
        return np.nan, np.nan, np.nan, np.nan
    r_base = float(np.corrcoef(x, y)[0, 1])
    r_sub = float(np.corrcoef(x[keep_mask], y[keep_mask])[0, 1])
    obs_d = r_sub - r_base

    # Draw exact (B, n) integer matrix in one call (bit-identical order to B sequential size=n calls)
    idx = rng.integers(0, n, size=(B, n))
    xb = x[idx]
    yb = y[idx]
    mb = keep_mask[idx]

    # Base Pearson r per row
    xm = xb - xb.mean(axis=1, keepdims=True)
    ym = yb - yb.mean(axis=1, keepdims=True)
    rb = np.sum(xm * ym, axis=1) / np.sqrt(np.sum(xm * xm, axis=1) * np.sum(ym * ym, axis=1))

    # Masked Pearson r per row
    cnt = mb.sum(axis=1)
    valid = cnt >= 5
    mf = mb.astype(float)
    cnt_safe = np.where(valid, cnt, 1.0)[:, None]
    mx = np.sum(xb * mf, axis=1, keepdims=True) / cnt_safe
    my = np.sum(yb * mf, axis=1, keepdims=True) / cnt_safe
    dx = (xb - mx) * mf
    dy = (yb - my) * mf
    denom = np.sqrt(np.sum(dx * dx, axis=1) * np.sum(dy * dy, axis=1))
    with np.errstate(divide="ignore", invalid="ignore"):
        rs = np.where(valid & (denom > 0), np.sum(dx * dy, axis=1) / denom, np.nan)
    deltas = rs - rb
    deltas = np.where(np.isfinite(deltas), deltas, 0.0)

    ci_lo, ci_hi = float(np.percentile(deltas, 2.5)), float(np.percentile(deltas, 97.5))
    p_le = (np.sum(deltas <= 0) + 1) / (B + 1)
    p_ge = (np.sum(deltas >= 0) + 1) / (B + 1)
    p_two = float(min(1.0, 2.0 * min(p_le, p_ge)))
    return obs_d, ci_lo, ci_hi, p_two


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Clean-room reproduction of all V3 statistics.")
    ap.add_argument("--data-dir", required=True, help="Directory containing shipped V3 .tsv.gz and .tsv files")
    args = ap.parse_args()
    d = args.data_dir

    # 1. Reproduce all 24,888 MR BH FDRs
    mr = pd.read_csv(os.path.join(d, "v3_mr_all_derived_dua_clean.tsv.gz"), sep="\t")
    assert len(mr) == 24888, f"Expected 24888 MR rows, got {len(mr)}"
    p1_re = 2.0 * stats.norm.sf(np.abs(mr["beta_mr"].values / mr["se_1st"].values))
    p2_re = 2.0 * stats.norm.sf(np.abs(mr["beta_mr"].values / mr["se_2nd"].values))
    qg1_re = mr.groupby(["platform", "outcome", "sex"])["p_1st"].transform(bh_fdr).values
    qg2_re = mr.groupby(["platform", "outcome", "sex"])["p_2nd"].transform(bh_fdr).values
    qgl1_re = bh_fdr(mr["p_1st"].values)
    qgl2_re = bh_fdr(mr["p_2nd"].values)

    diff_mr = max(
        float(np.max(np.abs(p1_re - mr["p_1st"].values))),
        float(np.max(np.abs(p2_re - mr["p_2nd"].values))),
        float(np.max(np.abs(qg1_re - mr["q_grouped_1st"].values))),
        float(np.max(np.abs(qg2_re - mr["q_grouped_2nd"].values))),
        float(np.max(np.abs(qgl1_re - mr["q_global_1st"].values))),
        float(np.max(np.abs(qgl2_re - mr["q_global_2nd"].values))),
    )
    print(f"[1/5] MR 24,888 rows (p_1st, p_2nd, grouped/global BH FDR): max_abs_diff = {diff_mr:.3e}")
    assert diff_mr < 1e-12, f"MR diff too large: {diff_mr}"

    # 2. Reproduce all 11,544 Sex-Heterogeneity Z, P, and BH FDRs
    het = pd.read_csv(os.path.join(d, "v3_sex_het_all_derived_dua_clean.tsv.gz"), sep="\t")
    assert len(het) == 11544, f"Expected 11544 sex-het rows, got {len(het)}"
    zh1 = (het["beta_mr_M"].values - het["beta_mr_F"].values) / np.sqrt(het["se_1st_M"].values**2 + het["se_1st_F"].values**2)
    ph1 = 2.0 * stats.norm.sf(np.abs(zh1))
    zh2 = (het["beta_mr_M"].values - het["beta_mr_F"].values) / np.sqrt(het["se_2nd_M"].values**2 + het["se_2nd_F"].values**2)
    ph2 = 2.0 * stats.norm.sf(np.abs(zh2))
    qhg1 = het.groupby(["platform", "outcome"])["p_het_1st"].transform(bh_fdr).values
    qhg2 = het.groupby(["platform", "outcome"])["p_het_2nd"].transform(bh_fdr).values
    qhgl1 = bh_fdr(het["p_het_1st"].values)
    qhgl2 = bh_fdr(het["p_het_2nd"].values)

    diff_het = max(
        float(np.max(np.abs(zh1 - het["z_het_1st"].values))),
        float(np.max(np.abs(ph1 - het["p_het_1st"].values))),
        float(np.max(np.abs(zh2 - het["z_het_2nd"].values))),
        float(np.max(np.abs(ph2 - het["p_het_2nd"].values))),
        float(np.max(np.abs(qhg1 - het["q_het_grouped_1st"].values))),
        float(np.max(np.abs(qhg2 - het["q_het_grouped_2nd"].values))),
        float(np.max(np.abs(qhgl1 - het["q_het_global_1st"].values))),
        float(np.max(np.abs(qhgl2 - het["q_het_global_2nd"].values))),
    )
    print(f"[2/5] Sex-Het 11,544 rows (Z, P, grouped/global BH FDR): max_abs_diff = {diff_het:.3e}")
    assert diff_het < 1e-12, f"Sex-het diff too large: {diff_het}"

    # 3. Reproduce all 56 stratified 5,000x paired bootstraps (seed=827)
    pairs = pd.read_csv(os.path.join(d, "v3_bootstrap_input_distinct_pairs.tsv.gz"), sep="\t")
    conc_ref = pd.read_csv(os.path.join(d, "v3_concordance_stratified_boot5000.tsv"), sep="\t")
    subsets = {
        "Distinct_SNP": lambda df: df[~df["same_snp"]],
        "Distinct_LD_lt_0.8": lambda df: df[(~df["same_snp"]) & (df["r2_eur"] < 0.8)],
        "Distinct_LD_lt_0.5": lambda df: df[(~df["same_snp"]) & (df["r2_eur"] < 0.5)],
        "Distinct_LD_lt_0.2": lambda df: df[(~df["same_snp"]) & (df["r2_eur"] < 0.2)],
        "Distinct_1Mb_Dedup": lambda df: df[df["locus_1mb_keep_distinct"]].sort_values("locus_1mb_rank"),
        "All_Shared": lambda df: df,
        "Identical_SNP_Only": lambda df: df[df["same_snp"]],
    }
    max_boot_diff = 0.0
    n_checked = 0
    def paired_boot_exact(x, y, keep_mask, B=5000, seed=827):
        rng = np.random.default_rng(seed)
        n = len(x)
        if n < 10 or keep_mask.sum() < 10: return np.nan, np.nan, np.nan, np.nan
        r_base = float(np.corrcoef(x, y)[0, 1])
        r_sub = float(np.corrcoef(x[keep_mask], y[keep_mask])[0, 1])
        obs_d = r_sub - r_base
        deltas = np.empty(B, dtype=float)
        for b in range(B):
            idx = rng.integers(0, n, size=n)
            xb, yb, mb = x[idx], y[idx], keep_mask[idx]
            if mb.sum() < 5:
                deltas[b] = 0.0
                continue
            d = np.corrcoef(xb[mb], yb[mb])[0, 1] - np.corrcoef(xb, yb)[0, 1]
            deltas[b] = d if np.isfinite(d) else 0.0
        ci_lo, ci_hi = float(np.percentile(deltas, 2.5)), float(np.percentile(deltas, 97.5))
        p_le = (np.sum(deltas <= 0) + 1) / (B + 1)
        p_ge = (np.sum(deltas >= 0) + 1) / (B + 1)
        return obs_d, ci_lo, ci_hi, float(min(1.0, 2.0 * min(p_le, p_ge)))

    for sname, sfn in subsets.items():
        sub = sfn(pairs)
        ref_sub = conc_ref[conc_ref["subset"] == sname].sort_values(["outcome", "sex"]).reset_index(drop=True)
        rows = []
        for (out, sex), g in sub.groupby(["outcome", "sex"], sort=True):
            gk = g[g["both_vep_known"]].copy()
            if len(gk) < 15:
                continue
            x1, y1 = gk["z_olink"].values, gk["z_soma"].values
            m_np = ~gk["is_pav_any"].values
            m_cl = (~gk["is_pav_any"].values) & (~gk["is_sqtl_any"].values)
            bfn = paired_boot_delta_r_vec
            dA, loA, hiA, pA = bfn(x1, y1, m_np, B=5000, seed=827)
            gk_np = gk[m_np]
            dB, loB, hiB, pB = bfn(
                gk_np["z_olink"].values, gk_np["z_soma"].values, ~gk_np["is_sqtl_any"].values, B=5000, seed=827
            )
            dC, loC, hiC, pC = bfn(x1, y1, m_cl, B=5000, seed=827)
            rows.append({"outcome": out, "sex": sex, "delta_A_pav": dA, "p_A_pav": pA, "delta_B_sqtl_given_pav": dB, "p_B_sqtl_given_pav": pB, "delta_C_pav_sqtl": dC, "p_C_pav_sqtl": pC})
        re_df = pd.DataFrame(rows).sort_values(["outcome", "sex"]).reset_index(drop=True)
        re_df["q_A_pav"] = bh_fdr(re_df["p_A_pav"].values)
        re_df["q_B_sqtl_given_pav"] = bh_fdr(re_df["p_B_sqtl_given_pav"].values)
        re_df["q_C_pav_sqtl"] = bh_fdr(re_df["p_C_pav_sqtl"].values)
        assert len(re_df) == len(ref_sub), f"Row mismatch in {sname}"
        for col in ["delta_A_pav", "p_A_pav", "q_A_pav", "delta_B_sqtl_given_pav", "p_B_sqtl_given_pav", "q_B_sqtl_given_pav", "delta_C_pav_sqtl", "p_C_pav_sqtl", "q_C_pav_sqtl"]:
            diff = float(np.nanmax(np.abs(re_df[col].values - ref_sub[col].values)))
            max_boot_diff = max(max_boot_diff, diff)
        n_checked += len(re_df)
    print(f"[3/5] Concordance 5,000x bootstrap ({n_checked} strata across 7 subsets): max_abs_diff = {max_boot_diff:.3e}")
    assert max_boot_diff < 1e-12, f"Bootstrap diff too large: {max_boot_diff}"

    # 4. Reproduce sQTL PIP sensitivity (Distinct_SNP: any, PIP>0.01, PIP>0.10)
    sens_ref = pd.read_csv(os.path.join(d, "v3_sqtl_pip_sensitivity.tsv"), sep="\t")
    max_sens_diff = 0.0
    sub = pairs[~pairs["same_snp"]]
    for defn, col in [("sQTL_any_SuSiE", "is_sqtl_any"), ("sQTL_PIP_gt_0.01", "is_sqtl_pip001"), ("sQTL_PIP_gt_0.10", "is_sqtl_pip010")]:
        ref_s = sens_ref[(sens_ref["subset"] == "Distinct_SNP") & (sens_ref["sqtl_definition"] == defn)].sort_values(["outcome", "sex"]).reset_index(drop=True)
        rows = []
        for (out, sex), g in sub.groupby(["outcome", "sex"], sort=True):
            gk = g[g["both_vep_known"]].copy()
            gk_np = gk[~gk["is_pav_any"]]
            dB, _, _, pB = paired_boot_delta_r_vec(
                gk_np["z_olink"].values, gk_np["z_soma"].values, ~gk_np[col].values, B=5000, seed=827
            )
            rows.append({"outcome": out, "sex": sex, "delta_B_sqtl_given_pav": dB, "p_B_sqtl_given_pav": pB})
        re_s = pd.DataFrame(rows).sort_values(["outcome", "sex"]).reset_index(drop=True)
        re_s["q_B_sqtl_given_pav"] = bh_fdr(re_s["p_B_sqtl_given_pav"].values)
        for c in ["delta_B_sqtl_given_pav", "p_B_sqtl_given_pav", "q_B_sqtl_given_pav"]:
            max_sens_diff = max(max_sens_diff, float(np.max(np.abs(re_s[c].values - ref_s[c].values))))
    print(f"[4/5] sQTL PIP sensitivity (24 Distinct_SNP strata x 5,000x boot): max_abs_diff = {max_sens_diff:.3e}")
    assert max_sens_diff < 1e-12, f"sQTL sensitivity diff too large: {max_sens_diff}"

    # 5. Reproduce Fisher exact OR/RR discordance enrichment tests
    disc_ref = pd.read_csv(os.path.join(d, "v3_discordance_enrichment_or_rr.tsv"), sep="\t")
    max_fish_diff = 0.0
    for r in disc_ref.itertuples(index=False):
        a, ft = int(r.flagged_disc), int(r.flagged_total)
        b, ct = int(r.clean_disc), int(r.clean_total)
        c, d_cnt = ft - a, ct - b
        or_v, p_v = stats.fisher_exact([[a, b], [c, d_cnt]])
        rr_v = (a / ft) / (b / ct) if ft > 0 and ct > 0 and b > 0 else np.nan
        max_fish_diff = max(
            max_fish_diff,
            abs(or_v - float(r.OR)),
            abs(p_v - float(r.fisher_p)),
            abs(rr_v - float(r.RR)),
        )
    print(f"[5/5] Fisher exact OR/RR enrichment ({len(disc_ref)} tests): max_abs_diff = {max_fish_diff:.3e}")
    assert max_fish_diff < 1e-12, f"Fisher diff too large: {max_fish_diff}"

    overall_max = max(diff_mr, diff_het, max_boot_diff, max_sens_diff, max_fish_diff)
    print(f"\nALL CLEAN-ROOM REPRODUCTION CHECKS PASSED in {time.time() - t0:.2f}s | OVERALL max_abs_diff = {overall_max:.3e}")


if __name__ == "__main__":
    main()
