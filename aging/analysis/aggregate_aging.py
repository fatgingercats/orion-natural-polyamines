#!/usr/bin/env python3
"""
Module 3 & 4 (Pure Anti-Ageing Focus): Human Dermal Fibroblast Aging & Progeria Atlas (GSE113957, n=143)
Strictly focused on the anti-ageing axes:
1. Endogenous Polyamine Synthesis & Spermidine-eIF5A Hypusination (ODC1, SRM, SMS, AMD1, DHPS, DOHH)
2. PRC2 Epigenetic Clock Maintenance (EZH2) & Nuclear Lamina (LMNA)
3. Cellular Senescence (CDKN1A/p21, CDKN2B/p15) & Amine Oxidation (MAOA)
4. Premature Ageing (10 HGPS Progeria children) & Age-Adjusted Partial Correlations
"""
import os
import argparse
import re
import numpy as np
import pandas as pd
from scipy import stats

parser = argparse.ArgumentParser(description="Reproduce aggregate polyamine ageing tables from public GSE113957.")
parser.add_argument("--input", required=True, help="Path to the GEO FPKM source file")
parser.add_argument("--output", default="aging/results", help="Directory for aggregate output CSVs")
args = parser.parse_args()
OUT3 = OUT4 = args.output
os.makedirs(OUT3, exist_ok=True)

TARGET_GENES = {
    "ODC1": "PA_Synthesis", "SRM": "PA_Synthesis", "SMS": "PA_Synthesis", "AMD1": "PA_Synthesis",
    "DHPS": "eIF5A_Autophagy", "DOHH": "eIF5A_Autophagy",
    "EZH2": "PRC2_Clock", "LMNA": "Nuclear_Lamina",
    "CDKN1A": "Senescence", "CDKN2B": "Senescence", "MAOA": "Amine_Oxidase",
}

df = pd.read_csv(args.input, sep="\t", low_memory=False)
gene_series = df["Annotation/Divergence"].astype(str).str.split("|").str[0].str.strip()
sample_cols = [c for c in df.columns[8:] if "_" in str(c)]

meta = []
for col in sample_cols:
    is_hgps = ("HGPS" in col.upper()) or ("PROGERIA" in col.upper()) or col.startswith(("197_", "198_", "199_", "200_", "201_", "202_", "203_", "204_"))
    parts = col.split("_")
    age_tok = parts[1] if len(parts) > 1 else ""
    m_ym = re.match(r"(\d+)y[rs](\d+)mo", age_tok, re.IGNORECASE)
    m_y = re.match(r"(\d+)(?:yr|y)?$", age_tok, re.IGNORECASE)
    m_m = re.match(r"(\d+)mo", age_tok, re.IGNORECASE)
    age = float(m_ym.group(1)) + float(m_ym.group(2))/12.0 if m_ym else (float(m_y.group(1)) if m_y else (float(m_m.group(1))/12.0 if m_m else np.nan))
    meta.append({"sample": col, "age": age, "is_hgps": is_hgps})
meta_df = pd.DataFrame(meta).set_index("sample")

healthy = meta_df[(~meta_df["is_hgps"]) & (meta_df["age"].notna())].index.tolist()
hgps = meta_df[meta_df["is_hgps"]].index.tolist()
young = meta_df[(~meta_df["is_hgps"]) & (meta_df["age"] <= 20)].index.tolist()
old = meta_df[(~meta_df["is_hgps"]) & (meta_df["age"] >= 65)].index.tolist()

mask = gene_series.isin(TARGET_GENES.keys())
sub_num = df.loc[mask, sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
sub_num["Gene"] = gene_series.loc[mask].values
glog = np.log2(sub_num.groupby("Gene")[sample_cols].sum() + 1.0)

ages_h = meta_df.loc[healthy, "age"].values
y_mask = ages_h <= 25
o_mask = ages_h >= 65

rows = []
for g, cat in TARGET_GENES.items():
    vals = glog.loc[g, healthy].values
    rho, p_s = stats.spearmanr(ages_h, vals)
    rows.append({
        "gene": g, "category": cat,
        "mean_log2_fpkm": round(float(np.mean(vals)), 3),
        "delta_old_vs_young": round(float(np.mean(vals[o_mask]) - np.mean(vals[y_mask])), 3),
        "spearman_rho": round(rho, 4), "spearman_p": p_s,
    })
res_df = pd.DataFrame(rows).sort_values("spearman_rho", ascending=False)
res_df.to_csv(os.path.join(OUT3, "m3_aging_genes_gse113957.csv"), index=False)

# Standardized pathway scores
gz = glog.copy()
for g in glog.index:
    gz.loc[g] = (glog.loc[g] - glog.loc[g, healthy].mean()) / (glog.loc[g, healthy].std() + 1e-9)

axes_def = {
    "PA_Synth_eIF5A": ["ODC1", "SRM", "SMS", "AMD1", "DHPS", "DOHH"],
    "EZH2_PRC2": ["EZH2"],
    "LMNA_Lamina": ["LMNA"],
    "Senescence_p21_p15": ["CDKN1A", "CDKN2B"],
}
scores = pd.DataFrame(index=sample_cols)
scores["age"] = meta_df["age"]
for k, gl in axes_def.items():
    scores[k] = gz.loc[gl].mean(axis=0)

h_df = scores.loc[healthy].copy()
rho_pe, p_pe = stats.spearmanr(h_df["PA_Synth_eIF5A"], h_df["EZH2_PRC2"])

# Age-adjusted partial correlations
def resid(y, x):
    m, b = np.polyfit(x, y, 1)
    return y - (m * x + b)

ax_names = list(axes_def.keys())
res_mat = pd.DataFrame({k: resid(h_df[k].values, h_df["age"].values) for k in ax_names})
pcorr = pd.DataFrame(index=ax_names, columns=ax_names, dtype=float)
ppval = pd.DataFrame(index=ax_names, columns=ax_names, dtype=float)
for a in ax_names:
    for b in ax_names:
        r, p = stats.pearsonr(res_mat[a], res_mat[b])
        pcorr.loc[a, b], ppval.loc[a, b] = r, p
pcorr.to_csv(os.path.join(OUT4, "m4_age_adjusted_partial_corr.csv"))
ppval.to_csv(os.path.join(OUT4, "m4_age_adjusted_partial_pvals.csv"))

comp_rows = []
for ax_name in ax_names:
    yv, hv, ov = scores.loc[young, ax_name].values, scores.loc[hgps, ax_name].values, scores.loc[old, ax_name].values
    _, p_yh = stats.ttest_ind(hv, yv, equal_var=False)
    _, p_yo = stats.ttest_ind(ov, yv, equal_var=False)
    comp_rows.append({
        "axis": ax_name,
        "young_mean": round(float(np.mean(yv)), 3), "young_sem": round(float(stats.sem(yv)), 3),
        "hgps_mean": round(float(np.mean(hv)), 3), "hgps_sem": round(float(stats.sem(hv)), 3),
        "old_mean": round(float(np.mean(ov)), 3), "old_sem": round(float(stats.sem(ov)), 3),
        "p_hgps_vs_young": p_yh, "p_old_vs_young": p_yo,
    })
comp_df = pd.DataFrame(comp_rows)
comp_df.to_csv(os.path.join(OUT4, "m4_young_hgps_old_comparison.csv"), index=False)
print(pcorr.round(3))
