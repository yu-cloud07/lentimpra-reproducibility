#!/usr/bin/env python3.11
# -*- coding: utf-8 -*-
"""基于真实 lentiMPRA 数据的可重复性检验分析。
数据源: HuggingFace Taykhoom/lentimpra-enhancer-activity (源自 Agarwal et al. 2025 Nature)
输出: results.json + 控制台日志（可追溯）
"""
import os, pandas as pd, numpy as np, json, platform, sys
from scipy.stats import pearsonr, spearmanr
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import silhouette_score

LOG = []
def log(s):
    print(s, flush=True)
    LOG.append(str(s))

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("LENTIMPRA_DATA", os.path.join(BASE, "data"))
R = {"env": {"python": platform.python_version(), "pandas": pd.__version__,
             "numpy": np.__version__}}

log("=== 数据源与环境 ===")
log(f"Python {platform.python_version()} | pandas {pd.__version__} | numpy {np.__version__}")
import sklearn; log(f"scikit-learn {sklearn.__version__}")
R["env"]["sklearn"] = sklearn.__version__
R["source"] = "HuggingFace: Taykhoom/lentimpra-enhancer-activity (Agarwal et al. 2025 Nature 公开数据整理版)"

# ---------- 1. 活性比例复现 ----------
log("\n=== 1. 活性比例复现（large-scale 数据）===")
active_ratio = {}
raw_stats = {}
for c in ["hepg2", "k562", "wtc11"]:
    df = pd.read_parquet(f"{DATA}/lentimpra-{c}.parquet")
    # 每个 element_id 有 forward / reverse 两条；活性判定按 element 层面。
    # 这里复现"元件"层面：同一 element_id 取 forward 方向的一条（与活性标签一致）。
    fwd = df[df["orientation"] == "forward"].copy()
    lab = fwd.dropna(subset=["active"])
    n_active = int((lab["active"] == 1).sum())
    n_total = len(lab)
    ratio = n_active / n_total * 100
    active_ratio[c] = {"n_active": n_active, "n_total": n_total, "ratio_pct": round(ratio, 2),
                       "n_missing_label": int(fwd["active"].isna().sum())}
    raw_stats[c] = {"rows_all": len(df), "rows_forward": len(fwd), "unique_elements": int(df["element_id"].nunique())}
    log(f"{c.upper():6s}: 活性 {n_active}/{n_total} = {ratio:.2f}% (标签缺失 {fwd['active'].isna().sum()})")

# 三系合并：以元件层面，取三系都有标签的并集计数（按各系活性元件数合计/各系元件数合计）
tot_active = sum(active_ratio[c]["n_active"] for c in active_ratio)
tot_total = sum(active_ratio[c]["n_total"] for c in active_ratio)
merged = tot_active / tot_total * 100
R["activity"] = {"per_cell": active_ratio, "merged": {"n_active": tot_active, "n_total": tot_total,
                                                        "ratio_pct": round(merged, 2)},
                 "paper_reported_pct": 41.7, "deviation_pp": round(merged - 41.7, 2)}
log(f"三系合并: {tot_active}/{tot_total} = {merged:.2f}% | 原论文 41.7% | 偏差 {merged-41.7:+.2f} 个百分点")
R["raw_stats"] = raw_stats

# ---------- 2. 跨细胞系相关性（joint 库）----------
log("\n=== 2. 跨细胞系相关性（joint 库，同一批元件）===")
j = pd.read_parquet(f"{DATA}/lentimpra-joint.parquet")
# joint 库本身就是同一 element_id 在三细胞系测试；forward 一条代表一个元件
jf = j[j["orientation"] == "forward"].copy()
cell_cols = {"HepG2": "hepg2_mean_log2_rna_dna",
             "K562": "k562_mean_log2_rna_dna",
             "WTC11": "wtc11_mean_log2_rna_dna"}
# 元件类别：promoter vs potential enhancer
def cat_group(x):
    if "promoter" in x and "enhancer" not in x:
        return "promoter"
    if "enhancer" in x:
        return "enhancer"
    return "other"
jf["grp"] = jf["category"].map(cat_group)
log(f"joint forward 元件数: {len(jf)} | promoter {(jf.grp=='promoter').sum()} | enhancer {(jf.grp=='enhancer').sum()}")

pairs = [("HepG2", "K562"), ("HepG2", "WTC11"), ("K562", "WTC11")]
corr = {}
for grp in ["promoter", "enhancer"]:
    sub = jf[jf["grp"] == grp]
    corr[grp] = {}
    for a, b in pairs:
        ca, cb = cell_cols[a], cell_cols[b]
        tmp = sub[[ca, cb]].dropna()
        r, p = pearsonr(tmp[ca], tmp[cb])
        rs, _ = spearmanr(tmp[ca], tmp[cb])
        corr[grp][f"{a}-{b}"] = {"pearson_r": round(float(r), 4), "spearman_r": round(float(rs), 4),
                                 "n_pairs": len(tmp), "p_value": float(f"{p:.3e}")}
        log(f"{grp:8s} {a}-{b}: Pearson r={r:.4f} Spearman={rs:.4f} n={len(tmp)} p={p:.2e}")
R["correlation"] = corr
R["correlation_paper"] = {"promoter_mean_r": 0.82,
                          "enhancer_range": "0.32-0.65 (依来源细胞系)",
                          "note": "原论文: mean Pearson r=0.82 (promoters); enhancers 0.32-0.65"}

# ---------- 3. K-Means 聚类（joint 库三细胞系活性向量）----------
log("\n=== 3. K-Means 聚类（joint 库，三细胞系活性向量）===")
X = jf[[cell_cols["HepG2"], cell_cols["K562"], cell_cols["WTC11"]]].dropna()
Xv = X.values
scaler = StandardScaler()
Xs = scaler.fit_transform(Xv)
log(f"聚类样本数（三系活性均非缺失）: {len(X)}")
cluster = {"n_samples": len(X), "k_values": {}}
for k in range(2, 9):
    km = KMeans(n_clusters=k, max_iter=100, n_init=10, random_state=42)
    labels = km.fit_predict(Xs)
    sil = silhouette_score(Xs, labels)
    inertia = float(km.inertia_)
    cluster["k_values"][str(k)] = {"silhouette": round(float(sil), 4), "inertia": round(inertia, 1)}
    log(f"K={k}: 轮廓系数={sil:.4f} 惯性={inertia:.1f}")
# 选最优 K（轮廓系数最大）
best_k = max(cluster["k_values"], key=lambda k: cluster["k_values"][k]["silhouette"])
cluster["best_k"] = int(best_k)
log(f"最优 K（轮廓系数最大）= {best_k}")
# 最优 K 的簇特征
km = KMeans(n_clusters=int(best_k), max_iter=100, n_init=10, random_state=42)
labels = km.fit_predict(Xs)
Xr = X.copy(); Xr["cluster"] = labels
prof = {}
for c in sorted(set(labels)):
    g = X[labels == c]
    prof[str(c)] = {
        "n": len(g), "pct": round(len(g)/len(X)*100, 1),
        "mean_log2_by_cell": {a: round(float(g[cell_cols[a]].mean()), 3) for a in cell_cols},
        "std_log2_by_cell": {a: round(float(g[cell_cols[a]].std()), 3) for a in cell_cols},
    }
    log(f"簇{c}: n={len(g)} ({len(g)/len(X)*100:.1f}%) 均值=" +
        ", ".join(f"{a}={g[cell_cols[a]].mean():.3f}" for a in cell_cols))
cluster["profiles"] = prof
R["cluster"] = cluster

# ---------- 4. motif 可行性预检（序列是否可得）----------
log("\n=== 4. motif 分析预检 ===")
seq_nonnull = jf["sequence"].notna().sum()
log(f"joint forward 中有序列的元件数: {seq_nonnull}（motif 扫描可行）")
R["motif_feasible"] = {"n_with_sequence": int(seq_nonnull)}

# 保存
with open(os.path.join(BASE, "results.json"), "w", encoding="utf-8") as f:
    json.dump(R, f, ensure_ascii=False, indent=2)
with open(os.path.join(BASE, "analysis_log.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(LOG))
log("\n=== 结果已保存 results.json / analysis_log.txt ===")
