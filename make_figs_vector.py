#!/usr/bin/env python3.11
# -*- coding: utf-8 -*-
"""基于真实分析结果生成论文矢量图（SVG，中文转曲）。"""
import pandas as pd, numpy as np, json, matplotlib, os
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler

# 中文字体 + 文字转曲（保证纯矢量、无字体依赖）
fp = "/usr/share/fonts/opentype/noto/NotoSerifCJK-Regular.ttc"
if not os.path.exists(fp):
    fp = "/usr/share/fonts/opentype/noto/NotoSerifCJK-Bold.ttc"
font_manager.fontManager.addfont(fp)
plt.rcParams["font.family"] = font_manager.FontProperties(fname=fp).get_name()
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["svg.fonttype"] = "path"
plt.rcParams["pdf.fonttype"] = 42

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("LENTIMPRA_DATA", os.path.join(BASE, "data"))
FIG = os.path.join(BASE, "figures_vector")
os.makedirs(FIG, exist_ok=True)
R = json.load(open(os.path.join(BASE, "results.json"), encoding="utf-8"))

cell_cols = {"HepG2": "hepg2_mean_log2_rna_dna",
             "K562": "k562_mean_log2_rna_dna",
             "WTC11": "wtc11_mean_log2_rna_dna"}

def save(fig, name):
    fig.savefig(f"{FIG}/{name}.svg", format="svg")
    plt.close(fig)

# ---- 图1: 活性比例复现对比 ----
act = R["activity"]["per_cell"]
cells = ["hepg2", "k562", "wtc11"]
vals = [act[c]["ratio_pct"] for c in cells]
merged = R["activity"]["merged"]["ratio_pct"]
fig, ax = plt.subplots(figsize=(7, 4.2))
bars = ax.bar(["HepG2", "K562", "WTC11", "三系合并"], vals + [merged], color=["#4C72B0", "#55A868", "#C44E52", "#8172B2"])
ax.axhline(41.7, color="#333", ls="--", lw=1.5, label="原论文报告 41.7%")
for b, v in zip(bars, vals + [merged]):
    ax.text(b.get_x()+b.get_width()/2, v+0.6, f"{v:.2f}%", ha="center", fontsize=10)
ax.set_ylabel("活性元件比例 (%)"); ax.set_title("图1  调控元件活性比例复现结果")
ax.set_ylim(0, 55); ax.legend(); ax.grid(axis="y", alpha=0.3)
fig.tight_layout(); save(fig, "fig1_activity_ratio")

# ---- 图2: 跨细胞系相关性热图（启动子 vs 增强子；纯矢量矩形色块，不用 imshow）----
from matplotlib.patches import Rectangle
import matplotlib as mpl
corr = R["correlation"]
pairs = ["HepG2-K562", "HepG2-WTC11", "K562-WTC11"]
cmap = mpl.colormaps["RdYlGn"]
fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
for ax, grp, title in zip(axes, ["promoter", "enhancer"], ["启动子 (promoter)", "潜在增强子 (enhancer)"]):
    for j, p in enumerate(pairs):
        v = corr[grp][p]["pearson_r"]
        ax.add_patch(Rectangle((j-0.42, -0.35), 0.84, 0.70, facecolor=cmap(v), edgecolor="none"))
        ax.text(j, 0, f"{v:.3f}", ha="center", va="center", fontsize=11, fontweight="bold",
                color="white" if v < 0.55 else "black")
    ax.set_xlim(-0.5, 2.5); ax.set_ylim(-0.5, 0.5)
    ax.set_xticks(range(3)); ax.set_xticklabels(pairs, fontsize=9)
    ax.set_yticks([0]); ax.set_yticklabels(["Pearson r"])
    ax.set_title(title)
fig.suptitle("图2  跨细胞系活性相关性热图（joint 库，同一批元件）", fontsize=13)
fig.tight_layout(); save(fig, "fig2_correlation_heatmap")

# ---- 图3: 轮廓系数随 K 变化 ----
kv = R["cluster"]["k_values"]
ks = sorted(int(k) for k in kv)
sil = [kv[str(k)]["silhouette"] for k in ks]
inertia = [kv[str(k)]["inertia"] for k in ks]
fig, ax1 = plt.subplots(figsize=(7, 4.2))
ax1.plot(ks, sil, "o-", color="#4C72B0", lw=2, label="轮廓系数")
ax1.set_xlabel("聚类数 K"); ax1.set_ylabel("轮廓系数", color="#4C72B0")
ax1.axvline(R["cluster"]["best_k"], color="#C44E52", ls="--", label=f"最优 K={R['cluster']['best_k']}")
ax1.legend(loc="upper right")
ax2 = ax1.twinx()
ax2.plot(ks, inertia, "s--", color="#C44E52", lw=1.5, alpha=0.7, label="惯性值")
ax2.set_ylabel("惯性值 (WCSS)", color="#C44E52")
ax1.set_title("图3  K-Means 轮廓系数与惯性值随 K 变化")
ax1.grid(alpha=0.3)
fig.tight_layout(); save(fig, "fig3_elbow_silhouette")

# ---- 图4: 聚类散点图（取前两细胞系；矢量抽样 6000 点保持分布形态）----
j = pd.read_parquet(os.path.join(DATA, "lentimpra-joint.parquet"))
jf = j[j["orientation"] == "forward"].copy()
X = jf[[cell_cols["HepG2"], cell_cols["K562"], cell_cols["WTC11"]]].dropna()
Xs = StandardScaler().fit_transform(X.values)
best_k = R["cluster"]["best_k"]
km = KMeans(n_clusters=best_k, max_iter=100, n_init=10, random_state=42)
labels = km.fit_predict(Xs)
rng = np.random.default_rng(42)
idx = rng.choice(len(Xs), size=min(6000, len(Xs)), replace=False)
fig, ax = plt.subplots(figsize=(6.5, 5))
for c in sorted(set(labels)):
    m = (labels == c)
    mc = m[idx]
    ax.scatter(Xs[idx[mc], 0], Xs[idx[mc], 1], s=6, alpha=0.35, label=f"簇{c} ({(m.sum()/len(X)*100):.1f}%)")
ax.set_xlabel("HepG2 活性 (标准化)"); ax.set_ylabel("K562 活性 (标准化)")
ax.set_title(f"图4  K-Means 聚类结果 (K={best_k}, 前两细胞系投影)")
ax.legend(markerscale=2, fontsize=9)
fig.tight_layout(); save(fig, "fig4_cluster_scatter")

# ---- 图5: 聚类各簇三细胞系活性均值 ----
prof = R["cluster"]["profiles"]
fig, ax = plt.subplots(figsize=(7, 4.2))
x = np.arange(3); w = 0.25
for i, (ck, pv) in enumerate(prof.items()):
    means = [pv["mean_log2_by_cell"][c] for c in ["HepG2", "K562", "WTC11"]]
    ax.bar(x + (i-len(prof)/2)*w, means, w, label=f"簇{ck} ({pv['pct']}%)")
ax.set_xticks(x); ax.set_xticklabels(["HepG2", "K562", "WTC11"])
ax.set_ylabel("平均 log2(RNA/DNA)"); ax.axhline(0, color="#333", lw=0.8)
ax.set_title("图5  各聚类簇在三细胞系中的活性均值"); ax.legend(); ax.grid(axis="y", alpha=0.3)
fig.tight_layout(); save(fig, "fig5_cluster_profile")

print("SVG 矢量图已生成:", sorted(os.listdir(FIG)))
for f in sorted(os.listdir(FIG)):
    print(f"  {f}: {os.path.getsize(f'{FIG}/{f}')/1024:.0f} KB")
