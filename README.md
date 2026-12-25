# lentiMPRA 调控元件活性数据再分析与稳健性检验

课程论文《基于 Spark 的 lentiMPRA 调控元件活性数据再分析与稳健性检验》的**分析代码与结果仓库**。

本仓库对 Agarwal et al. (*Nature*, 2025) 的 lentiMPRA 核心数值结论进行独立复现，并用 K-Means 聚类做拓展分析。所有数值均由本仓库代码在公开数据上实际运行生成。

## 数据来源

本仓库不包含原始数据（体积约 80 MB），请按下列地址获取：

- 原始论文：Agarwal V, Inoue F, Schubach M, et al. *Massively parallel characterization of transcriptional regulatory elements*. Nature, 2025, 639: 411–420. <https://www.nature.com/articles/s41586-024-08430-9>
- 实际使用的整理版数据集（4 个 parquet）：<https://huggingface.co/datasets/Taykhoom/lentimpra-enhancer-activity>
  - `lentimpra-hepg2.parquet`、`lentimpra-k562.parquet`、`lentimpra-wtc11.parquet`（large-scale 三细胞系）
  - `lentimpra-joint.parquet`（joint 库，同一批元件在三细胞系共同测试）
- 官方原始数据：ENCODE 门户 <https://www.encodeproject.org/>（实验编号见论文 2.1 节）
- 数据重建脚本：<https://github.com/TaykhoomDalal/LentiMPRA-Enhancer-Processing>

将下载的 4 个 parquet 放入 `data/` 目录（或设置环境变量 `LENTIMPRA_DATA` 指向数据目录）。

## 目录结构

```
.
├── analyze.py            # 活性比例复现、跨细胞系相关性、K-Means 聚类
├── make_figs.py          # 生成 PNG 图表 → figures/
├── make_figs_vector.py   # 生成 SVG 矢量图 → figures_vector/
├── results.json          # 结构化数值结果
├── analysis_log.txt      # 完整运行日志（含分母、口径）
├── run_output.txt        # 运行输出
├── figures/              # PNG 图表（5 张）
├── figures_vector/       # SVG 矢量图（中文已转曲）
├── requirements.txt
└── LICENSE               # MIT
```

## 复现步骤

```bash
git clone https://github.com/<your-username>/lentimpra-reproducibility.git
cd lentimpra-reproducibility
pip install -r requirements.txt
# 将 4 个 parquet 放入 data/（或 export LENTIMPRA_DATA=/path/to/data）
python analyze.py
python make_figs.py
python make_figs_vector.py
```

## 关键结果

| 分析项 | 本研究 | 原论文报告 | 说明 |
|---|---|---|---|
| 活性比例（三系合并） | 39.55%（84,669 / 214,064） | 41.7% | 偏差 −2.15 个百分点 |
| 启动子跨细胞系 Pearson r | 0.772–0.860 | 平均 0.82 | 方向一致、数值接近 |
| 增强子跨细胞系 Pearson r | 0.473–0.607 | 0.32–0.65 | 落在原文区间内 |
| K-Means 最优 K | 2（轮廓系数 0.475） | 未做此聚类 | 呈"低/高活性"二簇结构 |

## 口径说明

- 每个 `element_id` 含 forward / reverse 两条记录，按元件层面取 forward 方向，与活性标签一致；
- 活性标签 `active` 直接复用原论文的判定，未自行设定阈值；
- 相关性分析在 joint 库同一批元件上进行，避免跨库拼接的错误配对；
- 聚类仅使用三细胞系活性向量（三维），标准化后 K-Means（max_iter=100, n_init=10, random_state=42）。

## 许可

- 代码：MIT（见 LICENSE）
- 图表：CC BY 4.0
