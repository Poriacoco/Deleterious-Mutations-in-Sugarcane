# Chr08 PCoA 结果

本目录收录 Slurm 任务 2310841 的主坐标和距离，以及按 Data S5 修订的分组统计和图。可用 [复现说明](../../workflows/chr08/README.md) 在不读取 BCF 的情况下核验结果、重新分组汇总和绘图。

## 位点与距离

已屏蔽低质 GT 的 Chr08 BCF 包含 1,859,255 条双等位记录。有效 GT 至少 234/390，且有效样本的 ALT 读段比例等权均值在闭区间 [0.05, 0.95] 内。入选 525,178 条 SNP、111,314 条 Indel、6,337 条 MNP 和 1,842 条其他双等位记录，共 644,671 条。其中 29 条 GT 编码固定，保留并单独计数。未按 LD 剪枝，未填补缺失。

[筛选统计](selection.tsv) 的 Raw、Global60、PCA 依次表示原始、检出率达标和通过两项条件的记录数。PCA 是历史字段名，实际用这些位点计算 PCoA。GTpoly1、GTpoly0 按 GT 是否存在多态性区分，N234 统计恰有 234 个有效样本的入选事件，AllHet 表示有效 GT 全为杂合。此表只保留全体统计。

每个有效样本在每个位点取 `r = AD_ALT / (AD_REF + AD_ALT)`。对每一对样本，只在均有效的事件上计算 `mean(abs(r_i - r_j))`。每个事件权重相同。不同样本对的有效事件数为 303,118 至 575,669，中位数 493,096。该距离衡量 ALT 读段比例差异，不能换算为每碱基差异率或祖源比例。

对逐元素平方的距离矩阵双中心化，乘以 −1/2 后做特征分解。PCo1 和 PCo2 分别占正特征值之和的 58.29% 和 3.48%。前两轴合计 61.77%。负特征值绝对值占全部特征值绝对值之和约 0.102%。[诊断信息](run/diagnostics.json) 和 [特征值](run/eigenvalues.tsv) 给出完整数值。

## 样本分组

依据 [Science 论文](https://doi.org/10.1126/science.adx1616) 补充表 Data S5 的 Sample ID 与 Genetic Background 修正分组。论文表含 417 份材料，本次分析有 390 个测序编号。246 份同名，另 3 份通过明确别名对应。38 份 Sh 和 103 份 Ss 无法唯一映射，暂时沿用项目标签。没有根据遗传位置改组。

[分组记录](crosswalk.tsv) 中 IID 为测序编号，Group 为当前标签。Match 的 exact、alias 和 unresolved_keep 分别表示同名、别名和未唯一对应。S5Row 是工作表行号，无法唯一对应时记为 NA。[Population.list](run/Population.list) 使用下表的完整标签。

| 代码 | Group | 样本数 | 组内平均距离 | 5 个近邻多数同组 | 有效 DP 中位数 | 缺失率中位数 |
|---|---|---:|---:|---:|---:|---:|
| Sh | Cultivar | 237 | 0.13078 | 237/237 | 55.41 | 9.81% |
| So | Officinarum | 49 | 0.12111 | 47/49 | 36.83 | 15.55% |
| Ss | Wild | 103 | 0.11698 | 101/103 | 38.43 | 19.05% |
| Srob | Srob | 1 | 不可估计 | 不适用 | 35.12 | 17.54% |

![主坐标和配对距离](analysis/structure.png)

[配对距离统计](run/group_distances.tsv) 中 Sh–So 均值 0.15646，Sh–Ss 0.25690，So–Ss 0.31428。线段表示样本对分布的第 5 到 95 百分位。样本对共享个体。Srob 的组间距离仅描述一个样本，组内比较为 NA。

[逐样本统计](analysis/samples.tsv) 的组内平均距离排除自身。ClosestMean3 只比较三个有多个样本的组。按完整距离矩阵找 5 个近邻，至少 3 个同组才记多数。[复核表](analysis/review.tsv) 列出 4 份多数近邻与当前组别不同的材料，不对单例做一致性判定。

## 技术指标与结果文件

![按组观察第二主坐标与技术指标的关系](analysis/qc.png)

PCo1 与全体样本缺失率的 Pearson r 为 0.629，减去各自组内均值后为 0.036。Ss 内部 PCo2 与深度、缺失率的 r 分别为 0.344 和 −0.325。测序项目与群体高度相关，单条染色体的分析不能完全分离批次效应和遗传差异。

| 目录 | 文件及含义 |
|---|---|
| run | [坐标与 QC](run/coordinates.tsv) 含前 20 轴。[距离](run/distance.tsv) 与 [共同检出数](run/shared_sites.tsv) 的行列顺序相同。后者的对角线是样本有效位点数。[样本 QC](run/sample_qc.tsv) 仅统计入选事件。主图提供 [PNG](run/Chr08.PCoA.png) 和 [PDF](run/Chr08.PCoA.pdf)，另有 [技术指标着色图](run/Chr08.PCoA.QC.pdf)。 |
| analysis | [分位数](analysis/summary.tsv)、[样本对分层](analysis/strata.tsv)、[线性相关](analysis/correlations.tsv)、[秩相关](analysis/rank.tsv) 和 [回归模型](analysis/models.tsv) 均按当前分组汇总。模型比较仅分组、仅深度与缺失率及合并模型的单轴 R²。 |
| analysis | [检出模式](analysis/call_pattern.tsv) 比较 AD 距离、检出集合 Jaccard 距离和二元检出向量 φ 相关的近邻。[重叠统计](analysis/overlap.tsv) 描述距离和共同检出的关联。[临时排除记录](analysis/excluded.tsv) 对应 [敏感性分析](analysis/sensitivity.tsv)，按各非单例组的 DP 第 10 和缺失率第 90 百分位设界，保留原矩阵中的距离。 |
| analysis | [分群与距离 PDF](analysis/structure.pdf) 和 [组内 QC PDF](analysis/qc.pdf) 对应本页预览图。 |
| qc | [早期样本 QC](qc/Chr08.sample_qc.tsv)、[组内中位数](qc/Chr08.group_medians.tsv)、[PNG](qc/Chr08.sample_qc.png) 和 [PDF](qc/Chr08.sample_qc.pdf) 使用全部 1,530,235 个双等位 SNP，分母与 run 目录不同。 |
