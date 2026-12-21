# Deleterious Mutations in Sugarcane

本仓库记录甘蔗群体变异分析流程。当前完成了 **Chr08 单染色体的遗传距离和 PCoA 分析**。该结果用于检查群体分组及数据质量，尚未估计全基因组祖源或有害突变负荷。

| 内容 | 入口 |
|---|---|
| 方法、软件依赖和运行示例 | [Chr08 流程](workflows/chr08/README.md) |
| 筛选数量、群体距离和 QC | [Chr08 结果说明](reports/chr08/README.md) |
| 390 份材料的当前分组 | [Population.list](reports/chr08/run/Population.list) · [修订记录](reports/chr08/crosswalk.tsv) |
| 主要数值结果 | [主坐标](reports/chr08/run/coordinates.tsv) · [距离矩阵](reports/chr08/run/distance.tsv) · [共同有效位点数](reports/chr08/run/shared_sites.tsv) |

![Chr08 分群和遗传距离](reports/chr08/analysis/structure.png)

分析包含 644,671 个双等位事件和 75,855 对样本。图中的外圈标记遗传近邻与当前分组不一致的样本。分组经 Data S5 勘误，原坐标和距离保持不变。141 份材料暂时沿用原分组，具体见结果说明。

原始 BCF、工作簿和原始材料映射未随仓库发布。
