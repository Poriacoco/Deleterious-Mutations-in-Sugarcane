# Deleterious Mutations in Sugarcane

本仓库记录甘蔗 **Chr08 单染色体** 的群体结构、连锁不平衡、多样性与分化分析。PCoA 保留 390 份材料。后续步骤排除唯一的 Srob，使用 Sh 237、So 49、Ss 103 共 389 份材料。各步骤均采用 Data S5 勘误后的分组。

| 分析 | 计算流程 | 结果与解读 |
|---|---|---|
| 变异质控、遗传距离、PCoA | [输入与运行](workflows/chr08/) | [PCoA 报告](reports/chr08/) |
| LD 衰减与剪枝，SNP 与全部双等位事件 | [LD 流程](workflows/chr08/ld/) | [LD 图表和主剪枝清单](reports/chr08/ld/) |
| Step 6、7、9、10，全部双等位事件 | [环境和 Slurm 流程](workflows/chr08/population/) | [逐图解读](reports/chr08/population/) · [50 kb 联合表](reports/chr08/population/Chr08.aligned.50kb.tsv) |

后四步使用未剪枝的双等位记录，各自按分析目的筛选。π 和 Dxy 以图变异事件为单位。XP-CLR 使用均匀图谱和拟二倍体抽样，ΔDxy 表示局部相对亲近性。本仓库尚未估计全基因组祖源或有害突变负荷。

## PCoA 与样本分组

| 内容 | 入口 |
|---|---|
| 方法、软件依赖和运行示例 | [Chr08 流程](workflows/chr08/README.md) |
| 筛选数量、群体距离和 QC | [Chr08 结果说明](reports/chr08/README.md) |
| 390 份材料的当前分组 | [Population.list](reports/chr08/run/Population.list) · [修订记录](reports/chr08/crosswalk.tsv) |
| 主要数值结果 | [主坐标](reports/chr08/run/coordinates.tsv) · [距离矩阵](reports/chr08/run/distance.tsv) · [共同有效位点数](reports/chr08/run/shared_sites.tsv) |

![Chr08 分群和遗传距离](reports/chr08/analysis/structure.png)

分析包含 644,671 个双等位事件和 75,855 对样本。图中的外圈标记遗传近邻与当前分组不一致的样本。分组经 Data S5 勘误，原坐标和距离保持不变。141 份材料暂时沿用原分组，具体见结果说明。

原始 BCF、工作簿、原始材料映射、逐样本基因型矩阵和临时作业目录均不发布。公开报告中的原始统计量可用下列命令在仓库根目录核验。

```bash
(cd reports/chr08/ld && sha256sum -c SHA256SUMS)
(cd reports/chr08/population && sha256sum -c SHA256SUMS)
```
