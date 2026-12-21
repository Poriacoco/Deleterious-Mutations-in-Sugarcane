# Chr08 流程与复现

在仓库根目录运行下列命令。脚本针对此次 390 份材料、Chr08 坐标和 644,671 个候选事件设计，包含样本数、位点数和分组数量校验。其他染色体和样本集合需要单独设置。请使用 Python 3.10 或更新版本并保留断言。原分析使用 bcftools/HTSlib 1.24、NumPy 2.4.6 和 Matplotlib 3.11。

## 1　直接使用已发布的矩阵和坐标

需要 NumPy 和 Matplotlib。[common.py](common.py) 提供路径、TSV 读写和分组编码。[summarize.py](summarize.py) 在新目录中汇总组内与组间距离、近邻、回归和 QC 敏感性。[plots.py](plots.py) 使用这些表格重画主图、分群与距离图、组内技术指标图及前期样本 QC 图。此步骤不做特征分解。输出目录首次运行前应不存在。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 workflows/chr08/summarize.py reports/chr08 tmp/chr08-review
python3 workflows/chr08/plots.py reports/chr08 tmp/chr08-review
```

[发布的分组](../../reports/chr08/run/Population.list) 已经包含 Data S5 勘误。需要从原始资料复核分组时，[apply_s5.py](apply_s5.py) 读取本地补充工作簿和本地制表符分隔文件，其表头为 IID、Material、Previous，分别表示测序编号、材料名和原分组短码。按 IID 列表顺序输出 Population.list 及 crosswalk.tsv。只有完全同名才允许改变组别。输入资料不随仓库发布。

```bash
python3 workflows/chr08/apply_s5.py "$WORKBOOK" "$METADATA" tmp/chr08-labels
```

## 2　从本地基因型数据开始

需另备已在单样本阶段保留 PASS、GQ≥20、DP≥8、MAD≥1 有效 GT 的 Chr08 BCF。低质量调用必须已设为缺失。保留 GT、DP、GQ、AD，GT 在该批 BCF 中按两个等位编码存储。AD 支持比例不等于已确认的多倍体剂量。需要 Bash、GCC/OpenMP、HTSlib 开发文件、bcftools、bgzip、tabix、awk 及上述 Python 环境。将工具放入 PATH，若 HTSlib 不在系统默认路径，设置 HTSLIB_PREFIX 为含 include 和 lib 的安装前缀。

[prepare.sh](prepare.sh) 调用 bcftools view -m2 -M2 提取所有双等位记录，按 IID 关联当前分组，再编译并运行 [site_qc.c](site_qc.c)。[select_keys.sh](select_keys.sh) 从全体样本列提取 CHROM、POS、ID、REF、ALT 五列事件键并建立索引。原任务的 QC 表为 70 列，仓库版本增加 Srob 组后为 86 列，两者的全体统计列位置相同。筛选阈值以全体检出数和个体等权 ALT 比例为准。位点选择与分组无关。

```bash
mkdir -p tmp
pop=reports/chr08/run/Population.list
bash workflows/chr08/prepare.sh "$MASKED_CHR08_BCF" "$pop" tmp/chr08-input
```

如果已持有对应的双等位 BCF 和原始全体位点 QC 表，可单独运行筛选步骤，使用新的输出目录。

```bash
bash workflows/chr08/select_keys.sh "$SITE_QC_GZ" tmp/chr08-keys
```

## 3　遗传距离、PCoA 和 Slurm

[run.sh](run.sh) 将样本顺序与 BCF 对齐，并写入一个全新目录。[distance.c](distance.c) 每批处理 1,024 个事件，按完整键匹配，只累加共同有效的读段比例绝对差。[pcoa.py](pcoa.py) 实现平方距离双中心化、特征分解、坐标生成和基础绘图。仓库副本支持修正后的四类标签，单例组内距离为 NA。

```bash
bcf=tmp/chr08-input/Chr08.biallelic.all.bcf
keys=tmp/chr08-input/selected/Chr08.global60.AD05.keys.tsv.gz
pop=reports/chr08/run/Population.list
sbatch workflows/chr08/submit.sbatch "$bcf" "$keys" "$pop" tmp/chr08-full
```

[submit.sbatch](submit.sbatch) 申请 1 个节点、4 个 CPU、2 GiB 内存和 30 分钟，只运行距离计算与主坐标分析。按集群要求另设分区与账户。也可在计算资源充足的环境使用 `bash workflows/chr08/run.sh "$bcf" "$keys" "$pop" tmp/chr08-full`。

## 版本与边界

本仓库保存 Chr08 正式数值结果及整理后的可移植脚本。正式计算先采用原三组标签，再从不依赖分组的距离和坐标更新分组汇总。当前版本直接支持勘误后四类标签。主坐标整体反射不改变距离。重现时浮点舍入、软件版本和图形后端可能产生微小差异。

发布结果已包含单独完成的 SNP 样本 QC、入选事件类型统计和交叉映射。第 2 至 3 步覆盖从已屏蔽低质 GT 的 BCF 到 PCoA 的主流程。第 1 步读取发布目录中已有的 SNP 样本 QC 表。原始 BCF、逐位点大表、五列事件清单及工作簿均须自行准备或由上游数据生成。
