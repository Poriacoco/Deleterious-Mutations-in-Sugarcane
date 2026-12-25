# Chr08 LD 衰减与剪枝

[报告与数据](../../../reports/chr08/ld/)来自作业 2379780。这里是该次正式计算的可移植脚本，改用仓库相对路径并去除小样本调试分支。计数和样本核验限定为本批材料。没有随仓库分发 BCF。

## 输入与环境

从仓库根目录开始。准备 [Step 01](../README.md) 的同一份 390 样本屏蔽后 BCF 和五列位点键。需要 Slurm、GNU time、支持 OpenMP 的 GCC、HTSlib 头文件及库、bcftools、bgzip、tabix 和含 NumPy、Matplotlib 的 Python 3。HTSLIB_PREFIX 默认对应 Miniforge 下的 vg-merge 环境，原运行使用 HTSlib 1.24。可通过 PYTHON 指定 Python 解释器绝对路径。

若已具备 results/02_data_QC 下的两份 BCF 和 CSI 以及 results/04_Chr08_step01/local_global60 下的键表，直接进入提交步骤。在全新工作区按 [Step 01](../README.md) 准备 tmp/chr08-input 后可按下列示例布置输入。

```bash
set -euo pipefail
mkdir -p results/02_data_QC
for ext in bcf bcf.csi; do
    ln -s "$PWD/tmp/chr08-input/Chr08.biallelic.all.$ext" results/02_data_QC/
done
bcftools view -m2 -M2 -v snps -Ob --write-index=csi \
  -o results/02_data_QC/Chr08.biallelic.snp.bcf results/02_data_QC/Chr08.biallelic.all.bcf
export STEP01_KEYS="$PWD/tmp/chr08-input/selected/Chr08.global60.AD05.keys.tsv.gz"
```

## 提交和核验

```bash
LD_JOB=$(sbatch --parsable workflows/chr08/ld/submit.sbatch)
echo "$LD_JOB"
```

- [提交脚本](submit.sbatch) 申请 8 核、12 GB、3 小时。[运行脚本](run.sh) 从 [Data S5 勘误分组](../../../reports/chr08/run/Population.list) 剔除唯一 Srob，核查两个数据集顺序以及剔除前的 390 份材料位点键。
- [ld.c](ld.c) 用有效调用的 ALT 读段比例计算成对 Pearson 相关平方，按组统计距离分箱、共同标记与等样本量对照。剪枝池按 389 份全体检出率 ≥60%、样本等权平均 ALT 比例 5%–95% 筛选。主规则在 100 kb 内按任一信息充分的组内 r² > 0.2 去冗余。
- [validate.py](validate.py) 核对每种规则的候选数、去除数、保留键和位点类型。[plot.py](plot.py) 输出曲线、拟合、半衰距离与剪枝图。SNP 与 ALL 各六份清单只发布主清单，五列依次为 CHROM、POS、ID、REF、ALT。后续[群体遗传分析](../population/)使用 ALL 的未剪枝键核对样本和筛选。

## 补充图表

下列命令需等待作业成功。LD_JOB 取上一步打印的数字编号。输出目录须为新目录。

```bash
set -euo pipefail
W="$PWD/workflows/chr08/ld"
export LD_RUN="$PWD/results/06_Chr08_LD/run_$LD_JOB"
test -f "$LD_RUN/SUCCESS"
mkdir "$LD_RUN/interpretation"
(
  cd "$LD_RUN/interpretation"
  python3 "$W/review.py"
  for panel in SNP ALL; do
    python3 "$W/review.py" "$panel"
    python3 "$W/windows.py" "$panel"
  done
  python3 "$W/figures.py"
)
```

[review.py](review.py) 汇总距离曲线、清单交集和保留依据。[windows.py](windows.py) 计算标记窗口的实际物理半径及群体可评估性。[figures.py](figures.py) 生成补充图。执行这些脚本时请启用与主任务相同的 Python 环境。
