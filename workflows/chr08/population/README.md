# Chr08 群体遗传分析

[结果与方法](../../../reports/chr08/population/)使用 Sh 237、So 49、Ss 103，共 389 份材料。输入为本地 results/02_data_QC/Chr08.biallelic.all.bcf 及其 CSI。依赖[已完成的 LD 作业](../ld/)中的样本顺序和 ALL 未剪枝位点键，四步分别筛选。代码保留了本批输入的数量检查。改用其他染色体或样本集前需重新检查计数、倍性、组顺序、窗口、XP-CLR 容量和图注。

| 工序 | 原作业 | 入口与产物 |
|---|---|---|
| 软件环境 | 2453419 | [install.sbatch](install.sbatch) 编译 XP-CLR、安装 GenWin 和适配版 pcadapt |
| 读取与核对 | 2453439 | [prepare.sbatch](prepare.sbatch) 调用 [extract.c](extract.c)，比对 1,859,255 个事件、644,355 个 Step 01 键及各组样本顺序 |
| Step 6 | 2453585 | [pia.sbatch](pia.sbatch) 用 piawka 核算 233 个参考窗口 |
| Step 6、9 | 2453680 | [windows.sbatch](windows.sbatch) 和 [windows.py](windows.py) 输出四种尺度 π、FST、连续 AD 对照和 50 kb ΔDxy |
| Step 7 | 2453584、2453697 | [xp_input.py](xp_input.py) 构造拟二倍体输入，[xp.sbatch](xp.sbatch) 分段评分，[genwin.sbatch](genwin.sbatch) 运行原 genwin.r |
| Step 10 | 2453638 | [pc.sbatch](pc.sbatch) 调用 [pc.R](pc.R)，So、Ss 两个数组任务分别运行 pcadapt |

## 仅浏览已发布结果

在仓库根目录执行下列命令可由四张主图和联合表生成内嵌数据的本地离线页面。图注和示例区间针对本批 Chr08 数据。

```bash
(cd reports/chr08/population && python3 ../../../workflows/chr08/population/html.py)
```

## 新环境与外部依赖

以下各段使用同一个 Bash 会话，从仓库根目录开始。准备 [LD 环境](../ld/README.md) 和 HTSlib 1.24。Miniforge 基础环境的 Python 3 还需要 NumPy 与 Matplotlib。[linux-64.lock](linux-64.lock) 固定 saccharum-pop 的 150 个包，包括 R 4.5.3、piawka 0.9.1 和编译器。文件中的包 URL 和校验值仅适用于 Linux x86-64。软件源和原始数据需自行准备。先在可联网节点准备下列依赖，已有安装可跳过。请勿在原始结果目录重复安装。

```bash
set -euo pipefail
export MINIFORGE_ROOT="$HOME/miniforge3"
B="$MINIFORGE_ROOT"
W="$PWD/workflows/chr08/population"
"$B/bin/mamba" create -y -p "$B/envs/saccharum-pop" -f "$W/linux-64.lock"
git clone https://github.com/sdws1983/Saccharum-pg.git Saccharum-pg
git -C Saccharum-pg checkout --detach 33ecc4d1ce2e97b3c523554f9ddf6e773b0babda
mkdir -p results/07_Chr08_population/{logs,software}
(
  cd results/07_Chr08_population/software
  curl -fLO https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/XPCLR.tar
  curl -fLO https://cran.r-project.org/src/contrib/GenWin_1.0.tar.gz
  git clone https://github.com/cran/pcadapt.git pcadapt-master
  git -C pcadapt-master checkout --detach 0d9f6c6f0059408e9671211892d72870938d1e98
)
(cd results/07_Chr08_population && sbatch --parsable "$W/install.sbatch")
```

若 CRAN 主目录已移走 GenWin 1.0，可在 [CRAN 存档](https://cran.r-project.org/src/contrib/Archive/GenWin/) 取相同文件。安装脚本核验 GenWin 和 XP-CLR 1.0 的 SHA-256。[patch_pc.py](patch_pc.py) 检查 pcadapt 4.4.1 的源码提交后复制并适配整数矩阵读取，区分剂量 0–8 和缺失，不能使用 PLINK BED 路径。[patch_xp.py](patch_xp.py) 在副本中修改 XP-CLR，原版 MAXHAP=210 限制每组最多 105 个拟二倍体样本。两份补丁随安装生成在本地 software 目录。GenWin 使用 [Saccharum-pg 的原脚本](https://github.com/sdws1983/Saccharum-pg/blob/33ecc4d1ce2e97b3c523554f9ddf6e773b0babda/6.%20Population%20genomics/scripts/genwin.r)。

## 提交计算

等待安装完成。LD_JOB 为本地已成功的 LD 作业编号。以下命令在 results/07_Chr08_population 下提交，日志写入 logs。保存最后一行打印的变量供汇总使用。若集群返回带分号及集群名的编号，传给后续步骤时只使用数字部分。

```bash
set -euo pipefail
W="$PWD/workflows/chr08/population"
cd results/07_Chr08_population
test -f software/tools.ok
test -f "../06_Chr08_LD/run_$LD_JOB/SUCCESS"
D=$(sbatch --parsable "$W/prepare.sbatch" "$LD_JOB")
P=$(sbatch --parsable --dependency=afterok:"$D" "$W/pia.sbatch" "$D")
X=$(sbatch --parsable --dependency=afterok:"$D" "$W/xp.sbatch" "$D")
C=$(sbatch --parsable --dependency=afterok:"$D" "$W/pc.sbatch" "$D")
S=$(sbatch --parsable --dependency=afterok:"$P" "$W/windows.sbatch" "$D" "$P")
G=$(sbatch --parsable --dependency=afterok:"$X" "$W/genwin.sbatch" "$X")
printf 'D=%s P=%s X=%s C=%s S=%s G=%s\n' "$D" "$P" "$X" "$C" "$S" "$G"
```

events.bin 是小端、每条 88 字节的二进制记录。events8.vcf.gz 与 events.snp 的 A/C 仅表示两种状态，功能注释需按 Row 回查 events.keys.tsv.gz 的真实等位。So.pc.bin 和 Ss.pc.bin 逐标记存储单字节剂量，9 为缺失。xp.ad 依次存 So 和 Ss 的 float64 比例，负值为缺失。以上文件仅存本地。

## 汇总和作图

全部作业成功后，仍在 results/07_Chr08_population 下运行。为保护旧结果，两个输出目录必须尚不存在。[pc_qc.py](pc_qc.py)、[xp_qc.py](xp_qc.py)、[window_qc.py](window_qc.py) 分别生成对应质控表与主图。[join.py](join.py) 按 50 kb 坐标对齐各步结果。[describe.py](describe.py) 和 [support.py](support.py) 生成报告使用的补充统计与诊断图。

```bash
set -euo pipefail
W=$(realpath ../../workflows/chr08/population)
PY="$MINIFORGE_ROOT/bin/python3"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/mpl"
export S X C
mkdir report guide
(
  cd report
  "$PY" "$W/pc_qc.py" "../data_$D" "../step10_$C" ../../../reports/chr08/analysis/samples.tsv
  "$PY" "$W/xp_qc.py" "../step07_$X" "../genwin_$G"
  "$PY" "$W/window_qc.py" "../stats_$S"
  "$PY" "$W/join.py" "../stats_$S" "../step07_$X" "../step10_$C"
  "$PY" "$W/html.py"
)
(
  cd guide
  "$PY" "$W/describe.py"
  "$PY" "$W/support.py"
)
```

仓库选取可审阅的汇总、原始统计表和 PNG，保留 So、Ss 文件名前缀及两套 500 kb 表。GenWin-1.png 来自原 Rplots.pdf 的第一页。Markdown 解读为人工撰写。正式计算脚本已调整运行路径、安装方式与作业编号读取方式，移除了试运行入口。原始作业快照、日志、源码包、逐样本基因型和大型中间文件保留在本地。
