#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
W=$(cd "$(dirname "$0")" && pwd)
ROOT=$(realpath "$W/../../..")
D="$ROOT/results/06_Chr08_LD"
mkdir -p "$D"
H=${HTSLIB_PREFIX:-${MINIFORGE_ROOT:-$HOME/miniforge3}/envs/vg-merge}
PY=${PYTHON:-python3}
export PATH="$H/bin:$PATH"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
out="$D/run_${SLURM_JOB_ID:?}"
mkdir "$out"
echo "OUT=$out"
cd "$out"
export MPLCONFIGDIR="$out/mpl"
cp "$W"/{ld.c,run.sh,plot.py,validate.py,submit.sbatch} .
cp "$ROOT/reports/chr08/run/Population.list" Population.source.list
awk -F '\t' 'NR==1{print;next} $2=="Srob"{if($1!="SRR21866402")exit 1;k++;next} {print} END{if(NR!=391||k!=1)exit 1}' Population.source.list > Population.list
for g in Sh So Ss; do
    awk -v g="$g" '($2=="Cultivar"&&g=="Sh")||($2=="Officinarum"&&g=="So")||($2=="Wild"&&g=="Ss"){print $1}' Population.list > "$g.line"
done
sha256sum Population*.list ld.c *.sh > inputs.txt
for f in *.py *.sbatch; do if [[ -f "$f" ]]; then sha256sum "$f" >> inputs.txt; fi; done
gcc -std=c11 -O3 -march=native -Wall -Wextra -Werror -fopenmp -I"$H/include" ld.c -L"$H/lib" -Wl,-rpath,"$H/lib" -lhts -lm -o ld
for dataset in SNP ALL; do
    input="$ROOT/results/02_data_QC/Chr08.biallelic.${dataset,,}.bcf"
    stat -Lc '%n %s %y' "$input" "$input.csi" >> inputs.txt
    mkdir "$dataset"
    (cd "$dataset"; /usr/bin/time -v -o compute.time ../ld "$dataset" "$input" ../Population.list)
done
cmp SNP/order.tsv ALL/order.tsv
{
    original="${STEP01_KEYS:-$ROOT/results/04_Chr08_step01/local_global60/Chr08.global60.AD05.keys.tsv.gz}"
    sha256sum "$original" >> inputs.txt
    gzip -cd "$original" | cmp - ALL/audit390.keys
    cmp SNP/step.keys ALL/snp.keys
    cmp SNP/step.keys SNP/snp.keys
    for dir in SNP ALL; do
        (cd "$dir"
         for f in *.keys.tsv.gz; do tabix -s 1 -b 2 -e 2 "$f"; done
         bgzip -c step.keys > unpruned.keys.tsv.gz
         tabix -s 1 -b 2 -e 2 unpruned.keys.tsv.gz
         sha256sum *.keys > key_checksums.txt
         rm -- audit390.keys snp.keys step.keys)
    done
    "$PY" validate.py full
    "$PY" plot.py
    touch SUCCESS
}
echo "FINISHED $out"
