#!/bin/bash
#SBATCH -J chr08_extract
#SBATCH -c 8
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o logs/prepare-%j.log
set -euo pipefail
B=${MINIFORGE_ROOT:-$HOME/miniforge3}
ROOT=$(realpath ../..)
W="$ROOT/workflows/chr08/population"
H=${HTSLIB_PREFIX:-$B/envs/vg-merge}
LD="$ROOT/results/06_Chr08_LD/run_${1:?LD job ID required}"
test -f "$LD/SUCCESS"
BCF="$ROOT/results/02_data_QC/Chr08.biallelic.all.bcf"
cmp "$LD/Population.source.list" "$ROOT/reports/chr08/run/Population.list"
mkdir "data_$SLURM_JOB_ID"
cd "data_$SLURM_JOB_ID"
cp "$LD/Population.list" "$LD"/*.line "$W"/extract.c "$W"/prepare.sbatch .
awk -F'\t' 'NR==1||$2!="Srob"' "$LD/Population.source.list" | cmp - Population.list
stat -Lc '%n %s %y' "$BCF" "$BCF.csi" > input.txt
sha256sum Population.list *.line extract.c prepare.sbatch >> input.txt
gcc -std=c11 -O3 -Wall -Wextra -Werror -I"$H/include" extract.c -L"$H/lib" -Wl,-rpath,"$H/lib" -lhts -lm -o extract
/usr/bin/time -v -o time.txt ./extract "$BCF" Population.list 0 | tee counts.txt
gzip -dc "$LD/ALL/unpruned.keys.tsv.gz" | cmp - step.keys
for g in Sh So Ss; do awk -v g="$g" '$2==g{print $1}' groups.tsv | cmp - "$g.line"; done
"$H/bin/tabix" -@ 4 -p vcf events8.vcf.gz
"$H/bin/tabix" -@ 2 -s 1 -b 2 -e 2 -S 1 events.keys.tsv.gz
"$H/bin/bcftools" query -l events8.vcf.gz | cmp - <(cut -f1 groups.tsv)
test "$("$H/bin/bcftools" index -n events8.vcf.gz)" = 1859255
touch PREPARED
