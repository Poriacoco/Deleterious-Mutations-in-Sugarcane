#!/bin/bash
#SBATCH -J Chr08_Piawka
#SBATCH -c 10
#SBATCH --mem=10G
#SBATCH -t 02:00:00
#SBATCH -o logs/pia-%j.log
set -euo pipefail
B=${MINIFORGE_ROOT:-$HOME/miniforge3}
D="$PWD/data_$1"; test -f "$D/PREPARED"
W=$(realpath ../../workflows/chr08/population)
mkdir "pia_$SLURM_JOB_ID";cd "pia_$SLURM_JOB_ID"
cp "$W/pia.sbatch" .
export PATH="$B"/envs/saccharum-pop/bin:$PATH
export LC_ALL=C
printf 'Chr08\t62755067\n' > genome
for w in 10000 100000 500000 1000000; do
    bedtools makewindows -g genome -w "$w" -s "$((w/5))" | awk -v w="$w" 'BEGIN{OFS="\t"}{print $1,$2,$3,w"_"$2}' > "windows.$w.bed"
done
awk 'NR%5==1' windows.1000000.bed > reference.bed
for w in 10000 100000 500000; do
   awk 'NR%211==1{last=$0; print} END{if(last!=$0)print}' "windows.$w.bed" >> reference.bed
done
/usr/bin/time -v -o time.txt piawka calc -q -v "$D/events8.vcf.gz" -g "$D/groups.tsv" -s pi,fst,lines -j 8 -b reference.bed > reference.tsv
wc -l *.bed reference.tsv
test "$(wc -l < reference.tsv)" -gt 500
touch PIA_DONE
