#!/usr/bin/env bash
# Input GT calls must already carry the PASS, DP, GQ and MAD masks.
set -euo pipefail
[[ $# == 3 ]] || { echo 'Usage: bash prepare.sh MASKED_CHR08_BCF Population.list NEW_OUTPUT_DIRECTORY' >&2; exit 2; }
src=$(cd "$(dirname "$0")" && pwd)
bcf=$(realpath "$1")
pop=$(realpath "$2")
mkdir "$3"
cd "$3"
gcc -O3 -std=c11 -Wall -Wextra "$src/site_qc.c" \
    -I"${HTSLIB_PREFIX:-/usr}/include" -L"${HTSLIB_PREFIX:-/usr}/lib" \
    -Wl,-rpath,"${HTSLIB_PREFIX:-/usr}/lib" -lhts -lm -o site_qc
bcftools view --threads "${SLURM_CPUS_PER_TASK:-4}" -m2 -M2 -Ob --write-index=csi \
    -o Chr08.biallelic.all.bcf "$bcf"
bcftools query -l Chr08.biallelic.all.bcf > samples.txt
codes=$(python3 - "$pop" <<'PY'
import csv, sys
from pathlib import Path
ids = Path('samples.txt').read_text().splitlines()
with open(sys.argv[1]) as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
labels = {'Cultivar':'1', 'Officinarum':'2', 'Wild':'3', 'Srob':'4'}
mapping = {r['IID']: labels[r['Group']] for r in rows}
assert len(rows) == len(ids) == len(mapping) == 390 and set(ids) == set(mapping)
print(''.join(mapping[i] for i in ids))
PY
)
./site_qc Chr08.biallelic.all.bcf "$codes" Chr08.ALL samples.txt
tabix -s 1 -b 2 -e 2 Chr08.ALL.site_qc.tsv.gz
bash "$src/select_keys.sh" Chr08.ALL.site_qc.tsv.gz selected
