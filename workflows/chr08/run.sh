#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "Usage: bash run.sh BCF KEYS Population.list NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
src=$(cd "$(dirname "$0")" && pwd)
bcf=$(realpath "$1")
keys=$(realpath "$2")
pop=$(realpath "$3")
mkdir "$4"
cd "$4"
cp "$pop" Population.list
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$PWD/mpl"
bcftools query -l "$bcf" > samples.txt
[[ $(wc -l < samples.txt) == 390 ]]
# Keep the sample order used by the source BCF. Population.list is joined by IID.
python3 - <<'PY'
import csv
from pathlib import Path
ids = Path("samples.txt").read_text().splitlines()
with open("Population.list") as f:
    pop = list(csv.DictReader(f, delimiter="\t"))
assert len(pop) == len(set(ids)) == 390 and {r["IID"] for r in pop} == set(ids)
PY
gcc -O3 -std=c11 -Wall -Wextra -fopenmp "$src/distance.c" \
    -I"${HTSLIB_PREFIX:-/usr}/include" -L"${HTSLIB_PREFIX:-/usr}/lib" \
    -Wl,-rpath,"${HTSLIB_PREFIX:-/usr}/lib" -lhts -lm -o distance
./distance "$bcf" "$keys"
python3 "$src/pcoa.py"
[[ $(wc -l < pairs.tsv) == 75856 && $(wc -l < coordinates.tsv) == 391 ]]
touch SUCCESS
