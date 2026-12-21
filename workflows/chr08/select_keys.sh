#!/usr/bin/env bash
# Read the cohort-wide columns shared by the legacy and corrected QC tables.
set -euo pipefail
[[ $# -eq 2 ]] || { echo "Usage: bash select_keys.sh Chr08.ALL.site_qc.tsv.gz new_directory" >&2; exit 2; }
export LC_ALL=C
mkdir "$2"
keys="$2/Chr08.global60.AD05.keys.tsv.gz"
gzip -cd "$1" | awk -F '\t' '
BEGIN { OFS="\t" }
NR==1 {
    if ($1!="#CHROM" || $7!="All_Called" || $16!="All_AD_N" || $17!="All_MeanAltRatio") exit 1
    next
}
{
    if ((NF!=70 && NF!=86) || $1!="Chr08" || $7!=$16) exit 1
    if ($7>=234 && $17>=0.05 && $17<=0.95) {
        if ($2<=last) exit 1
        print $1,$2,$3,$4,$5
        last=$2
        count++
        if ($13==0 || $13==2*$7) fixed++
    }
}
END { if (NR!=1859256 || count!=644671 || fixed!=29) exit 1 }
' | bgzip -c > "$keys.tmp"
mv "$keys.tmp" "$keys"
tabix -s 1 -b 2 -e 2 "$keys"
