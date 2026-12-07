#!/usr/bin/env bash
# Split a converted RZooRoH file (chr pos + 3 columns per individual) into one file per population.
#
# Usage:  bash split_by_pop.sh mydata_rzooroh.txt popmap.txt
#
# popmap.txt: no header, two columns "sample_id population", one line per individual,
#             in the SAME ORDER as the BAM list you gave ANGSD (= column order in the file).
#
# Writes, for each population P:
#   mydata_rzooroh_P.txt       genotype file for zoodata()
#   mydata_rzooroh_P_ids.txt   sample IDs in the same order
 
set -euo pipefail
 
geno=${1:?give the converted RZooRoH file}
popmap=${2:?give the popmap file}
base=${geno%.txt}
 
# check the popmap has one line per individual in the genotype file
ncol=$(head -1 "$geno" | awk '{print NF}')
nind=$(( (ncol - 2) / 3 ))
nmap=$(awk 'NF' "$popmap" | wc -l)
if [ "$nind" -ne "$nmap" ]; then
  echo "ERROR: $nind individuals in $geno but $nmap lines in $popmap" >&2; exit 1
fi
 
for pop in $(awk 'NF {print $2}' "$popmap" | sort -u); do
  awk -v p="$pop" '$2 == p {print $1}' "$popmap" > "${base}_${pop}_ids.txt"
  awk -v p="$pop" '
    NR == FNR { if (NF) { i++; if ($2 == p) keep[++n] = i }; next }   # positions of this population
    {
      line = $1 " " $2
      for (k = 1; k <= n; k++) {
        c = 2 + 3 * (keep[k] - 1)                                     # individual i -> columns 3i..3i+2
        line = line " " $(c + 1) " " $(c + 2) " " $(c + 3)
      }
      print line
    }' "$popmap" "$geno" > "${base}_${pop}.txt"
  echo "$pop: $(wc -l < "${base}_${pop}_ids.txt") individuals -> ${base}_${pop}.txt"
done
