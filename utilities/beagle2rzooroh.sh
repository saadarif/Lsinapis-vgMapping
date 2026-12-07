#!/usr/bin/env bash
# Convert an ANGSD beagle file (-doGlf 2) to RZooRoH input, using only standard command-line tools.
#
# Usage:  bash beagle_to_rzooroh.sh mydata.beagle.gz mydata_rzooroh.txt [gl|gp]
#   gl (default): ANGSD likelihoods converted to Phred scores  -> zoodata(..., zformat = "gl")
#   gp          : values kept as they are (posterior probs)    -> zoodata(..., zformat = "gp")
#
# In : marker(chr_pos) allele1 allele2  Ind0 Ind0 Ind0  Ind1 Ind1 Ind1 ...   (header line)
# Out: chr pos  g11 g12 g22  g11 g12 g22 ...                                (no header)
#      missing genotypes (ANGSD's 0.333333 x3) written as 0 0 0; sorted by chr then pos

set -euo pipefail

in=${1:?give the input .beagle.gz file}
out=${2:?give the output file name}
fmt=${3:-gl}

gzip -cdf "$in" | awk -v fmt="$fmt" '
function abs(x) { return x < 0 ? -x : x }
function phred(p,   q) {
  if (p <= 0) return 255                 # ANGSD prints 0.000000 for very unlikely genotypes
  q = -10 * log(p) / log(10)
  if (q > 255) return 255
  if (q < 0.005) return 0
  return sprintf("%.2f", q)
}
NR == 1 {
  if ((NF - 3) % 3 != 0) { print "ERROR: unexpected number of columns in header" > "/dev/stderr"; exit 1 }
  nind = (NF - 3) / 3
  next
}
{
  # split chr_pos on the LAST underscore (scaffold names often contain "_")
  pos = $1; sub(/.*_/, "", pos)
  chr = substr($1, 1, length($1) - length(pos) - 1)
  line = chr " " pos
  for (i = 4; i <= NF; i += 3) {
    a = $i; b = $(i+1); c = $(i+2)
    if (abs(a - 1/3) < 1e-4 && abs(b - 1/3) < 1e-4 && abs(c - 1/3) < 1e-4) {
      line = line " 0 0 0"; nmiss++
    } else if (fmt == "gl") {
      line = line " " phred(a) " " phred(b) " " phred(c)
    } else {
      line = line " " a " " b " " c
    }
  }
  print line
}
END {
  if (NR > 1) printf "%d individuals, %d sites, %.1f%% genotypes missing\n",
                     nind, NR - 1, 100 * nmiss / (nind * (NR - 1)) > "/dev/stderr"
}' | LC_ALL=C sort -t ' ' -k1,1 -k2,2n > "$out"
