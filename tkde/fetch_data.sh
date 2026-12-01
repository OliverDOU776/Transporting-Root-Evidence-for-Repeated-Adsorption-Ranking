#!/bin/bash
# Rebuild the processed adsorption pools that the experiments load, from the public sources, and check each output against
# the SHA-256 recorded when the paper's runs were made.
#
#   NIST ISODB pools (not redistributed here; licence for redistribution not established):
#     data/processed_nist/nist.json                    (CO2 pairs; read by the code as c13/data/nist.json, a symlink)
#     data/processed_nist_multi/nist_multi.json        (other gas pairs)
#   Source: NIST/ARPA-E Database of Novel and Emerging Adsorbent Materials, GitHub mirror NIST-ISODB/isodb-library,
#   commit 9e1ee472967d66ec7845e23c5d5b986eca5ff020 (54,419 isotherm JSON records).
#
#   cDFT pool (shipped in this folder; CC-BY-4.0; rebuilt only with --cdft):
#     data/processed_granderath/cdft_ch4n2.json
#   Source: Granderath et al., Zenodo 10.5281/zenodo.21132903, file CoRE_MOF_cDFT_isotherms.zip.
#
# Usage (from this folder):
#   bash fetch_data.sh                 download the ISODB snapshot (18 MB; ~330 MB unpacked) and build both NIST pools
#   bash fetch_data.sh --cdft          also download the cDFT zip (31 MB) and rebuild the cDFT pool
# Offline / already downloaded copies:
#   ISODB_SRC=<folder holding Library/ of the snapshot> bash fetch_data.sh
#   CDFT_ZIP=<path to CoRE_MOF_cDFT_isotherms.zip>      bash fetch_data.sh --cdft
# Environment: PYTHON (default python3; needs numpy).
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
ISODB_COMMIT=9e1ee472967d66ec7845e23c5d5b986eca5ff020
CDFT_ZIP_SHA=639768b6d9ab69d86f893bebcbee5d302b8991b78e8867f711a73cebbd27631f
WANT_NIST=4038035763aeb0a795ca65ae649c57b347a9c38011aa5153043d7519d1fdcbdc
WANT_MULTI=58e55d4247fe6b8ad713d68753f900fc7757c6d9a0e959e00c964b22c4659a2f
WANT_CDFT=bb9423d516f2aa0d2cd6729903476f9abb818bb9ba73b890c9a09b4acc84d6cf
DO_CDFT=0; [ "${1:-}" = "--cdft" ] && DO_CDFT=1

check() {  # file expected-sha256
  local got; got=$(sha256sum "$1" | cut -d' ' -f1)
  if [ "$got" = "$2" ]; then echo "OK        $1  $got"; else echo "MISMATCH  $1  got $got, expected $2"; return 1; fi
}

mkdir -p data/raw
# 1) ISODB snapshot at data/raw/isodb_frozen/Library (the path prepare_nist_multi.py reads and records in each curve)
if [ ! -d data/raw/isodb_frozen/Library ]; then
  if [ -n "${ISODB_SRC:-}" ]; then
    ln -s "$(cd "$ISODB_SRC" && pwd)" data/raw/isodb_frozen
  else
    curl -L --fail -o data/raw/isodb-library-$ISODB_COMMIT.tar.gz \
      "https://github.com/NIST-ISODB/isodb-library/archive/$ISODB_COMMIT.tar.gz"
    tar -xzf data/raw/isodb-library-$ISODB_COMMIT.tar.gz -C data/raw
    mv data/raw/isodb-library-$ISODB_COMMIT data/raw/isodb_frozen
  fi
fi
n=$(find -L data/raw/isodb_frozen/Library -name '*.json' | wc -l)
echo "ISODB snapshot: $n JSON files (expected 54419)"
# 2) CO2 pools: prepare_nist_rooted.py <root> <dest> reads <root>/data/nist_snapshot/Library
mkdir -p data/nist_root/data/nist_snapshot
[ -e data/nist_root/data/nist_snapshot/Library ] || ln -s ../../../raw/isodb_frozen/Library data/nist_root/data/nist_snapshot/Library
"$PY" -B code/prep/prepare_nist_rooted.py data/nist_root data/processed_nist > /dev/null
mkdir -p c13/data
[ -e c13/data/nist.json ] || ln -s ../../data/processed_nist/nist.json c13/data/nist.json
# 3) other gas pairs
"$PY" -B code/prep/prepare_nist_multi.py > /dev/null
# 4) cDFT pool (optional; the shipped file is the one the runs used)
if [ $DO_CDFT = 1 ]; then
  Z=data/raw/zenodo21132903_granderath_cdft/CoRE_MOF_cDFT_isotherms.zip; mkdir -p "$(dirname $Z)"
  if [ ! -e $Z ]; then
    if [ -n "${CDFT_ZIP:-}" ]; then ln -s "$(cd "$(dirname "$CDFT_ZIP")" && pwd)/$(basename "$CDFT_ZIP")" $Z
    else curl -L --fail -o $Z "https://zenodo.org/records/21132903/files/CoRE_MOF_cDFT_isotherms.zip?download=1"; fi
  fi
  check $Z $CDFT_ZIP_SHA
  "$PY" -B code/prep/prepare_granderath.py > /dev/null
fi
# 5) the outputs must be byte-identical to the pools the paper's runs loaded
rc=0
check data/processed_nist/nist.json $WANT_NIST || rc=1
check c13/data/nist.json $WANT_NIST || rc=1
check data/processed_nist_multi/nist_multi.json $WANT_MULTI || rc=1
check data/processed_granderath/cdft_ch4n2.json $WANT_CDFT || rc=1
exit $rc
