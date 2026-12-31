#!/usr/bin/env bash
# Download the public inputs into multilink/ and data/ and check their SHA-256.
# Usage: bash src/get_inputs.sh
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); cd "$REPO"
get() { local url=$1 out=$2 sum=$3
  mkdir -p "$(dirname "$out")"
  [ -f "$out" ] || { echo "downloading $out"; curl -fsSL --retry 3 --max-time 900 -o "$out.part" "$url"; mv "$out.part" "$out"; }
  echo "$sum  $out" | sha256sum -c -; }

get https://multilink.donders.ru.nl/assets/2024/09/multilink-v2.2.0-release.zip multilink/multilink-v2.2.0-release.zip efac61085dac49718b3267d768114c8af721a1f5801f8971fb4221c51275c74d
get https://raw.githubusercontent.com/chaouch-orozco/Individual-factors-in-bilingual-word-recognition/4b13448360e90d5c971411133f484e5a9a8819cb/ldtset.csv data/co2021/ldtset.csv 8a397b6417c744a2a1e1613a43d455b7d059e9880909245a503ea10bd65aeb21
get https://osf.io/download/bkw9s/ data/co2023/ldt.data.immersion.csv 0fa69de03c8b15c7303fef1230aa4ec80f592aa35b44de8b8df3c89c81809b14
V='?view_only=52e6eb7edb8244f88033107377e9297e'
get "https://osf.io/download/m2dwh/$V" data/dijkstra2023/Dataset_CogNei_Exp1_40pp.txt f13b6e9b2bfe22e82df949ed7345f7c3f8bc63d30b54baf5889204c7f750d183
get "https://osf.io/download/mg5cr/$V" data/dijkstra2023/Dataset_CogNei_Exp2_40pp.txt 0d9861ef3e2e71ced77334d06e2b16a924936d69ba785968e007a6e87e5ee8ae

[ -d multilink/release ] || unzip -q multilink/multilink-v2.2.0-release.zip -d multilink/unpacked
if [ ! -d multilink/release ]; then
  jar=$(find multilink/unpacked -name multilink-v2.2.0.jar | head -1)
  mv "$(dirname "$jar")" multilink/release; rm -rf multilink/unpacked
fi
ls multilink/release/multilink-v2.2.0.jar multilink/release/simulations/example/parameters.json
echo "inputs ready"
