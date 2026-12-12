#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for d in global325 night56 refined261 local145 map9-seeds481 final3-8501/large mixture216 extend100 compare67249
do
  src=global325
  case "$d" in mixture216|extend100|compare67249) src=mixture216;; esac
  g++ -O3 -march=native -std=c++17 "results/$src/insert.cpp" -o "results/$d/insert"
  g++ -O3 -march=native -std=c++17 results/global325/compress.cpp -o "results/$d/compress"
done
for d in final3-8501/slow B48C32-final4-20000 Map06-final4-20000
do
  g++ -O3 -march=native -std=c++17 "results/$d/compress.cpp" -o "results/$d/compress"
done
