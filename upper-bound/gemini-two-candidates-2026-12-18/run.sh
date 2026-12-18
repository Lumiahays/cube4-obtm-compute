#!/bin/bash
set -euo pipefail
TABLE=$(realpath "${1:?need official all_distances.nibble}"); shift
sha256sum -c SHA256SUMS
test "$(stat -c %s "$TABLE")" = 3451246063
printf '%s  %s\n' c7dc31621c3b6b398bd223dd5cd768d11d510eafcab10375900309dbe4b771c2 "$TABLE" | sha256sum -c -
uname -m; g++ --version | sed -n '1p'; python3 --version
grep -q -w bmi2 /proc/cpuinfo
echo SANDBOX_OK
sed '/^int main(int argc/,$d' compact/check.cpp >compact/direct_check.cpp
cat direct_main.inc >>compact/direct_check.cpp
g++ -std=c++20 -O3 -march=native -fopenmp -pthread pilot_d5.cpp -o pilot_d5
g++ -std=c++20 -O3 -march=native -fopenmp -pthread compact/direct_check.cpp -o direct_check
if (($#==0)); then set -- NBX4608 NBX4804; fi
for n in "$@"; do
 case "$n" in NBX4608|NBX4804) ;; *) exit 2;; esac
 mkdir -p "$n"; ln -sf ../frozen.tsv "$n/frozen.tsv"; ln -sf ../model.txt "$n/model.txt"
 (cd "$n"; timeout 150 ../pilot_d5 "$TABLE" 4 full k27 10 "$n" >generation.log 2>&1)
 grep -F "  $n/" expected_words.sha | sha256sum -c - | tee "$n/wordhash.log"
 python3 replay_d10_44.py "$n" | tee "$n/replay.log"
 tail -n+2 "$n/${n}_k27_full4.tsv" | cut -f1 >"$n/cuts.txt"
 sha256sum "$n/cuts.txt" "$n/${n}_k27_full4.tsv" "$TABLE" >"$n/computed.sha"
 p=$(awk -v n="$n" '$1==n{print $6}' many.tsv)
 timeout 300 ./direct_check "$n/cuts.txt" "$n" 24000000000 600000000 2 "$p" 0 | tee "$n/check.log"
done
