#!/usr/bin/env bash
# ClawBio rnaseq-de (PyDESeq2) on every <tag>_counts.csv in <inputs>; keeps one result table per tag. Usage: 11_run_de.sh <inputs> <runs>
set -uo pipefail
P="$(cd "$(dirname "$0")" && pwd)"; IN="$(cd "$1" && pwd)"; mkdir -p "$2"; OUT="$(cd "$2" && pwd)"
run_one() {
  tag="$1"; d="$OUT/$tag"; [ -f "$OUT/$tag.csv" ] && return 0
  case "$tag" in *__Discovery|*__Replication) f="~ sex + age + condition";; *) f="~ sex + age + cohort + condition";; esac
  "$P/clawbio_run.sh" rnaseq-de/rnaseq_de.py --counts "$IN/${tag}_counts.csv" --metadata "$IN/${tag}_metadata.csv" \
    --formula "$f" --contrast "condition,CDinfl,Healthy" --backend pydeseq2 --output "$d" > "$OUT/$tag.log" 2>&1
  if [ -f "$d/tables/de_results.csv" ]; then cp "$d/tables/de_results.csv" "$OUT/$tag.csv"; rm -rf "$d"; echo "ok $tag"; else echo "FAILED $tag"; fi
}
export -f run_one; export P IN OUT
ls "$IN" | grep _counts.csv | sed 's/_counts.csv//' | xargs -P 4 -I{} bash -c 'run_one {}'
