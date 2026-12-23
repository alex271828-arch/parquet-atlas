#!/bin/sh
# A small end-to-end calculation. Activate the Python environment first.
set -eu
cd "$(dirname "$0")/.."
work=${1:-work/triangles}
jobs=${JOBS:-2}
if [ -e "$work" ]; then
    echo "Choose a new destination. $work already exists." >&2
    exit 1
fi
mkdir -p "$work"
software/census-2.0/census 3 --deep --workers "$jobs" --output "$work/census"
software/filter-2.1/filter 3 --input "$work/census" --output "$work/filter/pass-03" --workers "$jobs"
cmp "$work/filter/pass-03/3FDE.jsonl" output/srp-filter-2.1/run-001/pass-03/3FDE.jsonl
python3 -B tools/records.py extract "$work/swift" --pass 3 --filter "$work/filter" --inputs-only
solver=software/universal-swift/universal-swift
"$solver" "$work/swift/inputs" --jobs "$jobs" --out "$work/swift/results"
software/swift-coordinates/swift-coordinates "$work/swift" --out "$work/coordinates" --jobs "$jobs"
python3 -B software/swift-coordinates/audit.py "$work/swift" "$work/coordinates"
python3 -B tools/records.py extract "$work/reference" --case 3FDE1
"$solver" "$work/swift/inputs/3FDE1.json" --replay "$work/reference/results/3FDE1.json"
