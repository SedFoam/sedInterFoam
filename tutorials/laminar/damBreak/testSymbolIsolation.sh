#!/bin/bash
# Exercise dynamic loading in sedInterFoam and reject duplicate RTS entries.
set -euo pipefail

cd "${0%/*}" || exit 1

log=log.symbolIsolation

sedInterFoam \
    -lib fieldFunctionObjects \
    -lib sampling \
    2>&1 | tee "$log"

grep -q '^End$' "$log"

if grep -E 'Duplicate entry .* in runtime table dragModel' "$log"
then
    echo "Duplicate dragModel runtime-table entry detected" >&2
    exit 1
fi
