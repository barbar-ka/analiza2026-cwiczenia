#!/usr/bin/env bash
# Wypisuje sciezki 4 katalogow projekt_demo.
set -euo pipefail

for f in projekt_demo/{dane/raw,wyniki,skrypty,logi}; do
  echo "$f"
done
