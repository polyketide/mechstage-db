#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
python3 -m mechstage_db build-db -o /tmp/mechstage_demo.sqlite
python3 -m mechstage_db --db /tmp/mechstage_demo.sqlite stats
python3 -m mechstage_db --db /tmp/mechstage_demo.sqlite stage "mcsa_0001-S1"
python3 -m mechstage_db --db /tmp/mechstage_demo.sqlite stage "osyn0003-S1"
python3 -m mechstage_db --db /tmp/mechstage_demo.sqlite stage "fold_chorismate_claisen-S1"
python3 tools/dmca_hygiene_gate.py
rm -f /tmp/mechstage_demo.sqlite
