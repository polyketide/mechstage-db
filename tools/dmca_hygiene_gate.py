#!/usr/bin/env python3
"""Zero-tolerance DMCA, provenance, and copyright-hygiene gate for mechstage-db v1.0."""
from __future__ import annotations

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent

FORBIDDEN_GLOBAL = {
    "textbook_cohort_or_publisher": re.compile(
        r"\b(dewick|dewick_3ed|mcmurry_begley|mcmurry-bio|kagaku-dojin|enshu de manabu|fukuyama_304|fukuyama_gm|book_problem_id|primary_book)\b",
        re.I,
    ),
    "textbook_problem_title": re.compile(
        r"Group Meeting Problems|\bProblem\s+\d+\.\d+\s*:|\bmb_[AP]\d+|\bdw_[A-Z]_\d+",
        re.I,
    ),
    "local_machine_path": re.compile(
        chr(47) + r"Us" + r"ers/|" + chr(47) + r"ho" + r"me/|Ai4Science|\.chemvenv|_gemini-workspace|enzyme-research-agent",
        re.I,
    ),
    "cjk_character": re.compile(r"[\u3000-\u30ff\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff\uff01-\uff60]"),
}

ALLOW_EXTERNAL_BENCH_OR_PRIMARY_AUTHOR = {
    "eval_adapters/fukuyamabench_adapter.py",
    "README.md",
    "THIRD_PARTY_NOTICES.md",
    "DATA_GOVERNANCE_AND_TAKEDOWN.md",
    "tests/test_mechstage_db.py",
}
PRIMARY_FUKUYAMA_PAPER_RX = re.compile(r"Fukuyama,\s*T\.|Fukuyama nosyl", re.I)

SCAN_EXTS = {".py", ".sh", ".md", ".json", ".jsonl", ".csv", ".yml", ".yaml", ".toml", ".txt", ".svg"}

def main() -> int:
    violations = []
    scanned = 0

    # 1. Ensure data/textbooks/ does NOT exist
    if (ROOT / "data" / "textbooks").exists():
        violations.append("data/textbooks/ directory MUST NOT exist in public mechstage-db v1.0")

    # 2. Zero image files (.png/.jpg/.jpeg)
    for p in sorted(ROOT.rglob("*")):
        rel = p.relative_to(ROOT).as_posix()
        if rel.startswith((".git/", "site/", "__pycache__/", ".pytest_cache/")):
            continue
        if not p.is_file():
            continue
        if p.suffix.lower() in (".png", ".jpg", ".jpeg"):
            violations.append(f"{rel} [forbidden_image] scanned/raster image not permitted")
            continue
        if rel == "tools/dmca_hygiene_gate.py":
            continue
        if p.suffix.lower() not in SCAN_EXTS:
            continue
        scanned += 1
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for lineno, line in enumerate(txt.splitlines(), 1):
            for rule, rx in FORBIDDEN_GLOBAL.items():
                m = rx.search(line)
                if m:
                    violations.append(f"{rel}:{lineno} [{rule}] matched={m.group(0)!r}")
            if rel not in ALLOW_EXTERNAL_BENCH_OR_PRIMARY_AUTHOR and re.search(r"\bfukuyama\b", line, re.I) and not PRIMARY_FUKUYAMA_PAPER_RX.search(line):
                violations.append(f"{rel}:{lineno} [fukuyama_outside_adapter] {line[:90]}")

    # 3. Validate 100% of stage_mechanisms records carry legal provenance & 0 bare [H+]
    rxn_p = ROOT / "data" / "stage_mechanisms" / "reaction_records.jsonl"
    bare_h = re.compile(r"^\[H\+(?::\d+)?\]$")
    n_recs = 0
    for lineno, line in enumerate(rxn_p.open(encoding="utf-8"), 1):
        if not line.strip():
            continue
        r = json.loads(line)
        n_recs += 1
        lit = r.get("literature") or {}
        has_prov = bool(
            lit.get("doi")
            or lit.get("mcsa_id")
            or lit.get("mite_accession")
            or lit.get("mibig_accession")
            or lit.get("citation_status") in ("legacy_print_journal_no_publisher_doi", "canonical_public_domain_archetype")
        )
        if not has_prov:
            violations.append(f"reaction_records.jsonl:{lineno} ({r.get('reaction_id')}) missing open/primary provenance")
        if "book_problem_id" in lit:
            violations.append(f"reaction_records.jsonl:{lineno} ({r.get('reaction_id')}) retains book_problem_id")
        for sp in r.get("species") or []:
            sm = str(sp.get("smiles") or "").strip()
            ms = str(sp.get("mapped_smiles") or "").strip()
            if sm in ("[H+]", "H+") or bare_h.match(ms):
                violations.append(f"reaction_records.jsonl:{lineno} ({r.get('reaction_id')}) bare [H+] detected")

    if violations:
        print(f"DMCA HYGIENE GATE FAILED — {len(violations)} violation(s) across {scanned} files ({n_recs} stages):")
        for v in violations[:40]:
            print("  FAIL ", v)
        if len(violations) > 40:
            print(f"  ... ({len(violations) - 40} more)")
        return 1
    print(f"DMCA HYGIENE GATE PASS — 0 violations across {scanned} files and {n_recs} stage records")
    return 0

if __name__ == "__main__":
    sys.exit(main())
