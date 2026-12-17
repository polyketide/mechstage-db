"""Command-line interface for `mechstage-db` (zero external dependencies)."""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import argparse
import json
from pathlib import Path

from . import __version__
from .build_db import build_sqlite, repo_root_from
from .query import (
    audit_repo,
    ensure_db,
    query_arrows,
    query_benchmark,
    query_compound,
    query_search,
    query_stage,
    query_stats,
    run_selftest,
)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="mechstage-db",
        description="100%-English Stage, Workup & Biosynthesis Mechanism Database CLI",
    )
    parser.add_argument("--version", action="store_true", help="Print package version and exit")
    parser.add_argument("--selftest", action="store_true", help="Run full offline selftest and exit")
    parser.add_argument("--db", default=None, help="Optional SQLite path (relative or absolute)")

    sub = parser.add_subparsers(dest="cmd")

    sp_build = sub.add_parser("build-db", help="Build unified SQLite + FTS5 database from data/")
    sp_build.add_argument("-o", "--out", default="mechstage_db.sqlite", help="Output SQLite file path")

    sub.add_parser("stats", help="Show table counts and stage cohort breakdown")

    sp_s = sub.add_parser("search", help="Full-text search across stages, textbooks, compounds, M-CSA, MITE & benchmarks")
    sp_s.add_argument("query")
    sp_s.add_argument("--limit", type=int, default=10)

    sp_st = sub.add_parser("stage", help="Inspect stage reaction records by reaction_id, case_id, or keyword")
    sp_st.add_argument("id_or_query")
    sp_st.add_argument("--limit", type=int, default=10)

    sp_ar = sub.add_parser("arrows", help="Inspect elementary electron-pushing steps and arrow tables")
    sp_ar.add_argument("query")
    sp_ar.add_argument("--limit", type=int, default=10)

    sp_c = sub.add_parser("compound", help="Search RDKit-validated compounds by name or InChIKey")
    sp_c.add_argument("query")
    sp_c.add_argument("--limit", type=int, default=10)

    sp_b = sub.add_parser("benchmark", help="Query DOI-anchored ChemDraw specs and 3D cross-validation benchmarks")
    sp_b.add_argument("query")
    sp_b.add_argument("--limit", type=int, default=10)

    sp_au = sub.add_parser("audit", help="Run zero-CJK, zero-path, zero-bare-[H+] repository audit")
    sp_au.add_argument("path", nargs="?", default=".")

    args = parser.parse_args(argv)
    if args.version:
        print("mechstage-db " + __version__)
        return 0
    if args.selftest:
        res = run_selftest()
        print(json.dumps(res, indent=2))
        return 0

    root = repo_root_from()
    if args.cmd == "build-db":
        info = build_sqlite(root / "data", Path(args.out))
        print(json.dumps(info, indent=2))
        return 0
    if args.cmd == "audit":
        info = audit_repo(Path(args.path))
        print(json.dumps(info, indent=2))
        return 0

    db_arg = Path(args.db) if args.db else None
    db_path = ensure_db(root, db_arg)

    if args.cmd == "stats":
        print(json.dumps(query_stats(db_path), indent=2))
        return 0
    if args.cmd == "search":
        print(json.dumps({"query": args.query, "results": query_search(db_path, args.query, args.limit)}, indent=2))
        return 0
    if args.cmd == "stage":
        print(json.dumps({"query": args.id_or_query, "records": query_stage(db_path, args.id_or_query, args.limit)}, indent=2))
        return 0
    if args.cmd == "arrows":
        print(json.dumps({"query": args.query, "steps": query_arrows(db_path, args.query, args.limit)}, indent=2))
        return 0
    if args.cmd == "compound":
        print(json.dumps({"query": args.query, "compounds": query_compound(db_path, args.query, args.limit)}, indent=2))
        return 0
    if args.cmd == "benchmark":
        print(json.dumps(query_benchmark(db_path, args.query, args.limit), indent=2))
        return 0

    parser.print_help()
    return 2
