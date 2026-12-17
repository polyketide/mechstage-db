"""Read-only SQLite/FTS5 query helpers and repository self-auditor."""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import json
import re
import sqlite3
import tempfile
from pathlib import Path
from typing import Any

from .build_db import build_sqlite, repo_root_from

CJK_RE = re.compile(r"[\u3000-\u30ff\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff\uff01-\uff60]")
USERS_RE = re.compile(chr(47) + "Us" + "ers/|/ho" + "me/")
BARE_H_RE = re.compile(r"^\[H\+(?::\d+)?\]$")


def ro_conn(db_path: Path) -> sqlite3.Connection:
    con = sqlite3.connect("file:" + str(db_path) + "?mode=ro&immutable=1", uri=True)
    con.row_factory = sqlite3.Row
    return con


def ensure_db(root: Path, db_path: Path | None = None) -> Path:
    if db_path is not None and db_path.is_file():
        return db_path
    default_db = root / "mechstage_db.sqlite"
    if db_path is None and default_db.is_file():
        return default_db
    target = db_path or (Path(tempfile.gettempdir()) / "mechstage_db_readonly_cache.sqlite")
    if not target.is_file():
        build_sqlite(root / "data", target)
    return target


def query_stats(db_path: Path) -> dict[str, Any]:
    con = ro_conn(db_path)
    try:
        tables = [
            r[0]
            for r in con.execute(
                "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'en_search_fts%' ORDER BY name"
            )
        ]
        counts = {t: con.execute('SELECT COUNT(*) FROM "' + t + '"').fetchone()[0] for t in tables}
        cohorts = {
            r[0]: r[1]
            for r in con.execute("SELECT cohort, COUNT(*) FROM stage_reaction_records GROUP BY cohort ORDER BY cohort")
        }
        fts = con.execute("SELECT COUNT(*) FROM en_search_fts").fetchone()[0]
    finally:
        con.close()
    return {"table_counts": counts, "stage_cohorts": cohorts, "fts_rows": fts}


def query_search(db_path: Path, query: str, limit: int = 10) -> list[dict[str, Any]]:
    con = ro_conn(db_path)
    try:
        q = query.strip()
        try:
            rows = [
                dict(r)
                for r in con.execute(
                    "SELECT doc_type, doc_id, cohort_or_source, title, subtitle, substr(body, 1, 220) AS snippet "
                    "FROM en_search_fts WHERE en_search_fts MATCH ? ORDER BY rank LIMIT ?",
                    (q, limit),
                )
            ]
        except sqlite3.OperationalError:
            like_q = "%" + q + "%"
            rows = [
                dict(r)
                for r in con.execute(
                    "SELECT doc_type, doc_id, cohort_or_source, title, subtitle, substr(body, 1, 220) AS snippet "
                    "FROM en_search_fts WHERE title LIKE ? OR body LIKE ? LIMIT ?",
                    (like_q, like_q, limit),
                )
            ]
    finally:
        con.close()
    return rows


def query_stage(db_path: Path, id_or_query: str, limit: int = 10) -> list[dict[str, Any]]:
    con = ro_conn(db_path)
    try:
        q = id_or_query.strip()
        rows = [
            dict(r)
            for r in con.execute(
                "SELECT reaction_id, case_id, cohort, stage_id, reaction_type, is_workup, validation_mode, "
                "title, conditions, evidence, n_steps, n_arrows, n_arrows_1e, s4_exact_steps, alt_kekule_exact_steps "
                "FROM stage_reaction_records WHERE reaction_id = ? OR case_id = ? LIMIT ?",
                (q, q, limit),
            )
        ]
        if not rows:
            like = "%" + q + "%"
            rows = [
                dict(r)
                for r in con.execute(
                    "SELECT reaction_id, case_id, cohort, stage_id, reaction_type, is_workup, validation_mode, "
                    "title, conditions, evidence, n_steps, n_arrows, n_arrows_1e, s4_exact_steps, alt_kekule_exact_steps "
                    "FROM stage_reaction_records WHERE title LIKE ? OR conditions LIKE ? OR reaction_id LIKE ? LIMIT ?",
                    (like, like, like, limit),
                )
            ]
    finally:
        con.close()
    return rows


def query_arrows(db_path: Path, query: str, limit: int = 10) -> list[dict[str, Any]]:
    con = ro_conn(db_path)
    try:
        q = query.strip()
        like = "%" + q + "%"
        rows = [
            dict(r)
            for r in con.execute(
                "SELECT reaction_id, case_id, cohort, step_id, kind, description, replay_s4, replay_alt_kekule, arrows_json "
                "FROM stage_elementary_steps WHERE reaction_id = ? OR case_id = ? OR description LIKE ? OR anchor LIKE ? LIMIT ?",
                (q, q, like, like, limit),
            )
        ]
        for r in rows:
            r["arrows"] = json.loads(r.pop("arrows_json") or "[]")
    finally:
        con.close()
    return rows


def query_compound(db_path: Path, query: str, limit: int = 10) -> list[dict[str, Any]]:
    con = ro_conn(db_path)
    try:
        q = query.strip()
        like = "%" + q + "%"
        return [
            dict(r)
            for r in con.execute(
                "SELECT name, inchikey, inchikey14, canonical_smiles, formula, heavy_atoms, sources "
                "FROM validated_compounds WHERE name LIKE ? OR inchikey LIKE ? OR inchikey14 = ? LIMIT ?",
                (like, like, q[:14], limit),
            )
        ]
    finally:
        con.close()


def query_benchmark(db_path: Path, query: str, limit: int = 10) -> dict[str, Any]:
    con = ro_conn(db_path)
    try:
        q = query.strip()
        like = "%" + q + "%"
        cd_hits = [
            dict(r)
            for r in con.execute(
                "SELECT fig_key, benchmark_cohort, category, lit_or_ref_id, doi, tool, ready_for_render, stereo_status "
                "FROM lit_chemdraw_specs WHERE fig_key LIKE ? OR doi LIKE ? OR inchikeys_json LIKE ? LIMIT ?",
                (like, like, like, limit),
            )
        ]
        py_hits = [
            dict(r)
            for r in con.execute(
                "SELECT case_id, paper_id, pdb_id, doi, mechanism_family, blind_hit_v020, blind_hit_v021, "
                "catalytic_recall_v020, catalytic_recall_v021, guided_twin_ok "
                "FROM pymol_3d_mech_crossval WHERE case_id LIKE ? OR pdb_id LIKE ? OR doi LIKE ? OR mechanism_family LIKE ? LIMIT ?",
                (like, like, like, like, limit),
            )
        ]
    finally:
        con.close()
    return {"lit_chemdraw_specs": cd_hits, "pymol_3d_crossval": py_hits}


def audit_repo(root: Path) -> dict[str, Any]:
    """Run stdlib-only hygiene & data-invariant audit across `root`."""
    cjk_hits = 0
    path_hits = 0
    image_files = 0
    bare_h = 0
    records = 0
    concrete = 0
    query_carrier = 0

    for p in sorted(root.rglob("*")):
        rel = p.relative_to(root).as_posix()
        if rel.startswith((".git/", "site/", ".pytest_cache/", "__pycache__/")):
            continue
        if CJK_RE.search(rel):
            cjk_hits += 1
        if not p.is_file():
            continue
        if p.suffix.lower() in (".png", ".jpg", ".jpeg"):
            image_files += 1
            continue
        if p.suffix.lower() in (".json", ".jsonl", ".csv", ".md", ".py", ".yml", ".yaml", ".svg", ".toml", ".sh", ".html", ".txt"):
            txt = p.read_text(encoding="utf-8", errors="ignore")
            if CJK_RE.search(txt):
                cjk_hits += 1
            if USERS_RE.search(txt):
                path_hits += 1

    rxn_file = root / "data" / "stage_mechanisms" / "reaction_records.jsonl"
    f3_ik = ""
    allowed_cohorts = {"mcsa_catalytic_open", "literature_mechanisms", "canonical_archetypes", "enzymology_open", "literature_biosyn_open", "literature_modern", "orgsyn_open"}
    unknown_cohorts = 0
    lit_doi_records = 0
    with rxn_file.open(encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            r = json.loads(line)
            records += 1
            if r.get("cohort") not in allowed_cohorts:
                unknown_cohorts += 1
            if r.get("cohort") == "literature_mechanisms" and (r.get("literature") or {}).get("doi"):
                lit_doi_records += 1
            if r.get("validation_mode") == "query_carrier":
                query_carrier += 1
            else:
                concrete += 1
            if r.get("case_id") == "fold_chorismate_claisen":
                sp2 = next(sp for sp in r["species"] if sp["id"] == "sp_02")
                f3_ik = sp2.get("inchikey", "")
            for sp in r.get("species") or []:
                sm = str(sp.get("smiles") or "").strip()
                ms = str(sp.get("mapped_smiles") or "").strip()
                if sm in ("[H+]", "H+") or BARE_H_RE.match(ms):
                    bare_h += 1

    assert records == 1378 and concrete == 1058 and query_carrier == 320
    assert unknown_cohorts == 0 and lit_doi_records >= 393
    assert bare_h == 0 and cjk_hits == 0 and path_hits == 0 and image_files == 0
    assert f3_ik == "FPWMCUPFBRFMLH-XGAOUMNUSA-N"
    return {
        "records": records,
        "concrete": concrete,
        "query_carrier": query_carrier,
        "literature_doi_records": lit_doi_records,
        "bare_h": bare_h,
        "cjk_hits": cjk_hits,
        "abs_path_hits": path_hits,
        "image_files": image_files,
        "finding_f3_inchikey": f3_ik,
        "audit": "PASS",
    }


def run_selftest(root: Path | None = None) -> dict[str, Any]:
    r = repo_root_from(root)
    audit = audit_repo(r)
    with tempfile.TemporaryDirectory() as td:
        tmp_db = Path(td) / "test_mechstage.sqlite"
        binfo = build_sqlite(r / "data", tmp_db)
        st = query_stats(tmp_db)
        s_hits = query_search(tmp_db, "chorismate", 3)
        st_hits = query_stage(tmp_db, "fold_chorismate_claisen-S1", 2)
        ar_hits = query_arrows(tmp_db, "osyn0003-S1", 3)
        c_hits = query_compound(tmp_db, "prephenic acid", 3)
        b_hits = query_benchmark(tmp_db, "10.1002", 3)
        assert st["stage_cohorts"]["literature_mechanisms"] == 395
        assert len(s_hits) >= 1 and len(st_hits) == 1 and len(ar_hits) >= 1
        assert len(c_hits) >= 1 and len(b_hits["lit_chemdraw_specs"]) >= 1
    return {"audit": audit, "sqlite_build": binfo, "selftest": "PASS"}
