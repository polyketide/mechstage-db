"""Zero-dependency stdlib unit tests for `mechstage-db` v1.0.0."""
from __future__ import annotations

import sys
sys.dont_write_bytecode = True

import ast
import json
import re
import subprocess
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from mechstage_db.build_db import build_sqlite
from mechstage_db.cli import main as cli_main
from mechstage_db.query import (
    audit_repo,
    query_arrows,
    query_benchmark,
    query_compound,
    query_search,
    query_stage,
    query_stats,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


class TestMechstageDB(unittest.TestCase):
    def test_repo_audit_and_invariants(self) -> None:
        res = audit_repo(REPO_ROOT)
        self.assertEqual(res["records"], 1378)
        self.assertEqual(res["concrete"], 1058)
        self.assertEqual(res["query_carrier"], 320)
        self.assertEqual(res["bare_h"], 0)
        self.assertEqual(res["cjk_hits"], 0)
        self.assertEqual(res["abs_path_hits"], 0)
        self.assertEqual(res["image_files"], 0)
        self.assertEqual(res["finding_f3_inchikey"], "FPWMCUPFBRFMLH-XGAOUMNUSA-N")

    def test_dmca_hygiene_gate_pass(self) -> None:
        r = subprocess.run([sys.executable, str(REPO_ROOT / "tools" / "dmca_hygiene_gate.py")], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_external_eval_adapter_selftest(self) -> None:
        r = subprocess.run([sys.executable, str(REPO_ROOT / "eval_adapters" / "fukuyamabench_adapter.py"), "--selftest"], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_python310_ast_and_svg_xml(self) -> None:
        for p in sorted(REPO_ROOT.rglob("*.py")):
            if "site" in p.parts:
                continue
            ast.parse(p.read_text(encoding="utf-8"), filename=str(p), feature_version=(3, 10))
        hero = REPO_ROOT / "assets" / "hero.svg"
        self.assertTrue(hero.is_file())
        ET.fromstring(hero.read_text(encoding="utf-8"))

    def test_build_and_query_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            db_path = Path(td) / "mechstage.sqlite"
            info = build_sqlite(REPO_ROOT / "data", db_path)
            self.assertEqual(info["journal_mode"].lower(), "delete")
            st = query_stats(db_path)
            self.assertEqual(st["table_counts"]["stage_reaction_records"], 1378)
            self.assertEqual(st["stage_cohorts"]["mcsa_catalytic_open"], 529)
            self.assertEqual(st["stage_cohorts"]["literature_mechanisms"], 395)
            self.assertEqual(st["stage_cohorts"]["orgsyn_open"], 25)
            self.assertEqual(st["stage_cohorts"]["literature_modern"], 38)
            self.assertEqual(st["stage_cohorts"]["literature_biosyn_open"], 123)
            hits = query_search(db_path, "chorismate", 5)
            self.assertGreaterEqual(len(hits), 1)
            lit_hit = query_stage(db_path, "lm0109-S1", 2)
            self.assertEqual(len(lit_hit), 1)
            os_hit = query_stage(db_path, "osyn0001-S1", 2)
            self.assertEqual(len(os_hit), 1)
            mcsa_hit = query_stage(db_path, "mcsa_0001-S1", 2)
            self.assertEqual(len(mcsa_hit), 1)
            f3 = query_stage(db_path, "fold_chorismate_claisen-S1", 2)
            self.assertEqual(len(f3), 1)
            arrs = query_arrows(db_path, "osyn0003-S1", 5)
            self.assertGreaterEqual(len(arrs), 1)
            cmpds = query_compound(db_path, "prephenic acid", 5)
            self.assertGreaterEqual(len(cmpds), 1)
            bm = query_benchmark(db_path, "10.1002", 5)
            self.assertGreaterEqual(len(bm["lit_chemdraw_specs"]), 1)

    def test_cli_selftest_exit_zero(self) -> None:
        self.assertEqual(cli_main(["--selftest"]), 0)

    def test_demo_sample_has_no_local_paths(self) -> None:
        demo_out = REPO_ROOT / "examples" / "demo" / "sample_output.json"
        self.assertTrue(demo_out.is_file())
        txt = demo_out.read_text(encoding="utf-8")
        json.loads(txt)
        self.assertIsNone(re.search(chr(47) + "Us" + "ers/|/ho" + "me/", txt))


if __name__ == "__main__":
    unittest.main()
