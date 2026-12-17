#!/usr/bin/env python3
"""Read-only external benchmark adapter for FukuyamaBench (Dang et al., arXiv:2607.12771).

IMPORTANT GOVERNANCE BOUNDARY:
  `mechstage-db` does NOT bundle, mirror, or redistribute any FukuyamaBench problem files.
  Users who wish to evaluate models on FukuyamaBench must obtain the dataset directly from
  the upstream repository (https://github.com/HaCTang/ReactionMechanismReasoning, Apache-2.0)
  under its own license and point `--fukuyamabench-dir` to their local copy.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys
import tempfile
from typing import Any


def load_external_cases(bench_dir: pathlib.Path, partition: str | None = None) -> list[dict[str, Any]]:
    """Read local FukuyamaBench `mechanisms/<CASE_ID>/{mechanism.json,rxn.json,ckpt.txt}`."""
    cases = []
    if not bench_dir.is_dir():
        raise FileNotFoundError(f"External benchmark directory not found: {bench_dir}")
    for sub in sorted(bench_dir.iterdir()):
        if not sub.is_dir():
            continue
        cid = sub.name
        if partition and not cid.upper().startswith(partition.upper()):
            continue
        mech_p = sub / "mechanism.json"
        if not mech_p.is_file():
            continue
        data = json.loads(mech_p.read_text(encoding="utf-8"))
        ckpt_p = sub / "ckpt.txt"
        ckpts = [l.strip() for l in ckpt_p.read_text(encoding="utf-8").splitlines() if l.strip()] if ckpt_p.is_file() else []
        cases.append({
            "case_id": cid,
            "n_reactions": len(data.get("reactions") or []),
            "n_steps": len(data.get("mechanism") or []),
            "checkpoints": ckpts,
            "reactions": data.get("reactions") or [],
            "mechanism": data.get("mechanism") or [],
        })
    return cases


def evaluate_predictions(cases: list[dict[str, Any]], preds_by_case: dict[str, list[str]]) -> dict[str, Any]:
    """Compute step-set exact pathway match over externally loaded cases."""
    total = len(cases)
    matched = 0
    for c in cases:
        cid = c["case_id"]
        gt_steps = []
        for st in c["mechanism"]:
            prods = sorted(p.get("smiles", "") for p in (st.get("products") or []) if p.get("smiles"))
            gt_steps.append(".".join(prods))
        pred_steps = preds_by_case.get(cid) or []
        if pred_steps == gt_steps and total > 0:
            matched += 1
    return {
        "total_cases": total,
        "exact_pathway_match": matched,
        "exact_rate": round(matched / total, 4) if total else 0.0,
    }


def selftest() -> int:
    with tempfile.TemporaryDirectory() as td:
        d = pathlib.Path(td) / "A001"
        d.mkdir()
        (d / "mechanism.json").write_text(json.dumps({
            "reactions": [{"reaction_id": "1", "reactants": [{"smiles": "CC(=O)OC"}], "products": [{"smiles": "CC(=O)O"}]}],
            "mechanism": [{"mechanism_id": "1", "products": [{"smiles": "CC(=O)[O-]"}]}],
        }), encoding="utf-8")
        (d / "ckpt.txt").write_text("1\n", encoding="utf-8")
        cases = load_external_cases(pathlib.Path(td), partition="A")
        assert len(cases) == 1 and cases[0]["case_id"] == "A001"
        res_ok = evaluate_predictions(cases, {"A001": ["CC(=O)[O-]"]})
        res_bad = evaluate_predictions(cases, {"A001": ["CCO"]})
        assert res_ok["exact_pathway_match"] == 1 and res_bad["exact_pathway_match"] == 0
    print("SELFTEST OK — external adapter verified with synthetic mock case (0 hosted benchmark files)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Read-only external benchmark adapter (no bundled problem sets).")
    ap.add_argument("--fukuyamabench-dir", type=pathlib.Path, help="Path to user's local external mechanisms/ folder")
    ap.add_argument("--partition", default=None, help="Optional partition prefix filter (A, B, or C)")
    ap.add_argument("--predictions", type=pathlib.Path, help="Optional JSON mapping case_id -> list of step SMILES")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.fukuyamabench_dir:
        ap.error("--fukuyamabench-dir is required unless --selftest is passed")
    cases = load_external_cases(a.fukuyamabench_dir, a.partition)
    if a.predictions:
        preds = json.loads(a.predictions.read_text(encoding="utf-8"))
        print(json.dumps(evaluate_predictions(cases, preds), indent=2))
    else:
        print(json.dumps({"loaded_cases": len(cases), "partition": a.partition or "ALL"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
