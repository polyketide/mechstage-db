"""Deterministic stdlib-only builder for `mechstage_db.sqlite` (`journal_mode=DELETE`)."""
from __future__ import annotations

import sys
sys.dont_write_bytecode = True

import csv
import json
import sqlite3
from pathlib import Path
from typing import Any


def repo_root_from(start: Path | None = None) -> Path:
    cur = (start or Path(__file__).resolve()).resolve()
    for p in [cur] + list(cur.parents):
        if (p / "data" / "stage_mechanisms" / "reaction_records.jsonl").is_file():
            return p
    return Path.cwd()


def build_sqlite(data_dir: Path, out_db: Path) -> dict[str, Any]:
    """Build normalized SQLite + FTS5 database from `data/` using DELETE journal mode."""
    out_db.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("", "-shm", "-wal"):
        p = Path(str(out_db) + ext)
        if p.exists():
            p.unlink()

    con = sqlite3.connect(str(out_db))
    cur = con.cursor()
    cur.executescript(
        """
        PRAGMA journal_mode = DELETE;
        PRAGMA synchronous = NORMAL;

        CREATE TABLE stage_reaction_records (
            reaction_id TEXT PRIMARY KEY,
            case_id TEXT,
            cohort TEXT,
            stage_id TEXT,
            predecessor_reaction_id TEXT,
            reaction_type TEXT,
            is_workup INTEGER,
            boundary_kind TEXT,
            validation_mode TEXT,
            title TEXT,
            conditions TEXT,
            evidence TEXT,
            charge_json TEXT,
            mapped_reaction_smiles TEXT,
            n_steps INTEGER,
            n_arrows INTEGER,
            n_arrows_1e INTEGER,
            s4_exact_steps INTEGER,
            alt_kekule_exact_steps INTEGER,
            review_flags_json TEXT,
            record_json TEXT
        );

        CREATE TABLE stage_elementary_steps (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            reaction_id TEXT,
            case_id TEXT,
            cohort TEXT,
            step_id TEXT,
            kind TEXT,
            description TEXT,
            anchor TEXT,
            before_json TEXT,
            after_json TEXT,
            charges_json TEXT,
            arrows_json TEXT,
            replay_s4 TEXT,
            replay_alt_kekule TEXT,
            auxiliary_template_id TEXT,
            transferred_h_map TEXT
        );

        CREATE TABLE stage_species (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            reaction_id TEXT,
            case_id TEXT,
            cohort TEXT,
            species_id TEXT,
            label TEXT,
            smiles TEXT,
            mapped_smiles TEXT,
            inchikey TEXT,
            inchikey14 TEXT,
            formula TEXT,
            heavy_atoms INTEGER,
            charge INTEGER,
            basis TEXT,
            anchor TEXT
        );

        CREATE TABLE proton_carrier_events (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            reaction_id TEXT,
            case_id TEXT,
            cohort TEXT,
            step_id TEXT,
            h_atom_map INTEGER,
            carrier_code TEXT,
            site_map INTEGER,
            direction TEXT,
            validation_mode TEXT,
            rationale TEXT
        );

        CREATE TABLE hcl_hydration_instances (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            reaction_id TEXT,
            case_id TEXT,
            cohort TEXT,
            step_id TEXT,
            transferred_h_map INTEGER,
            water_o_map INTEGER,
            chloride_map INTEGER,
            conditions TEXT
        );

        CREATE TABLE validated_compounds (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            name TEXT,
            canonical_smiles TEXT,
            inchikey TEXT,
            inchikey14 TEXT,
            formula TEXT,
            heavy_atoms TEXT,
            sources TEXT,
            note TEXT
        );

        CREATE TABLE mcsa_entries (
            mcsa_id INTEGER PRIMARY KEY,
            enzyme_name TEXT,
            all_ecs TEXT,
            reference_uniprot_id TEXT,
            step_count INTEGER
        );

        CREATE TABLE mcsa_steps (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            mcsa_id INTEGER,
            mechanism_id INTEGER,
            step_id INTEGER,
            is_product INTEGER,
            flow_count INTEGER,
            flows_json TEXT
        );

        CREATE TABLE mcsa_residues (
            id INTEGER PRIMARY KEY,
            mcsa_id INTEGER,
            chain_name TEXT,
            residue_code TEXT,
            resid TEXT,
            roles_json TEXT
        );

        CREATE TABLE mite_reactions (
            id INTEGER PRIMARY KEY,
            accession TEXT,
            enzyme_name TEXT,
            uniprot_id TEXT,
            mibig_id TEXT,
            status TEXT,
            tailoring_json TEXT,
            reaction_smarts TEXT,
            substrate_smiles TEXT,
            substrate_inchikey TEXT,
            product_smiles_json TEXT,
            cofactors_json TEXT
        );

        CREATE TABLE lit_chemdraw_specs (
            fig_key TEXT PRIMARY KEY,
            benchmark_cohort TEXT,
            category TEXT,
            lit_or_ref_id TEXT,
            doi TEXT,
            tool TEXT,
            ready_for_render INTEGER,
            stereo_status TEXT,
            inchikeys_json TEXT,
            spec_json TEXT
        );

        CREATE TABLE pymol_3d_mech_crossval (
            case_id TEXT PRIMARY KEY,
            paper_id TEXT,
            pdb_id TEXT,
            doi TEXT,
            mechanism_family TEXT,
            blind_hit_v020 INTEGER,
            blind_hit_v021 INTEGER,
            catalytic_recall_v020 REAL,
            catalytic_recall_v021 REAL,
            mech_vector_recall_v021 REAL,
            visibility_2d_v021 REAL,
            guided_twin_ok INTEGER,
            record_json TEXT
        );

        CREATE VIRTUAL TABLE en_search_fts USING fts5(
            doc_type,
            doc_id,
            cohort_or_source,
            title,
            subtitle,
            body
        );
        """
    )

    fts_batch: list[tuple[str, str, str, str, str, str]] = []
    st_dir = data_dir / "stage_mechanisms"
    with (st_dir / "reaction_records.jsonl").open(encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            r = json.loads(line)
            sts = r.get("steps") or []
            n_arr = sum(len(st.get("arrows") or []) for st in sts)
            n_1e = sum(1 for st in sts for a in (st.get("arrows") or []) if int(a.get("electrons") or 2) == 1)
            s4_ex = sum(1 for st in sts if (st.get("replay") or {}).get("independent_s4") == "exact")
            ak_ex = sum(1 for st in sts if (st.get("replay") or {}).get("independent_alt_kekule") == "exact")
            ev_val = r.get("evidence") or ""
            cur.execute(
                "INSERT INTO stage_reaction_records VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (
                    r["reaction_id"], r["case_id"], r["cohort"], r.get("stage_id", "S1"), r.get("predecessor_reaction_id"),
                    r.get("reaction_type"), int(bool(r.get("is_workup"))), r.get("boundary_kind"), r.get("validation_mode"),
                    r.get("title"), r.get("conditions"), ev_val, json.dumps(r.get("charge", [0, 0])),
                    r.get("mapped_reaction_smiles", ""), len(sts), n_arr, n_1e, s4_ex, ak_ex,
                    json.dumps(r.get("review_flags") or []), line.strip(),
                ),
            )
            step_descs = []
            for st in sts:
                rep = st.get("replay") or {}
                s4_v = str(rep.get("independent_s4") or ("exact" if rep.get("passed", True) else "fail"))
                ak_v = str(rep.get("independent_alt_kekule") or s4_v)
                cur.execute(
                    "INSERT INTO stage_elementary_steps (reaction_id,case_id,cohort,step_id,kind,description,anchor,before_json,after_json,charges_json,arrows_json,replay_s4,replay_alt_kekule,auxiliary_template_id,transferred_h_map) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (
                        r["reaction_id"], r["case_id"], r["cohort"], st.get("id"), st.get("kind"),
                        st.get("description"), st.get("anchor"), json.dumps(st.get("before", [])),
                        json.dumps(st.get("after", [])), json.dumps(st.get("charges", [])),
                        json.dumps(st.get("arrows", []), ensure_ascii=False), s4_v, ak_v,
                        st.get("auxiliary_template_id"), json.dumps(st.get("transferred_h_map")),
                    ),
                )
                step_descs.append(str(st.get("description") or "") + " " + str(st.get("anchor") or ""))
                if st.get("auxiliary_template_id") == "HCl_water":
                    cur.execute(
                        "INSERT INTO hcl_hydration_instances (reaction_id,case_id,cohort,step_id,transferred_h_map,water_o_map,chloride_map,conditions) VALUES (?,?,?,?,?,?,?,?)",
                        (r["reaction_id"], r["case_id"], r["cohort"], st.get("id"), st.get("transferred_h_map"), st.get("water_o_map"), st.get("chloride_map"), r.get("conditions")),
                    )
            for sp in r.get("species") or []:
                cur.execute(
                    "INSERT INTO stage_species (reaction_id,case_id,cohort,species_id,label,smiles,mapped_smiles,inchikey,inchikey14,formula,heavy_atoms,charge,basis,anchor) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (
                        r["reaction_id"], r["case_id"], r["cohort"], sp.get("id"), sp.get("label"),
                        sp.get("smiles"), sp.get("mapped_smiles"), sp.get("inchikey", ""), sp.get("inchikey14", ""),
                        sp.get("formula", ""), sp.get("heavy_atoms"), sp.get("charge"), sp.get("basis"), sp.get("anchor"),
                    ),
                )
            for ev in r.get("carrier_events") or []:
                cur.execute(
                    "INSERT INTO proton_carrier_events (reaction_id,case_id,cohort,step_id,h_atom_map,carrier_code,site_map,direction,validation_mode,rationale) VALUES (?,?,?,?,?,?,?,?,?,?)",
                    (
                        r["reaction_id"], r["case_id"], r["cohort"], ev.get("step"), ev.get("hydrogen"),
                        ev.get("carrier"), ev.get("site"), ev.get("assignment"), r.get("validation_mode"), ev.get("basis"),
                    ),
                )
            fts_batch.append(("stage_mechanism", r["reaction_id"], r["cohort"], r.get("title", ""), r.get("conditions", ""), str(ev_val) + " " + " ".join(step_descs)))

    cmp_dir = data_dir / "compounds"
    with (cmp_dir / "validated_compounds_catalog.jsonl").open(encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            x = json.loads(line)
            srcs = "; ".join(x.get("sources") or [])
            cur.execute(
                "INSERT INTO validated_compounds (name,canonical_smiles,inchikey,inchikey14,formula,heavy_atoms,sources,note) VALUES (?,?,?,?,?,?,?,?)",
                (x["name"], x["canonical_smiles"], x["inchikey"], x["inchikey14"], x["formula"], str(x["heavy_atoms"]), srcs, x["note"]),
            )
            fts_batch.append(("validated_compound", x["inchikey"], srcs, x["name"], x["formula"], x["inchikey"] + " " + str(x["note"])))

    ez_dir = data_dir / "enzymology"
    with (ez_dir / "mcsa_catalytic_mechanisms.jsonl").open(encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            x = json.loads(line)
            cur.execute(
                "INSERT INTO mcsa_entries VALUES (?,?,?,?,?)",
                (x["mcsa_id"], x["enzyme_name"], x["all_ecs"], x["reference_uniprot_id"], x["step_count"]),
            )
            for st in x.get("steps") or []:
                cur.execute(
                    "INSERT INTO mcsa_steps (mcsa_id,mechanism_id,step_id,is_product,flow_count,flows_json) VALUES (?,?,?,?,?,?)",
                    (x["mcsa_id"], st["mechanism_id"], st["step_id"], st["is_product"], st["flow_count"], json.dumps(st["flows"])),
                )
            fts_batch.append(("mcsa", "M%04d" % int(x["mcsa_id"]), "M-CSA", x["enzyme_name"] or "", x["all_ecs"] or "", x["reference_uniprot_id"] or ""))

    with (ez_dir / "mcsa_residues.csv").open(encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            cur.execute(
                "INSERT INTO mcsa_residues VALUES (?,?,?,?,?,?)",
                (int(row["id"]), int(row["mcsa_id"]), row["chain_name"], row["residue_code"], row["resid"], row["roles_json"]),
            )

    with (ez_dir / "mite_tailoring_reactions.jsonl").open(encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            x = json.loads(line)
            cur.execute(
                "INSERT INTO mite_reactions VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                (
                    x["id"], x["accession"], x.get("enzyme_name", ""), x.get("uniprot_id", ""), x.get("mibig_id", ""),
                    x.get("status", ""), x.get("tailoring_json", ""), x.get("reaction_smarts", ""),
                    x.get("substrate_smiles", ""), x.get("substrate_inchikey", ""),
                    x.get("product_smiles_json", ""), x.get("cofactors_json", ""),
                ),
            )
            fts_batch.append(("mite", x["accession"], "MITE", x.get("enzyme_name") or x["accession"], x.get("mibig_id") or "", x.get("tailoring_json") or ""))

    bm_dir = data_dir / "benchmarks"
    with (bm_dir / "lit_chemdraw_specs_catalog.jsonl").open(encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            x = json.loads(line)
            cur.execute(
                "INSERT INTO lit_chemdraw_specs VALUES (?,?,?,?,?,?,?,?,?,?)",
                (
                    x["fig_key"], x["benchmark_cohort"], x["category"], x["lit_or_ref_id"], x["doi"],
                    x["tool"], int(bool(x["ready_for_render"])), x["stereo_status"],
                    json.dumps(x.get("inchikeys", {})), json.dumps(x.get("spec", {})),
                ),
            )
            iks = x.get("inchikeys") or {}
            ik_tokens = " ".join(str(k) for k in (iks.keys() if isinstance(iks, dict) else iks))
            fts_batch.append(("lit_chemdraw_spec", x["fig_key"], x["benchmark_cohort"], x["doi"] or x["fig_key"], x["category"], ik_tokens))

    with (bm_dir / "pymol_3d_mech_crossval.jsonl").open(encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            x = json.loads(line)
            cur.execute(
                "INSERT INTO pymol_3d_mech_crossval VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (
                    x["case_id"], x.get("paper_id", ""), x.get("pdb_id", ""), x.get("doi", ""),
                    x.get("mechanism_family", ""), int(bool(x.get("blind_hit_v020"))), int(bool(x.get("blind_hit_v021"))),
                    x.get("catalytic_recall_v020"), x.get("catalytic_recall_v021"),
                    x.get("mech_vector_recall_v021"), x.get("visibility_2d_v021"),
                    int(bool(x.get("guided_twin_ok"))), line.strip(),
                ),
            )
            fts_batch.append(("pymol_3d_crossval", x["case_id"], x.get("mechanism_family", ""), str(x.get("pdb_id") or "") + " " + str(x.get("doi") or ""), x.get("paper_id", ""), json.dumps(x.get("gt_ligands", []))))

    cur.executemany("INSERT INTO en_search_fts VALUES (?,?,?,?,?,?)", fts_batch)
    con.commit()
    cur.execute("VACUUM")
    cur.execute("ANALYZE")
    tables = [r[0] for r in cur.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'en_search_fts%' ORDER BY name")]
    fts_rows = cur.execute("SELECT COUNT(*) FROM en_search_fts").fetchone()[0]
    jmode = cur.execute("PRAGMA journal_mode").fetchone()[0]
    con.close()
    return {"db": str(out_db), "tables": len(tables), "fts_rows": fts_rows, "journal_mode": jmode}
