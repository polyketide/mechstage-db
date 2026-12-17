# mechstage-db

<p align="center">
  <img src="assets/hero.svg" alt="mechstage-db architecture overview" width="100%">
</p>

[![CI](https://github.com/polyketide/mechstage-db/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/mechstage-db/actions/workflows/ci.yml)
[![Pages Explorer](https://img.shields.io/badge/Live_Explorer-GitHub_Pages-0a6a44)](https://polyketide.github.io/mechstage-db/)
[![Release](https://img.shields.io/github/v/release/polyketide/mechstage-db?display_name=tag)](https://github.com/polyketide/mechstage-db/releases/tag/v1.0.0)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**`mechstage-db` (`v1.0.0`)** is a **100%-English**, DMCA-hygienic, replay-verified database and zero-dependency Python CLI unifying open-licensed enzymatic catalytic mechanisms (**EMBL-EBI M-CSA `CC BY 4.0`**, **MITE `CC0/MIT`**), primary-literature organic & biosynthetic electron-pushing stage graphs (**Organic Syntheses OA**, verified modern & classic DOIs), and 3D active-site benchmarks.

- **Interactive Online Explorer**: **[https://polyketide.github.io/mechstage-db/](https://polyketide.github.io/mechstage-db/)** (all **1378** mechanism pages with click-to-track atom mapping and dual cohort/workup filtering).
- **Zero Textbook Dependencies**: Contains zero scanned images, zero textbook problem banks or page catalogs, zero bare `[H+]`, and 100% open/primary-literature provenance enforced in CI by `tools/dmca_hygiene_gate.py`.

---

## Corpus Summary (`v1.0.0`)

| Cohort / Module | Contents | Verified Scale | License / Provenance |
| :--- | :--- | :--- | :--- |
| **`mcsa_catalytic_open`** | Multi-step EMBL-EBI M-CSA catalytic mechanisms converted from native MRV flows & RDKit replay-verified | **529** stages (**1,916** steps, **5,830** arrows) | **CC BY 4.0** (EMBL-EBI M-CSA) |
| **`literature_mechanisms`** | Classic primary-literature organic synthesis mechanisms (`302` verified DOIs + `2` legacy print-journal citations) | **395** stages | Independently authored arrows (MIT) |
| **`canonical_archetypes`** | Public-domain canonical bioorganic & biosynthetic reaction models (incl. `fold_chorismate_claisen-S1`) | **144** stages | Public-domain archetypes (MIT) |
| **`enzymology_open`** | Enzymatic & biosynthetic mechanisms anchored directly to M-CSA, MITE, and MIBiG 4.0 | **124** stages | Open-DB anchored (MIT / CC BY 4.0) |
| **`literature_biosyn_open`** | Biosynthetic mechanism cascades across **66** unique peer-reviewed DOIs | **123** stages (**317** steps, **964** arrows) | Primary DOI literature (MIT) |
| **`literature_modern`** | Modern organic synthesis mechanisms across **21** verified primary DOIs (*Nature*, *Science*, *JACS*, *Angew.*, *Nat. Commun.*, *Org. Lett.*) | **38** stages | Primary DOI literature (MIT) |
| **`orgsyn_open`** | Independent open-access *Organic Syntheses* (`10.15227/orgsyn.*`) multi-step mechanisms | **25** stages (**69** steps, **160** arrows) | Open Access + MIT arrows |
| **Total `stage_mechanisms/`** | **7** clean open/primary-literature cohorts (`1058` concrete + `320` query_carrier, **`0` bare `[H+]`**) | **1378** stages, **5615** steps, **15919** arrows (**807** 1e) | 100% replay-verified |
| **`data/enzymology/`** | Full M-CSA catalytic entries (`1,003`) & residues (`5,248`) + MITE tailoring reactions (`827`) | **1,830** open entries | **CC BY 4.0** & **CC0/MIT** |
| **`data/compounds/`** | RDKit-verified public chemical structures cross-tagged to NP Atlas & MIBiG 4.0 | **2694** canonical SMILES / InChIKeys | Public structure facts |
| **`data/benchmarks/`** | DOI-anchored literature layout specs & 3D active-site PDB pairs | **2,215** specs + **661** 3D pairs | Curated metadata (MIT) |

---

## Quick Demo (`Input -> Command -> Output`)

```bash
git clone https://github.com/polyketide/mechstage-db.git
cd mechstage-db
bash examples/demo/run_demo.sh
```

Or query directly on Python 3.10+ (zero third-party dependencies):
```bash
python3 -m mechstage_db build-db -o mechstage_db.sqlite
python3 -m mechstage_db stats
python3 -m mechstage_db stage "mcsa_0001-S1"
python3 -m mechstage_db stage "osyn0003-S1"
python3 -m mechstage_db stage "fold_chorismate_claisen-S1"
python3 tools/dmca_hygiene_gate.py
```

## External Benchmark Adapter (`eval_adapters/`)
`mechstage-db` includes a read-only evaluation adapter (`eval_adapters/fukuyamabench_adapter.py`) to score models against externally obtained **FukuyamaBench** (`Dang et al., arXiv:2607.12771`, upstream `HaCTang/ReactionMechanismReasoning`, Apache-2.0) without hosting or redistributing any upstream problem files.

## Companion Drawing & Curved-Arrow Agent Skill

To render publication-grade ACS-1996 2D structures, scaffold-locked reaction schemes, and editable zero-occlusion ChemDraw curved-arrow mechanisms from these stage graphs, see **[`polyketide/chemdraw-mechanism-skill`](https://github.com/polyketide/chemdraw-mechanism-skill)** (MIT, clean-room local-first CLI & Agent Skill).
