#!/usr/bin/env python3
"""Build interactive offline `<script id="db">` HTML explorer and Portal into `./site/`."""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import argparse
import html
import json
import re
import shutil
from pathlib import Path
from typing import Any

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    RDLogger.DisableLog("rdApp.*")
    HAS_RDKIT = True
except ImportError:
    HAS_RDKIT = False

TILE_W = 320
TILE_H = 210

COHORT_LABELS = {
    "mcsa_catalytic_open": "EMBL-EBI M-CSA Catalytic Mechanisms (CC BY 4.0)",
    "literature_mechanisms": "Classic Primary-Literature Organic Mechanisms",
    "canonical_archetypes": "Canonical Bioorganic & Biosynthetic Archetypes",
    "enzymology_open": "Open-DB Anchored Enzymology Mechanisms",
    "literature_biosyn_open": "Primary-Literature Biosynthetic Cascades",
    "literature_modern": "Modern Primary-Literature Organic Mechanisms",
    "orgsyn_open": "Organic Syntheses Open-Access Mechanisms",
}

_CSS = """
*{box-sizing:border-box}
body{margin:0;padding:18px 22px;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;background:#f6f7f9;color:#1b2430;font-size:14px;line-height:1.45}
a{color:#0f5cc0;text-decoration:none}a:hover{text-decoration:underline}
.top{background:#fff;border:1px solid #dde3ea;border-radius:10px;padding:16px 20px;margin-bottom:14px}
.hdr{display:flex;flex-wrap:wrap;justify-content:space-between;gap:10px;align-items:baseline}
h1{margin:0;font-size:20px}
.badges{display:flex;flex-wrap:wrap;gap:6px;margin-top:8px}
.b{display:inline-block;padding:2px 8px;border-radius:99px;font-size:12px;font-weight:600;background:#eef2f6;color:#2c3a4b}
.b.ok{background:#e3f5ec;color:#0a6a44}.b.warn{background:#fff3dc;color:#8a5200}.b.wu{background:#efe9ff;color:#4f2d9b}.b.aux{background:#e0f2fe;color:#0369a1}.b.coh{background:#f1f5f9;color:#334155}
.toolbar{display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin:10px 0 14px;padding:10px 14px;background:#fff;border:1px solid #dde3ea;border-radius:10px;position:sticky;top:8px;z-index:20}
.btn{border:1px solid #cbd5e1;background:#fff;padding:4px 10px;border-radius:6px;cursor:pointer;font-size:12px;color:#1e293b}
.btn.active{background:#0f5cc0;color:#fff;border-color:#0f5cc0}
.jump{display:inline-flex;gap:4px;flex-wrap:wrap}
.step-card{background:#fff;border:1px solid #dde3ea;border-radius:10px;padding:14px 16px;margin-bottom:14px}
.step-head{display:flex;flex-wrap:wrap;justify-content:space-between;gap:8px;margin-bottom:8px}
.canvas-wrap{overflow-x:auto;border:1px solid #eef1f5;border-radius:8px;background:#fbfcfd;padding:6px}
.step-svg{display:block;max-width:100%;height:auto}
.atom-hit{fill:transparent;stroke:transparent;cursor:pointer;transition:all .12s}
.atom-hit:hover,.atom-hit.hl{fill:rgba(245,158,11,.25);stroke:#d97706;stroke-width:2}
.mech-arrow{fill:none;stroke-linecap:round;pointer-events:none}
.arr-lbl{font-size:11px;font-weight:700;text-anchor:middle;dominant-baseline:central;paint-order:stroke;stroke:#fff;stroke-width:4px;stroke-linejoin:round;pointer-events:none}
table{width:100%;border-collapse:collapse;font-size:12.5px;margin-top:8px}
th,td{border:1px solid #e2e8f0;padding:5px 8px;text-align:left;vertical-align:top}
th{background:#f8fafc;font-weight:600}
code{background:#f1f5f9;padding:1px 4px;border-radius:4px;font-size:12px;word-break:break-all}
""".strip()

_CLIENT_JS = r"""
(() => {
  const dbEl = document.getElementById('db');
  if (!dbEl) return;
  const DB = JSON.parse(dbEl.textContent);
  const TW = 320, TH = 210, GAP = 48;
  let filterMode = 'all';
  let activeMap = null;

  const esc = (s) => String(s == null ? '' : s).replace(/[&<>"]/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
  const elSVG = (tag, attrs) => {
    const n = document.createElementNS('http://www.w3.org/2000/svg', tag);
    for (const [k, v] of Object.entries(attrs || {})) n.setAttribute(k, String(v));
    return n;
  };

  function getSiteCoord(tileIds, xyList) {
    if (!xyList || !xyList.length) return null;
    const pts = [];
    for (const am of xyList) {
      for (const t of tileIds) {
        const sp = DB.species[t.id];
        if (sp && sp.xy && sp.xy[String(am)]) {
          const p = sp.xy[String(am)];
          pts.push([p[0] + t.ox, p[1]]);
          break;
        }
      }
    }
    if (!pts.length) return null;
    if (pts.length === 1) return pts[0];
    return [(pts[0][0] + pts[1][0]) / 2, (pts[0][1] + pts[1][1]) / 2];
  }

  function trimSegment(p1, p2, d1, d2) {
    const dx = p2[0] - p1[0], dy = p2[1] - p1[1];
    const dist = Math.hypot(dx, dy) || 1;
    const u = [dx / dist, dy / dist];
    const t1 = Math.min(d1, dist * 0.25), t2 = Math.min(d2, dist * 0.25);
    return [[p1[0] + u[0] * t1, p1[1] + u[1] * t1], [p2[0] - u[0] * t2, p2[1] - u[1] * t2]];
  }

  function pickCtrl(p1, p2, allPts, idx) {
    const mx = (p1[0] + p2[0]) / 2, my = (p1[1] + p2[1]) / 2;
    const dx = p2[0] - p1[0], dy = p2[1] - p1[1];
    const dist = Math.hypot(dx, dy) || 1;
    const nx = -dy / dist, ny = dx / dist;
    const bow = Math.max(18, Math.min(46, dist * 0.36)) + (idx % 2) * 5;
    let best = [mx + nx * bow, my + ny * bow], bestScore = -1e9;
    for (const sgn of [1, -1]) {
      const cx = mx + nx * bow * sgn, cy = my + ny * bow * sgn;
      let minD = 1e9;
      for (const a of allPts) {
        const d = Math.hypot(a[0] - cx, a[1] - cy);
        if (d < minD) minD = d;
      }
      const edgePen = (cy < 12 || cy > TH - 12) ? -25 : 0;
      const sc = minD + edgePen;
      if (sc > bestScore) { bestScore = sc; best = [cx, cy]; }
    }
    return best;
  }

  function makeHead(tip, ctrl, elec) {
    const dx = tip[0] - ctrl[0], dy = tip[1] - ctrl[1];
    const d = Math.hypot(dx, dy) || 1;
    const ux = dx / d, uy = dy / d;
    const px = -uy, py = ux;
    const L = 7.2, W = 3.2;
    const bx = tip[0] - ux * L, by = tip[1] - uy * L;
    if (elec === 1) {
      return `M ${bx + px * W} ${by + py * W} L ${tip[0]} ${tip[1]}`;
    }
    return `M ${bx + px * W} ${by + py * W} L ${tip[0]} ${tip[1]} L ${bx - px * W} ${by - py * W}`;
  }

  function buildStepSVG(st) {
    const bIds = st.before || [], aIds = st.after || [];
    const totalTiles = Math.max(1, bIds.length) + Math.max(1, aIds.length);
    const totalW = totalTiles * TW + GAP;
    const svg = elSVG('svg', { class: 'step-svg', viewBox: `0 0 ${totalW} ${TH}`, width: totalW, height: TH });

    const bTiles = bIds.map((id, i) => ({ id, ox: i * TW }));
    const aStart = Math.max(1, bIds.length) * TW + GAP;
    const aTiles = aIds.map((id, i) => ({ id, ox: aStart + i * TW }));

    const drawSide = (tiles) => {
      const allPts = [];
      for (const t of tiles) {
        const sp = DB.species[t.id];
        if (!sp) continue;
        const g = elSVG('g', { transform: `translate(${t.ox},0)` });
        if (sp.svg) g.innerHTML = sp.svg;
        for (const [am, pt] of Object.entries(sp.xy || {})) {
          allPts.push([pt[0] + t.ox, pt[1]]);
          const c = elSVG('circle', {
            class: 'atom-hit' + (activeMap === am ? ' hl' : ''),
            'data-map': am,
            cx: pt[0], cy: pt[1], r: 10
          });
          c.innerHTML = `<title>${esc(t.id)} atom:${esc(am)}</title>`;
          g.appendChild(c);
        }
        const lbl = elSVG('text', { x: 8, y: 15, fill: '#64748b', 'font-size': 11, 'font-weight': 600 });
        lbl.textContent = `${t.id} (${sp.label || ''})`;
        g.appendChild(lbl);
        svg.appendChild(g);
      }
      return allPts;
    };

    const leftPts = drawSide(bTiles);
    drawSide(aTiles);

    const rx = Math.max(1, bIds.length) * TW + 8;
    const rx2 = rx + GAP - 16;
    svg.appendChild(elSVG('line', { x1: rx, y1: TH / 2, x2: rx2, y2: TH / 2, stroke: '#475569', 'stroke-width': 2 }));
    svg.appendChild(elSVG('path', { d: `M ${rx2 - 6} ${TH / 2 - 4} L ${rx2} ${TH / 2} L ${rx2 - 6} ${TH / 2 + 4}`, fill: 'none', stroke: '#475569', 'stroke-width': 2 }));

    const arrows = (st.arrows || []).filter(a => filterMode === 'all' || (a.basis || 'drawn') === filterMode);
    arrows.forEach((arr, idx) => {
      const head = arr.head || [], tail = arr.tail || [];
      if (head.length === 2) {
        const ha = getSiteCoord(bTiles, [head[0]]), hb = getSiteCoord(bTiles, [head[1]]);
        if (ha && hb) {
          svg.appendChild(elSVG('line', {
            x1: ha[0], y1: ha[1], x2: hb[0], y2: hb[1],
            stroke: '#94a3b8', 'stroke-width': 1.4, 'stroke-dasharray': '3,3'
          }));
        }
      }
      const p1Raw = getSiteCoord(bTiles, tail), p2Raw = getSiteCoord(bTiles, head);
      if (!p1Raw || !p2Raw) return;
      const [p1, p2] = trimSegment(p1Raw, p2Raw, tail.length === 1 ? 8 : 3, head.length === 1 ? 8 : 4);
      const ctrl = pickCtrl(p1, p2, leftPts, idx);
      const elec = Number(arr.electrons || 2);
      const color = elec === 1 ? '#b04c10' : '#007258';
      const dash = (arr.basis === 'inferred') ? '4,3' : null;
      const pAttrs = {
        class: 'mech-arrow',
        d: `M ${p1[0].toFixed(1)} ${p1[1].toFixed(1)} Q ${ctrl[0].toFixed(1)} ${ctrl[1].toFixed(1)} ${p2[0].toFixed(1)} ${p2[1].toFixed(1)}`,
        stroke: color,
        'stroke-width': elec === 1 ? 1.5 : 1.75
      };
      if (dash) pAttrs['stroke-dasharray'] = dash;
      svg.appendChild(elSVG('path', pAttrs));
      svg.appendChild(elSVG('path', {
        class: 'mech-arrow',
        d: makeHead(p2, ctrl, elec),
        stroke: color,
        'stroke-width': 1.75
      }));
      const lx = 0.25 * p1[0] + 0.5 * ctrl[0] + 0.25 * p2[0];
      const ly = 0.25 * p1[1] + 0.5 * ctrl[1] + 0.25 * p2[1];
      const num = elSVG('text', { class: 'arr-lbl', x: lx.toFixed(1), y: ly.toFixed(1), fill: color });
      num.textContent = String(idx + 1);
      svg.appendChild(num);
    });
    return svg;
  }

  function render() {
    const app = document.getElementById('app');
    const wuBadge = DB.is_workup ? '<span class="b wu">workup</span>' : `<span class="b">${esc(DB.reaction_type)}</span>`;
    const vmBadge = `<span class="b ${DB.validation_mode === 'concrete' ? 'ok' : 'warn'}">${esc(DB.validation_mode)}</span>`;

    let htmlStr = `
      <div class="top">
        <div class="hdr">
          <h1>${esc(DB.reaction_id)} <small style="color:#64748b;font-weight:400">(${esc(DB.case_id)} &middot; ${esc(DB.stage_id)})</small></h1>
          <div><a href="../index.html">&larr; Reaction Index</a> &middot; <a href="../../index.html">Portal</a></div>
        </div>
        <div class="badges">
          <span class="b coh">${esc(DB.cohort_label || DB.cohort)}</span>
          ${wuBadge}${vmBadge}
          <span class="b">boundary: ${esc(DB.boundary_kind)}</span>
          <span class="b">addition_group: ${esc(DB.addition_group)}</span>
          <span class="b">charge: [${esc((DB.charge || []).join(' -> '))}]</span>
          <span class="b">substrate_net_charge: [${esc((DB.substrate_net_charge || []).join(' -> '))}]</span>
          <span class="b">steps: ${DB.steps.length}</span>
          <span class="b">species: ${Object.keys(DB.species).length}</span>
        </div>
        <p style="margin:8px 0 4px"><strong>Title:</strong> ${esc(DB.title || '-')} &nbsp;|&nbsp; <strong>Conditions:</strong> ${esc(DB.conditions || '-')} &nbsp;|&nbsp; <strong>${DB.literature ? 'Literature' : 'Evidence'}:</strong> ${esc(DB.evidence || '-')}</p>
        ${(DB.case_notes && DB.case_notes.length) ? `<p style="margin:4px 0;color:#475569;font-size:12.5px"><strong>Notes:</strong> ${DB.case_notes.map(esc).join(' | ')}</p>` : ''}
      </div>
      <div class="toolbar">
        <strong>View Controls:</strong>
        <button class="btn ${filterMode === 'all' ? 'active' : ''}" data-filter="all">All Arrows</button>
        <button class="btn ${filterMode === 'drawn' ? 'active' : ''}" data-filter="drawn">Drawn Only</button>
        <button class="btn ${filterMode === 'inferred' ? 'active' : ''}" data-filter="inferred">Inferred Only</button>
        <span style="margin-left:8px;color:#475569">Step Jump:</span>
        <span class="jump">${DB.steps.map(s => `<a class="btn" href="#step-${esc(s.id)}">${esc(s.id)}</a>`).join('')}</span>
        <span id="hl-status" style="margin-left:auto;color:#b45309;font-size:12px">${activeMap ? 'Highlighted atom-map #' + activeMap + ' (click again to clear)' : 'Tip: click any atom circle to track its atom-map across steps'}</span>
      </div>
      <div id="steps-host"></div>
    `;

    if (DB.carrier_events && DB.carrier_events.length) {
      htmlStr += `<div class="top"><strong>Proton Carrier Events (carrier_events, ${DB.carrier_events.length})</strong><table><thead><tr><th>Step</th><th>H Map</th><th>Carrier</th><th>Direction</th><th>Site Map</th><th>Rationale</th></tr></thead><tbody>` +
        DB.carrier_events.map(e => `<tr><td>${esc(e.step)}</td><td>${esc(e.hydrogen)}</td><td><code>${esc(e.carrier)}</code></td><td>${esc(e.assignment)}</td><td>${esc(e.site)}</td><td>${esc(e.basis)}</td></tr>`).join('') +
        `</tbody></table></div>`;
    }

    htmlStr += `<div class="top"><strong>Deduplicated Species Registry (${Object.keys(DB.species).length} species)</strong><table><thead><tr><th>ID</th><th>Label</th><th>SMILES</th><th>InChIKey</th><th>Basis</th><th>Anchor</th></tr></thead><tbody>` +
      Object.values(DB.species).map(s => `<tr><td><code>${esc(s.id)}</code></td><td>${esc(s.label)}</td><td><code>${esc(s.smiles)}</code></td><td><code>${esc(s.inchikey || '')}</code></td><td>${esc(s.basis)}</td><td>${esc(s.anchor)}</td></tr>`).join('') +
      `</tbody></table></div>`;

    app.innerHTML = htmlStr;
    const host = document.getElementById('steps-host');
    DB.steps.forEach(st => {
      const card = document.createElement('div');
      card.className = 'step-card';
      card.id = 'step-' + st.id;
      const rep = st.replay || {};
      const ok = rep.passed !== false;
      const s4 = rep.independent_s4 || (ok ? 'exact' : 'fail');
      const altk = rep.independent_alt_kekule ? ` / alt_kekule: ${rep.independent_alt_kekule}` : '';
      const auxBadge = st.auxiliary_template_id ? `<span class="b aux">aux: ${esc(st.auxiliary_template_id)} (H${esc(st.transferred_h_map)})</span>` : '';
      const hBadge = (!st.auxiliary_template_id && st.transferred_h_map != null) ? `<span class="b aux">H_map: ${esc(Array.isArray(st.transferred_h_map) ? st.transferred_h_map.join(',') : st.transferred_h_map)}</span>` : '';
      const omBadge = (st.omitted_unchanged_species && st.omitted_unchanged_species.length) ? `<span class="b">omitted: ${esc(st.omitted_unchanged_species.join(','))}</span>` : '';
      card.innerHTML = `
        <div class="step-head">
          <div><strong>${esc(st.id)}</strong> ${st.book_label ? '&middot; ' + esc(st.book_label) : ''} <span class="b">${esc(st.kind || 'step')}</span> ${auxBadge}${hBadge}${omBadge}</div>
          <div><span class="b ${ok ? 'ok' : 'warn'}">replay: ${esc(s4)}${esc(altk)}</span> <span class="b">charges: [${esc((st.charges || []).join(' -> '))}]</span></div>
        </div>
        <div style="margin-bottom:6px;color:#334155">${esc(st.description || st.anchor || '')}</div>
        <div class="canvas-wrap"></div>
        <table><thead><tr><th>#</th><th>Electrons</th><th>Tail -&gt; Head</th><th>Basis</th><th>Mechanistic Anchor</th></tr></thead><tbody>` +
        (st.arrows || []).map((a, i) => `<tr><td>${i + 1}</td><td>${esc(a.electrons)}e</td><td><code>[${esc((a.tail || []).join(','))}] -&gt; [${esc((a.head || []).join(','))}]</code></td><td>${esc(a.basis)}</td><td>${esc(a.anchor)}</td></tr>`).join('') +
        `</tbody></table>`;
      card.querySelector('.canvas-wrap').appendChild(buildStepSVG(st));
      host.appendChild(card);
    });

    app.querySelectorAll('button[data-filter]').forEach(btn => {
      btn.onclick = () => { filterMode = btn.getAttribute('data-filter'); render(); };
    });
    app.querySelectorAll('.atom-hit').forEach(c => {
      c.onclick = () => {
        const am = c.getAttribute('data-map');
        activeMap = (activeMap === am) ? null : am;
        render();
      };
    });
  }

  render();
})();
""".strip()


def _strip_outer_svg(svg_text: str) -> str:
    s = re.sub(r"<\?xml[^>]*\?>", "", svg_text).strip()
    m = re.match(r"<svg[^>]*>(.*)</svg>\s*$", s, flags=re.DOTALL | re.IGNORECASE)
    inner = m.group(1) if m else s
    inner = re.sub(r"<rect[^>]*width=['\"]320\.0px['\"][^>]*>\s*</rect>", "", inner, flags=re.IGNORECASE)
    inner = re.sub(r"<rect[^>]*style=['\"][^'\"]*opacity:1\.0;fill:#FFFFFF[^>]*/>\s*", "", inner, flags=re.IGNORECASE)
    inner = re.sub(r"\s+class=['\"](?:bond-\d+|atom-\d+)[^'\"]*['\"]", "", inner)
    inner = re.sub(r"(\d+\.\d)\d+", r"\1", inner)
    inner = re.sub(r"\s+", " ", inner).strip()
    return inner


def compute_species_geometry(sp: dict[str, Any]) -> dict[str, Any]:
    sm = str(sp.get("mapped_smiles") or sp.get("smiles") or "").strip()
    xy: dict[str, list[float]] = {}
    bonds: list[list[int]] = []
    inner_svg = ""
    if HAS_RDKIT and sm:
        ps = Chem.SmilesParserParams()
        ps.removeHs = False
        mol = Chem.MolFromSmiles(sm, ps)
        if mol is not None:
            work = Chem.Mol(mol)
            try:
                rdDepictor.Compute2DCoords(work)
            except Exception:
                pass
            for b in work.GetBonds():
                a1 = b.GetBeginAtom().GetAtomMapNum()
                a2 = b.GetEndAtom().GetAtomMapNum()
                if a1 and a2:
                    bonds.append([int(a1), int(a2)])
            draw_mol = Chem.Mol(work)
            for a in draw_mol.GetAtoms():
                a.SetAtomMapNum(0)
            drawer = rdMolDraw2D.MolDraw2DSVG(TILE_W, TILE_H)
            opts = drawer.drawOptions()
            opts.clearBackground = False
            opts.addAtomIndices = False
            opts.padding = 0.14
            opts.bondLineWidth = 1.6
            try:
                drawer.DrawMolecule(draw_mol)
                drawer.FinishDrawing()
                inner_svg = _strip_outer_svg(drawer.GetDrawingText())
                for a in work.GetAtoms():
                    am = a.GetAtomMapNum()
                    if am:
                        pt = drawer.GetDrawCoords(a.GetIdx())
                        xy[str(am)] = [round(float(pt.x), 1), round(float(pt.y), 1)]
            except Exception:
                inner_svg = ""
    return {
        "id": sp.get("id", ""),
        "label": sp.get("label", ""),
        "smiles": sp.get("smiles", ""),
        "mapped_smiles": sp.get("mapped_smiles", ""),
        "inchikey": sp.get("inchikey", ""),
        "basis": sp.get("basis", "drawn"),
        "anchor": sp.get("anchor", ""),
        "xy": xy,
        "bonds": bonds,
        "svg": inner_svg,
    }


def render_reaction_html(rec: dict[str, Any]) -> str:
    species_dict: dict[str, Any] = {}
    for sp in rec.get("species") or []:
        sid = str(sp.get("id") or "")
        if sid and sid not in species_dict:
            species_dict[sid] = compute_species_geometry(sp)

    steps_out = [
        {
            "id": st.get("id", ""),
            "book_label": st.get("book_label", ""),
            "stage_id": st.get("stage_id", rec.get("stage_id", "")),
            "parent": st.get("parent"),
            "source_parent": st.get("source_parent"),
            "auxiliary_template_id": st.get("auxiliary_template_id"),
            "transferred_h_map": st.get("transferred_h_map"),
            "water_o_map": st.get("water_o_map"),
            "chloride_map": st.get("chloride_map"),
            "omitted_unchanged_species": st.get("omitted_unchanged_species") or [],
            "before": st.get("before", []),
            "after": st.get("after", []),
            "charges": st.get("charges", []),
            "kind": st.get("kind", ""),
            "description": st.get("description", ""),
            "anchor": st.get("anchor", ""),
            "replay": st.get("replay", {}),
            "arrows": st.get("arrows", []),
        }
        for st in (rec.get("steps") or [])
    ]

    lit_d = rec.get("literature") if isinstance(rec.get("literature"), dict) else None
    ev_disp = rec.get("evidence") or ""
    if not ev_disp and lit_d:
        if lit_d.get("doi"):
            ev_disp = f"DOI: {lit_d['doi']} | {lit_d.get('citation', '')}".strip(" |")
        else:
            ev_disp = lit_d.get("citation", "")

    payload = {
        "reaction_id": rec.get("reaction_id", ""),
        "case_id": rec.get("case_id", ""),
        "cohort": rec.get("cohort", ""),
        "cohort_label": COHORT_LABELS.get(str(rec.get("cohort", "")), str(rec.get("cohort", ""))),
        "stage_id": rec.get("stage_id", ""),
        "reaction_type": rec.get("reaction_type", "transformation"),
        "is_workup": bool(rec.get("is_workup", False)),
        "addition_group": rec.get("addition_group", 1),
        "boundary_kind": rec.get("boundary_kind", "root"),
        "validation_mode": rec.get("validation_mode", "concrete"),
        "title": rec.get("title", ""),
        "conditions": rec.get("conditions", ""),
        "evidence": ev_disp,
        "literature": lit_d,
        "charge": rec.get("charge", rec.get("substrate_net_charge", [0, 0])),
        "substrate_net_charge": rec.get("substrate_net_charge", [0, 0]),
        "auxiliary_step_ids": rec.get("auxiliary_step_ids", []),
        "mapped_reaction_smiles": rec.get("mapped_reaction_smiles", ""),
        "carrier_events": rec.get("carrier_events", []),
        "case_notes": rec.get("case_notes", []),
        "species": species_dict,
        "steps": steps_out,
    }
    db_json = json.dumps(payload, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    rid = html.escape(str(rec.get("reaction_id") or ""))
    return (
        "<!doctype html>\n"
        "<html lang=\"en\">\n"
        "<head>\n"
        "<meta charset=\"utf-8\">\n"
        "<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n"
        f"<title>{rid} - mechstage-db Explorer</title>\n"
        f"<style>{_CSS}</style>\n"
        "</head>\n"
        "<body>\n"
        "<div id=\"app\"></div>\n"
        f"<script id=\"db\" type=\"application/json\">{db_json}</script>\n"
        f"<script>{_CLIENT_JS}</script>\n"
        "</body>\n"
        "</html>\n"
    )


def render_stage_index_html(records: list[dict[str, Any]], stats: dict[str, Any]) -> str:
    rows_js = []
    for r in records:
        steps = r.get("steps") or []
        n1 = sum(1 for st in steps for a in (st.get("arrows") or []) if int(a.get("electrons") or 2) == 1)
        n2 = sum(1 for st in steps for a in (st.get("arrows") or []) if int(a.get("electrons") or 2) == 2)
        strict = (
            r.get("validation_mode") == "concrete"
            and not (r.get("review_flags") or [])
            and r.get("source_usage") == "complete_mechanism"
        )
        rows_js.append([
            r.get("reaction_id", ""),
            r.get("case_id", ""),
            r.get("cohort", ""),
            COHORT_LABELS.get(str(r.get("cohort", "")), str(r.get("cohort", ""))),
            r.get("title", ""),
            r.get("reaction_type", "transformation"),
            r.get("conditions", ""),
            len(steps),
            n1 + n2,
            n1,
            r.get("validation_mode", "concrete"),
            bool(r.get("is_workup", False)),
            bool(r.get("review_flags")),
            bool(strict),
        ])

    stats_json = json.dumps(stats, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    data_json = json.dumps(rows_js, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")

    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>mechstage-db Stage &amp; Workup Mechanism Index ({len(records)} Records)</title>
<style>
body{{font:15px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;color:#1b2430;background:#f6f7f9;margin:1.5rem auto;padding:0 1.2rem;max-width:1320px}}
.card{{background:#fff;border:1px solid #dde3ea;border-radius:10px;padding:16px 20px;margin-bottom:14px}}
h1{{margin:0 0 6px;font-size:24px}}
nav{{display:flex;gap:12px;flex-wrap:wrap;align-items:center;margin:10px 0}}
a{{color:#0f5cc0;text-decoration:none}}a:hover{{text-decoration:underline}}
form{{display:flex;gap:10px;flex-wrap:wrap;align-items:center;margin:10px 0}}
input,select,button{{font:inherit;padding:.35rem .65rem;border:1px solid #cbd5e1;border-radius:6px;background:#fff}}
button{{cursor:pointer;color:#0f5cc0}}
table{{width:100%;border-collapse:collapse;background:#fff;border:1px solid #dde3ea}}
th,td{{padding:.55rem .65rem;border-bottom:1px solid #e2e8f0;text-align:left;vertical-align:top;font-size:13.5px}}
th{{background:#f1f5f9;font-weight:600}}
.b{{display:inline-block;padding:2px 7px;border-radius:99px;font-size:11.5px;font-weight:600;background:#eef2f6;color:#334155}}
.b.ok{{background:#e3f5ec;color:#0a6a44}}.b.warn{{background:#fff3dc;color:#8a5200}}.b.wu{{background:#efe9ff;color:#4f2d9b}}
.wrap{{overflow:auto}}
small{{color:#64748b}}
</style>
</head>
<body>
<div class="card">
  <h1>mechstage-db Stage &amp; Workup Mechanism Index</h1>
  <p id="summary"></p>
  <nav>
    <a href="../index.html">&larr; Portal</a>
    <a href="reaction_index.csv">reaction_index.csv</a>
    <a href="case_coverage.csv">case_coverage.csv</a>
    <a href="hcl_hydration_instances.jsonl">hcl_hydration_instances.jsonl</a>
    <a href="query_segments.html">query_segments.html</a>
    <a href="progress.json">progress.json</a>
    <a href="validation_summary.json">validation_summary.json</a>
  </nav>
</div>

<div class="card">
  <form onsubmit="return false">
    <input id="q" type="search" placeholder="Search reaction ID, case ID, title, or conditions..." size="36">
    <select id="cohort" aria-label="Cohort filter">
      <option value="all">All Cohorts</option>
      <option value="mcsa_catalytic_open">EMBL-EBI M-CSA Catalytic Mechanisms (CC BY 4.0)</option>
      <option value="literature_mechanisms">Classic Primary-Literature Organic Mechanisms</option>
      <option value="canonical_archetypes">Canonical Bioorganic &amp; Biosynthetic Archetypes</option>
      <option value="enzymology_open">Open-DB Anchored Enzymology Mechanisms</option>
      <option value="literature_biosyn_open">Primary-Literature Biosynthetic Cascades</option>
      <option value="literature_modern">Modern Primary-Literature Organic Mechanisms</option>
      <option value="orgsyn_open">Organic Syntheses Open-Access Mechanisms</option>
    </select>
    <select id="filter" aria-label="Stage filter">
      <option value="all">All Stages</option>
      <option value="workup">Workup Stages Only</option>
      <option value="hydro">Hydrolysis / Saponification</option>
      <option value="strict">Strict Concrete (0 Flags)</option>
      <option value="query">Query Carrier (HA/A-)</option>
      <option value="radical">Radical Fishhook (1e-)</option>
      <option value="review">Flagged for Review</option>
    </select>
    <output id="n"></output>
    <button id="prev">Prev</button>
    <button id="next">Next</button>
  </form>
  <div class="wrap">
    <table>
      <thead><tr><th>Reaction ID / Case</th><th>Cohort</th><th>Type</th><th>Title / Conditions</th><th>Mode</th><th>Steps / Arrows</th></tr></thead>
      <tbody id="rows"></tbody>
    </table>
  </div>
</div>

<script>
const STATS = {stats_json};
const DATA = {data_json};
const esc = s => String(s == null ? '' : s).replace(/[&<>"]/g, c => ({{'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}}[c]));
document.getElementById('summary').textContent =
  `${{STATS.records}} stage records | ${{STATS.steps}} elementary steps | ${{STATS.arrows}} curved arrows (${{STATS.arrows_1e}} 1e fishhook) | ${{STATS.validation_mode.concrete}} concrete / ${{STATS.validation_mode.query_carrier}} query_carrier | free [H+] = ${{STATS.free_protons_in_normalized_reactions}}`;

const params = new URLSearchParams(location.search);
if (params.get('cohort')) document.getElementById('cohort').value = params.get('cohort');
if (params.get('filter')) document.getElementById('filter').value = params.get('filter');

let page = 0;
const PER = 60;
function filtered() {{
  const q = document.getElementById('q').value.trim().toLowerCase();
  const c = document.getElementById('cohort').value;
  const f = document.getElementById('filter').value;
  return DATA.filter(r => {{
    if (c !== 'all' && r[2] !== c) return false;
    if (f === 'workup' && !r[11]) return false;
    if (f === 'hydro' && r[5] !== 'aqueous_hydrolysis' && r[5] !== 'saponification') return false;
    if (f === 'strict' && !r[13]) return false;
    if (f === 'query' && r[10] !== 'query_carrier') return false;
    if (f === 'radical' && r[9] <= 0) return false;
    if (f === 'review' && !r[12]) return false;
    if (q) {{
      const hay = (r[0] + ' ' + r[1] + ' ' + r[3] + ' ' + r[4] + ' ' + r[5] + ' ' + r[6]).toLowerCase();
      if (!hay.includes(q)) return false;
    }}
    return true;
  }});
}}

function draw() {{
  const list = filtered();
  const maxPage = Math.max(0, Math.ceil(list.length / PER) - 1);
  if (page > maxPage) page = maxPage;
  const slice = list.slice(page * PER, (page + 1) * PER);
  document.getElementById('n').textContent = `${{list.length}} matching (page ${{page + 1}}/${{maxPage + 1}})`;
  document.getElementById('rows').innerHTML = slice.map(r => `
    <tr>
      <td><a href="mechanisms/${{esc(r[0])}}.html"><strong>${{esc(r[0])}}</strong></a><br><small>${{esc(r[1])}}</small></td>
      <td><span class="b">${{esc(r[3])}}</span></td>
      <td>${{r[11] ? '<span class="b wu">workup</span>' : esc(r[5])}}</td>
      <td><strong>${{esc(r[4])}}</strong><br><small>${{esc(r[6])}}</small></td>
      <td><span class="b ${{r[10] === 'concrete' ? 'ok' : 'warn'}}">${{esc(r[10])}}</span>${{r[12] ? ' <span class="b warn">review</span>' : ''}}</td>
      <td>${{r[7]}} steps / ${{r[8]}} arrows${{r[9] ? ` <small>(${{r[9]}} 1e)</small>` : ''}}</td>
    </tr>
  `).join('');
}}

document.getElementById('q').oninput = () => {{ page = 0; draw(); }};
document.getElementById('cohort').onchange = () => {{ page = 0; draw(); }};
document.getElementById('filter').onchange = () => {{ page = 0; draw(); }};
document.getElementById('prev').onclick = () => {{ if (page > 0) {{ page--; draw(); }} }};
document.getElementById('next').onclick = () => {{ page++; draw(); }};
draw();
</script>
</body>
</html>
"""


def render_query_segments_html(concrete_n: int, query_n: int) -> str:
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Query Substrate vs. Query Proton-Carrier Partition</title>
<style>body{{font:15px/1.6 system-ui;max-width:840px;margin:2rem auto;padding:0 1rem;color:#1b2430;background:#f6f7f9}}.card{{background:#fff;border:1px solid #dde3ea;border-radius:10px;padding:18px 22px}}code{{background:#f1f5f9;padding:2px 5px;border-radius:4px}}</style>
</head>
<body>
<div class="card">
  <h1>Query Substrate vs. Query Proton-Carrier Partition</h1>
  <p>All <strong>{concrete_n + query_n}</strong> first-party stage records involve concrete, fully defined organic substrates (zero Markush R-group substrate fragments).</p>
  <ul>
    <li><code>concrete</code>: <strong>{concrete_n}</strong> records with explicit, condition-grounded proton donors/acceptors (or reactions without proton carriers).</li>
    <li><code>query_carrier</code>: <strong>{query_n}</strong> records using atom-mapped wildcard query proton carriers (<code>HA / A-</code> with <code>*</code> dummy atom) when conditions are aprotic/unspecified or merge multiple sequential steps.</li>
  </ul>
  <p><a href="index.html">&larr; Back to Reaction Index</a> &middot; <a href="../index.html">Portal</a></p>
</div>
</body>
</html>
"""


def render_portal_html(stats: dict[str, Any], counts: dict[str, int]) -> str:
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>mechstage-db: Unified English Organic Mechanism &amp; Biosynthesis Corpus</title>
<style>
body{{font:15px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;color:#1b2430;background:#f4f6f9;margin:0;padding:24px}}
.wrap{{max-width:1220px;margin:0 auto}}
.hero{{background:#0f2942;color:#fff;border-radius:12px;padding:22px 26px;margin-bottom:18px}}
.hero h1{{margin:0 0 8px;font-size:24px}}
.hero p{{margin:4px 0;color:#cbd5e1}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:14px;margin-bottom:16px}}
.card{{background:#fff;border:1px solid #dde3ea;border-radius:10px;padding:16px 20px}}
.card h2{{margin:0 0 8px;font-size:17px;color:#0f2942}}
.stat{{font-size:24px;font-weight:700;color:#0a6a44;margin:6px 0}}
ul{{margin:8px 0;padding-left:18px}}
li{{margin:4px 0}}
a{{color:#0f5cc0;text-decoration:none}}a:hover{{text-decoration:underline}}
code{{background:#f1f5f9;padding:1px 5px;border-radius:4px;font-size:12.5px}}
.badge{{display:inline-block;padding:2px 8px;border-radius:99px;font-size:12px;font-weight:600;background:#e3f5ec;color:#0a6a44;margin-right:6px}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hero">
    <h1>mechstage-db: Unified English Stage, Workup &amp; Biosynthesis Mechanism Corpus</h1>
    <p>Open-source MIT + CC-BY-4.0 compliant mechanism database with atom-mapped elementary electron-pushing steps, zero bare free protons ([H+] = 0), interactive RDKit 2D SVGs, and a zero-dependency SQLite/FTS5 CLI.</p>
    <p><span class="badge">100% English (0 CJK)</span> <span class="badge">0 Bare Free [H+]</span> <span class="badge">Interactive Dynamic SVG Explorer</span></p>
  </div>

  <div class="grid">
    <div class="card">
      <h2>1. Stage &amp; Workup Mechanisms</h2>
      <div class="stat">{stats['records']} stages &middot; {stats['steps']} steps &middot; {stats['arrows']} arrows</div>
      <ul>
        <li><a href="stage_mechanisms/index.html"><strong>Interactive Mechanism Explorer ({stats['records']} pages)</strong></a></li>
        <li><a href="stage_mechanisms/index.html?cohort=mcsa_catalytic_open">EMBL-EBI M-CSA Catalytic Mechanisms (CC BY 4.0)</a>: {stats['cohorts']['mcsa_catalytic_open']['records']} stages / {stats['cohorts']['mcsa_catalytic_open']['steps']} steps</li>
        <li><a href="stage_mechanisms/index.html?cohort=literature_mechanisms">Classic Primary-Literature Organic Mechanisms</a>: {stats['cohorts']['literature_mechanisms']['records']} stages / {stats['cohorts']['literature_mechanisms']['steps']} steps</li>
        <li><a href="stage_mechanisms/index.html?cohort=canonical_archetypes">Canonical Bioorganic &amp; Biosynthetic Archetypes</a>: {stats['cohorts']['canonical_archetypes']['records']} stages / {stats['cohorts']['canonical_archetypes']['steps']} steps</li>
        <li><a href="stage_mechanisms/index.html?cohort=enzymology_open">Open-DB Anchored Enzymology Mechanisms</a>: {stats['cohorts']['enzymology_open']['records']} stages / {stats['cohorts']['enzymology_open']['steps']} steps</li>
        <li><a href="stage_mechanisms/index.html?cohort=literature_biosyn_open">Primary-Literature Biosynthetic Cascades</a>: {stats['cohorts']['literature_biosyn_open']['records']} stages / {stats['cohorts']['literature_biosyn_open']['steps']} steps</li>
        <li><a href="stage_mechanisms/index.html?cohort=literature_modern">Modern Primary-Literature Organic Mechanisms</a>: {stats['cohorts']['literature_modern']['records']} stages / {stats['cohorts']['literature_modern']['steps']} steps</li>
        <li><a href="stage_mechanisms/index.html?cohort=orgsyn_open">Organic Syntheses Open-Access Mechanisms</a>: {stats['cohorts']['orgsyn_open']['records']} stages / {stats['cohorts']['orgsyn_open']['steps']} steps</li>
      </ul>
    </div>

    <div class="card">
      <h2>2. Open Enzymology &amp; Validated Compounds</h2>
      <div class="stat">{counts['mcsa']} M-CSA &middot; {counts['mite']} MITE &middot; {counts['compounds']} compounds</div>
      <ul>
        <li><a href="data/compounds/validated_compounds_catalog.csv">validated_compounds_catalog.csv</a> ({counts['compounds']} RDKit-verified public compounds)</li>
        <li><a href="data/enzymology/mcsa_catalytic_mechanisms.csv">mcsa_catalytic_mechanisms.csv</a> ({counts['mcsa']} entries, CC BY 4.0)</li>
        <li><a href="data/enzymology/mite_tailoring_reactions.csv">mite_tailoring_reactions.csv</a> ({counts['mite']} MITE reactions, CC0/MIT)</li>
        <li><a href="data/enzymology/public_external_dbs_reference.json">public_external_dbs_reference.json</a> (Rhea, EnzymeMap, MetaNetX, MIBiG 4.0, NP Atlas, COCONUT)</li>
      </ul>
    </div>

    <div class="card">
      <h2>3. DOI-Anchored Benchmarks &amp; SQLite CLI</h2>
      <div class="stat">{counts['cd_specs']} CD specs &middot; {counts['pymol_3d']} 3D cases</div>
      <ul>
        <li><a href="data/benchmarks/lit_chemdraw_specs_catalog.csv">lit_chemdraw_specs_catalog.csv</a> ({counts['cd_specs']} DOI-anchored specs)</li>
        <li><a href="data/benchmarks/pymol_3d_mech_crossval.csv">pymol_3d_mech_crossval.csv</a> ({counts['pymol_3d']} DOI-anchored paper-PDB cases)</li>
        <li><a href="data/benchmarks/corpus_census_summary.json">corpus_census_summary.json</a> (v1.0.0 corpus census)</li>
      </ul>
      <pre style="background:#f8fafc;padding:10px;border-radius:6px;overflow:auto;font-size:12px">python3 -m mechstage_db build-db -o mechstage_db.sqlite
python3 -m mechstage_db stage "mcsa_0001-S1"
python3 -m mechstage_db stage "osyn0003-S1"</pre>
    </div>
  </div>
</div>
</body>
</html>
"""


def build_site(repo_root: Path, out_dir: Path) -> dict[str, Any]:
    data_dir = repo_root / "data"
    st_src = data_dir / "stage_mechanisms"
    out_st = out_dir / "stage_mechanisms"
    out_mechs = out_st / "mechanisms"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_mechs.mkdir(parents=True, exist_ok=True)

    records = [
        json.loads(line)
        for line in (st_src / "reaction_records.jsonl").open(encoding="utf-8")
        if line.strip()
    ]
    progress = json.loads((st_src / "progress.json").read_text(encoding="utf-8"))

    for r in records:
        (out_mechs / f"{r['reaction_id']}.html").write_text(render_reaction_html(r), encoding="utf-8")

    (out_st / "index.html").write_text(render_stage_index_html(records, progress), encoding="utf-8")
    (out_st / "query_segments.html").write_text(
        render_query_segments_html(progress["validation_mode"]["concrete"], progress["validation_mode"]["query_carrier"]),
        encoding="utf-8",
    )

    for fn in (
        "reaction_index.csv",
        "case_coverage.csv",
        "carrier_rewrites.csv",
        "hcl_hydration_instances.jsonl",
        "progress.json",
        "validation_summary.json",
    ):
        if (st_src / fn).is_file():
            shutil.copy2(st_src / fn, out_st / fn)

    # Copy linked CSV/JSON data tables under site/data/ so every portal link resolves on GitHub Pages
    for rel in (
        "compounds/validated_compounds_catalog.csv",
        "enzymology/mcsa_catalytic_mechanisms.csv",
        "enzymology/mite_tailoring_reactions.csv",
        "enzymology/public_external_dbs_reference.json",
        "benchmarks/lit_chemdraw_specs_catalog.csv",
        "benchmarks/pymol_3d_mech_crossval.csv",
        "benchmarks/corpus_census_summary.json",
    ):
        dst = out_dir / "data" / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(data_dir / rel, dst)

    counts = {
        "compounds": sum(1 for _ in (data_dir / "compounds" / "validated_compounds_catalog.jsonl").open(encoding="utf-8") if _.strip()),
        "mcsa": sum(1 for _ in (data_dir / "enzymology" / "mcsa_catalytic_mechanisms.jsonl").open(encoding="utf-8") if _.strip()),
        "mite": sum(1 for _ in (data_dir / "enzymology" / "mite_tailoring_reactions.jsonl").open(encoding="utf-8") if _.strip()),
        "cd_specs": sum(1 for _ in (data_dir / "benchmarks" / "lit_chemdraw_specs_catalog.jsonl").open(encoding="utf-8") if _.strip()),
        "pymol_3d": sum(1 for _ in (data_dir / "benchmarks" / "pymol_3d_mech_crossval.jsonl").open(encoding="utf-8") if _.strip()),
    }
    (out_dir / "index.html").write_text(render_portal_html(progress, counts), encoding="utf-8")
    return {"pages": len(records), "has_rdkit": HAS_RDKIT, "out_dir": str(out_dir)}


def main() -> int:
    parser = argparse.ArgumentParser(description="Build interactive HTML/SVG explorer into --out")
    parser.add_argument("--out", default="./site", help="Output directory (default: ./site)")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    res = build_site(root, Path(args.out))
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
