// Draws skeletal structures as SVG markup. Used by the lens dock (resonance and reaction stages, thumbnails).
// The main canvas in app.js has its own copy of this logic; unifying the two is a good later cleanup.
(function () {
  "use strict";

  const M = window.OrgoModel;
  const COLORS = {
    C: "#1c2333", Si: "#1c2333", H: "#555d70", O: "#d32f2f", N: "#2f4fd8", S: "#b58900",
    P: "#e65100", F: "#2e9d4a", Cl: "#2e9d4a", Br: "#a0522d", I: "#6a1b9a", B: "#d9638a",
  };
  const SUBSCRIPTS = { 2: "₂", 3: "₃", 4: "₄", 5: "₅", 6: "₆" };
  const INK = "#1c2333";
  const ARROW = "#e11d48";

  const clamp01 = (v) => Math.max(0, Math.min(1, v));
  const byId = (atoms) => { const m = {}; for (const a of atoms) m[a.id] = a; return m; };
  const keyOf = (b) => Math.min(b.a, b.b) + "-" + Math.max(b.a, b.b);

  // A model state (what model.js works on) from the drawn atoms plus one structure's charges and bonds.
  // `contributor.atoms` says which atoms exist in this state, `positions` (optional) where they are.
  // Bonds of order 0 are kept in `allBonds` so a bond that is forming or breaking can be drawn between two states.
  function stateFrom(baseAtoms, contributor) {
    const charges = {};
    for (const a of contributor.atoms) charges[a.id] = a.charge;
    const positions = contributor.positions || {};
    const present = baseAtoms.filter((a) => charges[a.id] !== undefined);
    const atoms = present.map((a) => {
      const p = positions[a.id];
      return { id: a.id, element: a.element, x: p ? p[0] : a.x, y: p ? p[1] : a.y, charge: charges[a.id] };
    });
    const bondOf = (b) => ({ a: b.a, b: b.b, order: b.order, wedge: b.wedge || null, wedge_from: b.wedge_from || null });
    const allBonds = contributor.bonds.map(bondOf);
    return { atoms, bonds: allBonds.filter((b) => b.order > 0), allBonds, nextId: 0 };
  }

  // Scale and centre the points so they fit a W x H box. `atoms` may include extra points (ids optional)
  // so the view stays still while atoms move.
  function fit(atoms, W, H, pad, maxScale) {
    const xs = atoms.map((a) => a.x), ys = atoms.map((a) => a.y);
    const x1 = Math.min(...xs), x2 = Math.max(...xs), y1 = Math.min(...ys), y2 = Math.max(...ys);
    const s = Math.min((W - 2 * pad) / Math.max(x2 - x1, 1), (H - 2 * pad) / Math.max(y2 - y1, 1), maxScale || 1);
    const cx = (x1 + x2) / 2, cy = (y1 + y2) / 2;
    const place = (x, y) => ({ x: (x - cx) * s + W / 2, y: (y - cy) * s + H / 2 });
    const located = {};
    for (const a of atoms) if (a.id !== undefined) located[a.id] = place(a.x, a.y);
    return { W, H, s, place, at: (id) => located[id] };
  }

  function labelVisible(state, atom) {
    return atom.element !== "C" || atom.charge !== 0 || M.neighbors(state, atom.id).length === 0;
  }

  function labelText(state, atom, withCharge) {
    const h = M.implicitHydrogens(state, atom);
    let text = atom.element;
    if (h > 0) text += "H" + (h > 1 ? SUBSCRIPTS[h] || h : "");
    if (withCharge === false) return text;
    const charge = M.chargeText(atom.charge).replace("+", "⁺").replace("−", "⁻").replace("2", "²");
    return text + charge;
  }

  function angularDistance(a, b) {
    const d = Math.abs(a - b) % (2 * Math.PI);
    return d > Math.PI ? 2 * Math.PI - d : d;
  }

  function freeAngles(state, atom, count) {
    const taken = M.neighbors(state, atom.id).map((n) => Math.atan2(n.atom.y - atom.y, n.atom.x - atom.x));
    const angles = [];
    for (let i = 0; i < count; i++) {
      let best = 0, bestScore = -1;
      for (let deg = 0; deg < 360; deg += 15) {
        const a = (deg * Math.PI) / 180;
        const score = taken.length ? Math.min(...taken.map((t) => angularDistance(a, t))) : 1;
        if (score > bestScore) { bestScore = score; best = a; }
      }
      taken.push(best);
      angles.push(best);
    }
    return angles;
  }

  // A wedge is a filled triangle, a dash is a set of short lines that widen; the narrow end is the stereocentre.
  function wedgeLines(view, a, b, kind, fromId, gapA, gapB) {
    const p = view.at(a.id), q = view.at(b.id);
    const dx = q.x - p.x, dy = q.y - p.y, len = Math.hypot(dx, dy);
    if (!len) return "";
    const ux = dx / len, uy = dy / len, nx = -uy, ny = ux;
    const fromA = fromId === a.id;
    const dir = fromA ? 1 : -1;
    const from = fromA ? p : q, to = fromA ? q : p;
    const gapFrom = fromA ? gapA : gapB, gapTo = fromA ? gapB : gapA;
    const sx = from.x + dir * ux * gapFrom, sy = from.y + dir * uy * gapFrom;
    const ex = to.x - dir * ux * gapTo, ey = to.y - dir * uy * gapTo;
    if (kind === "up") {
      return `<polygon points="${sx},${sy} ${ex + nx * 4.6},${ey + ny * 4.6} ${ex - nx * 4.6},${ey - ny * 4.6}" fill="${INK}" stroke="${INK}" stroke-linejoin="round"/>`;
    }
    const out = [];
    for (let i = 0; i < 6; i++) {
      const t = (i + 0.7) / 6.4;
      const x = sx + (ex - sx) * t, y = sy + (ey - sy) * t, half = 0.8 + 4 * t;
      out.push(`<line x1="${x + nx * half}" y1="${y + ny * half}" x2="${x - nx * half}" y2="${y - ny * half}" stroke="${INK}" stroke-width="1.7" stroke-linecap="round"/>`);
    }
    return out.join("");
  }

  function bondLines(view, a, b, order, gapA, gapB) {
    const p = view.at(a.id), q = view.at(b.id);
    const dx = q.x - p.x, dy = q.y - p.y, len = Math.hypot(dx, dy);
    if (!len) return "";
    const ux = dx / len, uy = dy / len, nx = -uy, ny = ux;
    const x1 = p.x + ux * gapA, y1 = p.y + uy * gapA, x2 = q.x - ux * gapB, y2 = q.y - uy * gapB;
    const d = 3.4 * Math.max(0.8, Math.min(view.s, 1.25));
    const lines = [];
    const line = (offset, alpha, dashed) => lines.push(
      `<line x1="${x1 + nx * offset}" y1="${y1 + ny * offset}" x2="${x2 + nx * offset}" y2="${y2 + ny * offset}" ` +
      `stroke="${INK}" stroke-width="2.2" stroke-linecap="round" opacity="${alpha}"${dashed ? ' stroke-dasharray="4 4"' : ""}/>`);
    if (order < 1) {
      // a bond that is forming or breaking: dashed, fading with its order
      if (order > 0.04) line(0, 0.25 + 0.75 * order, true);
    } else if (order <= 2) {
      const f = clamp01(order - 1);
      if (f === 0) line(0, 1);
      else { line(-d * f, 1); line(d * f, f); }
    } else {
      line(0, 1); line(d, clamp01(order - 1)); line(-d, clamp01(order - 2));
    }
    return lines.join("");
  }

  function labelsMarkup(view, A, B, t, aMap, bMap) {
    const out = [];
    const size = 18 * Math.max(0.85, Math.min(view.s, 1.1));
    const draw = (state, atom, opacity) => {
      if (!labelVisible(state, atom)) return;
      const p = view.at(atom.id);
      out.push(`<text x="${p.x}" y="${p.y}" text-anchor="middle" dominant-baseline="central" font-size="${size}" ` +
        `font-weight="600" fill="${COLORS[atom.element] || INK}" opacity="${opacity}">${labelText(state, atom, true)}</text>`);
    };
    const ids = Object.keys(Object.assign({}, aMap, bMap)).map(Number);
    for (const id of ids) {
      const a = aMap[id], b = bMap[id];
      const ta = a && labelVisible(A, a) ? labelText(A, a, true) : null;
      const tb = b && labelVisible(B, b) ? labelText(B, b, true) : null;
      if (ta === tb) { if (b) draw(B, b, 1); }
      else { if (a) draw(A, a, 1 - t); if (b) draw(B, b, t); }
    }
    return out.join("");
  }

  function lonePairsMarkup(view, state, opacity) {
    const out = [];
    for (const atom of state.atoms) {
      const count = M.lonePairCount(state, atom);
      const radius = labelVisible(state, atom) ? 16 : 9;
      const p = view.at(atom.id);
      freeAngles(state, atom, count).forEach((angle) => {
        const cx = p.x + radius * Math.cos(angle), cy = p.y + radius * Math.sin(angle);
        const px = -Math.sin(angle) * 3, py = Math.cos(angle) * 3;
        out.push(`<circle cx="${cx + px}" cy="${cy + py}" r="1.9" fill="${INK}" opacity="${opacity}"/>` +
          `<circle cx="${cx - px}" cy="${cy - py}" r="1.9" fill="${INK}" opacity="${opacity}"/>`);
      });
    }
    return out.join("");
  }

  // One frame of the morph between state A and state B (t = 0 is A, t = 1 is B). Atoms may move, appear or
  // disappear between the two, and bonds may form or break.
  function frame(view, A, B, t, opts) {
    opts = opts || {};
    const aMap = byId(A.atoms), bMap = byId(B.atoms);
    const at = (id) => {
      const a = aMap[id] || bMap[id], b = bMap[id] || aMap[id];
      return view.place(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t);
    };
    const v = { W: view.W, H: view.H, s: view.s, place: view.place, at };
    const out = [];

    for (const id of opts.highlight || []) {
      const p = (aMap[id] || bMap[id]) ? at(id) : null;
      if (p) out.push(`<circle cx="${p.x}" cy="${p.y}" r="15" fill="#fde68a" opacity="0.9"/>`);
    }

    const entries = {};
    for (const b of A.allBonds || A.bonds) entries[keyOf(b)] = { a: b.a, b: b.b, oa: b.order, ob: 0, wa: b.wedge ? b : null, wb: null };
    for (const b of B.allBonds || B.bonds) {
      const k = keyOf(b);
      if (!entries[k]) entries[k] = { a: b.a, b: b.b, oa: 0, ob: 0, wa: null, wb: null };
      entries[k].ob = b.order;
      entries[k].wb = b.wedge ? b : null;
    }
    const showsLabel = (id) => (aMap[id] && labelVisible(A, aMap[id])) || (bMap[id] && labelVisible(B, bMap[id]));
    for (const k of Object.keys(entries)) {
      const e = entries[k];
      const atomA = aMap[e.a] || bMap[e.a], atomB = aMap[e.b] || bMap[e.b];
      if (!atomA || !atomB) continue;
      const value = e.oa + (e.ob - e.oa) * t;
      const gapA = showsLabel(e.a) ? 11 : 0, gapB = showsLabel(e.b) ? 11 : 0;
      const w = t < 0.5 ? e.wa : e.wb;
      if (w && value > 0.95 && value < 1.05) out.push(wedgeLines(v, atomA, atomB, w.wedge, w.wedge_from, gapA, gapB));
      else out.push(bondLines(v, atomA, atomB, value, gapA, gapB));
    }

    out.push(labelsMarkup(v, A, B, t, aMap, bMap));
    if (opts.lonePairs !== false) {
      if (A === B || t === 0) out.push(lonePairsMarkup(v, A, 1));
      else if (t === 1) out.push(lonePairsMarkup(v, B, 1));
      else { out.push(lonePairsMarkup(v, A, 1 - t)); out.push(lonePairsMarkup(v, B, t)); }
    }
    return out.join("");
  }

  // The resonance hybrid: bonds that differ between structures get a solid line plus a dashed one,
  // and atoms that carry a charge in some structures get a partial charge.
  function hybrid(view, drawn, info, phase) {
    const out = [];
    const partial = {};
    for (const b of info.bonds) partial[Math.min(b.a, b.b) + "-" + Math.max(b.a, b.b)] = b;
    for (const b of drawn.bonds) {
      const a = M.getAtom(drawn, b.a), c = M.getAtom(drawn, b.b);
      const info2 = partial[Math.min(b.a, b.b) + "-" + Math.max(b.a, b.b)];
      const gapA = labelVisible(drawn, a) || info.atoms.some((x) => x.id === a.id) ? 11 : 0;
      const gapB = labelVisible(drawn, c) || info.atoms.some((x) => x.id === c.id) ? 11 : 0;
      if (!info2) { out.push(bondLines(view, a, c, b.order, gapA, gapB)); continue; }
      out.push(bondLines(view, a, c, info2.min, gapA, gapB));
      const p = view.at(a.id), q = view.at(c.id);
      const dx = q.x - p.x, dy = q.y - p.y, len = Math.hypot(dx, dy) || 1;
      const nx = -dy / len, ny = dx / len, off = info2.min === 1 ? 4.5 : 8;
      out.push(`<line x1="${p.x + dx / len * gapA + nx * off}" y1="${p.y + dy / len * gapA + ny * off}" ` +
        `x2="${q.x - dx / len * gapB + nx * off}" y2="${q.y - dy / len * gapB + ny * off}" stroke="${INK}" ` +
        `stroke-width="2.2" stroke-linecap="round" stroke-dasharray="5 4" stroke-dashoffset="${-phase * 9}"/>`);
    }
    for (const atom of drawn.atoms) {
      const p = view.at(atom.id);
      const mark = info.atoms.find((x) => x.id === atom.id);
      if (labelVisible(drawn, atom) || mark) {
        out.push(`<text x="${p.x}" y="${p.y}" text-anchor="middle" dominant-baseline="central" font-size="18" ` +
          `font-weight="600" fill="${COLORS[atom.element] || INK}">${labelText(drawn, atom, false)}</text>`);
      }
      if (mark) {
        const sign = mark.sign === "-" ? "δ⁻" : mark.sign === "+" ? "δ⁺" : "δ±";
        const color = mark.sign === "+" ? "#2563eb" : "#e11d48";
        out.push(`<text x="${p.x + 15}" y="${p.y - 15}" text-anchor="middle" font-size="${mark.major ? 17 : 12}" ` +
          `font-weight="700" fill="${color}" opacity="${mark.major ? 1 : 0.6}">${sign}</text>`);
      }
    }
    return out.join("");
  }

  // Curved electron-pushing arrows, drawn on the positions of `state`. `progress` runs 0..1.
  function arrows(view, state, list, progress) {
    const at = {};
    for (const a of state.atoms) at[a.id] = view.place(a.x, a.y);
    const points = Object.keys(at).map((k) => at[k]);
    const cx = points.reduce((s, p) => s + p.x, 0) / points.length;
    const cy = points.reduce((s, p) => s + p.y, 0) / points.length;

    function endpoint(ref) {
      if (ref.type === "bond") {
        const p = at[ref.a], q = at[ref.b];
        return { x: (p.x + q.x) / 2, y: (p.y + q.y) / 2 };
      }
      const p = at[ref.atom];
      const neighbours = M.neighbors(state, ref.atom);
      let angle = -Math.PI / 2;
      if (neighbours.length) {
        const sx = neighbours.reduce((s, n) => s + (at[n.atom.id].x - p.x), 0);
        const sy = neighbours.reduce((s, n) => s + (at[n.atom.id].y - p.y), 0);
        angle = Math.atan2(-sy, -sx);   // away from the bonds, where the lone pair is
      }
      return { x: p.x + 14 * Math.cos(angle), y: p.y + 14 * Math.sin(angle) };
    }

    const out = [];
    for (const arrow of list) {
      const from = endpoint(arrow.from), to = endpoint(arrow.to);
      const mx = (from.x + to.x) / 2, my = (from.y + to.y) / 2;
      const dx = to.x - from.x, dy = to.y - from.y, len = Math.hypot(dx, dy) || 1;
      let nx = -dy / len, ny = dx / len;
      if ((mx + nx - cx) * (mx + nx - cx) + (my + ny - cy) * (my + ny - cy) <
          (mx - nx - cx) * (mx - nx - cx) + (my - ny - cy) * (my - ny - cy)) { nx = -nx; ny = -ny; }
      const bend = 0.4 * len + 12;
      const qx = mx + nx * bend, qy = my + ny * bend;
      out.push(`<path d="M ${from.x} ${from.y} Q ${qx} ${qy} ${to.x} ${to.y}" pathLength="1" fill="none" stroke="${ARROW}" ` +
        `stroke-width="2.4" stroke-linecap="round" stroke-dasharray="1 1" stroke-dashoffset="${1 - clamp01(progress)}"/>`);
      if (progress > 0.96) {
        const tx = to.x - qx, ty = to.y - qy, tl = Math.hypot(tx, ty) || 1;
        const ux = tx / tl, uy = ty / tl, px = -uy, py = ux;
        out.push(`<polygon points="${to.x},${to.y} ${to.x - ux * 9 + px * 4.5},${to.y - uy * 9 + py * 4.5} ` +
          `${to.x - ux * 9 - px * 4.5},${to.y - uy * 9 - py * 4.5}" fill="${ARROW}"/>`);
      }
    }
    return out.join("");
  }

  function svg(view, inner, extra) {
    return `<svg viewBox="0 0 ${view.W} ${view.H}" width="100%" xmlns="http://www.w3.org/2000/svg" ${extra || ""}>${inner}</svg>`;
  }

  window.OrgoDraw = { stateFrom, fit, frame, hybrid, arrows, svg, labelText, labelVisible };
})();
