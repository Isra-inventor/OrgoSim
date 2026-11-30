// Draws skeletal structures as SVG markup. Used by the lens dock (resonance stage, thumbnails).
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

  // A model state (what model.js works on) from the drawn atoms plus one contributor's charges and bonds.
  function stateFrom(baseAtoms, contributor) {
    const charges = {};
    for (const a of contributor.atoms) charges[a.id] = a.charge;
    return {
      atoms: baseAtoms.map((a) => ({ id: a.id, element: a.element, x: a.x, y: a.y, charge: charges[a.id] || 0 })),
      bonds: contributor.bonds.map((b) => ({ a: b.a, b: b.b, order: b.order })),
      nextId: 0,
    };
  }

  // Scale and centre the atoms so they fit a W x H box.
  function fit(atoms, W, H, pad, maxScale) {
    const xs = atoms.map((a) => a.x), ys = atoms.map((a) => a.y);
    const x1 = Math.min(...xs), x2 = Math.max(...xs), y1 = Math.min(...ys), y2 = Math.max(...ys);
    const s = Math.min((W - 2 * pad) / Math.max(x2 - x1, 1), (H - 2 * pad) / Math.max(y2 - y1, 1), maxScale || 1);
    const cx = (x1 + x2) / 2, cy = (y1 + y2) / 2;
    const place = {};
    for (const a of atoms) place[a.id] = { x: (a.x - cx) * s + W / 2, y: (a.y - cy) * s + H / 2 };
    return { W, H, s, at: (id) => place[id] };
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

  function bondLines(view, a, b, order, gapA, gapB, opacity) {
    const p = view.at(a.id), q = view.at(b.id);
    const dx = q.x - p.x, dy = q.y - p.y, len = Math.hypot(dx, dy);
    if (!len) return "";
    const ux = dx / len, uy = dy / len, nx = -uy, ny = ux;
    const x1 = p.x + ux * gapA, y1 = p.y + uy * gapA, x2 = q.x - ux * gapB, y2 = q.y - uy * gapB;
    const d = 3.4 * Math.max(0.8, Math.min(view.s, 1.25));
    const lines = [];
    const line = (offset, alpha) => lines.push(
      `<line x1="${x1 + nx * offset}" y1="${y1 + ny * offset}" x2="${x2 + nx * offset}" y2="${y2 + ny * offset}" ` +
      `stroke="${INK}" stroke-width="2.2" stroke-linecap="round" opacity="${alpha * opacity}"/>`);
    const v = order;
    if (v <= 2) {
      const f = clamp01(v - 1);
      if (f === 0) line(0, 1);
      else { line(-d * f, 1); line(d * f, f); }
    } else {
      line(0, 1); line(d, clamp01(v - 1)); line(-d, clamp01(v - 2));
    }
    return lines.join("");
  }

  function atomMarkup(view, state, opacity, opts) {
    const out = [];
    for (const atom of state.atoms) {
      const p = view.at(atom.id);
      if (labelVisible(state, atom)) {
        out.push(`<text x="${p.x}" y="${p.y}" text-anchor="middle" dominant-baseline="central" font-size="${18 * Math.max(0.85, Math.min(view.s, 1.1))}" ` +
          `font-weight="600" fill="${COLORS[atom.element] || INK}" opacity="${opacity}">${labelText(state, atom, true)}</text>`);
      }
    }
    if (opts.lonePairs !== false) {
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
    }
    return out.join("");
  }

  // One frame of the morph between structure A and structure B (t = 0 is A, t = 1 is B).
  function frame(view, A, B, t, opts) {
    opts = opts || {};
    const out = [];
    for (const id of opts.highlight || []) {
      const p = view.at(id);
      if (p) out.push(`<circle cx="${p.x}" cy="${p.y}" r="15" fill="#fde68a" opacity="0.9"/>`);
    }
    const keyOf = (b) => Math.min(b.a, b.b) + "-" + Math.max(b.a, b.b);
    const orderB = {};
    for (const b of B.bonds) orderB[keyOf(b)] = b.order;
    for (const b of A.bonds) {
      const a = M.getAtom(A, b.a), c = M.getAtom(A, b.b);
      const va = b.order, vb = orderB[keyOf(b)] !== undefined ? orderB[keyOf(b)] : b.order;
      const gapA = labelVisible(A, a) || labelVisible(B, M.getAtom(B, b.a)) ? 11 : 0;
      const gapB = labelVisible(A, c) || labelVisible(B, M.getAtom(B, b.b)) ? 11 : 0;
      out.push(bondLines(view, a, c, va + (vb - va) * t, gapA, gapB, 1));
    }
    if (A === B || t === 0) out.push(atomMarkup(view, A, 1, opts));
    else if (t === 1) out.push(atomMarkup(view, B, 1, opts));
    else { out.push(atomMarkup(view, A, 1 - t, opts)); out.push(atomMarkup(view, B, t, opts)); }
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
      if (!info2) { out.push(bondLines(view, a, c, b.order, gapA, gapB, 1)); continue; }
      out.push(bondLines(view, a, c, info2.min, gapA, gapB, 1));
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

  // Curved electron-pushing arrows. `progress` runs 0..1 (the arrow is drawn out along its length).
  function arrows(view, state, list, progress) {
    const points = state.atoms.map((a) => view.at(a.id));
    const cx = points.reduce((s, p) => s + p.x, 0) / points.length;
    const cy = points.reduce((s, p) => s + p.y, 0) / points.length;

    function endpoint(ref) {
      if (ref.type === "bond") {
        const p = view.at(ref.a), q = view.at(ref.b);
        return { x: (p.x + q.x) / 2, y: (p.y + q.y) / 2 };
      }
      const atom = M.getAtom(state, ref.atom);
      const p = view.at(ref.atom);
      const neighbours = M.neighbors(state, ref.atom);
      let angle;
      if (neighbours.length === 0) angle = -Math.PI / 2;
      else {
        const sx = neighbours.reduce((s, n) => s + (view.at(n.atom.id).x - p.x), 0);
        const sy = neighbours.reduce((s, n) => s + (view.at(n.atom.id).y - p.y), 0);
        angle = Math.atan2(-sy, -sx);   // away from the bonds, where the lone pair is
        if (atom.element === "C" && neighbours.length >= 2) angle = Math.atan2(-sy, -sx);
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
