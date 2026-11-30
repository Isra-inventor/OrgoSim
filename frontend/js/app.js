// Drawing and interaction. The chemistry rules and the data live in model.js;
// this file reads that state, draws it as SVG, and turns mouse/keyboard input into changes.
(function () {
  "use strict";

  const M = window.OrgoModel;

  const BOND_LEN = 50;      // px length of a new bond
  const SNAP_DEG = 30;      // new bonds snap to multiples of this angle
  const GRID = 10;          // first atoms snap to this grid
  const ATOM_HIT = 16;      // how close a click must be to count as "on an atom"
  const BOND_HIT = 8;
  const DRAG_MIN = 6;       // px of movement before a click becomes a drag
  const LABEL_GAP = 12;     // bonds stop this far from a drawn label
  const STORAGE_KEY = "orgosim-drawing";

  const COLORS = {
    C: "#1c2333", Si: "#1c2333", H: "#555d70", O: "#d32f2f", N: "#2f4fd8", S: "#b58900",
    P: "#e65100", F: "#2e9d4a", Cl: "#2e9d4a", Br: "#a0522d", I: "#6a1b9a", B: "#d9638a",
  };
  const KEY_ELEMENTS = { c: "C", n: "N", o: "O", s: "S", p: "P", f: "F", h: "H", b: "B", i: "I", l: "Cl", r: "Br" };
  const PALETTE_ELEMENTS = ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "H"];
  const STYLES_3D = {
    ball: { stick: { radius: 0.14 }, sphere: { scale: 0.28 } },
    space: { sphere: { scale: 1.0 } },
  };
  const SUBSCRIPTS = { 2: "₂", 3: "₃", 4: "₄", 5: "₅", 6: "₆" };

  const svg = document.getElementById("canvas");
  const popup = document.getElementById("popup");
  const toastEl = document.getElementById("toast");
  const hint = document.getElementById("hint");
  const viewerEl = document.getElementById("viewer");

  let state = M.createState();
  const undoStack = [];
  const redoStack = [];
  let tool = "draw";
  let currentElement = "C";
  let showLonePairs = true;
  let hoverId = null;
  let popupId = null;
  let highlightIds = [];   // atoms highlighted from the dock (a hovered functional group, a rotating bond...)
  let selectedAnchor = null; // an atom id of the selected molecule (null = none chosen)
  let hoverComp = null;      // first atom id of the molecule under the select tool
  let marquee = null;        // {x1, y1, x2, y2} while dragging a selection rectangle
  let chips = [];            // clickable (i) badges, one per molecule: {x, y, anchor}
  let overlay = null;        // e.g. {type: "polarity"} requested by the dock
  let showOrbitals = false;
  let lastData = null;       // last 3D answer from the server (mol block + p-orbital geometry)
  let drag = null;      // {fromId, origin, startP, moved}
  let preview = null;   // {x1, y1, x2, y2}
  let mode = "draw";
  let viewer = null;
  let lastKey = null;
  let lastMolblock = null;

  // ---------- small helpers ----------

  let toastTimer = null;
  function toast(message, isError) {
    toastEl.textContent = message;
    toastEl.className = "show" + (isError === false ? "" : " error");
    clearTimeout(toastTimer);
    toastTimer = setTimeout(() => { toastEl.className = ""; }, 2800);
  }

  function save() {
    try { localStorage.setItem(STORAGE_KEY, M.snapshot(state)); } catch (e) { /* storage may be blocked */ }
    if (window.OrgoDock) window.OrgoDock.update();
  }

  function load() {
    try {
      const raw = localStorage.getItem(STORAGE_KEY);
      if (!raw) return;
      const saved = M.restore(raw);
      if (Array.isArray(saved.atoms) && Array.isArray(saved.bonds)) state = saved;
    } catch (e) { /* ignore a corrupt save */ }
  }

  function pointer(e) {
    const rect = svg.getBoundingClientRect();
    return { x: e.clientX - rect.left, y: e.clientY - rect.top };
  }

  function round1(v) { return Math.round(v * 10) / 10; }

  function atomAt(p, excludeId) {
    let best = null;
    let bestDist = ATOM_HIT;
    for (const atom of state.atoms) {
      if (atom.id === excludeId) continue;
      const d = Math.hypot(atom.x - p.x, atom.y - p.y);
      if (d <= bestDist) { best = atom; bestDist = d; }
    }
    return best;
  }

  function distanceToSegment(p, a, b) {
    const dx = b.x - a.x, dy = b.y - a.y;
    const lengthSq = dx * dx + dy * dy;
    let t = lengthSq === 0 ? 0 : ((p.x - a.x) * dx + (p.y - a.y) * dy) / lengthSq;
    t = Math.max(0, Math.min(1, t));
    return Math.hypot(p.x - (a.x + t * dx), p.y - (a.y + t * dy));
  }

  function bondAt(p) {
    for (const bond of state.bonds) {
      const a = M.getAtom(state, bond.a), b = M.getAtom(state, bond.b);
      if (distanceToSegment(p, a, b) <= BOND_HIT) return bond;
    }
    return null;
  }

  function snapGrid(p) {
    return { x: Math.round(p.x / GRID) * GRID, y: Math.round(p.y / GRID) * GRID };
  }

  // Where a new bond from `origin` toward `p` ends: fixed length, angle snapped to 30 degrees.
  function snapEnd(origin, p) {
    const step = (SNAP_DEG * Math.PI) / 180;
    const angle = Math.round(Math.atan2(p.y - origin.y, p.x - origin.x) / step) * step;
    return { x: round1(origin.x + BOND_LEN * Math.cos(angle)), y: round1(origin.y + BOND_LEN * Math.sin(angle)) };
  }

  // ---------- molecules and selection ----------

  // A "molecule" is a connected group of atoms. The selected one is what the dock and the 3D view use.
  function currentSelection() {
    const comps = M.components(state);
    let comp = null;
    if (selectedAnchor !== null) comp = comps.find((c) => c.ids.includes(selectedAnchor)) || null;
    if (!comp && comps.length === 1) comp = comps[0];
    return comp ? { ids: comp.ids, bbox: comp.bbox, graph: M.toGraph(state, comp.ids) } : null;
  }

  function openDock() {
    if (document.getElementById("dock").classList.contains("closed")) document.getElementById("infoToggle").click();
  }

  function selectAnchor(id) {
    selectedAnchor = id;
    if (id !== null) openDock();
    if (window.OrgoDock) window.OrgoDock.update();
    render();
  }

  // ---------- changing the state (with undo) ----------

  // Run a change. If it fails, throw it away; if it changed something, remember it for undo.
  function mutate(change) {
    const before = M.snapshot(state);
    const result = change(state) || { ok: true };
    if (result.ok === false) {
      state = M.restore(before);
      toast(result.message);
      render();
      return result;
    }
    if (M.snapshot(state) !== before) {
      undoStack.push(before);
      redoStack.length = 0;
      save();
    }
    render();
    return result;
  }

  function undo() {
    if (!undoStack.length) return;
    redoStack.push(M.snapshot(state));
    state = M.restore(undoStack.pop());
    afterHistoryChange();
  }

  function redo() {
    if (!redoStack.length) return;
    undoStack.push(M.snapshot(state));
    state = M.restore(redoStack.pop());
    afterHistoryChange();
  }

  function afterHistoryChange() {
    if (popupId !== null && !M.getAtom(state, popupId)) closePopup();
    save();
    render();
    renderPopup();
  }

  // ---------- drawing ----------

  function labelVisible(atom) {
    return atom.element !== "C" || atom.charge !== 0 || M.neighbors(state, atom.id).length === 0;
  }

  function labelText(atom) {
    const h = M.implicitHydrogens(state, atom);
    let text = atom.element;
    if (h > 0) text += "H" + (h > 1 ? SUBSCRIPTS[h] || h : "");
    const charge = M.chargeText(atom.charge).replace("+", "⁺").replace("−", "⁻").replace("2", "²");
    return text + charge;
  }

  function angularDistance(a, b) {
    const d = Math.abs(a - b) % (2 * Math.PI);
    return d > Math.PI ? 2 * Math.PI - d : d;
  }

  // Put each lone pair in the biggest remaining gap around the atom.
  function lonePairAngles(atom, count) {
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
  function wedgeMarkup(bond, a, b, ux, uy, nx, ny, gapA, gapB) {
    const fromA = bond.wedge.from === a.id;
    const from = fromA ? a : b, to = fromA ? b : a;
    const dir = fromA ? 1 : -1;
    const gapFrom = fromA ? gapA : gapB, gapTo = fromA ? gapB : gapA;
    const sx = from.x + dir * ux * gapFrom, sy = from.y + dir * uy * gapFrom;
    const ex = to.x - dir * ux * gapTo, ey = to.y - dir * uy * gapTo;
    if (bond.wedge.type === "up") {
      return `<polygon points="${sx},${sy} ${ex + nx * 5},${ey + ny * 5} ${ex - nx * 5},${ey - ny * 5}" fill="#1c2333" stroke="#1c2333" stroke-linejoin="round"/>`;
    }
    const lines = [];
    for (let i = 0; i < 7; i++) {
      const t = (i + 0.7) / 7.4;
      const x = sx + (ex - sx) * t, y = sy + (ey - sy) * t, half = 0.9 + 4.4 * t;
      lines.push(`<line x1="${x + nx * half}" y1="${y + ny * half}" x2="${x - nx * half}" y2="${y - ny * half}" stroke="#1c2333" stroke-width="1.9" stroke-linecap="round"/>`);
    }
    return lines.join("");
  }

  function bondMarkup(bond) {
    const a = M.getAtom(state, bond.a), b = M.getAtom(state, bond.b);
    const dx = b.x - a.x, dy = b.y - a.y;
    const length = Math.hypot(dx, dy);
    if (length === 0) return "";
    const ux = dx / length, uy = dy / length, nx = -uy, ny = ux;
    const gapA = labelVisible(a) ? LABEL_GAP : 0;
    const gapB = labelVisible(b) ? LABEL_GAP : 0;
    const x1 = a.x + ux * gapA, y1 = a.y + uy * gapA;
    const x2 = b.x - ux * gapB, y2 = b.y - uy * gapB;
    if (bond.wedge && bond.order === 1) return wedgeMarkup(bond, a, b, ux, uy, nx, ny, gapA, gapB);
    const offsets = bond.order === 1 ? [0] : bond.order === 2 ? [-3.5, 3.5] : [-5, 0, 5];
    return offsets.map((o) =>
      `<line x1="${x1 + nx * o}" y1="${y1 + ny * o}" x2="${x2 + nx * o}" y2="${y2 + ny * o}" ` +
      `stroke="#1c2333" stroke-width="2.4" stroke-linecap="round"/>`).join("");
  }

  function polarityMarkup(ids) {
    const set = new Set(ids);
    const out = [];
    const net = {};
    for (const bond of state.bonds) {
      if (!set.has(bond.a)) continue;
      const a = M.getAtom(state, bond.a), b = M.getAtom(state, bond.b);
      const diff = Math.abs(M.ELECTRONEGATIVITY[a.element] - M.ELECTRONEGATIVITY[b.element]);
      if (diff < 0.4) continue;
      const neg = M.ELECTRONEGATIVITY[a.element] > M.ELECTRONEGATIVITY[b.element] ? a : b;
      const pos = neg === a ? b : a;
      const dx = neg.x - pos.x, dy = neg.y - pos.y, len = Math.hypot(dx, dy) || 1;
      const ux = dx / len, uy = dy / len, nx = -uy, ny = ux, off = 18;
      const sx = pos.x + ux * len * 0.3 + nx * off, sy = pos.y + uy * len * 0.3 + ny * off;
      const ex = pos.x + ux * len * 0.7 + nx * off, ey = pos.y + uy * len * 0.7 + ny * off;
      out.push(`<line x1="${sx}" y1="${sy}" x2="${ex - ux * 7}" y2="${ey - uy * 7}" stroke="#e11d48" stroke-width="2.2" stroke-linecap="round"/>` +
        `<polygon points="${ex},${ey} ${ex - ux * 9 + nx * 4.5},${ey - uy * 9 + ny * 4.5} ${ex - ux * 9 - nx * 4.5},${ey - uy * 9 - ny * 4.5}" fill="#e11d48"/>` +
        `<line x1="${sx - nx * 4}" y1="${sy - ny * 4}" x2="${sx + nx * 4}" y2="${sy + ny * 4}" stroke="#2563eb" stroke-width="2.2" stroke-linecap="round"/>`);
      net[pos.id] = (net[pos.id] || 0) + diff;
      net[neg.id] = (net[neg.id] || 0) - diff;
    }
    for (const id of Object.keys(net)) {
      if (Math.abs(net[id]) < 0.4) continue;
      const atom = M.getAtom(state, Number(id));
      const negative = net[id] < 0;
      const strong = Math.abs(net[id]) >= 1;
      out.push(`<text x="${atom.x + 20}" y="${atom.y - 20}" text-anchor="middle" font-size="${strong ? 18 : 14}" font-weight="700" ` +
        `fill="${negative ? "#e11d48" : "#2563eb"}">${negative ? "\u03b4\u207b" : "\u03b4\u207a"}</text>`);
    }
    return out.join("");
  }

  function render() {
    const parts = [];
    const comps = M.components(state);
    const selection = currentSelection();
    chips = [];
    for (const comp of comps) {
      const b = comp.bbox;
      const selected = selection && selection.ids[0] === comp.ids[0];
      if (selected || (tool === "select" && hoverComp === comp.ids[0])) {
        parts.push(`<rect x="${b.x1 - 30}" y="${b.y1 - 30}" width="${b.x2 - b.x1 + 60}" height="${b.y2 - b.y1 + 60}" rx="18" ` +
          `fill="#4f46e5" fill-opacity="${selected ? 0.05 : 0.03}" stroke="#4f46e5" stroke-opacity="${selected ? 1 : 0.45}" ` +
          `stroke-width="1.6" stroke-dasharray="6 5"/>`);
      }
      chips.push({ x: b.x2 + 34, y: b.y1 - 34, anchor: comp.ids[0], selected: !!selected });
    }

    for (const atom of state.atoms) {
      if (atom.id === hoverId || atom.id === popupId) {
        parts.push(`<circle cx="${atom.x}" cy="${atom.y}" r="15" fill="#e8e7fd" opacity="0.9"/>`);
      }
    }
    for (const atom of state.atoms) {
      if (highlightIds.includes(atom.id)) {
        parts.push(`<circle cx="${atom.x}" cy="${atom.y}" r="17" fill="#fde68a" opacity="0.85"/>`);
      }
    }
    for (const bond of state.bonds) parts.push(bondMarkup(bond));

    if (preview) {
      parts.push(`<line x1="${preview.x1}" y1="${preview.y1}" x2="${preview.x2}" y2="${preview.y2}" ` +
        `stroke="#4f46e5" stroke-width="2.4" stroke-dasharray="5 5" stroke-linecap="round"/>`);
    }

    for (const atom of state.atoms) {
      if (labelVisible(atom)) {
        parts.push(`<text x="${atom.x}" y="${atom.y}" text-anchor="middle" dominant-baseline="central" ` +
          `font-size="20" font-weight="600" fill="${COLORS[atom.element] || "#1c2333"}">${labelText(atom)}</text>`);
      }
      if (showLonePairs) {
        const count = M.lonePairCount(state, atom);
        const radius = labelVisible(atom) ? 19 : 11;
        lonePairAngles(atom, count).forEach((angle) => {
          const cx = atom.x + radius * Math.cos(angle), cy = atom.y + radius * Math.sin(angle);
          const px = -Math.sin(angle) * 3.6, py = Math.cos(angle) * 3.6;
          parts.push(`<circle cx="${cx + px}" cy="${cy + py}" r="2.2" fill="#1c2333"/>` +
            `<circle cx="${cx - px}" cy="${cy - py}" r="2.2" fill="#1c2333"/>`);
        });
      }
    }

    if (overlay && overlay.type === "polarity" && selection) parts.push(polarityMarkup(selection.ids));

    for (const chip of chips) {
      parts.push(`<g style="cursor:pointer"><circle cx="${chip.x}" cy="${chip.y}" r="11" fill="${chip.selected ? "#4f46e5" : "#ffffff"}" ` +
        `stroke="#4f46e5" stroke-width="1.6"/><text x="${chip.x}" y="${chip.y + 0.5}" text-anchor="middle" dominant-baseline="central" ` +
        `font-size="13" font-weight="700" font-style="italic" fill="${chip.selected ? "#ffffff" : "#4f46e5"}">i</text></g>`);
    }
    if (marquee) {
      parts.push(`<rect x="${Math.min(marquee.x1, marquee.x2)}" y="${Math.min(marquee.y1, marquee.y2)}" ` +
        `width="${Math.abs(marquee.x2 - marquee.x1)}" height="${Math.abs(marquee.y2 - marquee.y1)}" fill="#4f46e5" fill-opacity="0.06" ` +
        `stroke="#4f46e5" stroke-dasharray="4 4"/>`);
    }

    svg.innerHTML = parts.join("");
    hint.classList.toggle("hidden", state.atoms.length > 0 || drag !== null);
    document.querySelector('[data-action="undo"]').disabled = undoStack.length === 0;
    document.querySelector('[data-action="redo"]').disabled = redoStack.length === 0;
  }

  // ---------- the atom popup ----------

  function closePopup() {
    popupId = null;
    popup.style.display = "none";
    render();
  }

  function openPopup(id) {
    popupId = id;
    renderPopup();
    render();
  }

  function renderPopup() {
    if (popupId === null) return;
    const atom = M.getAtom(state, popupId);
    if (!atom) { popup.style.display = "none"; return; }

    const chip = (attrs, label, active, extra) =>
      `<button class="chip${active ? " active" : ""}${extra ? " " + extra : ""}" ${attrs}>${label}</button>`;
    const charges = [[-1, "−"], [0, "0"], [1, "+"]]
      .map(([value, label]) => chip(`data-charge="${value}"`, label, atom.charge === value)).join("");
    const elements = M.ELEMENTS.map((el) => chip(`data-element="${el}"`, el, atom.element === el)).join("");
    const bonds = M.bondOrderSum(state, atom.id);
    const hybridization = window.OrgoDock ? window.OrgoDock.hybridization(atom.id) : null;

    popup.innerHTML =
      `<h4>Edit atom</h4>` +
      `<div class="row">${charges}${chip('data-action="delete"', "Delete", false, "danger")}</div>` +
      `<div class="row">${elements}</div>` +
      `<div class="info">Bonds ${bonds} &middot; hydrogens ${M.implicitHydrogens(state, atom)} ` +
      `&middot; lone pairs ${M.lonePairCount(state, atom)}${hybridization ? " &middot; " + hybridization : ""}</div>`;
    popup.style.display = "block";

    let left = atom.x + 30;
    let top = atom.y - 24;
    if (left + popup.offsetWidth > window.innerWidth - 12) left = atom.x - 30 - popup.offsetWidth;
    top = Math.max(70, Math.min(top, window.innerHeight - popup.offsetHeight - 12));
    popup.style.left = Math.max(12, left) + "px";
    popup.style.top = top + "px";
  }

  popup.addEventListener("click", (e) => {
    const button = e.target.closest("button");
    if (!button || popupId === null) return;
    const id = popupId;
    if (button.dataset.charge !== undefined) {
      mutate((s) => M.setCharge(s, id, Number(button.dataset.charge)));
    } else if (button.dataset.element) {
      mutate((s) => M.setElement(s, id, button.dataset.element));
    } else if (button.dataset.action === "delete") {
      mutate((s) => M.removeAtom(s, id));
      closePopup();
      return;
    }
    renderPopup();
  });

  // ---------- mouse ----------

  svg.addEventListener("pointerdown", (e) => {
    if (e.button !== 0 || mode !== "draw") return;
    if (popupId !== null) closePopup();
    const p = pointer(e);
    const chip = chips.find((c) => Math.hypot(c.x - p.x, c.y - p.y) <= 14);
    if (chip) { selectAnchor(chip.anchor); return; }
    const atom = atomAt(p);

    if (tool === "wedge") {
      const target = bondAt(p);
      if (!target) { toast("Click a bond to make it a wedge or a dash (click near the stereocentre end).", false); return; }
      const a = M.getAtom(state, target.a), b = M.getAtom(state, target.b);
      const fromId = Math.hypot(p.x - a.x, p.y - a.y) <= Math.hypot(p.x - b.x, p.y - b.y) ? a.id : b.id;
      mutate((s) => M.cycleWedge(s, M.findBond(s, target.a, target.b), fromId));
      return;
    }

    if (tool === "select") {
      if (atom) { selectAnchor(atom.id); return; }
      const hitBond = bondAt(p);
      if (hitBond) { selectAnchor(hitBond.a); return; }
      marquee = { x1: p.x, y1: p.y, x2: p.x, y2: p.y };
      svg.setPointerCapture(e.pointerId);
      return;
    }

    if (tool === "erase") {
      if (atom) mutate((s) => M.removeAtom(s, atom.id));
      else {
        const bond = bondAt(p);
        if (bond) mutate((s) => M.removeBond(s, bond));
      }
      return;
    }

    if (atom) {
      drag = { fromId: atom.id, origin: { x: atom.x, y: atom.y }, startP: p, moved: false };
    } else {
      const bond = bondAt(p);
      if (bond) { mutate((s) => M.cycleBond(s, M.findBond(s, bond.a, bond.b))); return; }
      drag = { fromId: null, origin: snapGrid(p), startP: p, moved: false };
    }
    svg.setPointerCapture(e.pointerId);
    render();
  });

  svg.addEventListener("pointermove", (e) => {
    if (mode !== "draw") return;
    const p = pointer(e);

    if (marquee) { marquee.x2 = p.x; marquee.y2 = p.y; render(); return; }
    if (tool === "select") {
      const under = atomAt(p);
      let id = null;
      if (under) id = M.components(state).find((c) => c.ids.includes(under.id)).ids[0];
      if (id !== hoverComp) { hoverComp = id; render(); }
      return;
    }

    if (drag) {
      if (!drag.moved && Math.hypot(p.x - drag.startP.x, p.y - drag.startP.y) > DRAG_MIN) drag.moved = true;
      if (drag.moved) {
        const target = atomAt(p, drag.fromId);
        let end = target ? { x: target.x, y: target.y } : snapEnd(drag.origin, p);
        if (!target) {
          const near = atomAt(end, drag.fromId);
          if (near) end = { x: near.x, y: near.y };
        }
        preview = { x1: drag.origin.x, y1: drag.origin.y, x2: end.x, y2: end.y };
      }
      render();
      return;
    }

    const atom = tool === "draw" ? atomAt(p) : null;
    const id = atom ? atom.id : null;
    if (id !== hoverId) { hoverId = id; render(); }
  });

  function finishMarquee() {
    const m = marquee;
    marquee = null;
    const x1 = Math.min(m.x1, m.x2), x2 = Math.max(m.x1, m.x2), y1 = Math.min(m.y1, m.y2), y2 = Math.max(m.y1, m.y2);
    let best = null, bestCount = 0;
    if (x2 - x1 > 4 || y2 - y1 > 4) {
      for (const comp of M.components(state)) {
        const count = comp.ids.filter((id) => {
          const a = M.getAtom(state, id);
          return a.x >= x1 && a.x <= x2 && a.y >= y1 && a.y <= y2;
        }).length;
        if (count > bestCount) { best = comp; bestCount = count; }
      }
    }
    if (best) selectAnchor(best.ids[0]);
    else selectAnchor(null);
  }

  svg.addEventListener("pointerup", (e) => {
    if (marquee) { finishMarquee(); return; }
    if (!drag) return;
    const d = drag;
    const p = pointer(e);
    drag = null;
    preview = null;

    if (!d.moved) {
      if (d.fromId !== null) openPopup(d.fromId);
      else mutate((s) => { M.addAtom(s, d.origin.x, d.origin.y, currentElement); });
      return;
    }

    mutate((s) => {
      const startId = d.fromId !== null ? d.fromId : M.addAtom(s, d.origin.x, d.origin.y, currentElement).id;
      const start = M.getAtom(s, startId);
      let targetId;
      const target = atomAt(p, startId);
      if (target) {
        targetId = target.id;
      } else {
        const end = snapEnd({ x: start.x, y: start.y }, p);
        const near = atomAt(end, startId);
        targetId = near ? near.id : M.addAtom(s, end.x, end.y, currentElement).id;
      }
      return M.connect(s, startId, targetId);
    });
  });

  svg.addEventListener("pointerleave", () => {
    if (!drag && (hoverId !== null || hoverComp !== null)) { hoverId = null; hoverComp = null; render(); }
  });

  // ---------- keyboard ----------

  document.addEventListener("keydown", (e) => {
    const key = e.key;
    const command = e.ctrlKey || e.metaKey;

    if (command && key.toLowerCase() === "z") { e.preventDefault(); if (e.shiftKey) redo(); else undo(); return; }
    if (command && key.toLowerCase() === "y") { e.preventDefault(); redo(); return; }
    if (key === "Escape") { closePopup(); return; }
    if (command || mode !== "draw") return;

    const id = hoverId !== null ? hoverId : popupId;
    if (id === null) return;
    const atom = M.getAtom(state, id);
    if (!atom) return;

    if (key === "Delete" || key === "Backspace") {
      mutate((s) => M.removeAtom(s, id));
      hoverId = null;
      closePopup();
    } else if (key === "+" || key === "=") {
      mutate((s) => M.setCharge(s, id, atom.charge + 1));
      renderPopup();
    } else if (key === "-" || key === "_") {
      mutate((s) => M.setCharge(s, id, atom.charge - 1));
      renderPopup();
    } else if (KEY_ELEMENTS[key.toLowerCase()]) {
      mutate((s) => M.setElement(s, id, KEY_ELEMENTS[key.toLowerCase()]));
      renderPopup();
    }
  });

  // ---------- palette ----------

  const elementGrid = document.getElementById("elements");
  elementGrid.innerHTML = PALETTE_ELEMENTS
    .map((el) => `<button class="tile${el === currentElement ? " active" : ""}" data-element="${el}">${el}</button>`).join("");

  elementGrid.addEventListener("click", (e) => {
    const button = e.target.closest("button");
    if (!button) return;
    currentElement = button.dataset.element;
    for (const b of elementGrid.children) b.classList.toggle("active", b === button);
  });

  document.getElementById("palette").addEventListener("click", (e) => {
    const button = e.target.closest("[data-tool], [data-action]");
    if (!button) return;
    if (button.dataset.tool) {
      tool = button.dataset.tool;
      for (const b of document.querySelectorAll("[data-tool]")) b.classList.toggle("active", b === button);
      svg.className.baseVal = tool;
      hoverId = null;
      render();
    } else if (button.dataset.action === "undo") undo();
    else if (button.dataset.action === "redo") redo();
    else if (button.dataset.action === "clear") {
      mutate((s) => { s.atoms = []; s.bonds = []; });
      closePopup();
    } else if (button.dataset.action === "lonepairs") {
      showLonePairs = !showLonePairs;
      button.classList.toggle("active", showLonePairs);
      render();
    }
  });

  // ---------- 3D view ----------

  function applyModeUI() {
    for (const b of document.querySelectorAll("#modes button")) b.classList.toggle("active", b.dataset.mode === mode);
    const is3d = mode !== "draw";
    document.body.classList.toggle("is-3d", is3d);
    viewerEl.style.display = is3d ? "block" : "none";
    svg.style.visibility = is3d ? "hidden" : "visible";
  }

  function webglAvailable() {
    try {
      const canvas = document.createElement("canvas");
      return !!(canvas.getContext("webgl") || canvas.getContext("experimental-webgl"));
    } catch (e) {
      return false;
    }
  }

  // To see p orbitals the molecule must be seen edge-on, with the lobes pointing up and down.
  // This rotates the coordinates (mol block, orbital centres and axes) so the p axis is vertical,
  // then tilts the view a little so the lobes don't sit exactly in front of each other.
  function rotationBetween(from, to) {
    const cross = [from[1] * to[2] - from[2] * to[1], from[2] * to[0] - from[0] * to[2], from[0] * to[1] - from[1] * to[0]];
    const c = from[0] * to[0] + from[1] * to[1] + from[2] * to[2];
    if (c < -0.9999) return [[1, 0, 0], [0, -1, 0], [0, 0, -1]];
    const k = 1 / (1 + c);
    const [x, y, z] = cross;
    return [
      [1 - k * (y * y + z * z), -z + k * x * y, y + k * x * z],
      [z + k * x * y, 1 - k * (x * x + z * z), -x + k * y * z],
      [-y + k * x * z, x + k * y * z, 1 - k * (x * x + y * y)],
    ];
  }

  function applyMatrix(R, v) {
    return [R[0][0] * v[0] + R[0][1] * v[1] + R[0][2] * v[2], R[1][0] * v[0] + R[1][1] * v[1] + R[1][2] * v[2],
      R[2][0] * v[0] + R[2][1] * v[1] + R[2][2] * v[2]];
  }

  let alignedCache = { source: null, value: null };
  function alignedForOrbitals(data) {
    if (alignedCache.source === data) return alignedCache.value;
    const orbitals = data.p_orbitals;
    if (!orbitals.length) return data;
    const ref = orbitals[0].axis;
    let sum = [0, 0, 0];
    for (const o of orbitals) {
      const s = o.axis[0] * ref[0] + o.axis[1] * ref[1] + o.axis[2] * ref[2] < 0 ? -1 : 1;
      sum = [sum[0] + s * o.axis[0], sum[1] + s * o.axis[1], sum[2] + s * o.axis[2]];
    }
    const length = Math.hypot(sum[0], sum[1], sum[2]) || 1;
    const up = rotationBetween([sum[0] / length, sum[1] / length, sum[2] / length], [0, 1, 0]);
    const tilt = (22 * Math.PI) / 180;
    const R = [[1, 0, 0], [0, Math.cos(tilt), -Math.sin(tilt)], [0, Math.sin(tilt), Math.cos(tilt)]];
    const full = (v) => applyMatrix(R, applyMatrix(up, v));

    const lines = data.molblock.split("\n");
    const atomCount = parseInt(lines[3].substr(0, 3), 10);
    for (let i = 0; i < atomCount; i++) {
      const line = lines[4 + i];
      const v = full([parseFloat(line.substr(0, 10)), parseFloat(line.substr(10, 10)), parseFloat(line.substr(20, 10))]);
      lines[4 + i] = v.map((c) => c.toFixed(4).padStart(10)).join("") + line.substr(30);
    }
    const value = {
      molblock: lines.join("\n"),
      p_orbitals: orbitals.map((o) => ({ atom: o.atom, center: full(o.center), axis: applyMatrix(R, applyMatrix(up, o.axis)) })),
      p_links: data.p_links,
    };
    alignedCache = { source: data, value };
    return value;
  }

  function paint3D() {
    if (!webglAvailable()) throw new Error("WebGL is turned off or unsupported in this browser.");
    if (!viewer) viewer = $3Dmol.createViewer(viewerEl, { backgroundColor: "#141a2b" });
    const data = showOrbitals && lastData ? alignedForOrbitals(lastData) : lastData;
    viewer.resize();
    viewer.clear();
    viewer.addModel(data.molblock, "sdf");
    viewer.setStyle({}, STYLES_3D[mode]);
    if (showOrbitals) drawOrbitals(data);
    viewer.zoomTo();
    viewer.render();
  }

  // Schematic p orbitals: two lobes per sp2 atom, blue and orange for the two phases. Neighbouring
  // lobes that line up get a green bridge (they can overlap); twisted ones get a red one.
  function drawOrbitals(data) {
    const LOBE = 0.9;
    const point = (o, side) => ({
      x: o.center[0] + side * o.axis[0] * LOBE, y: o.center[1] + side * o.axis[1] * LOBE, z: o.center[2] + side * o.axis[2] * LOBE,
    });
    const byAtom = {};
    for (const o of data.p_orbitals) {
      byAtom[o.atom] = o;
      viewer.addSphere({ center: point(o, 1), radius: 0.48, color: "#3b82f6", alpha: 0.7 });
      viewer.addSphere({ center: point(o, -1), radius: 0.48, color: "#f97316", alpha: 0.7 });
    }
    for (const link of data.p_links) {
      const a = byAtom[link.a], b = byAtom[link.b];
      const good = link.alignment >= 0.85;
      for (const side of [1, -1]) {
        viewer.addCylinder({ start: point(a, side), end: point(b, side), radius: good ? 0.13 : 0.07,
          color: good ? "#22c55e" : "#ef4444", alpha: good ? 0.7 : 0.55, fromCap: 1, toCap: 1 });
      }
    }
  }

  async function setMode(next) {
    if (next === mode) return;
    closePopup();

    if (next === "draw") { mode = "draw"; applyModeUI(); return; }
    if (mode !== "draw") { mode = next; applyModeUI(); paint3D(); return; }

    if (!state.atoms.length) { toast("Draw a molecule first.", false); return; }
    const selection = currentSelection();
    if (!selection) { toast("Several molecules are drawn. Select one first (click its \u24d8).", false); return; }

    // Ask the server (RDKit) to build the 3D structure from the selected molecule.
    const graph = selection.graph;
    const key = JSON.stringify(graph);
    if (key !== lastKey) {
      toast("Building 3D structure...", false);
      let response;
      try {
        response = await fetch("/api/molecule/graph", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(graph),
        });
      } catch (err) {
        toast("Can't reach the server.");
        return;
      }
      if (!response.ok) {
        const body = await response.json().catch(() => ({}));
        toast(typeof body.detail === "string"
          ? body.detail
          : "The server said no (HTTP " + response.status + "). Is it running the latest code?");
        return;
      }
      lastData = await response.json();
      lastMolblock = lastData.molblock;
      lastKey = key;
    }
    mode = next;
    applyModeUI();
    paint3D();
  }

  document.getElementById("modes").addEventListener("click", (e) => {
    const button = e.target.closest("button");
    if (!button) return;
    setMode(button.dataset.mode).catch((err) => {
      console.error(err);
      mode = "draw";
      applyModeUI();
      toast("3D view failed: " + err.message);
    });
  });

  const orbitalsToggle = document.getElementById("orbitalsToggle");
  orbitalsToggle.addEventListener("click", () => {
    if (!lastData || !lastData.p_orbitals.length) {
      toast("This molecule has no p orbitals to show: every atom is sp\u00b3.", false);
      return;
    }
    showOrbitals = !showOrbitals;
    orbitalsToggle.classList.toggle("active", showOrbitals);
    document.getElementById("orbitalsLegend").style.display = showOrbitals ? "block" : "none";
    paint3D();
  });

  // ---------- start ----------

  load();
  render();
  if (window.OrgoDock) {
    window.OrgoDock.attach({
      getState: () => state,
      getSelection: currentSelection,
      setHighlight: (ids) => { highlightIds = ids; render(); },
      setOverlay: (value) => { overlay = value; render(); },
      toast: toast,
    });
  }
})();
