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
  let highlightIds = [];   // atoms highlighted from the info panel (a hovered functional group)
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
    if (window.OrgoPanel) window.OrgoPanel.schedule();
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
    const offsets = bond.order === 1 ? [0] : bond.order === 2 ? [-3.5, 3.5] : [-5, 0, 5];
    return offsets.map((o) =>
      `<line x1="${x1 + nx * o}" y1="${y1 + ny * o}" x2="${x2 + nx * o}" y2="${y2 + ny * o}" ` +
      `stroke="#1c2333" stroke-width="2.4" stroke-linecap="round"/>`).join("");
  }

  function render() {
    const parts = [];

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
    const hybridization = window.OrgoPanel ? window.OrgoPanel.hybridization(atom.id) : null;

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
    const atom = atomAt(p);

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

  svg.addEventListener("pointerup", (e) => {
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
    if (!drag && hoverId !== null) { hoverId = null; render(); }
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

  function paint3D() {
    if (!webglAvailable()) throw new Error("WebGL is turned off or unsupported in this browser.");
    if (!viewer) viewer = $3Dmol.createViewer(viewerEl, { backgroundColor: "#141a2b" });
    viewer.resize();
    viewer.clear();
    viewer.addModel(lastMolblock, "sdf");
    viewer.setStyle({}, STYLES_3D[mode]);
    viewer.zoomTo();
    viewer.render();
  }

  async function setMode(next) {
    if (next === mode) return;
    closePopup();

    if (next === "draw") { mode = "draw"; applyModeUI(); return; }
    if (mode !== "draw") { mode = next; applyModeUI(); paint3D(); return; }

    if (!state.atoms.length) { toast("Draw a molecule first.", false); return; }

    // Ask the server (RDKit) to build the 3D structure from our drawing.
    const graph = M.toGraph(state);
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
      lastMolblock = (await response.json()).molblock;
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

  // ---------- start ----------

  load();
  render();
  if (window.OrgoPanel) {
    window.OrgoPanel.attach({
      getState: () => state,
      setHighlight: (ids) => { highlightIds = ids; render(); },
    });
  }
})();
