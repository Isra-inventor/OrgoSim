// The lens dock: for the selected molecule, shows only the "lenses" (views) that apply to it.
// Each lens lives in its own file and registers itself here. All chemistry comes from the server (RDKit).
(function () {
  "use strict";

  const M = window.OrgoModel;
  const dock = document.getElementById("dock");
  const titleEl = document.getElementById("dockTitle");
  const tabsEl = document.getElementById("dockTabs");
  const bodyEl = document.getElementById("dockBody");
  const toggle = document.getElementById("infoToggle");

  const lenses = [];
  let host = { getState: () => M.createState(), getSelection: () => null, setHighlight() {}, setOverlay() {}, toast() {} };
  let analysis = null;
  let selection = null;
  let activeId = "facts";
  let cleanups = [];
  let timer = null;
  let ticket = 0;
  let lastKey = null;

  // ---- small helpers the lenses share ----

  function escapeHtml(text) {
    return String(text).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  }

  function formulaHtml(formula) {
    return escapeHtml(formula).replace(/(\d+)/g, "<sub>$1</sub>").replace(/([+-])$/, "<sup>$1</sup>");
  }

  function subscripts(text) {
    return escapeHtml(text).replace(/(\d+)/g, "<sub>$1</sub>");
  }

  async function post(url, payload) {
    const response = await fetch(url, { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(payload) });
    if (!response.ok) {
      const data = await response.json().catch(() => ({}));
      throw new Error(typeof data.detail === "string" ? data.detail : "The server said no (HTTP " + response.status + ").");
    }
    return response.json();
  }

  // ---- registering lenses ----

  function register(lens) {
    lenses.push(lens);
  }

  function attach(options) {
    host = Object.assign(host, options);
    update();
  }

  // ---- lifecycle ----

  function disposeLens() {
    for (const fn of cleanups) { try { fn(); } catch (e) { /* ignore */ } }
    cleanups = [];
    host.setHighlight([]);
    host.setOverlay(null);
  }

  function update() {
    clearTimeout(timer);
    timer = setTimeout(refresh, 250);
  }

  function message(text) {
    disposeLens();
    titleEl.textContent = "Molecule";
    tabsEl.innerHTML = "";
    bodyEl.innerHTML = '<p class="empty">' + escapeHtml(text) + "</p>";
  }

  async function refresh() {
    const state = host.getState();
    selection = host.getSelection();
    if (!state.atoms.length) { analysis = null; lastKey = null; message("Draw a molecule, then select it to explore it."); return; }
    if (!selection) {
      analysis = null; lastKey = null;
      message("Several molecules are on the canvas. Click the ⓘ next to one (or use the select tool) to explore it.");
      return;
    }
    const key = JSON.stringify(selection.graph);
    if (key === lastKey && analysis) return;
    lastKey = key;
    const mine = ++ticket;
    try {
      const result = await post("/api/analyze", selection.graph);
      if (mine !== ticket) return;
      analysis = result;
    } catch (error) {
      if (mine !== ticket) return;
      analysis = null;
      message(error.message);
      return;
    }
    if (!enabled(activeId)) activeId = "facts";
    renderShell();
    renderLens();
  }

  function enabled(id) {
    const lens = lenses.find((l) => l.id === id);
    return !!lens && !!analysis && lens.enabled(analysis);
  }

  function renderShell() {
    titleEl.innerHTML = formulaHtml(analysis.formula);
    tabsEl.innerHTML = lenses.map((lens) => {
      const on = lens.enabled(analysis);
      const badge = on && lens.badge ? lens.badge(analysis) : "";
      return '<button class="tab' + (lens.id === activeId ? " active" : "") + '"' + (on ? "" : " disabled") +
        ' data-lens="' + lens.id + '" title="' + escapeHtml(on ? lens.hint : lens.unavailable) + '">' +
        escapeHtml(lens.title) + (badge ? '<span class="badge">' + escapeHtml(badge) + "</span>" : "") + "</button>";
    }).join("");
  }

  function renderLens() {
    disposeLens();
    const lens = lenses.find((l) => l.id === activeId);
    bodyEl.innerHTML = "";
    bodyEl.scrollTop = 0;
    lens.render(bodyEl, {
      analysis,
      graph: selection.graph,
      state: host.getState(),
      onDispose: (fn) => cleanups.push(fn),
      setHighlight: host.setHighlight,
      setOverlay: host.setOverlay,
      toast: host.toast,
      post,
    });
  }

  tabsEl.addEventListener("click", (e) => {
    const button = e.target.closest("button[data-lens]");
    if (!button || button.disabled) return;
    activeId = button.dataset.lens;
    renderShell();
    renderLens();
  });

  toggle.addEventListener("click", () => {
    const hidden = dock.classList.toggle("closed");
    toggle.classList.toggle("active", !hidden);
    if (hidden) disposeLens();
    else if (analysis) renderLens();
  });

  function sup(h) {
    return h.replace(/(\d)/, (d) => "\u00b2\u00b3".charAt(d === "2" ? 0 : 1)).replace("sp\u00b9", "sp");
  }

  window.OrgoDock = { register, attach, update, hybridization: (id) => {
    if (!analysis) return null;
    const atom = analysis.atoms.find((x) => x.id === id);
    if (!atom || atom.element === "H") return null;
    return sup(atom.hybridization) + (atom.delocalised ? " (lone pair delocalised)" : "");
  } };
  window.OrgoUI = { escapeHtml, formulaHtml, subscripts, post };
})();
