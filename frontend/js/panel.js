// The information panel: asks the server (RDKit) about the drawn molecule and shows the answer.
// Everything shown here is computed, except the one-line definitions, which are textbook definitions.
(function () {
  "use strict";

  const M = window.OrgoModel;
  const panel = document.getElementById("info");
  const body = document.getElementById("infoBody");
  const toggle = document.getElementById("infoToggle");

  let getState = () => M.createState();
  let setHighlight = () => {};
  let timer = null;
  let ticket = 0;       // lets us ignore answers that arrive after a newer drawing was sent
  let lastKey = null;
  let analysis = null;

  function attach(options) {
    getState = options.getState;
    setHighlight = options.setHighlight;
    schedule();
  }

  function escapeHtml(text) {
    return String(text).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  }

  function formulaHtml(formula) {
    return escapeHtml(formula).replace(/(\d+)/g, "<sub>$1</sub>");
  }

  function hybridizationText(h) {
    return h.replace(/(\d)/, (d) => "²³".charAt(d === "2" ? 0 : 1)).replace("sp¹", "sp");
  }

  // Called whenever the drawing changes. Waits a moment so we don't ask on every mouse move.
  function schedule() {
    clearTimeout(timer);
    timer = setTimeout(refresh, 250);
  }

  async function refresh() {
    const state = getState();
    if (!state.atoms.length) {
      analysis = null;
      lastKey = null;
      body.innerHTML = '<p class="empty">Draw a molecule to see its formula, mass, functional groups and more.</p>';
      return;
    }
    const graph = M.toGraph(state);
    const key = JSON.stringify(graph);
    if (key === lastKey) return;
    lastKey = key;
    const mine = ++ticket;

    let response;
    try {
      response = await fetch("/api/analyze", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(graph),
      });
    } catch (e) {
      if (mine === ticket) body.innerHTML = '<p class="empty">Can\'t reach the server.</p>';
      return;
    }
    if (mine !== ticket) return;
    if (!response.ok) {
      const data = await response.json().catch(() => ({}));
      body.innerHTML = '<p class="empty">' + escapeHtml(typeof data.detail === "string" ? data.detail : "Couldn't analyse this drawing.") + "</p>";
      return;
    }
    analysis = await response.json();
    if (mine === ticket) render();
  }

  function row(label, value, note) {
    return '<div class="stat"><span class="label">' + label + '</span><span class="value">' + value + "</span></div>" +
      (note ? '<div class="note">' + note + "</div>" : "");
  }

  function atomSummary(atoms) {
    const counts = {};
    for (const atom of atoms) {
      if (atom.element === "H") continue;
      const key = atom.element + " " + hybridizationText(atom.hybridization);
      counts[key] = (counts[key] || 0) + 1;
    }
    return Object.keys(counts).map((k) => "<li>" + escapeHtml(k) + " &times; " + counts[k] + "</li>").join("");
  }

  function render() {
    const a = analysis;
    const dou = a.degrees_of_unsaturation;
    const charged = a.net_charge !== 0;

    let html = "<h3>Overview</h3>" +
      row("Formula", formulaHtml(a.formula)) +
      row("Molar mass", a.molar_mass.toFixed(2) + " g/mol") +
      row("Net charge", charged ? M.chargeText(a.net_charge) : "0") +
      row("Degrees of unsaturation", dou === null ? "&ndash;" : String(dou),
        dou === null ? "Defined for neutral molecules of C, H, N, O, S and halogens."
          : "Each ring or &pi; bond counts 1; a triple bond counts 2.") +
      row("SMILES", '<code>' + escapeHtml(a.smiles) + "</code>");

    html += "<h3>Atoms</h3><ul class=\"plain\">" + atomSummary(a.atoms) + "</ul>" +
      '<div class="note">sp&sup3; &rarr; tetrahedral, about 109.5&deg;; sp&sup2; &rarr; trigonal planar, 120&deg;; ' +
      "sp &rarr; linear, 180&deg;. An atom whose lone pair is delocalised into a neighbouring &pi; bond " +
      "(the N of an amide, the O&ndash;H oxygen of an acid) is counted as sp&sup2;. " +
      "Click an atom in the drawing to see its own values.</div>";

    html += "<h3>Functional groups</h3>";
    if (!a.functional_groups.length) {
      html += '<p class="empty small">None of the groups we recognise.</p>';
    } else {
      html += a.functional_groups.map((g) =>
        '<div class="group" data-ids="' + g.atoms.join(",") + '">' +
        "<strong>" + escapeHtml(g.name) + (g.count > 1 ? " &times; " + g.count : "") + "</strong>" +
        "<span>" + escapeHtml(g.definition) + "</span></div>").join("");
      html += '<div class="note">Hover a group to highlight it in the drawing.</div>';
    }

    html += "<h3>Stereochemistry</h3>";
    if (a.stereocenters === 0) {
      html += '<p class="empty small">No possible stereocenters.</p>';
    } else {
      html += row("Possible stereocenters", String(a.stereocenters),
        "Up to 2<sup>" + a.stereocenters + "</sup> = " + Math.pow(2, a.stereocenters) +
        " stereoisomers (fewer if the molecule has symmetry, such as a meso compound).");
    }
    body.innerHTML = html;
  }

  function hybridization(id) {
    if (!analysis) return null;
    const atom = analysis.atoms.find((x) => x.id === id);
    return atom ? hybridizationText(atom.hybridization) : null;
  }

  body.addEventListener("mouseover", (e) => {
    const group = e.target.closest(".group");
    if (group) setHighlight(group.dataset.ids.split(",").map(Number));
  });
  body.addEventListener("mouseleave", () => setHighlight([]));
  body.addEventListener("mouseout", (e) => {
    if (!e.relatedTarget || !e.relatedTarget.closest || !e.relatedTarget.closest(".group")) setHighlight([]);
  });

  toggle.addEventListener("click", () => {
    const hidden = panel.classList.toggle("closed");
    toggle.classList.toggle("active", !hidden);
    if (hidden) setHighlight([]);
  });

  window.OrgoPanel = { attach, schedule, hybridization };
})();
