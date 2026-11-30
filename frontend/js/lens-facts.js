// Facts lens: formula, mass, degrees of unsaturation, atoms, functional groups, stereo preview.
(function () {
  "use strict";

  const M = window.OrgoModel;
  const { escapeHtml, formulaHtml } = window.OrgoUI;

  function sup(h) {
    return h.replace(/(\d)/, (d) => "²³".charAt(d === "2" ? 0 : 1)).replace("sp¹", "sp");
  }

  function row(label, value, note) {
    return '<div class="stat"><span class="label">' + label + '</span><span class="value">' + value + "</span></div>" +
      (note ? '<div class="note">' + note + "</div>" : "");
  }

  function atomSummary(atoms) {
    const counts = {};
    for (const atom of atoms) {
      if (atom.element === "H") continue;
      const key = atom.element + " " + sup(atom.hybridization) + (atom.delocalised ? "*" : "");
      counts[key] = (counts[key] || 0) + 1;
    }
    return Object.keys(counts).sort().map((k) => "<li>" + escapeHtml(k) + " &times; " + counts[k] + "</li>").join("");
  }

  function render(body, env) {
    const a = env.analysis;
    const dou = a.degrees_of_unsaturation;
    const delocalised = a.atoms.some((x) => x.delocalised);

    let html = "<h3>Overview</h3>" +
      row("Formula", formulaHtml(a.formula)) +
      row("Molar mass", a.molar_mass.toFixed(2) + " g/mol") +
      row("Net charge", a.net_charge > 0 ? "+" + a.net_charge : a.net_charge < 0 ? "\u2212" + Math.abs(a.net_charge) : "0") +
      row("Degrees of unsaturation", dou === null ? "&ndash;" : String(dou),
        dou === null ? "Defined for neutral molecules of C, H, N, O, S and halogens."
          : "Each ring or &pi; bond counts 1; a triple bond counts 2.") +
      row("SMILES", "<code>" + escapeHtml(a.smiles) + "</code>");

    html += "<h3>Atoms</h3><ul class=\"plain\">" + atomSummary(a.atoms) + "</ul>" +
      '<div class="note">sp&sup3; &rarr; tetrahedral, about 109.5&deg;; sp&sup2; &rarr; trigonal planar, 120&deg;; ' +
      "sp &rarr; linear, 180&deg;. Click an atom in the drawing to see its own values.</div>";
    if (delocalised) {
      html += '<div class="note callout">* These atoms have a lone pair next to a &pi; bond. Counting electrons alone ' +
        "gives sp&sup3;, but the delocalised lone pair makes them planar, so they behave as sp&sup2; " +
        "(the N of an amide, the O&ndash;H of an acid). Courses differ on which label they use; both are shown in an atom's popup.</div>";
    }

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
      const specified = a.stereo_drawn.filter((c) => c.code !== "?");
      html += row("As drawn", specified.length === a.stereocenters
        ? specified.map((c) => c.code).join(", ")
        : specified.length ? specified.length + " of " + a.stereocenters + " centers specified" : "not specified",
        specified.length === 0 ? "Use the wedge tool on the bonds around each stereocenter to say which enantiomer you mean. " +
          "The 3D view and the Stereo lens will follow it." : "R/S read from your wedges and dashes. The 3D view uses this configuration.");
      html += row("Possible stereocenters", String(a.stereocenters),
        "Up to 2<sup>" + a.stereocenters + "</sup> = " + Math.pow(2, a.stereocenters) +
        " stereoisomers (fewer if the molecule has symmetry, such as a meso compound). Open the Stereo lens to see them.");
    }
    body.innerHTML = html;

    body.addEventListener("mouseover", (e) => {
      const group = e.target.closest(".group");
      if (group) env.setHighlight(group.dataset.ids.split(",").map(Number));
    });
    body.addEventListener("mouseleave", () => env.setHighlight([]));
  }

  window.OrgoDock.register({
    id: "facts", title: "Facts", hint: "Formula, groups, hybridization",
    enabled: () => true, render,
  });
})();
