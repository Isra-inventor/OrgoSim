// Polarity lens: bond dipoles from electronegativity differences, drawn on the canvas.
(function () {
  "use strict";

  const M = window.OrgoModel;
  const { escapeHtml } = window.OrgoUI;
  const POLAR = 0.4;      // rule of thumb: a difference of 0.4 or more makes a bond polar
  const VERY_POLAR = 1.7; // and about 1.7 or more is mostly ionic

  function render(body, env) {
    const byId = {};
    for (const a of env.graph.atoms) byId[a.id] = a;
    const rows = env.graph.bonds.map((b) => {
      const A = byId[b.a], B = byId[b.b];
      const diff = Math.abs(M.ELECTRONEGATIVITY[A.element] - M.ELECTRONEGATIVITY[B.element]);
      const negative = M.ELECTRONEGATIVITY[A.element] > M.ELECTRONEGATIVITY[B.element] ? A : B;
      const positive = negative === A ? B : A;
      return { A, B, diff, negative, positive, order: b.order };
    }).sort((x, y) => y.diff - x.diff);

    const polar = rows.filter((r) => r.diff >= POLAR);
    const symbol = (r) => r.positive.element + ["", "–", "=", "≡"][r.order] + r.negative.element;

    body.innerHTML =
      '<div class="note lead">Electrons are pulled toward the more electronegative atom. Arrows point toward &delta;&minus;; the cross marks the &delta;+ end.</div>' +
      "<h3>Polar bonds</h3>" +
      (polar.length
        ? '<table class="cmp"><tr><th>Bond</th><th>&Delta;EN</th><th>Type</th></tr>' + polar.map((r) =>
          '<tr data-ids="' + r.A.id + "," + r.B.id + '"><td>' + escapeHtml(symbol(r)) + "</td><td>" + r.diff.toFixed(2) + "</td><td>" +
          (r.diff >= VERY_POLAR ? "very polar" : "polar") + "</td></tr>").join("") + "</table>"
        : '<p class="empty small">No polar bonds.</p>') +
      '<div class="note">C&ndash;H (&Delta;EN 0.35) counts as nonpolar. Thresholds are rules of thumb: polar from about 0.4, mostly ionic from about 1.7.</div>' +
      '<h3>Electronegativities used</h3><div class="note">' +
      Array.from(new Set(env.graph.atoms.map((a) => a.element))).map((e) => e + " " + M.ELECTRONEGATIVITY[e].toFixed(2)).join(" &middot; ") +
      " (Pauling scale)</div>" +
      '<div class="note callout">Whether the whole molecule is polar also depends on its 3D shape: bond dipoles can cancel (CO<sub>2</sub>, CCl<sub>4</sub>). ' +
      "This view shows individual bonds only.</div>";

    env.setOverlay({ type: "polarity" });
    body.addEventListener("mouseover", (e) => {
      const tr = e.target.closest("tr[data-ids]");
      if (tr) env.setHighlight(tr.dataset.ids.split(",").map(Number));
    });
    body.addEventListener("mouseleave", () => env.setHighlight([]));
  }

  window.OrgoDock.register({
    id: "polarity", title: "Polarity", hint: "Bond dipoles and partial charges",
    unavailable: "No polar bonds in this molecule.",
    enabled: (a) => a.lenses.polarity > 0,
    badge: (a) => String(a.lenses.polarity),
    render,
  });
})();
