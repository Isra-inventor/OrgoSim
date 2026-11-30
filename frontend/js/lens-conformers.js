// Conformations lens: rotate about a bond and watch the Newman projection, the 3D structure
// and the MMFF94 energy curve move together.
(function () {
  "use strict";

  const { escapeHtml, subscripts } = window.OrgoUI;

  // Inside SVG text we can't use <sub> (the HTML parser would end the SVG), so use Unicode subscripts.
  const SUB = { 0: "\u2080", 1: "\u2081", 2: "\u2082", 3: "\u2083", 4: "\u2084", 5: "\u2085", 6: "\u2086", 7: "\u2087", 8: "\u2088", 9: "\u2089" };
  const uni = (text) => escapeHtml(text).replace(/\d/g, (d) => SUB[d]);

  const NEWMAN = 170, CX = 85, CY = 85, RADIUS = 34, REACH = 30;
  const PLOT_W = 330, PLOT_H = 150, PAD_L = 34, PAD_R = 10, PAD_T = 14, PAD_B = 26;

  function polar(bearing, r) {
    const rad = (bearing * Math.PI) / 180;
    return { x: CX + r * Math.sin(rad), y: CY - r * Math.cos(rad) };
  }

  function render(body, env) {
    const bonds = env.analysis.lenses.conformations;
    let dead = false;
    let timer = null;
    let viewer = null;
    let firstModel = true;
    let scan = null;
    let index = 0;
    env.onDispose(() => { dead = true; clearInterval(timer); if (viewer) { try { viewer.clear(); } catch (e) { /* ignore */ } viewer = null; } });

    body.innerHTML =
      '<div class="note lead">Pick a bond to rotate about. Everything else relaxes at each angle (MMFF94 force field).</div>' +
      '<div class="chips" id="cfBonds"></div><div id="cfBody"></div>';
    const chipsEl = body.querySelector("#cfBonds");
    const main = body.querySelector("#cfBody");

    chipsEl.innerHTML = bonds.map((b, i) =>
      '<button class="chip-b' + (i === 0 ? " active" : "") + '" data-i="' + i + '">' +
      subscripts(b.front.join(" ")) + ' <span class="sep">&#8213;</span> ' + subscripts(b.back.join(" ")) + "</button>").join("");

    chipsEl.addEventListener("click", (e) => {
      const chip = e.target.closest(".chip-b");
      if (!chip) return;
      for (const el of chipsEl.children) el.classList.toggle("active", el === chip);
      load(Number(chip.dataset.i));
    });

    function webgl() {
      try { const c = document.createElement("canvas"); return !!(c.getContext("webgl") || c.getContext("experimental-webgl")); } catch (e) { return false; }
    }

    function load(i) {
      clearInterval(timer);
      const bond = bonds[i];
      env.setHighlight([bond.a, bond.b]);
      main.innerHTML = '<p class="empty">Scanning the rotation...</p>';
      env.post("/api/scan", { atoms: env.graph.atoms, bonds: env.graph.bonds, a: bond.a, b: bond.b })
        .then((data) => { if (!dead) build(data); })
        .catch((error) => { if (!dead) main.innerHTML = '<p class="empty">' + escapeHtml(error.message) + "</p>"; });
    }

    function build(data) {
      scan = data;
      index = Math.round(180 / 10) % data.frames.length;     // start at 180 degrees
      const frames = data.frames;
      const maxE = Math.max(1, Math.max(...frames.map((f) => f.relative)));
      firstModel = true;

      main.innerHTML =
        '<div class="two">' +
        '<div class="newman" id="cfNewman"></div>' +
        '<div class="mini3d" id="cfViewer"></div></div>' +
        '<div class="readout" id="cfReadout"></div>' +
        '<div class="plot" id="cfPlot"></div>' +
        '<div class="controls"><input type="range" id="cfSlider" min="0" max="' + (frames.length - 1) + '" value="' + index + '">' +
        '<button class="btn primary" id="cfPlay">&#9654; Rotate</button></div>' +
        '<div id="cfTable"></div>' +
        '<div class="note callout">Newman projection: the front carbon is the dot in the middle, the back carbon is the circle. ' +
        "Angle = dihedral between the heaviest group on each carbon (" + escapeHtml(data.ref_front) + " and " + escapeHtml(data.ref_back) + "). " +
        "Energies are MMFF94 force-field values, so they differ somewhat from textbook numbers.</div>";

      const newmanEl = body.querySelector("#cfNewman");
      const plotEl = body.querySelector("#cfPlot");
      const readout = body.querySelector("#cfReadout");
      const slider = body.querySelector("#cfSlider");

      // ---- energy plot (static parts built once) ----
      const x = (theta) => PAD_L + (theta / 360) * (PLOT_W - PAD_L - PAD_R);
      const y = (e) => PLOT_H - PAD_B - (e / (maxE * 1.12)) * (PLOT_H - PAD_T - PAD_B);
      const pts = frames.map((f) => [x(f.theta), y(f.relative)]);
      pts.push([x(360), y(frames[0].relative)]);
      const curve = pts.map((p, i) => (i ? "L" : "M") + p[0].toFixed(1) + " " + p[1].toFixed(1)).join(" ");
      let plotStatic =
        '<line x1="' + PAD_L + '" y1="' + y(0) + '" x2="' + (PLOT_W - PAD_R) + '" y2="' + y(0) + '" stroke="#c9cfdd"/>' +
        '<line x1="' + PAD_L + '" y1="' + PAD_T + '" x2="' + PAD_L + '" y2="' + y(0) + '" stroke="#c9cfdd"/>' +
        [0, 60, 120, 180, 240, 300, 360].map((t) =>
          '<line x1="' + x(t) + '" y1="' + y(0) + '" x2="' + x(t) + '" y2="' + (y(0) + 4) + '" stroke="#9aa3b8"/>' +
          '<text x="' + x(t) + '" y="' + (PLOT_H - 8) + '" font-size="9.5" text-anchor="middle" fill="#6b7385">' + t + "&deg;</text>").join("") +
        '<text x="10" y="' + (PLOT_H / 2) + '" font-size="9.5" fill="#6b7385" transform="rotate(-90 10 ' + PLOT_H / 2 + ')" text-anchor="middle">kcal/mol</text>' +
        '<path d="' + curve + '" fill="none" stroke="#4f46e5" stroke-width="2.4" stroke-linejoin="round"/>';
      for (const m of data.stationary) {
        const f = frames.find((fr) => fr.theta === m.theta);
        const above = m.kind === "max";
        plotStatic += '<circle cx="' + x(m.theta) + '" cy="' + y(f.relative) + '" r="2.6" fill="#4f46e5"/>' +
          '<text x="' + x(m.theta) + '" y="' + (y(f.relative) + (above ? -6 : 13)) + '" font-size="8.5" text-anchor="middle" fill="#6b7385">' + escapeHtml(m.name) + "</text>";
      }
      if (data.textbook) {
        for (const p of data.textbook.points) {
          for (const t of p.theta === 0 || p.theta === 180 ? [p.theta, p.theta === 0 ? 360 : p.theta] : [p.theta, 360 - p.theta]) {
            plotStatic += '<rect x="' + (x(t) - 3.5) + '" y="' + (y(p.kcal) - 3.5) + '" width="7" height="7" fill="none" stroke="#e11d48" stroke-width="1.6" transform="rotate(45 ' + x(t) + " " + y(p.kcal) + ')"/>';
          }
        }
      }

      function drawPlot() {
        const f = frames[index];
        plotEl.innerHTML = '<svg viewBox="0 0 ' + PLOT_W + " " + PLOT_H + '" width="100%">' + plotStatic +
          '<line x1="' + x(f.theta) + '" y1="' + PAD_T + '" x2="' + x(f.theta) + '" y2="' + y(0) + '" stroke="#e11d48" stroke-width="1.2" stroke-dasharray="3 3"/>' +
          '<circle cx="' + x(f.theta) + '" cy="' + y(f.relative) + '" r="5" fill="#e11d48"/></svg>' +
          (data.textbook ? '<div class="legend"><span class="dot mm"></span> MMFF94 <span class="dot tb"></span> textbook</div>' : "");
      }

      function drawNewman() {
        const f = frames[index];
        let s = '<circle cx="' + CX + '" cy="' + CY + '" r="' + RADIUS + '" fill="#f6f7fb" stroke="#1c2333" stroke-width="2.2"/>';
        f.back.forEach((bearing, i) => {
          const a = polar(bearing, RADIUS), b = polar(bearing, RADIUS + REACH), t = polar(bearing, RADIUS + REACH + 12);
          s += '<line x1="' + a.x + '" y1="' + a.y + '" x2="' + b.x + '" y2="' + b.y + '" stroke="#4f46e5" stroke-width="2.6" stroke-linecap="round"/>' +
            '<text x="' + t.x + '" y="' + t.y + '" font-size="11" font-weight="600" fill="#4f46e5" text-anchor="middle" dominant-baseline="central">' + uni(data.back_labels[i]) + "</text>";
        });
        f.front.forEach((bearing, i) => {
          const b = polar(bearing, RADIUS + REACH), t = polar(bearing, RADIUS + REACH + 12);
          s += '<line x1="' + CX + '" y1="' + CY + '" x2="' + b.x + '" y2="' + b.y + '" stroke="#1c2333" stroke-width="2.6" stroke-linecap="round"/>' +
            '<text x="' + t.x + '" y="' + t.y + '" font-size="11" font-weight="600" fill="#1c2333" text-anchor="middle" dominant-baseline="central">' + uni(data.front_labels[i]) + "</text>";
        });
        newmanEl.innerHTML = '<svg viewBox="0 0 ' + NEWMAN + " " + NEWMAN + '" width="100%">' + s + "</svg>";
      }

      function nearestName(theta) {
        let best = null, bestDistance = 12;
        for (const m of data.stationary) {
          const d = Math.min(Math.abs(m.theta - theta), 360 - Math.abs(m.theta - theta));
          if (d < bestDistance) { best = m; bestDistance = d; }
        }
        return best ? best.name : "";
      }

      function drawReadout() {
        const f = frames[index];
        const name = nearestName(f.theta);
        readout.innerHTML = "<strong>" + f.theta + "&deg;</strong>" + (name ? ' &middot; <span class="name">' + escapeHtml(name) + "</span>" : "") +
          ' &middot; <strong>+' + f.relative.toFixed(2) + "</strong> kcal/mol";
      }

      function draw3D() {
        if (!viewer) {
          if (!webgl()) { body.querySelector("#cfViewer").innerHTML = '<p class="empty small">WebGL is off, so the 3D view is hidden.</p>'; return; }
          viewer = $3Dmol.createViewer(body.querySelector("#cfViewer"), { backgroundColor: "#141a2b" });
        }
        viewer.removeAllModels();
        viewer.addModel(frames[index].molblock, "sdf");
        viewer.setStyle({}, { stick: { radius: 0.14 }, sphere: { scale: 0.26 } });
        if (firstModel) { viewer.zoomTo(); firstModel = false; }
        viewer.render();
      }

      function drawAll() { drawNewman(); drawPlot(); drawReadout(); draw3D(); }

      slider.addEventListener("input", () => { index = Number(slider.value); drawAll(); });
      const play = body.querySelector("#cfPlay");
      play.addEventListener("click", () => {
        if (timer) { clearInterval(timer); timer = null; play.innerHTML = "&#9654; Rotate"; return; }
        play.innerHTML = "&#10074;&#10074; Pause";
        timer = setInterval(() => {
          index = (index + 1) % frames.length;
          slider.value = index;
          drawAll();
        }, 110);
      });

      if (data.textbook) {
        const rows = data.textbook.points.map((p) => {
          const f = frames.find((fr) => fr.theta === p.theta) || frames.find((fr) => fr.theta === (360 - p.theta) % 360);
          return "<tr><td>" + escapeHtml(p.name) + "</td><td>" + p.theta + "&deg;</td><td>" + f.relative.toFixed(2) + "</td><td>" + p.kcal.toFixed(1) + "</td></tr>";
        }).join("");
        body.querySelector("#cfTable").innerHTML = '<h3>MMFF94 vs textbook</h3><table class="cmp"><tr><th>Conformer</th><th>Angle</th><th>MMFF94</th><th>Textbook</th></tr>' + rows +
          '</table><div class="note">kcal/mol relative to anti. Textbook: ' + escapeHtml(data.textbook.source) +
          ". Force fields and textbooks differ by a few tenths of a kcal/mol; check the numbers against your own course notes.</div>";
      }
      drawAll();
    }

    if (bonds.length) load(0);
  }

  window.OrgoDock.register({
    id: "conformers", title: "Conformers", hint: "Rotate about a bond: Newman projection and energy curve",
    unavailable: "No single, non-ring bond to rotate about.",
    enabled: (a) => a.lenses.conformations.length > 0,
    badge: (a) => String(a.lenses.conformations.length),
    render,
  });
})();
