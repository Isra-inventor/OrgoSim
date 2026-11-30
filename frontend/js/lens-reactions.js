// Reactions lens: SN1 / SN2 / E1 / E2 for an alkyl halide. Choose a reagent, solvent and heat; the server (rules +
// RDKit) says which mechanisms operate, which is major, what forms, and why. Each pathway has an animated mechanism.
(function () {
  "use strict";

  const D = window.OrgoDraw;
  const { escapeHtml, subscripts } = window.OrgoUI;

  const STAGE_W = 330, STAGE_H = 250;
  const ease = (p) => (p < 0.5 ? 2 * p * p : 1 - Math.pow(-2 * p + 2, 2) / 2);
  const config = { reagent: "naoet", solvent: "auto", heat: false, site: null };   // remembered between visits
  let optionsPromise = null;

  function getOptions() {
    if (!optionsPromise) {
      optionsPromise = fetch("/api/reactions/options").then((r) => r.json()).catch(() => { optionsPromise = null; throw new Error("Can't reach the server."); });
    }
    return optionsPromise;
  }

  function render(body, env) {
    let dead = false;
    let raf = null;
    let token = 0;
    let ticket = 0;
    let selected = 0;
    let result = null;
    function stop() { token++; if (raf) cancelAnimationFrame(raf); }
    env.onDispose(() => { dead = true; stop(); });

    body.innerHTML = '<p class="empty">Loading...</p>';
    getOptions().then((options) => { if (!dead) build(options); })
      .catch((error) => { if (!dead) body.innerHTML = '<p class="empty">' + escapeHtml(error.message) + "</p>"; });

    function build(options) {
      const reagentById = {};
      for (const r of options.reagents) reagentById[r.id] = r;
      const nSites = env.analysis.lenses.reactions;

      body.innerHTML =
        '<div class="note lead">Pick the conditions. The rules (nucleophile and base strength, solvent, heat, substrate) decide what happens.</div>' +
        '<div class="form">' +
        '<label>Reagent<select id="rxReagent">' + options.reagents.map((r) =>
          '<option value="' + r.id + '">' + escapeHtml(r.label) + "</option>").join("") + "</select></label>" +
        '<div class="tags" id="rxTags"></div>' +
        '<label>Solvent<select id="rxSolvent"><option value="auto">Automatic (usual for this reagent)</option>' + options.solvents.map((s) =>
          '<option value="' + s.id + '">' + escapeHtml(s.label) + "</option>").join("") + "</select></label>" +
        '<label class="check"><input type="checkbox" id="rxHeat"> Heat (&Delta;)</label>' +
        (nSites > 1 ? '<label>Reacting carbon<select id="rxSite"></select></label>' : "") +
        "</div>" +
        '<div id="rxResult"></div>';

      const reagentEl = body.querySelector("#rxReagent");
      const solventEl = body.querySelector("#rxSolvent");
      const heatEl = body.querySelector("#rxHeat");
      const siteEl = body.querySelector("#rxSite");
      const tagsEl = body.querySelector("#rxTags");
      const resultEl = body.querySelector("#rxResult");
      reagentEl.value = config.reagent;
      solventEl.value = config.solvent;
      heatEl.checked = config.heat;

      function showTags() {
        const r = reagentById[reagentEl.value];
        const tag = (text, cls) => '<span class="tag ' + (cls || "") + '">' + text + "</span>";
        tagsEl.innerHTML = tag(r.nuc === "strong" ? "strong nucleophile" : "weak nucleophile", r.nuc === "strong" ? "good" : "") +
          tag(r.base === "strong" ? "strong base" : "weak base", r.base === "strong" ? "warn" : "") + (r.bulky ? tag("bulky", "meso") : "");
      }

      function changed() {
        config.reagent = reagentEl.value;
        config.solvent = solventEl.value;
        config.heat = heatEl.checked;
        if (siteEl) config.site = Number(siteEl.value);
        showTags();
        predict();
      }
      [reagentEl, solventEl, heatEl].forEach((el) => el.addEventListener("change", changed));
      if (siteEl) siteEl.addEventListener("change", changed);
      showTags();
      predict();

      async function predict() {
        stop();
        const mine = ++ticket;
        resultEl.innerHTML = '<p class="empty">Working it out...</p>';
        let data;
        try {
          data = await env.post("/api/reactions/predict", {
            atoms: env.graph.atoms, bonds: env.graph.bonds, reagent: config.reagent,
            solvent: config.solvent === "auto" ? null : config.solvent, heat: config.heat, site: config.site,
          });
        } catch (error) {
          if (!dead && mine === ticket) resultEl.innerHTML = '<p class="empty">' + escapeHtml(error.message) + "</p>";
          return;
        }
        if (dead || mine !== ticket) return;
        result = data;
        if (siteEl && data.sites) {
          siteEl.innerHTML = data.sites.map((s) =>
            '<option value="' + s.carbon_id + '">' + escapeHtml(s.kind + " carbon with " + s.halogen) + "</option>").join("");
          if (data.site) siteEl.value = data.site.carbon_id;
        }
        selected = 0;
        show();
      }

      function show() {
        const data = result;
        if (!data.available) { resultEl.innerHTML = '<div class="note callout">' + escapeHtml(data.message) + "</div>"; return; }
        let html = '<h3>Result</h3><div class="verdict">' + escapeHtml(data.summary) + "</div>" +
          (data.borderline ? '<div class="note callout warn">Borderline case: textbooks differ here. Check which rule your course uses.</div>' : "") +
          '<details class="rules"><summary>How the rules decided</summary><ul>' + data.decision.map((d) => "<li>" + escapeHtml(d) + "</li>").join("") + "</ul></details>";
        if (!data.pathways.length) {
          html += '<div class="note callout">No SN1, SN2, E1 or E2 pathway is practical under these conditions. See the rules above for why.</div>';
          resultEl.innerHTML = html;
          return;
        }
        html += '<div class="paths">' + data.pathways.map((p, i) =>
          '<button class="path' + (i === selected ? " active" : "") + '" data-i="' + i + '"><span class="mech mech-' + p.mechanism + '">' + p.mechanism +
          '</span><span class="pt"><strong>' + escapeHtml(p.title.split(": ")[1]) + '</strong><small>' + escapeHtml(p.why[0] || "") + '</small></span>' +
          '<span class="role role-' + p.role + '">' + (p.role === "major" ? "Major" : "Minor") + "</span></button>").join("") + "</div>";
        html += '<div id="rxDetail"></div>';
        resultEl.innerHTML = html;
        resultEl.querySelector(".paths").addEventListener("click", (e) => {
          const b = e.target.closest(".path");
          if (!b) return;
          selected = Number(b.dataset.i);
          for (const el of resultEl.querySelectorAll(".path")) el.classList.toggle("active", el === b);
          detail(true);
        });
        detail(true);
      }

      // ---------- one pathway: products, mechanism animation, energy diagram ----------

      function detail(autoplay) {
        stop();
        const p = result.pathways[selected];
        const el = resultEl.querySelector("#rxDetail");
        const md = p.mechanism_data;
        el.innerHTML =
          '<h3>Mechanism</h3>' +
          '<div class="stage" id="rxStage"></div>' +
          '<div class="controls"><button class="btn primary" id="rxPlay">&#9654; Play</button><span class="caption" id="rxCaption"></span></div>' +
          '<ol class="steps" id="rxSteps">' + md.steps.map((s, i) =>
            '<li data-i="' + i + '"><strong>' + escapeHtml(s.title) + "</strong><span>" + escapeHtml(s.text) + "</span></li>").join("") + "</ol>" +
          '<h3>Products</h3><div class="products">' + p.products.map((x) =>
            '<div class="prod prod-' + x.role + '">' + x.svg + '<div class="tags"><span class="tag ' + (x.role === "major" ? "good" : "") + '">' +
            (x.role === "major" ? "major" : "minor") + '</span></div><div class="plabel">' + escapeHtml(x.label) +
            '</div><div class="pnote">' + (x.note ? escapeHtml(x.note) : "") + "</div></div>").join("") + "</div>" +
          '<div class="note">Also formed: ' + p.byproducts.map(escapeHtml).join("; ") + ".</div>" +
          '<div class="facts"><div><b>Rate</b> ' + escapeHtml(p.rate_law) + '</div><div><b>Stereochemistry</b> ' + escapeHtml(p.stereo) + "</div></div>" +
          '<h3>Energy (qualitative)</h3><div id="rxEnergy"></div>' +
          '<div class="note">Heights are a sketch of the usual shape, not calculated numbers.</div>' +
          '<h3>Why this pathway</h3><ul class="why">' + p.why.map((w) => "<li>" + escapeHtml(w) + "</li>").join("") + "</ul>";

        const base = md.atoms;
        const states = md.states.map((s) => D.stateFrom(base, s));
        const pts = base.map((a) => ({ x: a.x, y: a.y }));
        for (const s of md.states) for (const k of Object.keys(s.positions)) pts.push({ x: s.positions[k][0], y: s.positions[k][1] });
        const view = D.fit(pts, STAGE_W, STAGE_H, 36, 1.15);
        const stage = el.querySelector("#rxStage");
        const caption = el.querySelector("#rxCaption");
        const stepEls = el.querySelectorAll("#rxSteps li");

        function paint(A, B, t, arrows, progress) {
          let inner = D.frame(view, A, B, t, {});
          if (arrows && arrows.length) inner += D.arrows(view, A, arrows, progress);
          stage.innerHTML = D.svg(view, inner);
        }
        function paintState(i) { paint(states[i], states[i], 0, null, 0); }

        // energy diagram
        const stages = p.energy;
        const EW = 330, EH = 130, PX = 18, PY = 16;
        const px = (i) => PX + (i / (stages.length - 1)) * (EW - 2 * PX);
        const py = (y) => EH - PY - (y / 10) * (EH - 2 * PY);
        let path = "M " + px(0) + " " + py(stages[0].y);
        for (let i = 1; i < stages.length; i++) {
          const mid = (px(i - 1) + px(i)) / 2;
          path += " C " + mid + " " + py(stages[i - 1].y) + ", " + mid + " " + py(stages[i].y) + ", " + px(i) + " " + py(stages[i].y);
        }
        const labels = stages.map((s, i) =>
          '<circle cx="' + px(i) + '" cy="' + py(s.y) + '" r="2.4" fill="#4f46e5"/>' +
          '<text x="' + px(i) + '" y="' + (s.ts ? py(s.y) - 8 : py(s.y) + 15) + '" font-size="9" text-anchor="middle" fill="#6b7385">' +
          escapeHtml(s.label) + (s.ts ? " ‡" : "") + "</text>").join("");
        const energyEl = el.querySelector("#rxEnergy");
        energyEl.innerHTML = '<svg viewBox="0 0 ' + EW + " " + EH + '" width="100%"><line x1="' + PX + '" y1="' + (EH - PY + 6) + '" x2="' + (EW - PX) + '" y2="' + (EH - PY + 6) +
          '" stroke="#c9cfdd"/><text x="' + (EW / 2) + '" y="' + (EH - 2) + '" font-size="9" text-anchor="middle" fill="#6b7385">reaction coordinate</text>' +
          '<text x="8" y="' + (EH / 2) + '" font-size="9" fill="#6b7385" transform="rotate(-90 8 ' + EH / 2 + ')" text-anchor="middle">energy</text>' +
          '<path id="rxCurve" d="' + path + '" fill="none" stroke="#4f46e5" stroke-width="2.4"/>' + labels + '<circle id="rxMarker" r="5" fill="#e11d48" cx="' + px(0) + '" cy="' + py(stages[0].y) + '"/></svg>';
        const curve = energyEl.querySelector("#rxCurve"), marker = energyEl.querySelector("#rxMarker");
        function moveMarker(fraction) {
          const length = curve.getTotalLength();
          const point = curve.getPointAtLength(Math.max(0, Math.min(1, fraction)) * length);
          marker.setAttribute("cx", point.x);
          marker.setAttribute("cy", point.y);
        }

        function timeline(segments, onProgress, done) {
          stop();
          const mine = token;
          const total = segments.reduce((s, g) => s + g.dur, 0);
          let i = 0, start = null, elapsed = 0;
          function tick(ts) {
            if (mine !== token || dead) return;
            if (start === null) start = ts;
            const seg = segments[i];
            const pr = Math.min(1, (ts - start) / seg.dur);
            seg.draw(pr);
            if (onProgress) onProgress((elapsed + pr * seg.dur) / total);
            if (pr >= 1) {
              elapsed += seg.dur; i += 1; start = null;
              if (i >= segments.length) { if (done) done(); return; }
            }
            raf = requestAnimationFrame(tick);
          }
          raf = requestAnimationFrame(tick);
        }

        function segmentsFor(indices) {
          const segs = [];
          indices.forEach((k) => {
            const step = md.steps[k];
            const A = states[step.from], B = states[step.to];
            segs.push({ dur: 1000, draw: (pr) => { mark(k); caption.textContent = step.title; paint(A, A, 0, step.arrows, ease(pr)); } });
            segs.push({ dur: 1000, draw: (pr) => paint(A, B, ease(pr), step.arrows, 1) });
            segs.push({ dur: 450, draw: () => paint(B, B, 0, null, 0) });
          });
          return segs;
        }
        function mark(k) { stepEls.forEach((li, i) => li.classList.toggle("active", i === k)); }

        function playAll() {
          const all = md.steps.map((_, i) => i);
          moveMarker(0);
          timeline(segmentsFor(all), moveMarker, () => { moveMarker(1); caption.textContent = "Done"; mark(-1); paintState(states.length - 1); });
        }
        function playOne(k) {
          const total = md.steps.length;
          timeline(segmentsFor([k]), (f) => moveMarker((k + f) / total), () => { caption.textContent = "Step " + (k + 1) + " of " + total; });
        }

        el.querySelector("#rxPlay").addEventListener("click", playAll);
        el.querySelector("#rxSteps").addEventListener("click", (e) => {
          const li = e.target.closest("li");
          if (li) playOne(Number(li.dataset.i));
        });

        paintState(0);
        caption.textContent = "Press play, or click a step";
        const scrollTo = body.getBoundingClientRect().top;
        body.scrollTop += stage.getBoundingClientRect().top - scrollTo - 190;
        const startedAt = token;
        if (autoplay) setTimeout(() => { if (!dead && token === startedAt) playAll(); }, 500);
      }
    }
  }

  window.OrgoDock.register({
    id: "reactions", title: "Reactions", hint: "SN1, SN2, E1, E2: reagent, solvent, heat, products and mechanism",
    unavailable: "No alkyl halide (C–Cl, C–Br or C–I) in this molecule.",
    enabled: (a) => a.lenses.reactions > 0,
    badge: () => "SN/E",
    render,
  });
})();
