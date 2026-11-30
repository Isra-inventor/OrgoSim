// Resonance lens: animated electron pushing between the contributing structures,
// a ranking with reasons, and the resonance hybrid.
(function () {
  "use strict";

  const D = window.OrgoDraw;
  const { escapeHtml } = window.OrgoUI;

  const STAGE_W = 330, STAGE_H = 230;
  const ease = (p) => (p < 0.5 ? 2 * p * p : 1 - Math.pow(-2 * p + 2, 2) / 2);

  function render(body, env) {
    body.innerHTML = '<p class="empty">Working out the resonance structures...</p>';
    let dead = false;
    let raf = null;
    let token = 0;
    function stop() { token++; if (raf) cancelAnimationFrame(raf); }
    env.onDispose(() => { dead = true; stop(); });

    env.post("/api/resonance", env.graph).then((data) => { if (!dead) build(data); })
      .catch((error) => { if (!dead) body.innerHTML = '<p class="empty">' + escapeHtml(error.message) + "</p>"; });

    function build(data) {
      const base = env.graph.atoms;
      const shown = data.contributors.filter((c) => c.shown);
      const states = {};
      for (const c of data.contributors) states[c.id] = D.stateFrom(base, c);
      const drawn = data.contributors.find((c) => c.is_drawn);
      const view = D.fit(base, STAGE_W, STAGE_H, 44, 1.3);
      const byId = {};
      for (const c of data.contributors) byId[c.id] = c;

      let selectedId = drawn.id;
      let showingHybrid = false;
      let stageHighlight = [];

      body.innerHTML =
        '<div class="note lead">' + escapeHtml(data.summary) + "</div>" +
        '<div class="stage" id="resStage"></div>' +
        '<div class="controls">' +
        '<button class="btn primary" id="resPlay">&#9654; Play all</button>' +
        '<button class="btn" id="resHybrid">Show hybrid</button>' +
        '<span class="caption" id="resCaption"></span></div>' +
        "<h3>Structures, most stable first</h3>" +
        '<div class="cards" id="resCards"></div>' +
        (data.hidden ? '<div class="note">+ ' + data.hidden + " less important form" + (data.hidden === 1 ? "" : "s") + " not shown.</div>" : "") +
        '<h3 id="resWhyTitle">Why</h3><ul class="why" id="resWhy"></ul>' +
        '<div class="note callout">Textbook ranking: (1) more atoms with complete octets, (2) fewer formal charges, ' +
        "(3) negative charge on the more electronegative atom, (4) more bonds. " +
        "Resonance structures are not real: the molecule is a single hybrid of them.</div>";

      const stage = body.querySelector("#resStage");
      const caption = body.querySelector("#resCaption");
      const cardsEl = body.querySelector("#resCards");
      const whyEl = body.querySelector("#resWhy");

      function paint(A, B, t, arrowList, progress) {
        let inner = D.frame(view, A, B, t, { highlight: stageHighlight });
        if (arrowList && arrowList.length) inner += D.arrows(view, A, arrowList, progress);
        stage.innerHTML = D.svg(view, inner);
      }

      function paintStatic(id) {
        paint(states[id], states[id], 0, null, 0);
      }

      function paintHybrid(phase) {
        stage.innerHTML = D.svg(view, D.hybrid(view, states[drawn.id], data.hybrid, phase));
      }

      function setCaption(text) { caption.textContent = text; }

      // Run a list of {dur, draw(progress)} segments one after another.
      function timeline(segments, done) {
        stop();
        const mine = token;
        let i = 0, start = null;
        function tick(ts) {
          if (mine !== token || dead) return;
          if (start === null) start = ts;
          const seg = segments[i];
          const p = Math.min(1, (ts - start) / seg.dur);
          seg.draw(p);
          if (p >= 1) {
            i += 1; start = null;
            if (i >= segments.length) { if (done) done(); return; }
          }
          raf = requestAnimationFrame(tick);
        }
        raf = requestAnimationFrame(tick);
      }

      function segmentsFor(contributor) {
        const segs = [];
        for (const step of contributor.path) {
          const A = states[step.from], B = states[step.to];
          segs.push({ dur: 1000, draw: (p) => { setCaption("Electrons move..."); paint(A, A, 0, step.arrows, ease(p)); } });
          segs.push({ dur: 800, draw: (p) => { setCaption("...and the structure changes"); paint(A, B, ease(p), step.arrows, 1); } });
          segs.push({ dur: 350, draw: () => paint(B, B, 0, null, 0) });
        }
        return segs;
      }

      function select(id, animate) {
        showingHybrid = false;
        body.querySelector("#resHybrid").textContent = "Show hybrid";
        selectedId = id;
        const c = byId[id];
        markCards();
        showWhy(c);
        if (animate && c.path.length) {
          timeline(segmentsFor(c).concat([{ dur: 1, draw: () => { paintStatic(id); setCaption(c.major ? "Major contributor" : "Minor contributor"); } }]));
        } else {
          stop();
          paintStatic(id);
          setCaption(c.is_drawn ? "As you drew it" : c.major ? "Major contributor" : "Minor contributor");
        }
      }

      function playAll() {
        showingHybrid = false;
        body.querySelector("#resHybrid").textContent = "Show hybrid";
        const others = shown.filter((c) => !c.is_drawn);
        const segs = [{ dur: 700, draw: () => { paintStatic(drawn.id); setCaption("As you drew it"); markCards(drawn.id); showWhy(drawn); } }];
        for (const c of others) {
          segs.push({ dur: 1, draw: () => { markCards(c.id); showWhy(c); } });
          segs.push.apply(segs, segmentsFor(c));
          segs.push({ dur: 1100, draw: () => { setCaption(c.major ? "Major contributor" : "Minor contributor"); } });
          segs.push({ dur: 1, draw: () => paintStatic(drawn.id) });
          segs.push({ dur: 450, draw: () => {} });
        }
        timeline(segs, () => select(drawn.id, false));
      }

      function showHybrid() {
        stop();
        showingHybrid = true;
        body.querySelector("#resHybrid").textContent = "Show structures";
        setCaption("The hybrid: dashed = partial bond, δ = partial charge");
        markCards(null);
        whyEl.innerHTML = "<li>The real molecule is the weighted average of its contributors, not any one of them.</li>" +
          "<li>Bonds that change between structures are drawn partly dashed; atoms that carry a charge in some structures carry a partial charge (δ).</li>" +
          "<li>A larger δ means the charge sits there in the major form(s).</li>";
        const mine = token;
        const startTime = performance.now();
        (function loop(ts) {
          if (mine !== token || dead) return;
          paintHybrid(((ts || startTime) - startTime) / 1000);
          raf = requestAnimationFrame(loop);
        })();
      }

      function showWhy(c) {
        body.querySelector("#resWhyTitle").textContent = c.is_drawn ? "Why (the structure you drew)" : "Why";
        whyEl.innerHTML = c.why.map((r, i) => '<li data-atoms="' + r.atoms.join(",") + '">' + escapeHtml(r.text) + "</li>").join("");
      }

      function markCards(id) {
        const current = id === undefined ? selectedId : id;
        for (const el of cardsEl.children) el.classList.toggle("active", el.dataset.id === current);
      }

      // ---- cards ----
      const sorted = shown.slice();
      cardsEl.innerHTML = sorted.map((c) => {
        const view2 = D.fit(base, 150, 100, 18, 1);
        const markup = D.svg(view2, D.frame(view2, states[c.id], states[c.id], 0, {}));
        const tag = c.major ? '<span class="tag good">' + (data.contributors.filter((x) => x.major && x.shown).length > 1 ? "equally stable" : "most stable") + "</span>"
          : '<span class="tag">less stable</span>';
        return '<button class="card-s" data-id="' + c.id + '">' + markup + '<div class="tags">' + tag +
          (c.is_drawn ? '<span class="tag drawn">as drawn</span>' : "") + "</div></button>";
      }).join("");

      cardsEl.addEventListener("click", (e) => {
        const card = e.target.closest(".card-s");
        if (card) select(card.dataset.id, true);
      });
      whyEl.addEventListener("mouseover", (e) => {
        const li = e.target.closest("li[data-atoms]");
        if (!li) return;
        const ids = li.dataset.atoms ? li.dataset.atoms.split(",").filter(Boolean).map(Number) : [];
        stageHighlight = ids;
        if (!showingHybrid && !raf) paintStatic(selectedId);
        else if (!showingHybrid) paintStatic(selectedId);
      });
      whyEl.addEventListener("mouseleave", () => { stageHighlight = []; if (!showingHybrid) paintStatic(selectedId); });

      body.querySelector("#resPlay").addEventListener("click", playAll);
      body.querySelector("#resHybrid").addEventListener("click", () => { if (showingHybrid) select(selectedId, false); else showHybrid(); });

      paintStatic(drawn.id);
      markCards(drawn.id);
      showWhy(drawn);
      setCaption("As you drew it");
      setTimeout(() => { if (!dead && selectedId === drawn.id && !showingHybrid) playAll(); }, 500);
    }
  }

  window.OrgoDock.register({
    id: "resonance", title: "Resonance", hint: "Resonance structures, arrows, stability and the hybrid",
    unavailable: "No resonance: no lone pair, charge or polar π bond is next to a π system.",
    enabled: (a) => a.lenses.resonance > 1,
    badge: (a) => String(a.lenses.resonance),
    render,
  });
})();
