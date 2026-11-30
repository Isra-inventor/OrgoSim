// Stereo lens: every stereoisomer as a wedge drawing, with R/S and E/Z labels,
// and how each one relates to the selected one (enantiomer, diastereomer, meso).
(function () {
  "use strict";

  const { escapeHtml } = window.OrgoUI;

  function label(isomer) {
    return isomer.label ? "(" + isomer.label + ")" : "(no label)";
  }

  function render(body, env) {
    body.innerHTML = '<p class="empty">Enumerating the stereoisomers...</p>';
    let dead = false;
    env.onDispose(() => { dead = true; });
    env.post("/api/stereoisomers", env.graph).then((data) => { if (!dead) build(data); })
      .catch((error) => { if (!dead) body.innerHTML = '<p class="empty">' + escapeHtml(error.message) + "</p>"; });

    function build(data) {
      const isomers = data.isomers;
      let selected = 0;

      const parts = [];
      if (data.centers) parts.push(data.centers + " stereocenter" + (data.centers === 1 ? "" : "s"));
      if (data.double_bonds) parts.push(data.double_bonds + " stereo double bond" + (data.double_bonds === 1 ? "" : "s"));

      body.innerHTML =
        '<div class="note lead"><strong>' + data.count + " stereoisomer" + (data.count === 1 ? "" : "s") + "</strong> &middot; " +
        parts.join(" + ") + (data.truncated ? " (showing the first " + data.count + ")" : "") + "</div>" +
        '<div class="cards stereo" id="stCards"></div>' +
        '<div id="stMirror"></div>' +
        '<h3>How they relate</h3><div id="stInfo" class="relations"></div>' +
        '<div class="note callout">Enantiomers are non-superimposable mirror images. Diastereomers are stereoisomers that are not mirror images. ' +
        "R/S and E/Z labels follow the CIP rules (RDKit's new CIP labeler).</div>";

      const cardsEl = body.querySelector("#stCards");
      const infoEl = body.querySelector("#stInfo");
      const mirrorEl = body.querySelector("#stMirror");

      cardsEl.innerHTML = isomers.map((iso) =>
        '<button class="card-s stereo-card" data-i="' + iso.index + '">' + iso.svg +
        '<div class="tags"><span class="tag strong">' + escapeHtml(label(iso)) + "</span>" +
        (iso.meso ? '<span class="tag meso">meso</span>' : "") + (iso.as_drawn ? '<span class="tag drawn">as drawn</span>' : "") +
        '<span class="rel"></span></div></button>').join("");

      function isEnantiomers(a, b) {
        return isomers[a].enantiomer === b;
      }

      function select(index) {
        selected = index;
        const sel = isomers[index];
        const diastereomers = [];
        [].forEach.call(cardsEl.children, (el, i) => {
          el.classList.toggle("active", i === index);
          el.classList.remove("enant", "diast");
          const rel = el.querySelector(".rel");
          rel.textContent = "";
          if (i === index) return;
          if (isEnantiomers(index, i)) { el.classList.add("enant"); rel.textContent = "mirror image"; }
          else { el.classList.add("diast"); rel.textContent = "diastereomer"; diastereomers.push(isomers[i]); }
        });

        const lines = [];
        if (sel.meso) {
          lines.push("<strong>" + escapeHtml(label(sel)) + " is a meso compound.</strong> It has stereocenters but an internal mirror plane, " +
            "so it is achiral: identical to its own mirror image.");
        } else if (sel.enantiomer !== null) {
          const other = isomers[sel.enantiomer];
          lines.push("<strong>" + escapeHtml(label(sel)) + " and " + escapeHtml(label(other)) + " are enantiomers:</strong> non-superimposable mirror images. " +
            "They have identical melting points, boiling points and energies, and rotate plane-polarised light in opposite directions.");
        } else if (data.centers === 0) {
          lines.push("<strong>E and Z isomers</strong> differ in how the groups sit across the double bond. They are diastereomers (cis/trans), " +
            "with different physical properties, and neither is chiral.");
        } else {
          lines.push("<strong>" + escapeHtml(label(sel)) + " has no enantiomer in this list</strong> (it is achiral).");
        }
        if (diastereomers.length && data.centers > 0) {
          lines.push("<strong>Diastereomers:</strong> " + diastereomers.map((d) => escapeHtml(label(d))).join(", ") +
            ". Not mirror images, so they have different physical properties and can be separated by ordinary methods.");
        }
        infoEl.innerHTML = lines.map((l) => "<p>" + l + "</p>").join("") +
          (sel.enantiomer !== null ? '<button class="btn" id="stFlip">Show the mirror image</button>' : "");
        mirrorEl.innerHTML = "";
        const flip = infoEl.querySelector("#stFlip");
        if (flip) flip.addEventListener("click", () => mirror(sel, isomers[sel.enantiomer]));
      }

      // The mirror animation: a ghost copy of A crosses the mirror, flipping as it goes,
      // and lands next to B, which is the actual enantiomer.
      function mirror(a, b) {
        mirrorEl.innerHTML =
          '<div class="mirror-stage"><div class="m-left">' + a.svg + '</div><div class="m-line"></div>' +
          '<div class="m-right" id="mRight">' + b.svg + '</div><div class="m-ghost" id="mGhost">' + a.svg + "</div></div>" +
          '<div class="note">' + escapeHtml(label(a)) + " reflected in the mirror gives " + escapeHtml(label(b)) +
          ". Try rotating it to match the original: you can't.</div>";
        const ghost = mirrorEl.querySelector("#mGhost");
        const right = mirrorEl.querySelector("#mRight");
        right.style.opacity = "0";
        const stage = mirrorEl.querySelector(".mirror-stage");
        const distance = stage.clientWidth / 2;   // from the left picture's centre to the right picture's centre
        if (ghost.animate) {
          const animation = ghost.animate([
            { transform: "translateX(0) scaleX(1)", opacity: 0.85 },
            { transform: "translateX(" + distance / 2 + "px) scaleX(0.02)", opacity: 0.85, offset: 0.5 },
            { transform: "translateX(" + distance + "px) scaleX(-1)", opacity: 0.0 },
          ], { duration: 2200, easing: "ease-in-out", fill: "forwards" });
          animation.onfinish = () => { right.style.transition = "opacity .6s"; right.style.opacity = "1"; };
        } else {
          right.style.opacity = "1";
        }
      }

      cardsEl.addEventListener("click", (e) => {
        const card = e.target.closest(".stereo-card");
        if (card) select(Number(card.dataset.i));
      });
      const drawn = isomers.findIndex((iso) => iso.as_drawn);
      select(drawn >= 0 ? drawn : 0);
    }
  }

  window.OrgoDock.register({
    id: "stereo", title: "Stereo", hint: "Stereoisomers, R/S, enantiomers, diastereomers",
    unavailable: "No stereocenters or stereo double bonds in this molecule.",
    enabled: (a) => a.lenses.stereoisomers > 1,
    badge: (a) => String(a.lenses.stereoisomers),
    render,
  });
})();
