// The editor's data model and chemistry rules. No drawing happens here.
// The drawing code (app.js) reads this state and draws it; the state is the truth.
(function (global) {
  "use strict";

  // Valence electrons by element (used to work out lone pairs).
  const VALENCE_ELECTRONS = { H: 1, B: 3, C: 4, N: 5, O: 6, F: 7, Si: 4, P: 5, S: 6, Cl: 7, Br: 7, I: 7 };

  // How many bonds a neutral atom can have, smallest to largest.
  // S and P list several values because they can expand their octet.
  const BASE_VALENCES = {
    H: [1], B: [3], C: [4], N: [3], O: [2], F: [1],
    Si: [4], P: [3, 5], S: [2, 4, 6], Cl: [1], Br: [1], I: [1],
  };

  const ELEMENTS = Object.keys(BASE_VALENCES);

  // Pauling electronegativities.
  const ELECTRONEGATIVITY = {
    H: 2.20, B: 2.04, C: 2.55, N: 3.04, O: 3.44, F: 3.98, Si: 1.90, P: 2.19, S: 2.58, Cl: 3.16, Br: 2.96, I: 2.66,
  };
  const CHARGE_LIMIT = 2;

  // A charge changes how many bonds an atom can hold:
  // NH4+ has 4 bonds, but neutral N has 3; O- has 1 bond; carbocations and carbanions have 3.
  function allowedValences(element, charge) {
    if (element === "C" || element === "Si") return [4 - Math.abs(charge)];
    if (element === "H") return [Math.max(0, 1 - Math.abs(charge))];
    if (element === "B") return [3 - charge];
    if (charge === 0) return BASE_VALENCES[element];
    return [Math.max(0, BASE_VALENCES[element][0] + charge)];
  }

  function maxValence(element, charge) {
    const values = allowedValences(element, charge);
    return values[values.length - 1];
  }

  function chargeText(charge) {
    if (charge === 0) return "";
    const size = Math.abs(charge) === 1 ? "" : String(Math.abs(charge));
    return size + (charge > 0 ? "+" : "−");
  }

  // ---- state ----

  function createState() {
    return { atoms: [], bonds: [], nextId: 1 };
  }

  function snapshot(state) {
    return JSON.stringify(state);
  }

  function restore(json) {
    return JSON.parse(json);
  }

  function getAtom(state, id) {
    return state.atoms.find((a) => a.id === id) || null;
  }

  function findBond(state, aId, bId) {
    return state.bonds.find((b) => (b.a === aId && b.b === bId) || (b.a === bId && b.b === aId)) || null;
  }

  function neighbors(state, id) {
    const result = [];
    for (const bond of state.bonds) {
      if (bond.a === id) result.push({ atom: getAtom(state, bond.b), bond });
      else if (bond.b === id) result.push({ atom: getAtom(state, bond.a), bond });
    }
    return result;
  }

  function bondOrderSum(state, id) {
    return neighbors(state, id).reduce((sum, n) => sum + n.bond.order, 0);
  }

  // Hydrogens are not drawn as atoms; they fill the remaining valence.
  function implicitHydrogens(state, atom) {
    const used = bondOrderSum(state, atom.id);
    const target = allowedValences(atom.element, atom.charge).find((v) => v >= used);
    return target === undefined ? 0 : target - used;
  }

  // lone pairs = (valence electrons - charge - bonds - hydrogens) / 2
  // This uses valence electrons, not the octet rule, so it also works for expanded octets.
  function lonePairCount(state, atom) {
    const bonds = bondOrderSum(state, atom.id) + implicitHydrogens(state, atom);
    const nonbonding = VALENCE_ELECTRONS[atom.element] - atom.charge - bonds;
    return Math.max(0, Math.floor(nonbonding / 2));
  }

  function hasRoom(state, id, extra) {
    const atom = getAtom(state, id);
    return bondOrderSum(state, id) + extra <= maxValence(atom.element, atom.charge);
  }

  function roomMessage(atom) {
    const max = maxValence(atom.element, atom.charge);
    const label = atom.element + chargeText(atom.charge);
    if (max === 0) return label + " can't form any bonds.";
    return label + " can't have more than " + max + " bond" + (max === 1 ? "" : "s") + ".";
  }

  // ---- actions: each returns {ok: true} or {ok: false, message} ----

  function addAtom(state, x, y, element) {
    const atom = { id: state.nextId, element, x, y, charge: 0 };
    state.nextId += 1;
    state.atoms.push(atom);
    return atom;
  }

  function removeAtom(state, id) {
    state.atoms = state.atoms.filter((a) => a.id !== id);
    state.bonds = state.bonds.filter((b) => b.a !== id && b.b !== id);
    return { ok: true };
  }

  function removeBond(state, bond) {
    state.bonds = state.bonds.filter((b) => b !== bond);
    return { ok: true };
  }

  function cycleBond(state, bond) {
    const next = (bond.order % 3) + 1;
    if (next > bond.order) {
      for (const id of [bond.a, bond.b]) {
        if (!hasRoom(state, id, 1)) return { ok: false, message: roomMessage(getAtom(state, id)) };
      }
    }
    bond.order = next;
    if (bond.order !== 1) delete bond.wedge;   // wedges and dashes only belong on single bonds
    return { ok: true };
  }

  // Wedge / dash tool: the narrow end sits on `fromId` (the stereocentre).
  // Clicking again goes solid wedge -> hashed dash -> plain; clicking near the other end moves the narrow end.
  function cycleWedge(state, bond, fromId) {
    if (bond.order !== 1) return { ok: false, message: "Wedges and dashes go on single bonds." };
    const w = bond.wedge;
    if (!w || w.from !== fromId) bond.wedge = { type: "up", from: fromId };
    else if (w.type === "up") bond.wedge = { type: "down", from: fromId };
    else delete bond.wedge;
    return { ok: true };
  }

  // Connect two atoms with a single bond, or raise the order if they are already bonded.
  function connect(state, aId, bId) {
    if (aId === bId) return { ok: false, message: "An atom can't bond to itself." };
    const existing = findBond(state, aId, bId);
    if (existing) return cycleBond(state, existing);
    for (const id of [aId, bId]) {
      if (!hasRoom(state, id, 1)) return { ok: false, message: roomMessage(getAtom(state, id)) };
    }
    state.bonds.push({ a: aId, b: bId, order: 1 });
    return { ok: true };
  }

  function setElement(state, id, element) {
    const atom = getAtom(state, id);
    if (!ELEMENTS.includes(element)) return { ok: false, message: "Unknown element: " + element };
    if (bondOrderSum(state, id) > maxValence(element, atom.charge)) {
      return { ok: false, message: roomMessage({ element, charge: atom.charge }) + " Remove a bond first." };
    }
    atom.element = element;
    return { ok: true };
  }

  function setCharge(state, id, charge) {
    const atom = getAtom(state, id);
    if (Math.abs(charge) > CHARGE_LIMIT) return { ok: false, message: "Charges beyond ±2 aren't supported." };
    if (bondOrderSum(state, id) > maxValence(atom.element, charge)) {
      return { ok: false, message: roomMessage({ element: atom.element, charge }) + " Remove a bond first." };
    }
    atom.charge = charge;
    return { ok: true };
  }

  // Separate molecules on the canvas are the connected groups of atoms.
  function components(state) {
    const seen = new Set();
    const groups = [];
    for (const atom of state.atoms) {
      if (seen.has(atom.id)) continue;
      const ids = [];
      const stack = [atom.id];
      seen.add(atom.id);
      while (stack.length) {
        const id = stack.pop();
        ids.push(id);
        for (const n of neighbors(state, id)) {
          if (!seen.has(n.atom.id)) { seen.add(n.atom.id); stack.push(n.atom.id); }
        }
      }
      const members = ids.map((id) => getAtom(state, id));
      groups.push({
        ids: ids.sort((a, b) => a - b),
        bbox: {
          x1: Math.min(...members.map((a) => a.x)), y1: Math.min(...members.map((a) => a.y)),
          x2: Math.max(...members.map((a) => a.x)), y2: Math.max(...members.map((a) => a.y)),
        },
      });
    }
    return groups;
  }

  // The JSON the backend expects (see graph_to_mol in backend/app/chem.py).
  // Pass `ids` to send just one molecule.
  function toGraph(state, ids) {
    const keep = ids ? new Set(ids) : null;
    return {
      atoms: state.atoms.filter((a) => !keep || keep.has(a.id)).map((a) => ({
        id: a.id, element: a.element, x: a.x, y: a.y, charge: a.charge,
        lone_pairs: lonePairCount(state, a),
      })),
      bonds: state.bonds.filter((b) => !keep || (keep.has(b.a) && keep.has(b.b)))
        .map((b) => ({
          a: b.a, b: b.b, order: b.order,
          wedge: b.wedge ? b.wedge.type : null, wedge_from: b.wedge ? b.wedge.from : null,
        })),
    };
  }

  global.OrgoModel = {
    ELEMENTS, ELECTRONEGATIVITY, VALENCE_ELECTRONS, allowedValences, maxValence, chargeText,
    createState, snapshot, restore, getAtom, findBond, neighbors, bondOrderSum,
    implicitHydrogens, lonePairCount, hasRoom, roomMessage,
    addAtom, removeAtom, removeBond, cycleBond, cycleWedge, connect, setElement, setCharge, toGraph, components,
  };
})(window);
