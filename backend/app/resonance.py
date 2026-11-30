"""Resonance contributors by electron pushing.

We start from the structure the student drew and apply the standard arrow-pushing moves:

  M1  lone pair (or negative charge) on A, next to a pi bond B=C      A-B=C   ->  A(+)=B-C(-)
  M2  empty orbital (cation) on A, next to a pi bond B=C              A(+)-B=C ->  A=B-C(+)
  M3  polarising a C=O / C=N / C=S pi bond toward the electronegative atom   C=X -> C(+)-X(-)
  M4  shifting the double bonds of an aromatic ring (only when nothing else moves)

Every new structure has to be chemically valid and plausible (no more than one incomplete octet,
at most one extra +/- pair). Each structure is then ranked with the usual textbook rules:
  1. fewer atoms without a complete octet,
  2. fewer formal charges,
  3. negative charge on the more electronegative atom (positive on the less electronegative),
  4. more bonds.
"""
from collections import deque

from rdkit import Chem

from app.chem import graph_to_mol
from app.rules import ELECTRONEGATIVITY, VALENCE_ELECTRONS, allowed_valences

MAX_STATES = 60
MAX_SHOWN = 8   # list at most this many structures, best first
POLAR_PI_ELEMENTS = ("O", "N", "S")


class _Engine(object):
    def __init__(self, graph):
        mol, id_of = graph_to_mol(graph)
        self.mol = mol
        self.id_of = id_of
        index_of = dict((v, k) for k, v in id_of.items())
        n = mol.GetNumAtoms()
        self.n = n
        self.elements = [a.GetSymbol() for a in mol.GetAtoms()]
        self.hydrogens = [a.GetTotalNumHs() for a in mol.GetAtoms()]

        charges = [0] * n
        for atom in graph["atoms"]:
            charges[index_of[atom["id"]]] = atom.get("charge", 0)

        self.edges = []
        orders = []
        for bond in graph["bonds"]:
            i, j = index_of[bond["a"]], index_of[bond["b"]]
            self.edges.append((i, j))
            orders.append(bond.get("order", 1))
        self.edge_of = {}
        self.neighbors = [[] for _ in range(n)]
        for k, (i, j) in enumerate(self.edges):
            self.edge_of[(i, j)] = k
            self.edge_of[(j, i)] = k
            self.neighbors[i].append((j, k))
            self.neighbors[j].append((i, k))
        self.start = (tuple(charges), tuple(orders))

    # ---- electron bookkeeping ----

    def bonds_at(self, state, i):
        orders = state[1]
        return sum(orders[k] for _, k in self.neighbors[i]) + self.hydrogens[i]

    def lone_pairs(self, state, i):
        return (VALENCE_ELECTRONS[self.elements[i]] - state[0][i] - self.bonds_at(state, i)) // 2

    def electrons_around(self, state, i):
        return VALENCE_ELECTRONS[self.elements[i]] - state[0][i] + self.bonds_at(state, i)

    def is_valid(self, state):
        for i in range(self.n):
            element = self.elements[i]
            if self.bonds_at(state, i) not in allowed_valences(element, state[0][i]):
                return False
            if VALENCE_ELECTRONS[element] - state[0][i] - self.bonds_at(state, i) < 0:
                return False
        return True

    def deficits(self, state):
        """Atoms that lack a complete octet. Returns None if the state is implausible."""
        found = []
        for i in range(self.n):
            element = self.elements[i]
            if element in ("H", "B") or element not in ("C", "N", "O", "F"):
                continue
            if self.electrons_around(state, i) < 8:
                if element != "C":
                    return None
                found.append(i)
        return found

    def is_plausible(self, state, start_charge):
        deficits = self.deficits(state)
        if deficits is None or len(deficits) > 1:
            return False
        if sum(abs(q) for q in state[0]) > start_charge + 2:
            return False
        # A carbon cation next to a carbon anion is just a polarised C=C, not a real contributor.
        for i, j in self.edges:
            if self.elements[i] == "C" and self.elements[j] == "C" and state[0][i] * state[0][j] < 0:
                return False
        return True

    # ---- moves ----

    def _step(self, state, order_changes, charge_changes):
        charges = list(state[0])
        orders = list(state[1])
        for k, delta in order_changes:
            orders[k] += delta
        for i, delta in charge_changes:
            charges[i] += delta
        return (tuple(charges), tuple(orders))

    def _bond_ref(self, i, j):
        return {"type": "bond", "a": self.id_of[i], "b": self.id_of[j]}

    def _lp_ref(self, i):
        return {"type": "lone_pair", "atom": self.id_of[i]}

    def moves(self, state):
        orders = state[1]
        for a in range(self.n):
            # M1: lone pair on A pushes into A-B, breaking the pi bond B=C
            if self.elements[a] != "H" and self.lone_pairs(state, a) >= 1:
                for b, k_ab in self.neighbors[a]:
                    if orders[k_ab] != 1:
                        continue
                    for c, k_bc in self.neighbors[b]:
                        if c != a and orders[k_bc] >= 2:
                            yield (self._step(state, [(k_ab, 1), (k_bc, -1)], [(a, 1), (c, -1)]),
                                   [{"from": self._lp_ref(a), "to": self._bond_ref(a, b)},
                                    {"from": self._bond_ref(b, c), "to": self._lp_ref(c)}])
            # M2: pi bond B=C pushes toward a carbon cation on A
            if self.elements[a] == "C" and self.electrons_around(state, a) < 8:
                for b, k_ab in self.neighbors[a]:
                    if orders[k_ab] != 1:
                        continue
                    for c, k_bc in self.neighbors[b]:
                        if c != a and orders[k_bc] >= 2:
                            yield (self._step(state, [(k_ab, 1), (k_bc, -1)], [(a, -1), (c, 1)]),
                                   [{"from": self._bond_ref(b, c), "to": self._bond_ref(a, b)}])
        # M3: polarise a C=X double bond toward X
        for k, (i, j) in enumerate(self.edges):
            if orders[k] != 2:
                continue
            for x, y in ((i, j), (j, i)):
                if self.elements[x] == "C" and self.elements[y] in POLAR_PI_ELEMENTS:
                    # If a lone pair next to the carbon can already donate into the C=X bond
                    # (amides, esters, acids, enolates...), that is the story we tell instead.
                    if any(self.lone_pairs(state, n) >= 1 for n, _ in self.neighbors[x] if n != y):
                        continue
                    diff = ELECTRONEGATIVITY[self.elements[y]] - ELECTRONEGATIVITY["C"]
                    if diff >= 0.4 or self.elements[y] == "O":
                        yield (self._step(state, [(k, -1)], [(x, 1), (y, -1)]),
                               [{"from": self._bond_ref(x, y), "to": self._lp_ref(y)}])

    def ring_flips(self, state):
        """Kekule forms of an aromatic ring: swap the double and single bonds around the ring."""
        orders = state[1]
        for ring in self.mol.GetRingInfo().AtomRings():
            if not all(self.mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                continue
            bonds = [self.edge_of.get((ring[t], ring[(t + 1) % len(ring)])) for t in range(len(ring))]
            if None in bonds:
                continue
            ring_orders = [orders[k] for k in bonds]
            if any(ring_orders[t] == ring_orders[(t + 1) % len(bonds)] for t in range(len(bonds))):
                continue   # the bonds must alternate single, double, single, double...
            changes = [(k, 1 if orders[k] == 1 else -1) for k in bonds]
            arrows = []
            for t, k in enumerate(bonds):
                if orders[k] == 2:
                    nxt = bonds[(t + 1) % len(bonds)]
                    i, j = self.edges[k]
                    p, q = self.edges[nxt]
                    arrows.append({"from": self._bond_ref(i, j), "to": self._bond_ref(p, q)})
            yield self._step(state, changes, []), arrows


def _score(engine, state):
    deficits = len(engine.deficits(state) or [])
    charge_count = sum(abs(q) for q in state[0])
    placement = sum(q * ELECTRONEGATIVITY[engine.elements[i]] for i, q in enumerate(state[0]))
    bonds = sum(state[1])
    return (deficits, charge_count, round(placement, 2), -bonds)


def _charged(engine, state, sign):
    return [i for i, q in enumerate(state[0]) if (q < 0 if sign < 0 else q > 0)]


def _describe_atoms(engine, indices):
    return sorted(set(engine.elements[i] for i in indices))


def _reasons(engine, state, score, best_score, group_size):
    """Why this structure is as stable as it is, in textbook terms. Each reason lists atoms to highlight."""
    reasons = []
    if score == best_score:
        if score[0] == 0:
            reasons.append({"text": "Every atom has a complete octet.", "atoms": []})
        if score[1] == 0:
            reasons.append({"text": "No formal charges.", "atoms": []})
        else:
            reasons.append({"text": "Fewest formal charges (%d)." % score[1], "atoms": []})
        negatives = _charged(engine, state, -1)
        if negatives:
            names = _describe_atoms(engine, negatives)
            reasons.append({"text": "Negative charge on %s, the most electronegative atom it can sit on." % "/".join(names),
                            "atoms": [engine.id_of[i] for i in negatives]})
        if group_size > 1:
            reasons.append({"text": "Equivalent to %d other form%s: same energy, so they contribute equally." %
                            (group_size - 1, "" if group_size == 2 else "s"), "atoms": []})
        return reasons

    if score[0] > best_score[0]:
        deficient = engine.deficits(state) or []
        reasons.append({"text": "A carbon has only 6 electrons (incomplete octet).",
                        "atoms": [engine.id_of[i] for i in deficient]})
    if score[1] > best_score[1]:
        reasons.append({"text": "More charge separation: %d formal charges instead of %d." % (score[1], best_score[1]),
                        "atoms": [engine.id_of[i] for i, q in enumerate(state[0]) if q]})
    if score[2] > best_score[2] and score[:2] == best_score[:2]:
        negatives = _charged(engine, state, -1)
        if negatives:
            names = "/".join(_describe_atoms(engine, negatives))
            reasons.append({"text": "Negative charge sits on %s, which is less electronegative than in the best form." % names,
                            "atoms": [engine.id_of[i] for i in negatives]})
    if not reasons:
        reasons.append({"text": "Fewer bonds than the best form.", "atoms": []})
    return reasons


def analyze_resonance(graph):
    """All plausible resonance structures of the drawing, ranked, with the electron-pushing arrows."""
    engine = _Engine(graph)
    start = engine.start
    start_charge = sum(abs(q) for q in start[0])

    parent = {start: None}
    depth = {start: 0}
    order = [start]
    queue = deque([start])
    while queue and len(order) < MAX_STATES:
        state = queue.popleft()
        for new, arrows in engine.moves(state):
            if new in parent or not engine.is_valid(new) or not engine.is_plausible(new, start_charge):
                continue
            parent[new] = (state, arrows)
            depth[new] = depth[state] + 1
            order.append(new)
            queue.append(new)
            if len(order) >= MAX_STATES:
                break

    if len(order) == 1:
        for new, arrows in engine.ring_flips(start):
            if new not in parent and engine.is_valid(new):
                parent[new] = (start, arrows)
                depth[new] = 1
                order.append(new)

    scores = dict((s, _score(engine, s)) for s in order)
    best_score = min(scores.values())
    group_sizes = {}
    for s in order:
        group_sizes[scores[s]] = group_sizes.get(scores[s], 0) + 1

    ids = dict((s, "s%d" % t) for t, s in enumerate(order))

    def path_steps(state):
        steps = []
        while parent[state] is not None:
            previous, arrows = parent[state]
            steps.append({"from": ids[previous], "to": ids[state], "arrows": arrows})
            state = previous
        return list(reversed(steps))

    contributors = []
    for s in order:
        contributors.append({
            "id": ids[s],
            "is_drawn": s == start,
            "atoms": [{"id": engine.id_of[i], "charge": s[0][i]} for i in range(engine.n)],
            "bonds": [{"a": engine.id_of[i], "b": engine.id_of[j], "order": s[1][k]} for k, (i, j) in enumerate(engine.edges)],
            "major": scores[s] == best_score,
            "rank": sorted(set(scores.values())).index(scores[s]),
            "path": path_steps(s),
            "why": _reasons(engine, s, scores[s], best_score, group_sizes[scores[s]]),
        })
    contributors.sort(key=lambda c: (c["rank"], not c["is_drawn"], c["id"]))
    for position, c in enumerate(contributors):
        c["shown"] = position < MAX_SHOWN
    shown_ids = set(c["id"] for c in contributors if c["shown"])
    shown_states = [s for s in order if ids[s] in shown_ids]

    # The hybrid: bonds whose order differs between structures, atoms whose charge differs.
    hybrid_bonds = []
    for k, (i, j) in enumerate(engine.edges):
        values = set(s[1][k] for s in shown_states)
        if len(values) > 1:
            hybrid_bonds.append({"a": engine.id_of[i], "b": engine.id_of[j], "min": min(values), "max": max(values)})
    hybrid_atoms = []
    major_states = [s for s in order if scores[s] == best_score]
    for i in range(engine.n):
        values = set(s[0][i] for s in shown_states)
        if len(values) > 1:
            sign = "-" if any(v < 0 for v in values) and not any(v > 0 for v in values) else "+"
            if any(v > 0 for v in values) and any(v < 0 for v in values):
                sign = "+-"
            in_major = any(s[0][i] != 0 for s in major_states)
            hybrid_atoms.append({"id": engine.id_of[i], "sign": sign, "major": in_major})

    count = len(shown_states)
    major_count = len([s for s in shown_states if scores[s] == best_score])
    if count == 1:
        summary = "No resonance: no lone pair, charge or polar pi bond is next to a pi system."
    elif major_count == count:
        summary = "%d equivalent forms. None is the real structure; the molecule is their average (the hybrid)." % count
    else:
        summary = "%d forms; %d major and %d minor. The real structure is mostly the major form, with a little of the others." % (
            count, major_count, count - major_count)

    return {"count": count, "hidden": len(order) - count, "summary": summary, "contributors": contributors,
            "hybrid": {"bonds": hybrid_bonds, "atoms": hybrid_atoms}}
