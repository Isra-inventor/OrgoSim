"""Relaxed dihedral scans: rotate about one single bond, minimise everything else with MMFF94,
and report the energy plus the Newman-projection angles at every step."""
import math

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from app.chem import graph_to_mol

SCAN_STEP = 10
MAX_HEAVY_ATOMS = 40

# Textbook values for butane about C2-C3 (McMurry, Organic Chemistry): kJ/mol converted to kcal/mol.
BUTANE_TEXTBOOK = {
    "source": "McMurry, Organic Chemistry (kJ/mol converted to kcal/mol)",
    "points": [
        {"theta": 180, "name": "anti", "kcal": 0.0},
        {"theta": 60, "name": "gauche", "kcal": 0.9},
        {"theta": 120, "name": "eclipsed (CH3/H)", "kcal": 3.8},
        {"theta": 0, "name": "fully eclipsed (CH3/CH3)", "kcal": 4.5},
    ],
}


# ---- tiny vector helpers (so we don't depend on numpy) ----

def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(a):
    length = math.sqrt(_dot(a, a)) or 1.0
    return (a[0] / length, a[1] / length, a[2] / length)


def _pos(conf, index):
    p = conf.GetAtomPosition(index)
    return (p.x, p.y, p.z)


def _wrap(angle):
    """Wrap to (-180, 180]."""
    angle = (angle + 180.0) % 360.0 - 180.0
    return 180.0 if angle == -180.0 else angle


# ---- labels for the groups on each carbon ----

def _group_label(mol, centre, neighbour):
    """A short label for the branch that starts at `neighbour`, away from `centre`."""
    seen = {centre, neighbour}
    stack = [neighbour]
    while stack:
        atom = mol.GetAtomWithIdx(stack.pop())
        for nxt in atom.GetNeighbors():
            if nxt.GetIdx() not in seen:
                seen.add(nxt.GetIdx())
                stack.append(nxt.GetIdx())
    seen.discard(centre)
    counts = {}
    hydrogens = 0
    for index in seen:
        atom = mol.GetAtomWithIdx(index)
        if atom.GetSymbol() == "H":
            hydrogens += 1
        else:
            counts[atom.GetSymbol()] = counts.get(atom.GetSymbol(), 0) + 1
            hydrogens += atom.GetTotalNumHs()
    if not counts:
        return "H"
    if sum(counts.values()) == 1:
        symbol = list(counts)[0]
        return symbol + ("H" + (str(hydrogens) if hydrogens > 1 else "") if hydrogens else "")
    parts = []
    for symbol in sorted(counts, key=lambda s: (s != "C", s)):
        parts.append(symbol + (str(counts[symbol]) if counts[symbol] > 1 else ""))
        if symbol == "C" and hydrogens:
            parts.append("H" + (str(hydrogens) if hydrogens > 1 else ""))
    if "C" not in counts and hydrogens:
        parts.append("H" + (str(hydrogens) if hydrogens > 1 else ""))
    return "".join(parts)


def rotatable_bonds(graph):
    """Single, non-ring bonds between two atoms that each carry other groups."""
    mol, id_of = graph_to_mol(graph)
    mol_h = Chem.AddHs(mol)
    found = []
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.SINGLE or bond.IsInRing():
            continue
        a, b = bond.GetBeginAtom(), bond.GetEndAtom()
        a_h, b_h = mol_h.GetAtomWithIdx(a.GetIdx()), mol_h.GetAtomWithIdx(b.GetIdx())
        if a_h.GetDegree() < 3 or b_h.GetDegree() < 3:
            continue
        heavy_a = a.GetDegree() - 1
        heavy_b = b.GetDegree() - 1
        found.append({"a": id_of[a.GetIdx()], "b": id_of[b.GetIdx()],
                      "interesting": heavy_a >= 1 and heavy_b >= 1,
                      "front": [_group_label(mol_h, a.GetIdx(), n.GetIdx()) for n in a_h.GetNeighbors() if n.GetIdx() != b.GetIdx()],
                      "back": [_group_label(mol_h, b.GetIdx(), n.GetIdx()) for n in b_h.GetNeighbors() if n.GetIdx() != a.GetIdx()]})
    found.sort(key=lambda r: (not r["interesting"], r["a"], r["b"]))
    return found


def _bearing(vector, axis, up, right):
    """Clockwise angle (degrees, 0 = straight up) of a bond seen down the axis."""
    in_plane = _sub(vector, tuple(axis[i] * _dot(vector, axis) for i in range(3)))
    return math.degrees(math.atan2(_dot(in_plane, right), _dot(in_plane, up))) % 360.0


def _name_stationary_points(energies, thetas, both_heavy):
    """Mark the minima and maxima of the curve and give them textbook names."""
    n = len(energies)
    marks = []
    for i in range(n):
        left, right = energies[(i - 1) % n], energies[(i + 1) % n]
        kind = None
        if energies[i] < left and energies[i] <= right:
            kind = "min"
        elif energies[i] > left and energies[i] >= right:
            kind = "max"
        if kind is None:
            continue
        theta = thetas[i]
        folded = theta if theta <= 180 else theta - 360
        if both_heavy:
            if kind == "min":
                name = "anti" if abs(folded) > 150 else "gauche"
            else:
                name = "fully eclipsed" if abs(folded) < 30 else "eclipsed"
        else:
            name = "staggered" if kind == "min" else "eclipsed"
        marks.append({"theta": theta, "kind": kind, "name": name})
    return marks


def scan_dihedral(graph, a_id, b_id, step=SCAN_STEP):
    mol, id_of = graph_to_mol(graph)
    index_of = dict((v, k) for k, v in id_of.items())
    if a_id not in index_of or b_id not in index_of:
        raise ValueError("That bond does not exist.")
    if mol.GetNumHeavyAtoms() > MAX_HEAVY_ATOMS:
        raise ValueError("This molecule is too large for the live scan (limit %d heavy atoms)." % MAX_HEAVY_ATOMS)
    a1, a2 = index_of[a_id], index_of[b_id]
    bond = mol.GetBondBetweenAtoms(a1, a2)
    if bond is None or bond.GetBondType() != Chem.BondType.SINGLE or bond.IsInRing():
        raise ValueError("Pick a single bond that is not in a ring.")

    mol_h = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol_h, randomSeed=7) == -1:
        raise ValueError("Could not build 3D coordinates for this structure.")
    props = AllChem.MMFFGetMoleculeProperties(mol_h)
    if props is None:
        raise ValueError("MMFF94 has no parameters for this molecule, so it can't be scanned.")
    AllChem.MMFFGetMoleculeForceField(mol_h, props).Minimize(maxIts=5000)

    front = [n.GetIdx() for n in mol_h.GetAtomWithIdx(a1).GetNeighbors() if n.GetIdx() != a2]
    back = [n.GetIdx() for n in mol_h.GetAtomWithIdx(a2).GetNeighbors() if n.GetIdx() != a1]
    if not front or not back:
        raise ValueError("Both ends of the bond need other groups on them.")

    def priority(index):   # heaviest group first: it defines the 0 degree reference
        return (-mol_h.GetAtomWithIdx(index).GetAtomicNum(), index)
    ref_front = sorted(front, key=priority)[0]
    ref_back = sorted(back, key=priority)[0]
    both_heavy = mol_h.GetAtomWithIdx(ref_front).GetAtomicNum() > 1 and mol_h.GetAtomWithIdx(ref_back).GetAtomicNum() > 1

    frames = []
    for theta in range(0, 360, step):
        m = Chem.Mol(mol_h)
        conf = m.GetConformer()
        target = _wrap(theta)
        rdMolTransforms.SetDihedralDeg(conf, ref_front, a1, a2, ref_back, target)
        ff = AllChem.MMFFGetMoleculeForceField(m, props)
        ff.MMFFAddTorsionConstraint(ref_front, a1, a2, ref_back, False, target - 0.5, target + 0.5, 1000.0)
        ff.Initialize()
        ff.Minimize(maxIts=5000)
        energy = AllChem.MMFFGetMoleculeForceField(m, props).CalcEnergy()   # without the constraint term

        conf = m.GetConformer()
        p1, p2 = _pos(conf, a1), _pos(conf, a2)
        axis = _unit(_sub(p2, p1))
        v_ref = _sub(_pos(conf, ref_front), p1)
        up = _unit(_sub(v_ref, tuple(axis[i] * _dot(v_ref, axis) for i in range(3))))
        right = _cross(axis, up)
        frames.append({
            "theta": theta,
            "actual": round(rdMolTransforms.GetDihedralDeg(conf, ref_front, a1, a2, ref_back) % 360, 1),
            "energy": energy,
            "front": [round(_bearing(_sub(_pos(conf, n), p1), axis, up, right), 1) for n in front],
            "back": [round(_bearing(_sub(_pos(conf, n), p2), axis, up, right), 1) for n in back],
            "molblock": Chem.MolToMolBlock(m),
        })

    lowest = min(f["energy"] for f in frames)
    for f in frames:
        f["relative"] = round(f["energy"] - lowest, 3)
        del f["energy"]

    result = {
        "bond": [a_id, b_id],
        "front_labels": [_group_label(mol_h, a1, n) for n in front],
        "back_labels": [_group_label(mol_h, a2, n) for n in back],
        "ref_front": _group_label(mol_h, a1, ref_front),
        "ref_back": _group_label(mol_h, a2, ref_back),
        "frames": frames,
        "stationary": _name_stationary_points([f["relative"] for f in frames], [f["theta"] for f in frames], both_heavy),
        "units": "kcal/mol (MMFF94)",
    }
    if Chem.MolToSmiles(mol) == "CCCC" and set((a_id, b_id)) == set(
            [id_of[i] for i in range(mol.GetNumAtoms()) if mol.GetAtomWithIdx(i).GetDegree() == 2]):
        result["textbook"] = BUTANE_TEXTBOOK
    return result
