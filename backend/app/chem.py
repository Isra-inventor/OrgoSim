from rdkit import Chem
from rdkit.Chem import AllChem

BOND_TYPES = {
    1: Chem.BondType.SINGLE,
    2: Chem.BondType.DOUBLE,
    3: Chem.BondType.TRIPLE,
}


def _embed(mol):
    """Add hydrogens and generate 3D coordinates. Returns the new molecule, or None on failure."""
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=42) == -1:
        return None
    return mol


def _embed_to_molblock(mol):
    """Add hydrogens, generate 3D coordinates, return a mol block (or None on failure)."""
    embedded = _embed(mol)
    return None if embedded is None else Chem.MolToMolBlock(embedded)


# ---- schematic p orbitals ----

def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(a):
    length = _dot(a, a) ** 0.5 or 1.0
    return (a[0] / length, a[1] / length, a[2] / length)


def p_orbital_data(mol_h):
    """Where the p orbitals point on every sp2 atom, and how well neighbouring ones line up.

    A p orbital is perpendicular to the plane of the atom's neighbours. Atoms with a single
    neighbour (the O of C=O) borrow the axis of that neighbour. These are schematic lobes, not
    electron densities.
    """
    conf = mol_h.GetConformer()

    def pos(i):
        p = conf.GetAtomPosition(i)
        return (p.x, p.y, p.z)

    sp2 = [a.GetIdx() for a in mol_h.GetAtoms()
           if a.GetAtomicNum() > 1 and a.GetHybridization() == Chem.HybridizationType.SP2]
    axes = {}
    for i in sp2:
        neighbours = [n.GetIdx() for n in mol_h.GetAtomWithIdx(i).GetNeighbors()]
        if len(neighbours) >= 2:
            v1 = _sub(pos(neighbours[0]), pos(i))
            v2 = _sub(pos(neighbours[1]), pos(i))
            axes[i] = _unit(_cross(v1, v2))
    for i in sp2:
        if i not in axes:
            neighbours = [n.GetIdx() for n in mol_h.GetAtomWithIdx(i).GetNeighbors()]
            if len(neighbours) == 1 and neighbours[0] in axes:
                axes[i] = axes[neighbours[0]]

    # Point neighbouring axes the same way so adjacent lobes get matching colours (same phase).
    seen = set()
    for start in axes:
        if start in seen:
            continue
        seen.add(start)
        stack = [start]
        while stack:
            i = stack.pop()
            for n in mol_h.GetAtomWithIdx(i).GetNeighbors():
                j = n.GetIdx()
                if j in axes and j not in seen:
                    if _dot(axes[i], axes[j]) < 0:
                        axes[j] = tuple(-c for c in axes[j])
                    seen.add(j)
                    stack.append(j)

    orbitals = [{"atom": i, "center": [round(c, 3) for c in pos(i)], "axis": [round(c, 4) for c in axes[i]]}
                for i in sorted(axes)]
    links = []
    for bond in mol_h.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in axes and j in axes:
            links.append({"a": i, "b": j, "alignment": round(abs(_dot(axes[i], axes[j])), 3),
                          "order": bond.GetBondTypeAsDouble()})
    return orbitals, links


def smiles_to_molblock(smiles):
    """Return a 3D molecule as a mol block string, or None if it can't be built."""
    mol = Chem.MolFromSmiles(smiles)
    # An empty string parses into a valid molecule with zero atoms, so check for that too.
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    return _embed_to_molblock(mol)


def graph_to_mol(graph):
    """Build a validated RDKit molecule (no 3D yet) from the editor's drawing.

    graph = {"atoms": [{"id", "element", "charge"}, ...],
             "bonds": [{"a", "b", "order"}, ...]}

    Returns (mol, id_of) where id_of maps RDKit atom index -> editor atom id.
    Raises ValueError with a readable message if the drawing is invalid.
    """
    atoms = graph.get("atoms", [])
    bonds = graph.get("bonds", [])
    if not atoms:
        raise ValueError("The drawing is empty.")

    periodic_table = Chem.GetPeriodicTable()
    rw = Chem.RWMol()
    index_of = {}  # editor atom id -> RDKit atom index (they are not the same thing)
    id_of = {}     # the reverse, used to report errors in the editor's own ids

    for atom in atoms:
        atom_id = atom["id"]
        if atom_id in index_of:
            raise ValueError("Two atoms share the id %s." % atom_id)
        element = atom["element"]
        try:
            periodic_table.GetAtomicNumber(element)
        except (RuntimeError, ValueError):
            raise ValueError("Unknown element: %r." % element)
        rdkit_atom = Chem.Atom(element)
        rdkit_atom.SetFormalCharge(atom.get("charge", 0))
        index = rw.AddAtom(rdkit_atom)
        index_of[atom_id] = index
        id_of[index] = atom_id

    seen_pairs = set()
    for bond in bonds:
        a, b, order = bond["a"], bond["b"], bond.get("order", 1)
        if a not in index_of or b not in index_of:
            raise ValueError("A bond refers to an atom that does not exist (%s-%s)." % (a, b))
        if a == b:
            raise ValueError("Atom %s cannot be bonded to itself." % a)
        if order not in BOND_TYPES:
            raise ValueError("Bond order must be 1, 2 or 3, not %r." % order)
        pair = frozenset((a, b))
        if pair in seen_pairs:
            raise ValueError("Atoms %s and %s are bonded twice." % (a, b))
        seen_pairs.add(pair)
        rw.AddBond(index_of[a], index_of[b], BOND_TYPES[order])

    mol = rw.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Chem.AtomValenceException as error:
        cause = getattr(error, "cause", None)
        index = cause.GetAtomIdx() if cause is not None else None
        if index in id_of:
            symbol = mol.GetAtomWithIdx(index).GetSymbol()
            raise ValueError("Atom %s (%s) has too many bonds for its charge." % (id_of[index], symbol))
        raise ValueError("An atom has too many bonds for its charge.")
    except Chem.MolSanitizeException as error:
        raise ValueError("That structure is not chemically valid: %s" % error)

    return mol, id_of


def graph_to_molblock(graph):
    """Build a 3D mol block from the editor's drawing (see graph_to_mol for the format)."""
    mol, _ = graph_to_mol(graph)
    molblock = _embed_to_molblock(mol)
    if molblock is None:
        raise ValueError("Could not build 3D coordinates for this structure.")
    return molblock


def graph_to_3d(graph):
    """The 3D structure plus the schematic p-orbital geometry, for the 3D view."""
    mol, _ = graph_to_mol(graph)
    embedded = _embed(mol)
    if embedded is None:
        raise ValueError("Could not build 3D coordinates for this structure.")
    orbitals, links = p_orbital_data(embedded)
    return {"molblock": Chem.MolToMolBlock(embedded), "p_orbitals": orbitals, "p_links": links}
