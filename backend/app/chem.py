from rdkit import Chem
from rdkit.Chem import AllChem

BOND_TYPES = {
    1: Chem.BondType.SINGLE,
    2: Chem.BondType.DOUBLE,
    3: Chem.BondType.TRIPLE,
}


def _embed_to_molblock(mol):
    """Add hydrogens, generate 3D coordinates, return a mol block (or None on failure)."""
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=42) == -1:
        return None
    return Chem.MolToMolBlock(mol)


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
