from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from app.chem import graph_to_mol
from app.conformers import rotatable_bonds
from app.reactions import find_sites
from app.rules import ELECTRONEGATIVITY
from app.resonance import analyze_resonance
from app.stereo import enumerate_stereoisomers

# (name, SMARTS pattern, one-line textbook definition)
FUNCTIONAL_GROUPS = [
    ("Alkene", "[CX3;!a]=[CX3;!a]", "A carbon-carbon double bond."),
    ("Alkyne", "[CX2]#[CX2]", "A carbon-carbon triple bond."),
    ("Alcohol", "[CX4][OX2H]", "An -OH group on an sp3 carbon."),
    ("Phenol", "[c][OX2H]", "An -OH group on an aromatic ring."),
    ("Enol", "[CX3]=[CX3][OX2H]", "An -OH group on a carbon that is part of a C=C double bond."),
    ("Ether", "[OX2D2]([#6;!$(C=[O,N,S])])[#6;!$(C=[O,N,S])]",
     "An oxygen bonded to two carbons, neither of them a carbonyl carbon."),
    ("Aldehyde", "[CX3H1](=O)[#6]", "A C=O whose carbon has one hydrogen and one carbon substituent."),
    ("Ketone", "[#6][CX3](=O)[#6]", "A C=O whose carbon is bonded to two other carbons."),
    ("Carboxylic acid", "[CX3](=O)[OX2H1]", "A carbonyl carbon bonded to an -OH group."),
    ("Carboxylate", "[CX3](=O)[OX1-]", "The deprotonated form of a carboxylic acid."),
    ("Ester", "[CX3](=O)[OX2][#6;!$([CX3]=O)]", "A carbonyl carbon bonded to an -OR group."),
    ("Anhydride", "[CX3](=O)[OX2][CX3](=O)", "Two carbonyl carbons sharing one oxygen."),
    ("Amide", "[CX3](=O)[NX3]", "A carbonyl carbon bonded to a nitrogen."),
    ("Acyl halide", "[CX3](=O)[F,Cl,Br,I]", "A carbonyl carbon bonded to a halogen."),
    ("Amine", "[NX3;+0;!$(N-C=[O,S,N]);!$(N=*)]", "A neutral nitrogen with three single bonds and no carbonyl on it."),
    ("Nitrile", "[NX1]#[CX2]", "A carbon-nitrogen triple bond (-C#N)."),
    ("Nitro", "[N+](=O)[O-]", "A nitrogen bonded to two oxygens (-NO2)."),
    ("Alkyl halide", "[CX4][F,Cl,Br,I]", "A halogen on an sp3 carbon."),
    ("Aryl halide", "[c][F,Cl,Br,I]", "A halogen on an aromatic ring."),
    ("Thiol", "[CX4][SX2H]", "An -SH group on an sp3 carbon."),
    ("Thioether", "[SX2D2]([#6])[#6]", "A sulfur bonded to two carbons."),
    ("Sulfoxide", "[#16X3](~[OX1])([#6])[#6]", "A sulfur bonded to two carbons and one oxygen (S=O)."),
    ("Ammonium", "[NX4+]", "A positively charged nitrogen with four bonds."),
]

_COMPILED = [(name, Chem.MolFromSmarts(smarts), definition) for name, smarts, definition in FUNCTIONAL_GROUPS]

# Elements the degrees-of-unsaturation formula is defined for.
_DOU_ELEMENTS = {"C", "H", "N", "O", "S", "F", "Cl", "Br", "I"}
_HALOGENS = {"F", "Cl", "Br", "I"}


def degrees_of_unsaturation(mol):
    """(2C + 2 + N - H - X) / 2, for neutral molecules made of C, H, N, O, S and halogens.

    Each ring and each pi bond counts as 1 (a triple bond counts as 2).
    Returns None when the formula doesn't apply.
    """
    if Chem.GetFormalCharge(mol) != 0:
        return None
    counts = {"C": 0, "N": 0, "H": 0, "X": 0}
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol()
        if symbol not in _DOU_ELEMENTS:
            return None
        if atom.GetNumRadicalElectrons():
            return None
        counts["H"] += atom.GetTotalNumHs()
        if symbol in ("C", "N", "H"):
            counts[symbol] += 1
        elif symbol in _HALOGENS:
            counts["X"] += 1
    # (H atoms drawn explicitly are counted by the symbol branch above, the rest by GetTotalNumHs.)
    total = 2 * counts["C"] + 2 + counts["N"] - counts["H"] - counts["X"]
    if total % 2:
        return None
    return total // 2


def find_functional_groups(mol, id_of):
    groups = []
    for name, pattern, definition in _COMPILED:
        matches = mol.GetSubstructMatches(pattern)
        if matches:
            groups.append({
                "name": name,
                "definition": definition,
                "count": len(matches),
                "atoms": sorted({id_of[i] for match in matches for i in match}),
            })

    ring_info = mol.GetRingInfo()
    aromatic_rings = [ring for ring in ring_info.AtomRings()
                      if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring)]
    if aromatic_rings:
        groups.append({
            "name": "Aromatic ring",
            "definition": "A ring with a cyclic, planar, fully conjugated pi system (RDKit's aromaticity model).",
            "count": len(aromatic_rings),
            "atoms": sorted({id_of[i] for ring in aromatic_rings for i in ring}),
        })
    return groups


_VSEPR_HYBRIDIZATION = {2: "sp", 3: "sp2", 4: "sp3", 5: "sp3d", 6: "sp3d2"}


def _vsepr_hybridization(atom):
    """Hybridization from the electron count alone: sigma bonds + lone pairs."""
    if atom.GetAtomicNum() == 1:
        return "s"
    neighbours = atom.GetDegree() + atom.GetTotalNumHs()
    bonds = sum(b.GetBondTypeAsDouble() for b in atom.GetBonds()) + atom.GetTotalNumHs()
    valence_electrons = Chem.GetPeriodicTable().GetNOuterElecs(atom.GetAtomicNum())
    lone_pairs = max(0, int((valence_electrons - atom.GetFormalCharge() - bonds) // 2))
    return _VSEPR_HYBRIDIZATION.get(neighbours + lone_pairs, "sp3")


def analyze_graph(graph):
    """Facts about the drawn molecule. Raises ValueError if the drawing is invalid."""
    mol, id_of = graph_to_mol(graph)

    atoms = []
    for atom in mol.GetAtoms():
        rdkit_hybridization = str(atom.GetHybridization()).lower()
        counted = _vsepr_hybridization(atom)
        atoms.append({
            "id": id_of[atom.GetIdx()],
            "element": atom.GetSymbol(),
            "hybridization": rdkit_hybridization,       # takes delocalised lone pairs into account
            "by_electron_count": counted,                # sigma bonds + lone pairs only
            "delocalised": rdkit_hybridization == "sp2" and counted == "sp3",
            "hydrogens": atom.GetTotalNumHs(),
        })

    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    stereo_drawn = [{"atom": id_of[i], "code": code} for i, code in centers]
    resonance_count = analyze_resonance(graph)["count"]
    stereo = enumerate_stereoisomers(graph, draw=False)
    bonds = rotatable_bonds(graph)
    polar_bonds = sum(
        1 for b in mol.GetBonds()
        if abs(ELECTRONEGATIVITY[b.GetBeginAtom().GetSymbol()] - ELECTRONEGATIVITY[b.GetEndAtom().GetSymbol()]) >= 0.4)

    return {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "molar_mass": round(Descriptors.MolWt(mol), 3),
        "smiles": Chem.MolToSmiles(mol),
        "net_charge": Chem.GetFormalCharge(mol),
        "degrees_of_unsaturation": degrees_of_unsaturation(mol),
        "atoms": atoms,
        "functional_groups": find_functional_groups(mol, id_of),
        "stereocenters": len(centers),
        "stereo_drawn": stereo_drawn,        # [{"atom": id, "code": "R" | "S" | "?"}]
        "lenses": {
            "resonance": resonance_count if resonance_count > 1 else 0,
            "stereoisomers": stereo["count"] if stereo["isomers"] else 0,
            "conformations": bonds,
            "polarity": polar_bonds,
            "reactions": len(find_sites(mol, id_of)),      # carbons that carry a Cl, Br or I
        },
    }
