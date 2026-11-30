import pytest
from rdkit import Chem

from app.analysis import analyze_graph


def graph_from_smiles(smiles):
    """Turn a SMILES into the same {atoms, bonds} JSON the editor sends."""
    mol = Chem.MolFromSmiles(smiles)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    atoms = [{"id": a.GetIdx() + 1, "element": a.GetSymbol(), "charge": a.GetFormalCharge()}
             for a in mol.GetAtoms()]
    bonds = [{"a": b.GetBeginAtomIdx() + 1, "b": b.GetEndAtomIdx() + 1, "order": int(b.GetBondTypeAsDouble())}
             for b in mol.GetBonds()]
    return {"atoms": atoms, "bonds": bonds}


def analyze(smiles):
    return analyze_graph(graph_from_smiles(smiles))


def group_names(smiles):
    return {g["name"] for g in analyze(smiles)["functional_groups"]}


# ---- formula and mass (textbook values) ----

def test_ethanol_formula_and_mass():
    result = analyze("CCO")
    assert result["formula"] == "C2H6O"
    assert result["molar_mass"] == pytest.approx(46.069, abs=0.01)


def test_acetic_acid_mass():
    assert analyze("CC(=O)O")["molar_mass"] == pytest.approx(60.052, abs=0.01)


# ---- degrees of unsaturation ----

@pytest.mark.parametrize("smiles, expected", [
    ("CCCC", 0),            # C4H10, alkane
    ("CCO", 0),
    ("C1CCCCC1", 1),        # ring
    ("C1=CCCCC1", 2),       # ring + C=C
    ("c1ccccc1", 4),        # benzene: ring + 3 pi bonds
    ("CC(=O)O", 1),         # C=O counts as one
    ("CC#N", 2),            # triple bond counts as two
    ("CCBr", 0),            # halogens count like hydrogens
])
def test_degrees_of_unsaturation(smiles, expected):
    assert analyze(smiles)["degrees_of_unsaturation"] == expected


def test_degrees_of_unsaturation_not_defined_for_ions():
    assert analyze("C[N+](C)(C)C")["degrees_of_unsaturation"] is None


# ---- functional groups ----

@pytest.mark.parametrize("smiles, expected", [
    ("CCO", {"Alcohol"}),
    ("COC", {"Ether"}),
    ("CC=O", {"Aldehyde"}),
    ("CC(C)=O", {"Ketone"}),
    ("CC(=O)O", {"Carboxylic acid"}),
    ("CC(=O)[O-]", {"Carboxylate"}),
    ("CC(=O)OC", {"Ester"}),            # not also an ether or a ketone
    ("CC(N)=O", {"Amide"}),             # not also an amine
    ("CC(=O)Cl", {"Acyl halide"}),      # not also an alkyl halide
    ("CCN", {"Amine"}),
    ("C[N+](=O)[O-]", {"Nitro"}),       # not also an amine
    ("CC#N", {"Nitrile"}),
    ("CC#C", {"Alkyne"}),
    ("C=CC", {"Alkene"}),
    ("CCBr", {"Alkyl halide"}),
    ("CS", {"Thiol"}),
    ("CSC", {"Thioether"}),
    ("Oc1ccccc1", {"Phenol", "Aromatic ring"}),
    ("Nc1ccccc1", {"Amine", "Aromatic ring"}),
    ("Brc1ccccc1", {"Aryl halide", "Aromatic ring"}),
    ("CCCC", set()),
])
def test_functional_groups(smiles, expected):
    assert group_names(smiles) == expected


def test_group_reports_the_editor_atom_ids():
    # Ethanol is drawn C(1)-C(2)-O(3); the alcohol is atoms 2 and 3.
    groups = analyze("CCO")["functional_groups"]
    assert groups[0]["atoms"] == [2, 3]


# ---- hybridization ----

def test_hybridization():
    hybridization = {a["element"] + str(a["id"]): a["hybridization"] for a in analyze("C=CC#C")["atoms"]}
    assert hybridization == {"C1": "sp2", "C2": "sp2", "C3": "sp", "C4": "sp"}


def test_amide_nitrogen_is_sp2():
    nitrogen = [a for a in analyze("CC(N)=O")["atoms"] if a["element"] == "N"][0]
    assert nitrogen["hybridization"] == "sp2"   # lone pair delocalised into the C=O


# ---- stereocenters ----

@pytest.mark.parametrize("smiles, expected", [("CCCC", 0), ("CCC(C)O", 1), ("CC(Br)C(Br)C", 2)])
def test_possible_stereocenters(smiles, expected):
    assert analyze(smiles)["stereocenters"] == expected


def test_hybridization_follows_delocalised_lone_pairs():
    # In an acid the O-H oxygen's lone pair is delocalised into the C=O, so it is counted sp2.
    # In an alcohol there is nothing to delocalise into, so it stays sp3.
    acid_oh = [a for a in analyze("CC(=O)O")["atoms"] if a["element"] == "O" and a["hydrogens"] == 1][0]
    alcohol_oh = [a for a in analyze("CCO")["atoms"] if a["element"] == "O"][0]
    assert acid_oh["hybridization"] == "sp2"
    assert alcohol_oh["hybridization"] == "sp3"


# ---- groups added after the audit ----

@pytest.mark.parametrize("smiles, expected", [
    ("C=CO", {"Alkene", "Enol"}),
    ("CS(C)=O", {"Sulfoxide"}),
    ("C[N+](C)(C)C", {"Ammonium"}),
    ("CC(=O)OC(C)=O", {"Anhydride"}),        # no longer mislabelled as an ester
    ("O=C=O", set()),
])
def test_groups_found_by_the_audit(smiles, expected):
    assert group_names(smiles) == expected


# ---- hybridization: electron count vs delocalised lone pairs ----

def test_electron_count_hybridization_and_delocalisation_flag():
    amide_n = [a for a in analyze("CC(N)=O")["atoms"] if a["element"] == "N"][0]
    assert amide_n["by_electron_count"] == "sp3" and amide_n["hybridization"] == "sp2" and amide_n["delocalised"]
    amine_n = [a for a in analyze("CCN")["atoms"] if a["element"] == "N"][0]
    assert amine_n["by_electron_count"] == "sp3" and amine_n["hybridization"] == "sp3" and not amine_n["delocalised"]
    carbonyl_o = [a for a in analyze("CC=O")["atoms"] if a["element"] == "O"][0]
    assert carbonyl_o["by_electron_count"] == "sp2" and not carbonyl_o["delocalised"]


# ---- which lenses apply (the dock switches them on and off automatically) ----

def test_lenses_available_for_butane():
    lenses = analyze("CCCC")["lenses"]
    assert lenses["resonance"] == 0 and lenses["stereoisomers"] == 0 and lenses["polarity"] == 0
    assert len(lenses["conformations"]) == 3


def test_lenses_available_for_acetate_and_butanol():
    acetate = analyze("CC(=O)[O-]")["lenses"]
    assert acetate["resonance"] == 2 and acetate["stereoisomers"] == 0
    butanol = analyze("CCC(C)O")["lenses"]
    assert butanol["stereoisomers"] == 2 and butanol["resonance"] == 0
