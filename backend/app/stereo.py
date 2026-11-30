"""Stereoisomers of a drawn molecule: enumeration, R/S and E/Z labels, mirror-image relationships,
and 2D wedge drawings (as SVG) so the browser doesn't need to know any chemistry."""
import re

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

from app.chem import graph_to_mol

MAX_ISOMERS = 24


def _mirror_smiles(mol):
    """Canonical SMILES of the mirror image (every tetrahedral centre inverted)."""
    mirror = Chem.Mol(mol)
    for atom in mirror.GetAtoms():
        tag = atom.GetChiralTag()
        if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        elif tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    return Chem.MolToSmiles(mirror)


def _draw_svg(mol):
    drawer = rdMolDraw2D.MolDraw2DSVG(280, 210)
    options = drawer.drawOptions()
    options.addStereoAnnotation = True
    options.bondLineWidth = 2
    options.padding = 0.12
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", svg)
    svg = re.sub(r"<rect[^>]*style='opacity:1\.0;fill:#FFFFFF[^>]*/>", "", svg)   # transparent background
    return svg


def render_molecule(mol):
    """A wedge drawing (SVG) of a molecule with CIP labels, plus its SMILES."""
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    rdDepictor.Compute2DCoords(m)
    return {"svg": _draw_svg(m), "smiles": Chem.MolToSmiles(m)}


def enumerate_stereoisomers(graph, draw=True):
    mol, id_of = graph_to_mol(graph)
    elements = Chem.FindPotentialStereo(mol)
    centers = [e for e in elements if e.type == Chem.StereoType.Atom_Tetrahedral]
    double_bonds = [e for e in elements if e.type == Chem.StereoType.Bond_Double]
    if not elements:
        return {"count": 1, "centers": 0, "double_bonds": 0, "isomers": [], "truncated": False}

    options = StereoEnumerationOptions(onlyUnassigned=False, unique=True, maxIsomers=MAX_ISOMERS + 1)
    found = list(EnumerateStereoisomers(mol, options=options))
    truncated = len(found) > MAX_ISOMERS
    found = found[:MAX_ISOMERS]

    smiles = [Chem.MolToSmiles(m) for m in found]
    drawn = Chem.MolToSmiles(mol)   # the configuration the wedges describe (if every centre is specified)
    isomers = []
    for position, m in enumerate(found):
        rdCIPLabeler.AssignCIPLabels(m)
        if draw:
            rdDepictor.Compute2DCoords(m)
        codes = []
        for atom in m.GetAtoms():
            if atom.HasProp("_CIPCode"):
                codes.append({"atom": id_of[atom.GetIdx()], "code": atom.GetProp("_CIPCode")})
        for bond in m.GetBonds():
            if bond.HasProp("_CIPCode"):
                codes.append({"bond": [id_of[bond.GetBeginAtomIdx()], id_of[bond.GetEndAtomIdx()]],
                              "code": bond.GetProp("_CIPCode")})
        codes.sort(key=lambda c: c.get("atom", c.get("bond", [0])[0]))

        mirror = _mirror_smiles(m)
        has_centers = any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in m.GetAtoms())
        achiral = mirror == smiles[position]
        partner = None
        if not achiral:
            for other, s in enumerate(smiles):
                if s == mirror:
                    partner = other
        isomers.append({
            "index": position,
            "label": ",".join(c["code"] for c in codes),
            "codes": codes,
            "svg": _draw_svg(m) if draw else "",
            "meso": bool(achiral and has_centers and len(centers) >= 2),
            "achiral": bool(achiral),
            "enantiomer": partner,
            "smiles": smiles[position],
            "as_drawn": smiles[position] == drawn,
        })
    return {"count": len(isomers), "centers": len(centers), "double_bonds": len(double_bonds),
            "isomers": isomers, "truncated": truncated}
