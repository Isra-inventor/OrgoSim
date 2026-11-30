"""SN1 / SN2 / E1 / E2 for alkyl halides.

A rule-based predictor in the style of the usual textbook flow chart (no machine learning):
  substrate class (methyl, primary, secondary, tertiary) + nucleophile / base strength + solvent + heat
  -> which mechanisms operate, which is major, which products form, with the reasons written out.

For each pathway we also build the mechanism as a list of steps. Each step is a pair of states of one
"scene" (the substrate plus the reagent) and the curved arrows that turn one into the other, so the
browser can animate it with the same renderer as the resonance lens.
"""
import math

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdDepictor, rdMolDescriptors
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

from app.chem import graph_to_mol
from app.stereo import render_molecule

LEAVING_GROUPS = ("Cl", "Br", "I")
UNIT = 33.3   # pixels per RDKit bond-length unit when laying out reagents

# ---------------------------------------------------------------------------------------------
# Reagents. nuc / base: "strong" or "weak". bulky: a very hindered base (it can't reach carbon).
# `attack` is the index of the atom in the SMILES that attacks (as a nucleophile) or removes H (as a base).
# ---------------------------------------------------------------------------------------------
REAGENTS = [
    {"id": "naoh", "label": "NaOH / KOH (hydroxide)", "smiles": "[OH-]", "attack": 0, "nuc": "strong", "base": "strong", "bulky": False, "solvent": "protic"},
    {"id": "naome", "label": "NaOCH3 (methoxide)", "smiles": "C[O-]", "attack": 1, "nuc": "strong", "base": "strong", "bulky": False, "solvent": "protic"},
    {"id": "naoet", "label": "NaOCH2CH3 (ethoxide)", "smiles": "CC[O-]", "attack": 2, "nuc": "strong", "base": "strong", "bulky": False, "solvent": "protic"},
    {"id": "kotbu", "label": "KOC(CH3)3 (tert-butoxide)", "smiles": "CC(C)(C)[O-]", "attack": 4, "nuc": "weak", "base": "strong", "bulky": True, "solvent": "protic"},
    {"id": "nacn", "label": "NaCN (cyanide)", "smiles": "[C-]#N", "attack": 0, "nuc": "strong", "base": "weak", "bulky": False, "solvent": "aprotic"},
    {"id": "nan3", "label": "NaN3 (azide)", "smiles": "[N-]=[N+]=[N-]", "attack": 0, "nuc": "strong", "base": "weak", "bulky": False, "solvent": "aprotic"},
    {"id": "nai", "label": "NaI (iodide)", "smiles": "[I-]", "attack": 0, "nuc": "strong", "base": "weak", "bulky": False, "solvent": "aprotic"},
    {"id": "nash", "label": "NaSH (hydrosulfide)", "smiles": "[SH-]", "attack": 0, "nuc": "strong", "base": "weak", "bulky": False, "solvent": "aprotic"},
    {"id": "h2o", "label": "H2O (water)", "smiles": "O", "attack": 0, "nuc": "weak", "base": "weak", "bulky": False, "solvent": "protic"},
    {"id": "meoh", "label": "CH3OH (methanol)", "smiles": "CO", "attack": 1, "nuc": "weak", "base": "weak", "bulky": False, "solvent": "protic"},
    {"id": "etoh", "label": "CH3CH2OH (ethanol)", "smiles": "CCO", "attack": 2, "nuc": "weak", "base": "weak", "bulky": False, "solvent": "protic"},
]
REAGENT_BY_ID = dict((r["id"], r) for r in REAGENTS)

SOLVENTS = [
    {"id": "protic", "label": "Polar protic (water, alcohols)"},
    {"id": "aprotic", "label": "Polar aprotic (DMSO, acetone, DMF)"},
]


def reagent_options():
    return {"reagents": [dict((k, r[k]) for k in ("id", "label", "nuc", "base", "bulky", "solvent")) for r in REAGENTS],
            "solvents": SOLVENTS}


# ---------------------------------------------------------------------------------------------
# Finding the reacting carbon
# ---------------------------------------------------------------------------------------------

def _carbon_neighbours(atom):
    return [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 6]


def _is_sp3_carbon(atom):
    return atom.GetAtomicNum() == 6 and not atom.GetIsAromatic() and all(
        b.GetBondType() == Chem.BondType.SINGLE for b in atom.GetBonds())


def find_sites(mol, id_of):
    """Every carbon that carries a halogen leaving group, with what we need to know about it."""
    sites = []
    for halogen in mol.GetAtoms():
        if halogen.GetSymbol() not in LEAVING_GROUPS or halogen.GetDegree() != 1 or halogen.GetFormalCharge() != 0:
            continue
        carbon = halogen.GetNeighbors()[0]
        if carbon.GetAtomicNum() != 6:
            continue
        site = {"carbon": carbon.GetIdx(), "lg": halogen.GetIdx(), "halogen": halogen.GetSymbol(),
                "carbon_id": id_of[carbon.GetIdx()], "lg_id": id_of[halogen.GetIdx()]}
        if not _is_sp3_carbon(carbon):
            site["kind"] = "sp2"
            sites.append(site)
            continue
        carbons = _carbon_neighbours(carbon)
        site["kind"] = ["methyl", "primary", "secondary", "tertiary"][min(len(carbons), 3)]
        site["allylic"] = any(
            not n.GetIsAromatic() and any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtomIdx(n.GetIdx()) != carbon.GetIdx()
                                          for b in n.GetBonds()) for n in carbons)
        site["benzylic"] = any(n.GetIsAromatic() for n in carbons)
        betas = [n for n in carbons if _is_sp3_carbon(n) and n.GetTotalNumHs() > 0]
        site["betas"] = [n.GetIdx() for n in betas]
        # neopentyl: a primary carbon whose neighbour carbon has no hydrogens and three more carbons
        site["neopentyl"] = site["kind"] == "primary" and all(
            len(_carbon_neighbours(n)) == 4 or (len(_carbon_neighbours(n)) == 3 and n.GetTotalNumHs() == 0) for n in carbons)
        sites.append(site)
    return sites


# ---------------------------------------------------------------------------------------------
# The decision rules
# ---------------------------------------------------------------------------------------------

def _decide(site, reagent, solvent, heat):
    """Returns (pathways, notes, borderline). A pathway is {"mechanism", "role", "why"}."""
    kind = site["kind"]
    strong_base = reagent["base"] == "strong"
    strong_nuc = reagent["nuc"] == "strong"
    bulky = reagent["bulky"]
    weak = not strong_base and not strong_nuc
    ionizes = kind in ("secondary", "tertiary") or site["allylic"] or site["benzylic"]
    has_beta = bool(site["betas"])
    notes, paths, borderline = [], [], False

    notes.append("Substrate: %s alkyl halide (%s)%s." % (
        kind, site["halogen"], ", allylic" if site["allylic"] else ", benzylic" if site["benzylic"] else ""))
    if weak:
        notes.append("Reagent: a weak nucleophile and weak base (neutral molecule).")
    elif bulky:
        notes.append("Reagent: a strong but very bulky base. It can pull off a hydrogen on the edge of the molecule, but it cannot reach the carbon to act as a nucleophile.")
    elif strong_base:
        notes.append("Reagent: a strong nucleophile and a strong base.")
    else:
        notes.append("Reagent: a strong nucleophile but only a weak base.")
    notes.append("Solvent: polar %s%s." % (solvent, " (favors SN2 by leaving the nucleophile bare)" if solvent == "aprotic" and strong_nuc else
                                         " (stabilizes carbocations and anions, favors SN1/E1 with weak reagents)" if solvent == "protic" and weak else ""))
    notes.append("Heat: %s." % ("yes. Elimination makes more molecules (positive entropy change), so heat favors E over SN." if heat else "no (room temperature)."))

    def add(mechanism, role, *why):
        paths.append({"mechanism": mechanism, "role": role, "why": list(why)})

    sn2_blocked = "A tertiary carbon is too crowded for backside attack, so SN2 cannot happen."

    if kind == "methyl":
        if weak:
            add("SN2", "minor", "A methyl carbon cannot form a carbocation, so only SN2 is possible, and a weak nucleophile makes it very slow.")
        else:
            add("SN2", "major", "Methyl carbon: backside attack is easiest here, and there are no beta hydrogens for elimination.")
    elif kind == "primary":
        if weak:
            if ionizes:
                add("SN1", "major", "The allylic/benzylic carbocation is resonance stabilized, so ionization is possible with a weak nucleophile.")
                if has_beta:
                    add("E1", "minor", "Loss of a beta hydrogen competes (more with heat).")
            else:
                notes.append("No practical reaction: a primary carbocation is too unstable for SN1/E1, and a weak nucleophile is too slow for SN2.")
        elif bulky:
            if has_beta:
                add("E2", "major", "A bulky strong base removes the more accessible hydrogen: E2 wins, giving the less substituted (Hofmann) alkene.")
            else:
                add("SN2", "minor", "No beta hydrogens, so E2 is impossible; SN2 is the only path but the bulky base makes it very slow.")
        elif strong_base:
            if site["neopentyl"]:
                notes.append("Neopentyl-type carbon: the crowded neighbour blocks backside attack, so SN2 is extremely slow, and there are no beta hydrogens for E2. No practical reaction.")
            else:
                add("SN2", "major", "Primary carbon: backside attack is easy, so SN2 beats E2 even with a strong base.")
                if has_beta:
                    add("E2", "minor", "A strong base can also remove a beta hydrogen (more with heat or a branched substrate).")
        else:
            add("SN2", "major", "Strong nucleophile that is only a weak base on a primary carbon: clean SN2.")
    elif kind == "secondary":
        if weak:
            add("SN1", "minor" if heat else "major", "Weak nucleophile in a polar protic solvent: the secondary carbocation can form slowly, then the solvent attacks it.")
            if has_beta:
                add("E1", "major" if heat else "minor", "The same carbocation can lose a beta hydrogen; heat favors this elimination.")
        elif bulky:
            add("E2", "major", "Bulky strong base: E2 (Hofmann-selective); SN2 is blocked.")
        elif strong_base:
            if has_beta:
                add("E2", "major", "A strong base on a secondary carbon: E2 is faster than SN2.")
            add("SN2", "minor", "Backside attack on a secondary carbon is possible but slower; less with heat.")
        else:
            add("SN2", "major", "A good nucleophile that is a weak base on a secondary carbon: SN2%s." % (" (best in a polar aprotic solvent)" if solvent == "aprotic" else ""))
            if has_beta:
                add("E2", "minor", "A little E2 competes, more with heat.")
    else:  # tertiary
        if strong_base or bulky:
            if has_beta:
                add("E2", "major", "Tertiary carbon + strong base: E2 (SN2 is impossible).")
            else:
                notes.append("Tertiary carbon with no beta hydrogens: elimination is impossible, and SN2 is blocked.")
            notes.append(sn2_blocked)
        elif weak:
            add("SN1", "minor" if heat else "major", "Weak nucleophile, polar protic solvent: the tertiary carbocation forms easily (SN1), and the solvent attacks it.")
            if has_beta:
                add("E1", "major" if heat else "minor", "The same carbocation can lose a beta hydrogen; heat favors this elimination.")
            notes.append(sn2_blocked)
        else:
            borderline = True
            add("SN1", "major", "A tertiary carbon cannot do SN2. A strong nucleophile that is a weak base usually leads to SN1/E1 with this substrate.")
            if has_beta:
                add("E1", "minor", "E1 competes from the same carbocation.")
            notes.append(sn2_blocked)
            notes.append("Borderline case: textbooks differ here. Some predict E2 for a strong nucleophile on a tertiary halide.")
    return paths, notes, borderline


# ---------------------------------------------------------------------------------------------
# Building products with RDKit
# ---------------------------------------------------------------------------------------------

def _nucleophile_mol(reagent):
    return Chem.MolFromSmiles(reagent["smiles"])


def _final_charge(reagent):
    """Charge of the attacking atom once the product is neutral."""
    return 0


def _finish(rw):
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def _invert(tag):
    if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
        return Chem.ChiralType.CHI_TETRAHEDRAL_CCW
    if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
        return Chem.ChiralType.CHI_TETRAHEDRAL_CW
    return tag


def _attach_nucleophile(rw, reagent, onto_atom_idx=None, reuse_idx=None):
    """Add the nucleophile's atoms to rw. Either reuse an existing atom (the leaving group, so the bond keeps
    its place around the carbon) or add all atoms new and bond the attacking atom to `onto_atom_idx`."""
    nuc = _nucleophile_mol(reagent)
    mapping = {}
    for atom in nuc.GetAtoms():
        i = atom.GetIdx()
        if i == reagent["attack"] and reuse_idx is not None:
            target = rw.GetAtomWithIdx(reuse_idx)
            target.SetAtomicNum(atom.GetAtomicNum())
            target.SetFormalCharge(0)
            target.SetNumExplicitHs(0)
            target.SetNoImplicit(False)
            mapping[i] = reuse_idx
        else:
            new = Chem.Atom(atom.GetAtomicNum())
            new.SetFormalCharge(0 if i == reagent["attack"] else atom.GetFormalCharge())
            mapping[i] = rw.AddAtom(new)
    for bond in nuc.GetBonds():
        a, b = mapping[bond.GetBeginAtomIdx()], mapping[bond.GetEndAtomIdx()]
        if rw.GetBondBetweenAtoms(a, b) is None:
            rw.AddBond(a, b, bond.GetBondType())
    if reuse_idx is None:
        rw.AddBond(onto_atom_idx, mapping[reagent["attack"]], Chem.BondType.SINGLE)
    return mapping


def _substitute_in_place(mol, site, reagent, invert):
    """Nu takes the leaving group's place around the same carbon (inversion flips the chiral tag)."""
    rw = Chem.RWMol(mol)
    carbon = rw.GetAtomWithIdx(site["carbon"])
    _attach_nucleophile(rw, reagent, reuse_idx=site["lg"])
    if invert:
        carbon.SetChiralTag(_invert(carbon.GetChiralTag()))
    return _finish(rw)


def _remove_atom(rw, remove_idx, keep):
    """RemoveAtom shifts later indices down by one. Returns the new indices of `keep`."""
    rw.RemoveAtom(remove_idx)
    return dict((k, v - 1 if v > remove_idx else v) for k, v in keep.items())


def _cation_after_shift(rw, mol, site, shift):
    """Applies a 1,2 shift to rw (bonds only). Returns the index of the carbon that now carries the cation."""
    if shift is None:
        return site["carbon"]
    if shift["type"] == "alkyl":
        rw.RemoveBond(shift["beta"], shift["migrating"])
        rw.AddBond(site["carbon"], shift["migrating"], Chem.BondType.SINGLE)
    return shift["beta"]


def _substitute_moved(mol, site, reagent, shift):
    """Substitution on the rearranged carbocation: the leaving group is gone and Nu bonds to the new cation."""
    rw = Chem.RWMol(mol)
    cation = _cation_after_shift(rw, mol, site, shift)
    rw.GetAtomWithIdx(site["carbon"]).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    rw.GetAtomWithIdx(cation).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    _attach_nucleophile(rw, reagent, onto_atom_idx=cation)
    keep = _remove_atom(rw, site["lg"], {"c": cation})
    return _finish(rw)


def _eliminate(mol, site, shift, beta):
    """Loses the leaving group and a beta hydrogen: a C=C forms between the cation carbon and `beta`."""
    rw = Chem.RWMol(mol)
    cation = _cation_after_shift(rw, mol, site, shift)
    for idx in (site["carbon"], cation, beta):
        rw.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    bond = rw.GetBondBetweenAtoms(cation, beta)
    bond.SetBondType(Chem.BondType.DOUBLE)
    _remove_atom(rw, site["lg"], {})
    return _finish(rw)


def _substitution_degree(mol):
    """For each C=C, how many carbons are attached to its two ends (more = more substituted = Zaitsev)."""
    best = 0
    for bond in mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE and bond.GetBeginAtom().GetAtomicNum() == 6 and bond.GetEndAtom().GetAtomicNum() == 6:
            count = 0
            for end, other in ((bond.GetBeginAtom(), bond.GetEndAtom()), (bond.GetEndAtom(), bond.GetBeginAtom())):
                count += len([n for n in _carbon_neighbours(end) if n.GetIdx() != other.GetIdx()])
            best = max(best, count)
    return best


def _expand_stereo(mol):
    """E and Z (or both enantiomers) for a product that has unspecified stereo elements."""
    elements = Chem.FindPotentialStereo(mol)
    if not [e for e in elements if e.specified == Chem.StereoSpecified.Unspecified]:
        return [mol]
    options = StereoEnumerationOptions(onlyUnassigned=True, unique=True, maxIsomers=4)
    return list(EnumerateStereoisomers(mol, options=options))


def _shift_options(mol, site):
    """The 1,2-shifts that would turn the carbocation into a more stable one."""
    carbon = mol.GetAtomWithIdx(site["carbon"])
    here = len(_carbon_neighbours(carbon))
    options = []
    for beta in _carbon_neighbours(carbon):
        if not _is_sp3_carbon(beta):
            continue
        there = len(_carbon_neighbours(beta))
        if there <= here:
            continue
        if beta.GetTotalNumHs() > 0:
            options.append({"type": "hydride", "beta": beta.GetIdx()})
        else:
            migrating = [n for n in _carbon_neighbours(beta) if n.GetIdx() != carbon.GetIdx()]
            # a methyl group migrates in preference to anything bigger
            migrating.sort(key=lambda n: (n.GetDegree(), n.GetIdx()))
            if migrating:
                options.append({"type": "alkyl", "beta": beta.GetIdx(), "migrating": migrating[0].GetIdx()})
    return options[:1]


# ---------------------------------------------------------------------------------------------
# Describing products
# ---------------------------------------------------------------------------------------------

def _describe(mol, role, label, note=None):
    result = render_molecule(mol)
    result.update({"role": role, "label": label, "formula": rdMolDescriptors.CalcMolFormula(mol), "note": note})
    return result


def _product_name(mol):
    from app.analysis import find_functional_groups
    ids = dict((i, i) for i in range(mol.GetNumAtoms()))
    names = [g["name"] for g in find_functional_groups(mol, ids) if g["name"] != "Aromatic ring"]
    return ", ".join(names) if names else "product"


def _substitution_products(mol, site, reagent, mechanism):
    """Substitution products: SN2 inverts a drawn stereocentre; SN1 gives both configurations (racemic)."""
    carbon = mol.GetAtomWithIdx(site["carbon"])
    drawn_stereo = carbon.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
    items = []
    if mechanism == "SN2":
        product = _substitute_in_place(mol, site, reagent, invert=True)
        note = "Inversion of configuration (Walden inversion): the nucleophile attacks from the side opposite the leaving group." \
            if drawn_stereo else None
        if not drawn_stereo and Chem.FindPotentialStereo(product):
            note = "Draw a wedge or dash on the carbon in the substrate to see the inversion."
        items.append((Chem.MolToSmiles(product), _describe(product, "major", _product_name(product), note), None))
        return _dedupe(items)

    # SN1: the carbocation is planar, so the nucleophile can attack either face
    shifts = _shift_options(mol, site)
    plain = _substitute_in_place(mol, site, reagent, invert=False)
    plain.GetAtomWithIdx(site["carbon"]).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    variants = []
    for p in _expand_stereo(_clean_copy(plain, site["carbon"])):
        variants.append(p)
    role_plain = "minor" if shifts else "major"
    for p in variants:
        note = "Both faces of the planar carbocation are attacked, so a new stereocentre forms as a racemic mixture (R and S)." \
            if len(variants) > 1 else None
        items.append((Chem.MolToSmiles(p), _describe(p, role_plain, _product_name(p), note), None))
    if shifts:
        moved = _substitute_moved(mol, site, reagent, shifts[0])
        for p in _expand_stereo(moved):
            note = "Formed after a %s shift gave a more stable carbocation." % ("hydride" if shifts[0]["type"] == "hydride" else "methyl")
            items.append((Chem.MolToSmiles(p), _describe(p, "major", _product_name(p), note), shifts[0]))
    return _dedupe(items)


def _clean_copy(mol, carbon_idx):
    copy = Chem.Mol(mol)
    copy.GetAtomWithIdx(carbon_idx).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    return copy


def _elimination_products(mol, site, bulky, mechanism):
    """Alkenes: Zaitsev (most substituted) is major, unless a bulky base gives Hofmann (E2 only). E beats Z."""
    shifts = _shift_options(mol, site) if mechanism == "E1" else []
    sources = [(None, "")]
    if shifts:
        sources = [(shifts[0], "rearranged"), (None, "")]
    items = []
    candidates = []
    for shift, _tag in sources:
        if shift is None:
            betas = site["betas"]
        else:
            beta_atom = mol.GetAtomWithIdx(shift["beta"])
            betas = [n.GetIdx() for n in _carbon_neighbours(beta_atom)
                     if _is_sp3_carbon(n) and (n.GetTotalNumHs() > 0 or n.GetIdx() == site["carbon"])]
            if shift["type"] == "alkyl":
                betas = [b for b in betas if b != shift["migrating"]]
        for beta in betas:
            try:
                alkene = _eliminate(mol, site, shift, beta)
            except Exception:
                continue
            candidates.append((shift, beta, alkene))
    if not candidates:
        return items
    degrees = [_substitution_degree(a) for _, _, a in candidates]
    for (shift, beta, alkene), degree in zip(candidates, degrees):
        peers = [d for (s, _, _), d in zip(candidates, degrees) if (s is None) == (shift is None)]
        if bulky:
            top = degree == min(peers)
            kind = "Hofmann (less substituted) alkene" if top else "Zaitsev (more substituted) alkene"
        else:
            top = degree == max(peers)
            kind = "Zaitsev (more substituted) alkene" if top else "Hofmann (less substituted) alkene"
        if len(set(peers)) == 1:
            kind = "alkene"
        role = "major" if top else "minor"
        if shifts and shift is None:
            role = "minor"        # products of the rearranged cation dominate
        for variant in _expand_stereo(alkene):
            label = kind
            note = "Formed after a %s shift." % ("hydride" if shift["type"] == "hydride" else "methyl") if shift else None
            vrole = role
            rdCIPLabeler.AssignCIPLabels(variant)
            codes = [b.GetProp("_CIPCode") for b in variant.GetBonds() if b.HasProp("_CIPCode")]
            if codes:
                label += " (%s)" % codes[0]
                if codes[0] == "Z":
                    vrole = "minor"
                    note = (note + " " if note else "") + "The Z (cis) alkene is less stable than E (trans), so it is the minor stereoisomer."
                elif role == "major":
                    note = (note + " " if note else "") + "The E (trans) alkene is more stable, so it is the major stereoisomer."
            items.append((Chem.MolToSmiles(variant), _describe(variant, vrole, label, note), (shift, beta)))
    return _dedupe(items)


def _dedupe(items):
    """Drop repeated products (same SMILES). Each item is (smiles, description, source)."""
    seen, out = set(), []
    for key, item, source in items:
        if key not in seen:
            seen.add(key)
            out.append((item, source))
    return out


# ---------------------------------------------------------------------------------------------
# Mechanism scenes: the substrate plus the reagent as atoms with positions, charges and bond orders.
# A snapshot is one state; a step is (state before, state after, curved arrows between them).
# ---------------------------------------------------------------------------------------------

def _key(a, b):
    return (a, b) if a < b else (b, a)


def _unit(v):
    length = math.hypot(v[0], v[1]) or 1.0
    return (v[0] / length, v[1] / length)


class _Scene(object):
    def __init__(self, graph):
        self.element, self.charge, self.pos, self.first_pos = {}, {}, {}, {}
        self.order, self.wedges = {}, {}
        for atom in graph["atoms"]:
            i = atom["id"]
            self.element[i] = atom["element"]
            self.charge[i] = atom.get("charge", 0)
            self.pos[i] = (float(atom.get("x", 0)), float(atom.get("y", 0)))
            self.first_pos[i] = self.pos[i]
        for bond in graph["bonds"]:
            k = _key(bond["a"], bond["b"])
            self.order[k] = bond.get("order", 1)
            if bond.get("wedge") and bond.get("wedge_from") in k:
                self.wedges[k] = {"wedge": bond["wedge"], "wedge_from": bond["wedge_from"]}
        self.visible = set(self.element)
        self.next_id = max(self.element) + 1000
        self.snaps = []

    def add_atom(self, element, x, y, charge=0):
        i = self.next_id
        self.next_id += 1
        self.element[i], self.charge[i], self.pos[i], self.first_pos[i] = element, charge, (x, y), (x, y)
        self.visible.add(i)
        return i

    def set_order(self, a, b, order):
        self.order[_key(a, b)] = order

    def bonded(self, i):
        return [b if a == i else a for (a, b), o in self.order.items() if o > 0 and i in (a, b)]

    def free_direction(self, i):
        x, y = self.pos[i]
        taken = [math.atan2(self.pos[j][1] - y, self.pos[j][0] - x) for j in self.bonded(i)]
        best, best_score = 0.0, -1.0
        for deg in range(0, 360, 15):
            a = math.radians(deg)
            score = min([abs((a - t + math.pi) % (2 * math.pi) - math.pi) for t in taken]) if taken else 1.0
            if score > best_score:
                best, best_score = a, score
        return (math.cos(best), math.sin(best))

    def toward(self, a, b):
        return _unit((self.pos[b][0] - self.pos[a][0], self.pos[b][1] - self.pos[a][1]))

    def move(self, i, point):
        self.pos[i] = point

    def snapshot(self):
        first = not self.snaps
        self.snaps.append({"charge": dict(self.charge), "order": dict(self.order), "pos": dict(self.pos),
                           "visible": set(self.visible), "wedges": dict(self.wedges) if first else {}})
        return len(self.snaps) - 1

    def place_reagent(self, reagent, point, away):
        """Add the reagent's atoms with its attacking atom at `point` and the rest of it extending along `away`."""
        mol = Chem.MolFromSmiles(reagent["smiles"])
        rdDepictor.Compute2DCoords(mol)
        conf = mol.GetConformer()
        a0 = conf.GetAtomPosition(reagent["attack"])
        rel = dict((a.GetIdx(), ((conf.GetAtomPosition(a.GetIdx()).x - a0.x) * UNIT, -(conf.GetAtomPosition(a.GetIdx()).y - a0.y) * UNIT))
                   for a in mol.GetAtoms())
        others = [i for i in rel if i != reagent["attack"]]
        rotation = 0.0
        if others:
            cx = sum(rel[i][0] for i in others) / len(others)
            cy = sum(rel[i][1] for i in others) / len(others)
            rotation = math.atan2(away[1], away[0]) - math.atan2(cy, cx)
        mapping = {}
        for a in mol.GetAtoms():
            x, y = rel[a.GetIdx()]
            rx = x * math.cos(rotation) - y * math.sin(rotation)
            ry = x * math.sin(rotation) + y * math.cos(rotation)
            mapping[a.GetIdx()] = self.add_atom(a.GetSymbol(), point[0] + rx, point[1] + ry, a.GetFormalCharge())
        for b in mol.GetBonds():
            self.set_order(mapping[b.GetBeginAtomIdx()], mapping[b.GetEndAtomIdx()], int(b.GetBondTypeAsDouble()))
        return mapping[reagent["attack"]]

    def explicit_hydrogen(self, carbon, distance=34):
        """Show one hydrogen of `carbon` as its own atom (so an arrow can point at it)."""
        u = self.free_direction(carbon)
        h = self.add_atom("H", self.pos[carbon][0] + u[0] * distance, self.pos[carbon][1] + u[1] * distance)
        self.set_order(carbon, h, 1)
        return h, u

    def export(self, steps):
        atoms = [{"id": i, "element": self.element[i], "x": self.first_pos[i][0], "y": self.first_pos[i][1]} for i in sorted(self.element)]
        keys = sorted(set(self.order))
        states = []
        for s in self.snaps:
            vis = s["visible"]
            bonds = []
            for (a, b) in keys:
                if a in vis and b in vis:
                    item = {"a": a, "b": b, "order": s["order"].get((a, b), 0)}
                    if (a, b) in s["wedges"]:
                        item.update(s["wedges"][(a, b)])
                    bonds.append(item)
            states.append({"atoms": [{"id": i, "charge": s["charge"][i]} for i in sorted(vis)], "bonds": bonds,
                           "positions": dict((str(i), [round(s["pos"][i][0], 1), round(s["pos"][i][1], 1)]) for i in sorted(vis))})
        return {"atoms": atoms, "states": states, "steps": steps}


def _lp(i):
    return {"type": "lone_pair", "atom": i}


def _bond(a, b):
    return {"type": "bond", "a": a, "b": b}


def _attacker_charge_after(scene, atom_id):
    scene.charge[atom_id] += 1


def _step(title, text, a, b, arrows):
    return {"title": title, "text": text, "from": a, "to": b, "arrows": arrows}


def _deprotonate(scene, steps, oxonium, reagent):
    """A solvent molecule removes the extra proton from an oxonium ion (the O of the attacked nucleophile)."""
    h, u = scene.explicit_hydrogen(oxonium, 34)
    base = scene.place_reagent(reagent, (scene.pos[h][0] + u[0] * 42, scene.pos[h][1] + u[1] * 42), u)
    scene.set_order(base, h, 0)
    before = scene.snapshot()
    scene.set_order(base, h, 1)
    scene.set_order(oxonium, h, 0)
    scene.charge[oxonium] -= 1
    scene.charge[base] += 1
    scene.move(h, (scene.pos[base][0] - u[0] * 30, scene.pos[base][1] - u[1] * 30))
    after = scene.snapshot()
    steps.append(_step("Deprotonation",
                       "A second solvent molecule removes the extra proton from the positively charged oxygen, giving the neutral product.",
                       before, after, [{"from": _lp(base), "to": _bond(base, h)}, {"from": _bond(oxonium, h), "to": _lp(oxonium)}]))


def _take_beta_hydrogen(scene, steps, cation_or_c, beta, reagent, lg=None, concerted=False):
    """The base removes a hydrogen from `beta`; the C-H electrons become the C=C bond."""
    h, u = scene.explicit_hydrogen(beta, 34)
    base = scene.place_reagent(reagent, (scene.pos[h][0] + u[0] * 42, scene.pos[h][1] + u[1] * 42), u)
    scene.set_order(base, h, 0)
    before = scene.snapshot()
    scene.set_order(base, h, 1)
    scene.set_order(beta, h, 0)
    scene.set_order(cation_or_c, beta, 2)
    scene.charge[base] += 1
    arrows = [{"from": _lp(base), "to": _bond(base, h)}, {"from": _bond(beta, h), "to": _bond(cation_or_c, beta)}]
    scene.move(h, (scene.pos[base][0] - u[0] * 30, scene.pos[base][1] - u[1] * 30))
    if concerted:
        c = cation_or_c
        scene.set_order(c, lg, 0)
        scene.charge[lg] = -1
        away = scene.toward(c, lg)
        scene.move(lg, (scene.pos[lg][0] + away[0] * 50, scene.pos[lg][1] + away[1] * 50))
        arrows.append({"from": _bond(c, lg), "to": _lp(lg)})
    else:
        scene.charge[cation_or_c] -= 1
    after = scene.snapshot()
    return before, after, arrows


def _mechanism(graph, id_of, site, reagent, mechanism, source):
    """Build the animated mechanism for `mechanism` (SN2, SN1, E2 or E1). `source` is the shift / beta used."""
    s = _Scene(graph)
    c, lg = site["carbon_id"], site["lg_id"]
    steps = []
    neutral_nucleophile = reagent["nuc"] == "weak" and reagent["base"] == "weak"
    x = site["halogen"]

    if mechanism == "SN2":
        d = s.toward(c, lg)
        back = (-d[0], -d[1])
        nu = s.place_reagent(reagent, (s.pos[c][0] + back[0] * 62, s.pos[c][1] + back[1] * 62), back)
        s.set_order(nu, c, 0)
        before = s.snapshot()
        s.set_order(nu, c, 1)
        s.set_order(c, lg, 0)
        s.charge[nu] += 1
        s.charge[lg] = -1
        s.move(lg, (s.pos[lg][0] + d[0] * 52, s.pos[lg][1] + d[1] * 52))
        after = s.snapshot()
        steps.append(_step("One concerted step",
                           "The nucleophile attacks the carbon from the side opposite the leaving group while the C–%s bond breaks, all at once. "
                           "Rate = k[RX][Nu], so the step is bimolecular. The carbon turns inside out like an umbrella (inversion of configuration)." % x,
                           before, after, [{"from": _lp(nu), "to": _bond(nu, c)}, {"from": _bond(c, lg), "to": _lp(lg)}]))
        if neutral_nucleophile:
            _deprotonate(s, steps, nu, reagent)
        return s.export(steps), "SN2"

    if mechanism == "E2":
        shift, beta_index = source
        beta = id_of[beta_index]
        before, after, arrows = _take_beta_hydrogen(s, steps, c, beta, reagent, lg=lg, concerted=True)
        steps.append(_step("One concerted step",
                           "The base removes a beta hydrogen, the C–H electrons form the C=C pi bond, and the leaving group departs, all at once. "
                           "The H and the leaving group must be anti-periplanar. Rate = k[RX][base], so the step is bimolecular.",
                           before, after, arrows))
        return s.export(steps), "E2"

    # SN1 and E1 start the same way: the leaving group departs
    before = s.snapshot()
    d = s.toward(c, lg)
    s.set_order(c, lg, 0)
    s.charge[c] += 1
    s.charge[lg] = -1
    s.move(lg, (s.pos[lg][0] + d[0] * 56, s.pos[lg][1] + d[1] * 56))
    shift = source[0] if mechanism == "E1" else source
    cation = c
    shift_atoms = None
    if shift:
        beta_id = id_of[shift["beta"]]
        if shift["type"] == "hydride":
            h, u = s.explicit_hydrogen(beta_id, 34)
            shift_atoms = (beta_id, h)
        else:
            shift_atoms = (beta_id, id_of[shift["migrating"]])
    after = s.snapshot()
    steps.append(_step("The leaving group leaves",
                       "The C–%s bond breaks and the halogen takes both electrons, leaving as %s⁻. This slow step makes a planar carbocation and is "
                       "rate-determining: rate = k[RX], so the step is unimolecular." % (x, x),
                       before, after, [{"from": _bond(c, lg), "to": _lp(lg)}]))

    if shift:
        beta_id, mover = shift_atoms
        before = s.snapshot()
        s.set_order(beta_id, mover, 0)
        s.set_order(c, mover, 1)
        s.charge[c] -= 1
        s.charge[beta_id] += 1
        free = s.free_direction(c)
        s.move(mover, (s.pos[c][0] + free[0] * 36, s.pos[c][1] + free[1] * 36))
        after = s.snapshot()
        what = "a hydrogen (with its bonding pair)" if shift["type"] == "hydride" else "a methyl group (with its bonding pair)"
        steps.append(_step("Carbocation rearrangement",
                           "%s moves to the positive carbon (a 1,2-%s shift). A more stable, more substituted carbocation forms, so this step is fast and favorable." %
                           (what[0].upper() + what[1:], "hydride" if shift["type"] == "hydride" else "methyl"),
                           before, after, [{"from": _bond(beta_id, mover), "to": _bond(c, mover)}]))
        cation = beta_id

    if mechanism == "SN1":
        free = s.free_direction(cation)
        nu = s.place_reagent(reagent, (s.pos[cation][0] + free[0] * 62, s.pos[cation][1] + free[1] * 62), free)
        s.set_order(nu, cation, 0)
        before = s.snapshot()
        s.set_order(nu, cation, 1)
        s.charge[cation] -= 1
        s.charge[nu] += 1
        after = s.snapshot()
        steps.append(_step("The nucleophile attacks",
                           "The nucleophile attacks the empty p orbital of the carbocation. It can approach either face of the planar carbon, "
                           "which is why a new stereocenter forms as a racemic mixture.",
                           before, after, [{"from": _lp(nu), "to": _bond(nu, cation)}]))
        if neutral_nucleophile:
            _deprotonate(s, steps, nu, reagent)
        return s.export(steps), "SN1"

    # E1: a base removes a hydrogen next to the cation
    _shift, beta_index = source
    beta = id_of[beta_index]
    before, after, arrows = _take_beta_hydrogen(s, steps, cation, beta, reagent)
    steps.append(_step("Deprotonation",
                       "A base (the solvent) removes a hydrogen from a carbon next to the carbocation. The C–H electrons form the C=C pi bond. "
                       "The more substituted alkene (Zaitsev) is usually the major product.",
                       before, after, arrows))
    return s.export(steps), "E1"


# ---------------------------------------------------------------------------------------------
# Presentation details per mechanism
# ---------------------------------------------------------------------------------------------

MECHANISM_INFO = {
    "SN2": {"title": "SN2: bimolecular substitution", "rate": "rate = k[RX][Nu⁻]",
            "stereo": "Inversion of configuration at the carbon (backside attack).",
            "energy": [("Reactants", 2, False), ("Transition state", 8, True), ("Products", 1, False)]},
    "SN1": {"title": "SN1: unimolecular substitution", "rate": "rate = k[RX]",
            "stereo": "Racemization: the planar carbocation is attacked from either face (often a small excess of inversion, because the leaving group briefly shields one face).",
            "energy": [("Reactants", 2, False), ("TS 1 (slow)", 9, True), ("Carbocation", 5, False), ("TS 2", 6.5, True), ("Products", 1, False)]},
    "E2": {"title": "E2: bimolecular elimination", "rate": "rate = k[RX][base]",
           "stereo": "The beta hydrogen and the leaving group must be anti-periplanar. The more substituted alkene (Zaitsev) wins unless the base is bulky (Hofmann).",
           "energy": [("Reactants", 2, False), ("Transition state", 8, True), ("Products", 1, False)]},
    "E1": {"title": "E1: unimolecular elimination", "rate": "rate = k[RX]",
           "stereo": "No geometric requirement. The more substituted alkene (Zaitsev) is major, and carbocation rearrangements can occur.",
           "energy": [("Reactants", 2, False), ("TS 1 (slow)", 9, True), ("Carbocation", 5, False), ("TS 2", 6.5, True), ("Products", 1, False)]},
}


def _energy_profile(mechanism, rearranged):
    stages = list(MECHANISM_INFO[mechanism]["energy"])
    if rearranged:
        stages = stages[:3] + [("TS (shift)", 6.5, True), ("More stable carbocation", 3.5, False)] + stages[3:]
    return [{"label": l, "y": y, "ts": ts} for l, y, ts in stages]


ROLE_ORDER = {"major": 0, "minor": 1}


def predict_reaction(graph, reagent_id, solvent=None, heat=False, site_carbon=None):
    """Predict SN1 / SN2 / E1 / E2 for the drawn alkyl halide under the given conditions."""
    if reagent_id not in REAGENT_BY_ID:
        raise ValueError("Unknown reagent.")
    reagent = REAGENT_BY_ID[reagent_id]
    solvent = solvent if solvent in ("protic", "aprotic") else reagent["solvent"]
    mol, id_of = graph_to_mol(graph)
    sites = find_sites(mol, id_of)
    options = [{"carbon_id": s["carbon_id"], "halogen": s["halogen"], "kind": s["kind"]} for s in sites]
    if not sites:
        return {"available": False, "sites": [], "message":
                "No alkyl halide found. This version handles substitution and elimination of C–Cl, C–Br and C–I bonds on an sp3 carbon."}
    site = [s for s in sites if s["carbon_id"] == site_carbon][0] if site_carbon in [s["carbon_id"] for s in sites] else sites[0]
    if site["kind"] == "sp2":
        return {"available": False, "sites": options, "message":
                "This halogen sits on an sp2 (vinyl or aryl) carbon. SN1, SN2, E1 and E2 do not occur readily there, because the carbocation would be unstable and backside attack is blocked."}

    decisions, notes, borderline = _decide(site, reagent, solvent, heat)
    pathways = []
    for decision in decisions:
        mechanism = decision["mechanism"]
        if mechanism in ("SN1", "SN2"):
            made = _substitution_products(mol, site, reagent, mechanism)
        else:
            made = _elimination_products(mol, site, reagent["bulky"], mechanism)
        if not made:
            continue
        made.sort(key=lambda item: ROLE_ORDER.get(item[0]["role"], 2))
        major_source = made[0][1]
        if mechanism == "SN2":
            source = None
        elif mechanism == "SN1":
            source = major_source
        else:
            source = major_source if major_source else (None, site["betas"][0])
        mechanism_data, _ = _mechanism(graph, id_of, site, reagent, mechanism, source)
        rearranged = bool(source) and mechanism in ("SN1",) or (mechanism == "E1" and source and source[0] is not None)
        info = MECHANISM_INFO[mechanism]
        leaving = "%s⁻" % site["halogen"]
        pathways.append({
            "mechanism": mechanism, "role": decision["role"], "title": info["title"], "rate_law": info["rate"],
            "stereo": info["stereo"], "why": decision["why"],
            "products": [item for item, _ in made],
            "byproducts": [leaving + " (leaving group)"] + (["the protonated base / solvent"] if mechanism in ("E1", "E2") else []),
            "mechanism_data": mechanism_data, "energy": _energy_profile(mechanism, rearranged),
        })
    pathways.sort(key=lambda p: ROLE_ORDER.get(p["role"], 2))

    if pathways:
        majors = [p["mechanism"] for p in pathways if p["role"] == "major"]
        summary = "Major pathway: %s. %s" % (" + ".join(majors), "Minor: %s." % ", ".join(p["mechanism"] for p in pathways if p["role"] != "major")
                                            if any(p["role"] != "major" for p in pathways) else "")
    else:
        summary = "No practical reaction under these conditions."
    return {"available": True, "site": {"carbon_id": site["carbon_id"], "halogen": site["halogen"], "kind": site["kind"]},
            "sites": options, "reagent": dict((k, reagent[k]) for k in ("id", "label")), "solvent": solvent, "heat": bool(heat),
            "summary": summary.strip(), "decision": notes, "borderline": borderline, "pathways": pathways}
