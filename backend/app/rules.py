"""Chemistry rules shared by the analysis modules.

The same valence rules live in frontend/js/model.js (the editor enforces them while drawing);
keep the two in step.
"""

# Valence electrons (used to count lone pairs and octets).
VALENCE_ELECTRONS = {"H": 1, "B": 3, "C": 4, "N": 5, "O": 6, "F": 7, "Si": 4, "P": 5, "S": 6, "Cl": 7, "Br": 7, "I": 7}

# Bonds a neutral atom can have, smallest to largest (S and P can expand their octet).
BASE_VALENCES = {
    "H": [1], "B": [3], "C": [4], "N": [3], "O": [2], "F": [1],
    "Si": [4], "P": [3, 5], "S": [2, 4, 6], "Cl": [1], "Br": [1], "I": [1],
}

# Pauling electronegativities.
ELECTRONEGATIVITY = {
    "H": 2.20, "B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44, "F": 3.98,
    "Si": 1.90, "P": 2.19, "S": 2.58, "Cl": 3.16, "Br": 2.96, "I": 2.66,
}


def allowed_valences(element, charge):
    """Bond counts (including hydrogens) an atom of this element and charge can have."""
    if element in ("C", "Si"):
        return [4 - abs(charge)]
    if element == "H":
        return [max(0, 1 - abs(charge))]
    if element == "B":
        return [3 - charge]
    if charge == 0:
        return BASE_VALENCES[element]
    return [max(0, BASE_VALENCES[element][0] + charge)]
