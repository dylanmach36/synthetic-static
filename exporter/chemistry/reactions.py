"""Reaction library.

Copied from the original Streamlit page (app_pages/Synthesis.py), including the
commented-out work-in-progress reactions, with these changes: the benzene-only EAS entries
were replaced by chemistry/eas.py, nitro reduction now keeps ring substituents, and the alkene/alkyne
entries (which had no regiochemistry) were replaced by chemistry/alkenes.py.
To add a reaction, add an entry to REACTIONS below.
"""
from rdkit.Chem import AllChem

from .data import GRIGNARD_GROUPS, SULFIDE_GROUPS
from .alkenes import build_alkene_alkyne_reactions
from .alpha import build_alpha_reactions
from .carbonyl import build_carbonyl_reactions
from .eas import build_eas_reactions

def make_grignard_reactions(group_smiles):

    return [
        # aldehyde
        AllChem.ReactionFromSmarts(
            f"[CH:1]=O>>{group_smiles}[CH:1]O"
        ),

        # ketone
        AllChem.ReactionFromSmarts(
            f"[CH:1](=O)[#6:2]>>[C:1]([#6:2])(O){group_smiles}"
        ),

        # ketone (fully substituted)
        AllChem.ReactionFromSmarts(
            f"[CX3:1](=O)([#6:2])[#6:3]>>"
            f"[C:1]([#6:2])([#6:3])(O){group_smiles}"
        ),

        # carboxylic acid
        AllChem.ReactionFromSmarts(
            f"[C:1](=O)O>>[C:1](O)({group_smiles}){group_smiles}"
        ),

        # acyl halide
        AllChem.ReactionFromSmarts(
            f"[C:1](=O)[F,Cl,Br,I]>>"
            f"[C:1](O)({group_smiles}){group_smiles}"
        )
    ]

def make_sulfide_reactions(group_smiles):
    return [AllChem.ReactionFromSmarts(f"[C;X4:1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]>>[C:1]S{group_smiles}")]

REACTIONS = {

    # ==================================================
    # ALKYL HALIDE CREATION
    # ==================================================

    "PBr3": {
        "type": "Substitution",
        "reagent": "PBr3",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1][OH:2]>>[C:1]Br"
        )]
    },

    "SOCl2": {
        "type": "Substitution",
        "reagent": "SOCl2",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1][OH:2]>>[C:1]Cl"
        )]
    },

    # ==================================================
    # SN2
    # ==================================================

    "SN2 with NaOH": {
        "type": "Substitution",
        "reagent": "NaOH",
        "exhaustive": "yes",
        "forbidden": ["[F,Cl,Br,I][#6]-[#6][F,Cl,Br,I]", "[C;X4;H0;$(C([#6])([#6])[#6]):1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]"],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C;X4;H2,H3:1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]>>[C:1]O"
        )]
    },

    "SN2 with CN": {
        "type": "Substitution",
        "reagent": "NaCN",
        "exhaustive": "yes",
        "forbidden": ["[C;X4;H0;$(C([#6])([#6])[#6]):1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]"],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C;X4:1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]>>[C:1]C#N"
        )]
    },

    "SN2 with N3": {
        "type": "Substitution",
        "reagent": "NaN3",
        "exhaustive": "yes",
        "forbidden": ["[C;X4;H0;$(C([#6])([#6])[#6]):1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]"],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C;X4:1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]>>[C:1][N-]=[N+]=N"
        )]
    },

    "SN2 with NaCl": {
        "type": "Substitution",
        "reagent": "NaCl",
        "exhaustive": "yes",
        "forbidden": ["[C;X4;H0;$(C([#6])([#6])[#6]):1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]"],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C;X4:1]-[$([Br,I]),$([O]S(=O)(=O)[C,c])]>>[C:1]Cl"
        )]
    },

    "SN2 with KBr": {
        "type": "Substitution",
        "reagent": "KBr",
        "exhaustive": "yes",
        "forbidden": ["[C;X4;H0;$(C([#6])([#6])[#6]):1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]"],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C;X4:1]-[$([Cl,I]),$([O]S(=O)(=O)[C,c])]>>[C:1]Br"
        )]
    },

    "SN2 with KI": {
        "type": "Substitution",
        "reagent": "KI",
        "exhaustive": "yes",
        "forbidden": ["[C;X4;H0;$(C([#6])([#6])[#6]):1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]"],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C;X4:1]-[$([Cl,Br]),$([O]S(=O)(=O)[C,c])]>>[C:1]I"
        )]
    },

    "SN2 with NaSH": {
        "type": "Substitution",
        "reagent": "NaSH",
        "exhaustive": "yes",
        "forbidden": ["[C;X4;H0;$(C([#6])([#6])[#6]):1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]"],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C;X4:1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]>>[C:1]S"
        )]
    },

    # "SN2 with NaSEt": {
    #     "type": "Substitution",
    #     "reagent": "NaSEt",
    #     "exhaustive": "yes",
    #     "forbidden": ["[C;X4;H0;$(C([#6])([#6])[#6]):1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]"],
    #     "selectivity": "none",
    #     "rxn": [AllChem.ReactionFromSmarts(
    #         "[C;X4:1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]>>[C:1]SCC"
    #     )]
    # },

    # ==================================================
    # PROTECTION
    # ==================================================

    # "Protection with OTs": {
    #     "type": "substitution",
    #     "reagent": "TsCl, pyridine",
    #     "exhaustive": "yes",
    #     "forbidden": [],
    #     "selectivity": "none",
    #     "rxn": AllChem.ReactionFromSmarts(
    #         "[C:1]-[OH:2]>>[C:1]-[O:2]S(=O)(=O)c1ccc(C)cc1"
    #     )
    # },
    
    # ==================================================
    # ELIMINATION
    # ==================================================

    "E2 Bulky Base": {
        "type": "Elimination",
        "reagent": "KOtBu",
        "exhaustive": "no",
        "forbidden": ["[F,Cl,Br,I][#6]-[#6][F,Cl,Br,I]"],
        "selectivity": "hofmann",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C;H1,H2,H3:2]-[C:1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]>>[C:2]=[C:1]"
        )]
    },

    "E2 Non Bulky Base": {
        "type": "Elimination",
        "reagent": r"NaOH, \Delta",
        "exhaustive": "no",
        "forbidden": ["[F,Cl,Br,I][#6]-[#6][F,Cl,Br,I]"],
        "selectivity": "zaitsev",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C;H1,H2,H3:2]-[C;H0,H1:1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]>>[C:2]=[C:1]"
        )]
    },

    # ==================================================
    # ALKENE ADDITIONS
    # ==================================================

    "Hydrogenation": {
        "type": "Reduction",
        "reagent": "H2/Pd",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>[C:1][C:2]"
        )]
    },

    "Br2 Addition": {
        "type": "Alkenes",
        "reagent": "Br2",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>[C:1](Br)[C:2](Br)"
        )]
    },

    "Cl2 Addition": {
        "type": "Alkenes",
        "reagent": "Cl2",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>[C:1](Cl)[C:2](Cl)"
        )]
    },

    "I2 Addition": {
        "type": "Alkenes",
        "reagent": "I2",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>[C:1](I)[C:2](I)"
        )]
    },

    "Syn Dihydroxylation": {
        "type": "Alkenes",
        "reagent": "OsO4/NMO",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>O[C:1][C:2]O"
        )]
    },

    # ==================================================
    # OXIDATION
    # ==================================================

    "PCC": {
        "type": "Oxidation",
        "reagent": "PCC",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[CH2:1][OX2H1]>>[CH:1]=O"
        ),
        AllChem.ReactionFromSmarts(
            "[CH1:1]([OX2H1])>>[C:1]=O"
        )]
    },

    "Chromic Acid": {
        "type": "Oxidation",
        "reagent": "CrO3/H2SO4",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[CH2:1][OX2H1]>>[C:1](=O)O"
        ),
        AllChem.ReactionFromSmarts(
            "[CH:1]([OX2H1])>>[C:1](=O)"
        )]
    },

    # ==================================================
    # REDUCTION
    # ==================================================

    "NaBH4, Aldehyde": {
        "type": "Reduction",
        "reagent": "NaBH4",
        "exhaustive": "yes",
        "forbidden": ["[CX3](=O)[OX2H]", "[C:1](=O)[F,Cl,Br,I]"],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[CH:1]=O>>[CH2:1]O"
        ),
        AllChem.ReactionFromSmarts(
            "[C:2][C:1](=O)[C:3]>>[C:2][C:1](O)[C:3]"
        ),
        AllChem.ReactionFromSmarts(
            "[C:2][C:1](=O)[Cl,Br,I,F]>>[C:2][CH2:1]O"
        )]
        
    },

    "LiAlH4, Acid": {
        "type": "Reduction",
        "reagent": "LiAlH4",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1](=O)O>>[CH2:1]O"
        ),
        AllChem.ReactionFromSmarts(
            "[C:1](=O)O[C]>>[CH2:1]O"
        )]
    },

    "Reduction of Nitroarene": {
        "type": "Reduction",
        "reagent": "Zn, HCl",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[c:1]-[N+](=O)[O-]>>[c:1]-[NH2]"
        )]
    },

    # ==================================================
    # ETHER SYNTHESIS
    # ==================================================

    # "Williamson": {
    #     "type": "Ether Synthesis",
    #     "reagent": "RO-, RBr",
    #     "exhaustive": "yes",
    #     "forbidden": [],
    #     "selectivity": "none",
    #     "rxn": AllChem.ReactionFromSmarts(
    #         "[C:1]O.[C:2]Br>>[C:1]O[C:2]"
    #     )
    # },

    # ==================================================
    # ESTERIFICATION
    # ==================================================

    # "Fischer Esterification": {
    #     "type": "Esterification",
    #     "reagent": "ROH, H+",
    #     "exhaustive": "yes",
    #     "forbidden": [],
    #     "selectivity": "none",
    #     "rxn": AllChem.ReactionFromSmarts(
    #         "[C:1](=O)O.[O:2][C:3]>>[C:1](=O)O[C:3]"
    #     )
    # },

    # ==================================================
    # EPOXIDE CHEMISTRY
    # ==================================================

    "Epoxidation": {
        "type": "Epoxides",
        "reagent": "mCPBA",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>[C:1]1O[C:2]1"
        )]
    },

    "Epoxide Hydrolysis": {
        "type": "Epoxides",
        "reagent": "H3O+",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]1O[C:2]1>>[C:1](O)[C:2](O)"
        )]
    },

    # ==================================================
    # ALKYNE REACTIONS
    # ==================================================

    # ==================================================
    # GRIGNARDS
    # ==================================================
    # "MeMgBr": {
    #     "type": "Grignard",
    #     "reagent": "1. CH3MgBr \\ 2. H3O+",
    #     "exhaustive": "yes",
    #     "forbidden": ["[OX2H]", "[CX3](=O)[OX2H]", "[SX2H]", "[NX3;H1,H2]", "[CX2]#[CH]", "[C:1](=O)O[C]",
    #                   "C(=O)[F,Cl,Br,I]"],
    #     "selectivity": "none",
    #     "rxn": [AllChem.ReactionFromSmarts(
    #         "[CH:1]=O>>C[CH:1]O"
    #     ),
    #     AllChem.ReactionFromSmarts(
    #         "[CH:1](=O)[#6:2]>>[C:1]([#6:2])(O)C"
    #     ),
    #     AllChem.ReactionFromSmarts(
    #         "[CX3:1](=O)([#6:2])[#6:3]>>[C:1]([#6:2])([#6:3])(O)C"
    #     ),
    #     AllChem.ReactionFromSmarts(
    #         "[C:1](=O)O>>[C:1](O)(C)C"
    #     ),
    #     AllChem.ReactionFromSmarts(
    #         "[C:1](=O)[F,Cl,Br,I]>>[C:1](O)(C)C"
    #     )]
    # },

    # "PhMgBr": {
    #     "type": "Grignard",
    #     "reagent": "1. PhMgBr \\ 2. H3O+",
    #     "exhaustive": "yes",
    #     "forbidden": ["[OX2H]", "[CX3](=O)[OX2H]", "[SX2H]", "[NX3;H1,H2]", "[CX2]#[CH]", "[C:1](=O)O[C]",
    #                   "C(=O)[F,Cl,Br,I]"],
    #     "selectivity": "none",
    #     "rxn": [AllChem.ReactionFromSmarts(
    #         "[CH:1]=O>>c1ccccc1[CH:1]O"
    #     ),
    #     AllChem.ReactionFromSmarts(
    #         "[CH:1](=O)[#6:2]>>[C:1]([#6:2])(O)c1ccccc1"
    #     ),
    #     AllChem.ReactionFromSmarts(
    #         "[CX3:1](=O)([#6:2])[#6:3]>>[C:1]([#6:2])([#6:3])(O)c1ccccc1"
    #     ),
    #     AllChem.ReactionFromSmarts(
    #         "[C:1](=O)O>>[C:1](O)(c1ccccc1)c1ccccc1"
    #     ),
    #     AllChem.ReactionFromSmarts(
    #         "[C:1](=O)[F,Cl,Br,I]>>[C:1](O)(c1ccccc1)c1ccccc1"
    #     )]
    # },

    # ==================================================
    # AROMATIC
    # ==================================================

    "Arenediazonium Salt Preparation": {
        "type": "Sandmeyer",
        "reagent": "NaNO2, HCl",
        "exhaustive": "no",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[c:1]-[NH2]>>[c:1]-[N+]#N"
        )]
    },

    "Sandmeyer, H30+": {
        "type": "Sandmeyer",
        "reagent": "H3O+",
        "exhaustive": "no",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[c:1]-[N+:2]#[N:3]>>[c:1]O"
        )]
    },

    "Sandmeyer, CuCN": {
        "type": "Sandmeyer",
        "reagent": "CuCN",
        "exhaustive": "no",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[c:1]-[N+:2]#[N:3]>>[c:1]C#N"
        )]
    },

    "Sandmeyer, HBF4": {
        "type": "Sandmeyer",
        "reagent": "HBF4",
        "exhaustive": "no",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[c:1]-[N+:2]#[N:3]>>[c:1]F"
        )]
    },

    "Sandmeyer, KI": {
        "type": "Sandmeyer",
        "reagent": "KI",
        "exhaustive": "no",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[c:1]-[N+:2]#[N:3]>>[c:1]I"
        )]
    },

    "Sandmeyer, H3PO2": {
        "type": "Sandmeyer",
        "reagent": "H3PO2",
        "exhaustive": "no",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[c:1]-[N+:2]#[N:3]>>[c:1][H]"
        )]
    }
}

# Dynamic Grignards
for name, fragment in GRIGNARD_GROUPS.items():

    REACTIONS[name] = {
        "type": "Grignard",
        "reagent": rf"1. {name} \  2. H3O+",
        "exhaustive": "yes",
        "forbidden": [
            "[OX2H]",
            "[CX3](=O)[OX2H]",
            "[SX2H]",
            "[NX3;H1,H2]",
            "[CX2]#[CH]",
            "[C:1](=O)O[C]",
            "C(=O)[F,Cl,Br,I]"
        ],
        "selectivity": "none",
        "rxn": make_grignard_reactions(fragment)
    }

# Dynamic Thiols
for name, fragment in SULFIDE_GROUPS.items():

    REACTIONS[name] = {
        "type": "Substitution",
        "reagent": f"{name}",
        "exhaustive": "yes",
        "forbidden": ["[C;X4;H0;$(C([#6])([#6])[#6]):1]-[$([Cl,Br,I]),$([O]S(=O)(=O)[C,c])]"],
        "selectivity": "none",
        "rxn": make_sulfide_reactions(fragment)
    }

# Electrophilic aromatic substitution (directing groups, Friedel-Crafts rearrangements, ...)
REACTIONS.update(build_eas_reactions())

# Alkene and alkyne reactions with regiochemistry, rearrangements and cis/trans (chemistry/alkenes.py)
REACTIONS.update(build_alkene_alkyne_reactions())

# Alpha-carbon chemistry: enolates, aldol, Claisen, Michael (chemistry/alpha.py)
REACTIONS.update(build_alpha_reactions())

# Carbonyl chemistry: acyl substitution, Gilman reagents, nitriles, reductive amination, Wittig (chemistry/carbonyl.py)
REACTIONS.update(build_carbonyl_reactions())

# Guards added for the alkene/alkyne work (these reactions' products now feed each other):
#  * a halohydrin treated with base closes to an epoxide, so neither E2 nor hydroxide SN2 is offered on one;
#  * vinyl halides do not undergo E2 with these bases.
_HALOHYDRIN = "[CX4]([OX2H])[CX4][Cl,Br,I]"
_VINYL_HALIDE = "[CX3,CX2][Cl,Br,I]"
_ALPHA_HALO_CARBONYL = "[CX4]([Cl,Br,I])[CX3]=O"   # an alpha-halo carbonyl has its own elimination (pyridine, heat)
for _name, _reaction in REACTIONS.items():
    if _reaction["type"] == "Elimination":
        _reaction["forbidden"] = list(_reaction["forbidden"]) + [_HALOHYDRIN, _VINYL_HALIDE, _ALPHA_HALO_CARBONYL]
