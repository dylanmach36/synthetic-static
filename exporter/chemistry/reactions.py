"""Reaction library.

Copied verbatim from the original Streamlit page (app_pages/Synthesis.py,
lines 123-745), including the commented-out work-in-progress reactions.
To add a reaction, add an entry to REACTIONS below.
"""
from rdkit.Chem import AllChem

from .data import GRIGNARD_GROUPS, SULFIDE_GROUPS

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

    "HBr Addition": {
        "type": "Alkene Addition",
        "reagent": "HBr",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>[C:1][C:2]Br"
        )]
    },

    "Hydration": {
        "type": "Alkene Addition",
        "reagent": "H3O+",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>[C:1][C:2](O)"
        )]
    },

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
        "type": "Alkene Addition",
        "reagent": "Br2",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>[C:1](Br)[C:2](Br)"
        )]
    },

    "Cl2 Addition": {
        "type": "Alkene Addition",
        "reagent": "Cl2",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>[C:1](Cl)[C:2](Cl)"
        )]
    },

    "I2 Addition": {
        "type": "Alkene Addition",
        "reagent": "I2",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]=[C:2]>>[C:1](I)[C:2](I)"
        )]
    },

    "Syn Dihydroxylation": {
        "type": "Alkene Addition",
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

    "Reduction of Nitrobenzene": {
        "type": "Reduction",
        "reagent": "Zn, HCl",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[c:1]1[c:2][c:3]([N+](=O)[O-])[c:4][c:5][c:6]1>>c1ccc(cc1)N"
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

    "Alkyne Hydrogenation": {
        "type": "Reduction",
        "reagent": "H2/Pd",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]#[C:2]>>[C:1][C:2]"
        )]
    },

    "Lindlar": {
        "type": "Reduction",
        "reagent": "H2/Lindlar",
        "exhaustive": "yes",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[C:1]#[C:2]>>[C:1]=[C:2]"
        )]
    },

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

    "Nitration": {
        "type": "EAS",
        "reagent": "HNO3/H2SO4",
        "exhaustive": "no",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[cH1:1]1[cH1:2][cH1:3][cH1:4][cH1:5][cH1:6]1>>[c:1]1[c:2][c:3]([N+](=O)[O-])[c:4][c:5][c:6]1"
        )]
    },

    "Aromatic Bromination": {
        "type": "EAS",
        "reagent": "Br2/FeBr3",
        "exhaustive": "no",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[cH1:1]1[cH1:2][cH1:3][cH1:4][cH1:5][cH1:6]1>>[c:1]1([Br])[cH1:2][cH1:3][cH1:4][cH1:5][cH1:6]1"
        )]
    },

    "Aromatic Chlorination": {
        "type": "EAS",
        "reagent": "Cl2/AlCl3",
        "exhaustive": "no",
        "forbidden": [],
        "selectivity": "none",
        "rxn": [AllChem.ReactionFromSmarts(
            "[cH1:1]1[cH1:2][cH1:3][cH1:4][cH1:5][cH1:6]1>>[c:1]1([Cl])[cH1:2][cH1:3][cH1:4][cH1:5][cH1:6]1"
        )]
    },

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
