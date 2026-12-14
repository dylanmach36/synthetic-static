"""Carbonyl chemistry (Orgo 2): acyl substitution, Gilman reagents, nitriles, aldehyde/ketone additions.

What the original table already had and this module does NOT repeat: acid -> acid chloride (SOCl2) and
LiAlH4 reduction of acids/esters. (The original Grignard and NaBH4 entries mention esters and acid chlorides in
their patterns, but their `forbidden` lists block those groups, so those patterns never fire; the double
Grignard addition is therefore added here.)

Two reaction classes
  Acyl Substitution       acid chlorides, anhydrides, acids, esters, amides, nitriles
  Aldehydes and Ketones   reductive amination, Wittig, cyanohydrin, acetals, Gilman 1,4-addition

RULES (textbook, simplified; please review as a chemist)
--------------------------------------------------------
Acyl donors      An acid chloride or an anhydride reacts with H2O (acid), an alcohol (ester) or an amine
                 (amide). Esters can be hydrolysed (acid or base) or exchanged (transesterification).
                 Amides hydrolyse to acids. Lactones and lactams are left alone (the ring would open).
Gilman reagents  R2CuLi stops at the ketone with an acid chloride (a Grignard adds twice, giving a tertiary
                 alcohol), and adds 1,4 to an enone, where a Grignard adds 1,2.
Reductions       LiAlH4 turns amides and nitriles into amines; DIBAL-H stops at the aldehyde with an ester;
                 LiAlH(OtBu)3 stops at the aldehyde with an acid chloride.
Nitriles         hydrolyse to acids, and a Grignard turns them into ketones.
Protecting group A ketone/aldehyde is only protected as a cyclic acetal when the molecule also has an
                 ester, amide or nitrile (the situation in which a protecting group is needed).
Scope            To keep the number of molecules manageable every reaction only acts on simple substrates
                 (C, H, O plus the functional group in question), as the textbook examples are written, and
                 Wittig, reductive amination, cyanohydrin and Gilman 1,4-addition only on molecules of at most
                 12 non-hydrogen atoms.
Not modelled     anhydride formation, imines/enamines as isolated products, Baeyer-Villiger, Hofmann/Curtius,
                 Corey-House coupling, hydrates, stereochemistry.
"""
from __future__ import annotations

from .alkenes import AnyOf, _entry, _smarts
from .data import GRIGNARD_GROUPS

ACYL = "Acyl Substitution"
ADDITION_SIZE_LIMIT = 12    # heavy atoms; applies to Wittig, reductive amination, cyanohydrin, Gilman 1,4
CARBONYL = "Aldehydes and Ketones"


class RequiresSubstructure:
    """Wraps a reaction so that it only applies to molecules that also contain `required` (a SMARTS)."""

    def __init__(self, reaction, required: str):
        from rdkit import Chem

        self.reaction = reaction
        self.required = Chem.MolFromSmarts(required)

    def RunReactants(self, reactants):
        if not reactants[0].HasSubstructMatch(self.required):
            return []
        return self.reaction.RunReactants(reactants)


class MaxHeavyAtoms:
    """Wraps a reaction so it only applies to molecules of at most `limit` non-hydrogen atoms
    (textbook examples are small; without this, every large molecule in the graph would qualify)."""

    def __init__(self, reaction, limit: int):
        self.reaction = reaction
        self.limit = limit

    def RunReactants(self, reactants):
        if reactants[0].GetNumHeavyAtoms() > self.limit:
            return []
        return self.reaction.RunReactants(reactants)


# ---------------------------------------------------------------------------
# reactant patterns (every atom we want to keep is mapped)
# ---------------------------------------------------------------------------
ACID_CHLORIDE = "[#6:2]-[CX3:1](=O)-[Cl]"
ANHYDRIDE = "[#6:2]-[CX3:1](=O)-[OX2]-[CX3](=O)-[#6:3]"
ACID = "[#6:2]-[CX3:1](=O)-[OX2H1]"
ESTER = "[#6:2]-[CX3:1](=O)-!@[OX2]-!@[CX4]"        # acyclic, so lactones are left alone
AMIDE = "[#6:2]-[CX3:1](=O)-!@[NX3]"                # acyclic, so lactams are left alone
NITRILE = "[#6:2]-[CX2:1]#[NX1]"
KETONE = "[#6:3]-[CX3:1](=O)-[#6:2]"
ALDEHYDE = "[CX3H1:1](=O)-[#6:2]"

# ---------------------------------------------------------------------------
# which molecules each reaction may act on (SMARTS that BLOCK the reaction)
# ---------------------------------------------------------------------------
_NOT_CHO = "[!#6;!#8]"                                   # any atom other than C or O
_NOT_CHO_OR_ACYL_CL = "[!#6;!#8;!$([Cl][CX3]=O)]"        # ... except the Cl of an acid chloride
_NOT_CHO_OR_AMIDE_N = "[!#6;!#8;!$([NX3][CX3]=O)]"
_NOT_CHO_OR_NITRILE_N = "[!#6;!#8;!$([NX1]#C)]"
_NOT_CHO_AMIDE_OR_NITRILE_N = "[!#6;!#8;!$([NX3][CX3]=O);!$([NX1]#C)]"
_ALCOHOL = "[OX2H][CX4]"
_ACIDIC_OR_ELECTROPHILIC = ["[OX2H]", "[NX3;H1,H2]", "[SX2H]", "[CX3]=O"]   # would eat a Grignard / hydride

ACYL_DONOR_BLOCKS = [_NOT_CHO_OR_ACYL_CL, _ALCOHOL, "[OX2H]"]
ESTER_BLOCKS = [_NOT_CHO]
AMIDE_BLOCKS = [_NOT_CHO_OR_AMIDE_N]
NITRILE_BLOCKS = [_NOT_CHO_OR_NITRILE_N, "[NX1]#[CX2].[NX1]#[CX2]"]   # exactly one nitrile
CARBONYL_BLOCKS = [_NOT_CHO, "[CX3]=O.[CX3]=O"]          # only C, H, O and a single C=O

ALCOHOLS = [("CH3OH", "OC"), ("CH3CH2OH", "OCC")]
AMINES = [("NH3", "N"), ("CH3NH2", "NC")]
GILMAN = [("(CH3)2CuLi", "C")]      # add ("(CH3CH2)2CuLi", "CC") etc. for more (each one adds ~250 molecules)
GRIGNARDS_ON_NITRILES = [("CH3MgBr", GRIGNARD_GROUPS["MeMgBr"]), ("C6H5MgBr", GRIGNARD_GROUPS["PhMgBr"])]


def _acyl_donors(product: str) -> AnyOf:
    """The same transformation for an acid chloride and for an anhydride."""
    return AnyOf(f"{ACID_CHLORIDE}>>{product}", f"{ANHYDRIDE}>>{product}")


def build_carbonyl_reactions() -> dict:
    r: dict = {}

    # ===== acid chlorides and anhydrides ==========================================================
    r["Hydrolysis of Acid Chloride or Anhydride"] = _entry(
        ACYL, "H2O", _acyl_donors("[#6:2]-[C:1](=O)O"), ACYL_DONOR_BLOCKS)
    for name, group in ALCOHOLS:
        r[f"Alcoholysis of Acid Chloride or Anhydride, {name}"] = _entry(
            ACYL, f"{name}, pyridine", _acyl_donors(f"[#6:2]-[C:1](=O){group}"), ACYL_DONOR_BLOCKS)
    for name, group in AMINES:
        r[f"Aminolysis of Acid Chloride or Anhydride, {name}"] = _entry(
            ACYL, f"{name} (excess)", _acyl_donors(f"[#6:2]-[C:1](=O){group}"), ACYL_DONOR_BLOCKS)
    r["Acid Chloride to Aldehyde"] = _entry(
        ACYL, r"1. LiAlH(OtBu)3 \  2. H2O",
        _smarts(f"{ACID_CHLORIDE}>>[#6:2]-[CH1:1]=O"), ACYL_DONOR_BLOCKS)
    for name, group in GILMAN:
        r[f"Gilman Reagent with Acid Chloride, {name}"] = _entry(
            ACYL, name, _smarts(f"{ACID_CHLORIDE}>>[#6:2]-[C:1](=O){group}"), ACYL_DONOR_BLOCKS)

    # a Grignard does NOT stop at the ketone: two equivalents give a tertiary alcohol with two identical groups
    for name, group in GRIGNARDS_ON_NITRILES:
        r[f"Grignard Addition to Ester or Acid Chloride, {name}"] = _entry(
            ACYL, rf"1. 2 {name} \  2. H3O+",
            AnyOf(f"{ACID_CHLORIDE}>>[#6:2]-[C:1]({group})({group})O", f"{ESTER}>>[#6:2]-[C:1]({group})({group})O"),
            [_NOT_CHO_OR_ACYL_CL, "[OX2H]", "[NX3;H1,H2]", "[SX2H]", "[CX3]=O.[CX3]=O"])

    # ===== carboxylic acids and esters ==========================================================
    for name, group in ALCOHOLS:
        r[f"Fischer Esterification, {name}"] = _entry(
            ACYL, f"{name}, H2SO4 (cat.)", _smarts(f"{ACID}>>[#6:2]-[C:1](=O){group}"),
            ESTER_BLOCKS + [_ALCOHOL])
    r["Ester Hydrolysis, Acid"] = _entry(
        ACYL, r"H3O+, \Delta", _smarts(f"{ESTER}>>[#6:2]-[C:1](=O)O"), ESTER_BLOCKS)
    r["Ester Hydrolysis, Base"] = _entry(
        ACYL, r"1. NaOH, H2O \  2. H3O+", _smarts(f"{ESTER}>>[#6:2]-[C:1](=O)O"), ESTER_BLOCKS)
    for name, group in ALCOHOLS:
        r[f"Transesterification, {name}"] = _entry(
            ACYL, f"{name}, H+", _smarts(f"{ESTER}>>[#6:2]-[C:1](=O){group}"), ESTER_BLOCKS + ["[OX2H]"])
    r["Ester to Aldehyde, DIBAL-H"] = _entry(
        ACYL, r"1. DIBAL-H, -78 °C \  2. H2O", _smarts(f"{ESTER}>>[#6:2]-[CH1:1]=O"), ESTER_BLOCKS + ["[CX3]=O.[CX3]=O"])

    # ===== amides ==============================================================================
    r["Amide Hydrolysis"] = _entry(
        ACYL, r"H3O+, \Delta", _smarts(f"{AMIDE}>>[#6:2]-[C:1](=O)O"), AMIDE_BLOCKS)
    r["Amide Reduction"] = _entry(
        ACYL, r"1. LiAlH4 \  2. H2O",
        _smarts("[#6:2]-[CX3:1](=O)-[NX3:3]>>[#6:2]-[CH2:1]-[N:3]"), AMIDE_BLOCKS)

    # ===== nitriles ============================================================================
    r["Nitrile Hydrolysis"] = _entry(
        ACYL, r"H3O+, \Delta", _smarts(f"{NITRILE}>>[#6:2]-[C:1](=O)O"), NITRILE_BLOCKS)
    r["Nitrile Reduction"] = _entry(
        ACYL, r"1. LiAlH4 \  2. H2O", _smarts(f"{NITRILE}>>[#6:2]-[CH2:1]N"), NITRILE_BLOCKS)
    for name, group in GRIGNARDS_ON_NITRILES:
        r[f"Grignard Addition to Nitrile, {name}"] = _entry(
            ACYL, rf"1. {name} \  2. H3O+", _smarts(f"{NITRILE}>>[#6:2]-[C:1](=O){group}"),
            NITRILE_BLOCKS + _ACIDIC_OR_ELECTROPHILIC)

    # ===== aldehydes and ketones ================================================================
    for name, group in AMINES:
        r[f"Reductive Amination, {name}"] = _entry(
            CARBONYL, f"{name}, NaBH3CN",
            MaxHeavyAtoms(
                AnyOf(f"{KETONE}>>[#6:3]-[CH1:1](-{group})-[#6:2]", f"{ALDEHYDE}>>[CH2:1](-{group})-[#6:2]"),
                ADDITION_SIZE_LIMIT),
            CARBONYL_BLOCKS)
    r["Wittig Reaction"] = _entry(
        CARBONYL, "Ph3P=CH2",
        MaxHeavyAtoms(
            AnyOf(f"{KETONE}>>[#6:3]-[C:1](=C)-[#6:2]", f"{ALDEHYDE}>>[CH1:1](=C)-[#6:2]"), ADDITION_SIZE_LIMIT),
        CARBONYL_BLOCKS)
    r["Cyanohydrin Formation"] = _entry(
        CARBONYL, "NaCN, HCl",
        MaxHeavyAtoms(
            AnyOf(f"{KETONE}>>[#6:3]-[C:1](O)(C#N)-[#6:2]", f"{ALDEHYDE}>>[CH1:1](O)(C#N)-[#6:2]"),
            ADDITION_SIZE_LIMIT),
        CARBONYL_BLOCKS)

    # protecting group: only offered when something else in the molecule would also react
    other_group = "[$([CX3](=O)[OX2]),$([CX3](=O)[NX3]),$(C#N)]"
    r["Acetal Protection"] = _entry(
        CARBONYL, "HOCH2CH2OH, H+",
        RequiresSubstructure(
            AnyOf(f"{KETONE}>>[#6:3]-[C:1]1(-[#6:2])OCCO1", f"{ALDEHYDE}>>[CH1:1]1(-[#6:2])OCCO1"), other_group),
        [_NOT_CHO_AMIDE_OR_NITRILE_N, "[OX2H]"])
    r["Acetal Deprotection"] = _entry(
        CARBONYL, "H3O+",
        AnyOf("[#6:3]-[C;X4;H0:1]1(-[#6:2])OCCO1>>[#6:3]-[C:1](=O)-[#6:2]",
              "[C;X4;H1:1]1(-[#6:2])OCCO1>>[CH1:1](=O)-[#6:2]"))

    # Gilman reagents add 1,4 to an enone (a Grignard adds 1,2)
    for name, group in GILMAN:
        r[f"Gilman Conjugate Addition, {name}"] = _entry(
            CARBONYL, rf"1. {name} \  2. H3O+",
            MaxHeavyAtoms(
                _smarts(f"[CX3;!$(C-[OX2]):1]=[CX3:2]-[CX3;!$(C-[OX2,NX3]):3]=[OX1]>>[C:1]({group})-[C:2]-[C:3]=O"),
                ADDITION_SIZE_LIMIT),
            [_NOT_CHO, "[CX3]=O.[CX3]=O"])
    return r