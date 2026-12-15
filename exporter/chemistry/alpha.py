"""Alpha-carbon chemistry (Orgo 2): enols, enolates, aldol, Claisen, Michael ...

Like eas.py and alkenes.py, the reactions that need decisions (which alpha carbon?) are Python classes
with a RunReactants method, so they plug into the same REACTIONS table. Simple ones are SMARTS.

RULES (textbook, simplified; please review as a chemist)
--------------------------------------------------------
Alpha carbon  an sp3 carbon next to a C=O that still has an H.
Regiochemistry on unsymmetrical ketones
  * LDA, kinetic enolate, and enamines  -> the LESS substituted alpha carbon.
  * Acid-catalysed halogenation (enol)  -> the MORE substituted alpha carbon.
  * If the two alpha carbons are equally substituted, both products are offered.
Scope
  * Enolate, enamine, aldol and bromination reactions only act on simple carbonyl compounds (C, H, O only, a
    single C=O); that is how the textbook examples are written, and it keeps the molecule count manageable.
  * LDA alkylation: ketones and esters (not aldehydes, which would do aldol). Stork enamine alkylation:
    aldehydes and ketones. Rings/groups that would interfere (OH, NH, other C=O, alkyl halides) block it.
  * Aldol: self-aldol of an aldehyde that has exactly one C=O and an alpha H (addition, or condensation
    with heat, which needs two alpha H). Ketone self-aldol is left out (equilibrium lies on the side of the
    ketone). Crossed aldol condensation uses benzaldehyde (cannot enolise), on the less substituted alpha
    carbon with at least two H. Intramolecular aldol condensation closes 5- and 6-membered rings.
  * Claisen: ethyl esters only (NaOEt matches the ester), exactly one C=O in the molecule.
  * Malonic / acetoacetic ester chemistry: alkylation of the carbon between two carbonyls, then
    hydrolysis + decarboxylation (one step) to the carboxylic acid or ketone.
  * Not modelled: polyalkylation, stereochemistry, Robinson annulation, Dieckmann, crossed Claisen.
"""
from __future__ import annotations

from rdkit import Chem

from .alkenes import DOUBLE, SINGLE, _attach, _dedupe, _entry, _frag, _smarts

_SP3 = Chem.HybridizationType.SP3
TYPE = "Alpha Carbon"


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def carbonyls(mol):
    """Yield (carbon index, oxygen index, kind) for each aldehyde, ketone, ester or acid C=O."""
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        oxygen = [b.GetOtherAtom(atom) for b in atom.GetBonds()
                  if b.GetBondType() == DOUBLE and b.GetOtherAtom(atom).GetAtomicNum() == 8]
        if not oxygen:
            continue
        others = [n for n in atom.GetNeighbors() if n.GetIdx() != oxygen[0].GetIdx()]
        carbons = [n for n in others if n.GetAtomicNum() == 6]
        hetero = [n for n in others if n.GetAtomicNum() != 6]
        kind = None
        if not hetero and len(carbons) == 1 and atom.GetTotalNumHs() == 1:
            kind = "aldehyde"
        elif not hetero and len(carbons) == 2:
            kind = "ketone"
        elif len(carbons) == 1 and len(hetero) == 1 and hetero[0].GetAtomicNum() == 8:
            kind = "acid" if hetero[0].GetTotalNumHs() == 1 else "ester"
        if kind:
            yield atom.GetIdx(), oxygen[0].GetIdx(), kind


def alpha_carbons(mol, carbonyl: int, min_h: int = 1) -> list[int]:
    """sp3 carbons next to the carbonyl carbon that carry at least `min_h` hydrogens."""
    return [n.GetIdx() for n in mol.GetAtomWithIdx(carbonyl).GetNeighbors()
            if n.GetAtomicNum() == 6 and n.GetHybridization() == _SP3 and n.GetTotalNumHs() >= min_h]


def _substitution(mol, idx: int) -> int:
    return sum(1 for n in mol.GetAtomWithIdx(idx).GetNeighbors() if n.GetAtomicNum() == 6)


def _finish(mol):
    Chem.SanitizeMol(mol)
    return mol


# ---------------------------------------------------------------------------
# put a group on an alpha carbon (halogenation, enolate / enamine alkylation, crossed aldol)
# ---------------------------------------------------------------------------
class AlphaSubstitution:
    """Replace H on an alpha carbon by `fragment`.

    regio   "less" / "more": which alpha carbon of an unsymmetrical carbonyl reacts (ties: both)
    min_h   alpha carbons need at least this many H (2 for condensations that lose both)
    order   bond order to the new group (DOUBLE for a condensation C=CHAr)"""

    def __init__(self, fragment: str, kinds, regio: str, min_h: int = 1, order=SINGLE):
        self.fragment = _frag(fragment)
        self.kinds = set(kinds)
        self.regio = regio
        self.min_h = min_h
        self.order = order

    def RunReactants(self, reactants):
        mol = reactants[0]
        sites: list[int] = []
        for c, _o, kind in carbonyls(mol):
            if kind not in self.kinds:
                continue
            alphas = alpha_carbons(mol, c, self.min_h)
            if not alphas:
                continue
            scores = {a: _substitution(mol, a) for a in alphas}
            best = max(scores.values()) if self.regio == "more" else min(scores.values())
            sites += [a for a in alphas if scores[a] == best]
        return _dedupe(_finish(_attach(mol, a, self.fragment, self.order)) for a in sites)


class ActiveMethyleneAlkylation:
    """Alkylate (or add a Michael acceptor to) the CH2 between two C=O groups (malonate, acetoacetate).
    Only one group is added (the carbon must still be a CH2), which keeps the number of molecules in check."""

    def __init__(self, fragment: str):
        self.fragment = _frag(fragment)

    def RunReactants(self, reactants):
        mol = reactants[0]
        carbonyl_carbons = {c for c, _o, kind in carbonyls(mol) if kind in ("ketone", "ester")}
        sites = []
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() == 6 and atom.GetHybridization() == _SP3 and atom.GetTotalNumHs() == 2:
                if sum(1 for n in atom.GetNeighbors() if n.GetIdx() in carbonyl_carbons) == 2:
                    sites.append(atom.GetIdx())
        return _dedupe(_finish(_attach(mol, a, self.fragment)) for a in sites)


# ---------------------------------------------------------------------------
# aldol and Claisen
# ---------------------------------------------------------------------------
def _only_one_carbonyl(mol) -> bool:
    return len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=O"))) == 1


class SelfAldol:
    """Aldol of an aldehyde with a second molecule of itself: addition (b-hydroxy aldehyde) or
    condensation (a,b-unsaturated aldehyde, loses water)."""

    def __init__(self, condense: bool):
        self.condense = condense

    def RunReactants(self, reactants):
        mol = reactants[0]
        found = list(carbonyls(mol))
        if len(found) != 1 or found[0][2] != "aldehyde" or not _only_one_carbonyl(mol):
            return []
        c, o, _ = found[0]
        offset = mol.GetNumAtoms()
        products = []
        for a in alpha_carbons(mol, c, 2 if self.condense else 1):
            rw = Chem.RWMol(Chem.CombineMols(mol, mol))
            if self.condense:
                rw.AddBond(a, c + offset, DOUBLE)
                rw.RemoveAtom(o + offset)
            else:
                rw.AddBond(a, c + offset, SINGLE)
                rw.GetBondBetweenAtoms(c + offset, o + offset).SetBondType(SINGLE)
            products.append(_finish(rw.GetMol()))
        return _dedupe(products)


class IntramolecularAldolCondensation:
    """An alpha carbon attacks another carbonyl of the same molecule; water is lost. 5- and 6-rings only."""

    def RunReactants(self, reactants):
        mol = reactants[0]
        found = [(c, o) for c, o, kind in carbonyls(mol) if kind in ("aldehyde", "ketone")]
        if len(found) < 2:
            return []
        distance = Chem.GetDistanceMatrix(mol)
        products = []
        for c_donor, _o in found:
            for a in alpha_carbons(mol, c_donor, 2):
                for c_acceptor, o_acceptor in found:
                    if c_acceptor == c_donor or mol.GetBondBetweenAtoms(a, c_acceptor) is not None:
                        continue
                    if distance[a][c_acceptor] + 1 not in (5, 6):  # ring size after closing
                        continue
                    rw = Chem.RWMol(mol)
                    rw.AddBond(a, c_acceptor, DOUBLE)
                    rw.RemoveAtom(o_acceptor)
                    products.append(_finish(rw.GetMol()))
        return _dedupe(products)


class ClaisenCondensation:
    """Ethyl ester + NaOEt: the alpha carbon of one attacks the carbonyl of another, OEt leaves (b-keto ester)."""

    def RunReactants(self, reactants):
        mol = reactants[0]
        found = list(carbonyls(mol))
        if len(found) != 1 or found[0][2] != "ester" or not _only_one_carbonyl(mol):
            return []
        c, o, _ = found[0]
        ethoxy = None
        for n in mol.GetAtomWithIdx(c).GetNeighbors():
            if n.GetAtomicNum() == 8 and n.GetIdx() != o:
                chain = [m for m in n.GetNeighbors() if m.GetIdx() != c]
                if len(chain) == 1 and chain[0].GetDegree() == 2:
                    tail = [m for m in chain[0].GetNeighbors() if m.GetIdx() != n.GetIdx()]
                    if len(tail) == 1 and tail[0].GetDegree() == 1 and tail[0].GetAtomicNum() == 6:
                        ethoxy = [n.GetIdx(), chain[0].GetIdx(), tail[0].GetIdx()]
        if ethoxy is None:
            return []
        offset = mol.GetNumAtoms()
        products = []
        for a in alpha_carbons(mol, c, 2):
            rw = Chem.RWMol(Chem.CombineMols(mol, mol))
            rw.AddBond(a, c + offset, SINGLE)
            for idx in sorted((i + offset for i in ethoxy), reverse=True):
                rw.RemoveAtom(idx)
            products.append(_finish(rw.GetMol()))
        return _dedupe(products)


# ---------------------------------------------------------------------------
# reaction table entries
# ---------------------------------------------------------------------------
_INTERFERES = [
    "[OX2H]", "[NX3;H1,H2]", "[SX2H]", "[CX4][Cl,Br,I]",   # acidic X-H, or an alkyl halide
    "[CX3H1]=O",                                            # an aldehyde would do aldol instead
    "[CX3](=O)[CX4][CX3](=O)",                              # 1,3-dicarbonyls have their own chemistry
]
_NO_ALKENE = ["[CX3]=[CX3]", "[CX2]#[CX2]"]
# The textbook reactions are done on simple carbonyl compounds: only C, H and O, and a single C=O.
# (Without this every halogenated or multi-functional ketone in the graph would qualify, and the
# number of molecules explodes.)
_SIMPLE = ["[!#6;!#8]", "[CX3]=O.[CX3]=O"]

ALKYL_HALIDES = [("CH3I", "*C"), ("CH3CH2Br", "*CC")]
ACTIVE_METHYLENE_HALIDES = [("CH3I", "*C"), ("CH3CH2Br", "*CC")]


def build_alpha_reactions() -> dict:
    r: dict = {}

    # ----- halogenation -----------------------------------------------------------------
    r["Alpha Bromination (acid)"] = _entry(
        TYPE, "Br2, H3O+",
        AlphaSubstitution("*Br", kinds=("aldehyde", "ketone"), regio="more"), _NO_ALKENE + _SIMPLE)
    r["Hell-Volhard-Zelinsky"] = _entry(
        TYPE, r"1. Br2, PBr3 \  2. H2O",
        _smarts("[CX4;!H0:1]-[C:2](=O)-[OX2H1]>>[C:1](Br)-[C:2](=O)O"), _NO_ALKENE)
    r["Haloform Reaction"] = _entry(
        TYPE, r"1. I2, NaOH \  2. H3O+",
        _smarts("[CH3]-[C:2](=O)-[#6:1]>>[#6:1]-[C:2](=O)O"), _NO_ALKENE + ["[OX2H][CX4]"])
    r["Dehydrobromination of Alpha-Bromo Ketone"] = _entry(
        TYPE, r"Pyridine, \Delta",
        _smarts("[#6:4]-[CX3:3](=O)-[CX4:1](-[Br])-[CX4;!H0:2]>>[#6:4]-[C:3](=O)-[C:1]=[C:2]"))

    # ----- enolate and enamine alkylation ---------------------------------------------------
    for formula, group in ALKYL_HALIDES:
        r[f"Enolate Alkylation, LDA, {formula}"] = _entry(
            TYPE, rf"1. LDA \  2. {formula}",
            AlphaSubstitution(group, kinds=("ketone", "ester"), regio="less"), _INTERFERES + _SIMPLE)
    # one alkyl halide is enough to show the enamine route (the alkyl halide does not change the idea)
    r["Stork Enamine Alkylation, CH3I"] = _entry(
        TYPE, r"1. Pyrrolidine, H+ \  2. CH3I \  3. H3O+",
        AlphaSubstitution("*C", kinds=("aldehyde", "ketone"), regio="less"),
        [x for x in _INTERFERES if x != "[CX3H1]=O"] + _SIMPLE)

    # ----- malonic and acetoacetic ester chemistry --------------------------------------------
    for formula, group in ACTIVE_METHYLENE_HALIDES:
        r[f"Active Methylene Alkylation, {formula}"] = _entry(
            TYPE, rf"1. NaOEt \  2. {formula}", ActiveMethyleneAlkylation(group), ["[OX2H]"])
    r["Michael Addition, Methyl Vinyl Ketone"] = _entry(
        TYPE, "CH2=CHCOCH3, NaOEt", ActiveMethyleneAlkylation("*CCC(C)=O"), ["[OX2H]"])
    r["Acetoacetic Ester Decarboxylation"] = _entry(
        TYPE, r"1. NaOH, H2O \  2. H3O+, \Delta",
        _smarts("[#6:1]-[C:2](=O)-[C;X4:3]-[C:4](=O)-[OX2]-[#6]>>[#6:1]-[C:2](=O)-[C:3]"))
    r["Malonic Ester Decarboxylation"] = _entry(
        TYPE, r"1. NaOH, H2O \  2. H3O+, \Delta",
        _smarts("[#6]-[OX2]-[C](=O)-[C;X4:3]-[C:5](=O)-[OX2]-[#6]>>[C:3]-[C:5](=O)O"))

    # ----- aldol ---------------------------------------------------------------------------
    r["Aldol Addition"] = _entry(TYPE, r"NaOH, H2O \  (2 equiv. of the aldehyde)", SelfAldol(condense=False), _SIMPLE[:1])
    r["Aldol Condensation"] = _entry(TYPE, r"NaOH, H2O, \Delta \  (2 equiv. of the aldehyde)", SelfAldol(condense=True), _SIMPLE[:1])
    r["Crossed Aldol Condensation, Benzaldehyde"] = _entry(
        TYPE, r"C6H5CHO, NaOH, \Delta",
        AlphaSubstitution("*Cc1ccccc1", kinds=("aldehyde", "ketone"), regio="less", min_h=2, order=DOUBLE),
        ["[OX2H]", "[CX4][Cl,Br,I]"] + _SIMPLE)
    r["Intramolecular Aldol Condensation"] = _entry(
        TYPE, r"NaOH, H2O, \Delta", IntramolecularAldolCondensation())

    # ----- Claisen and Michael -----------------------------------------------------------------
    r["Claisen Condensation"] = _entry(TYPE, r"1. NaOEt, EtOH (2 equiv. of the ester) \  2. H3O+", ClaisenCondensation())
    r["Michael Addition, Diethyl Malonate"] = _entry(
        TYPE, "CH2(CO2Et)2, NaOEt",
        _smarts("[CX3;!$(C-[OX2]):1]=[CX3:2]-[CX3:3]=[OX1]>>"
                "[C:1](-[CH](C(=O)OCC)C(=O)OCC)-[C:2]-[C:3]=O"),
        ["[OX2H]"] + _SIMPLE[:1])
    return r