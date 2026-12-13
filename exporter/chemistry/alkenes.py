"""Alkene and alkyne reactions (Orgo 1) with regiochemistry, rearrangements and cis/trans.

Plain SMARTS cannot say which carbon of C=C gets the nucleophile, so these reactions are
Python classes with a RunReactants method (like chemistry/eas.py) and plug into REACTIONS.

RULES (textbook, simplified; please review as a chemist)
--------------------------------------------------------
Regiochemistry
  A carbon's "cation score" is its number of carbon neighbours, +1 if it is benzylic or allylic.
  * Markovnikov (HX, H3O+, oxymercuration, halohydrin, alkyne hydration): the nucleophile goes
    to the carbon with the higher score.
  * Anti-Markovnikov (HBr/ROOR, hydroboration-oxidation, Sia2BH): to the lower score.
  * If both carbons score the same, both regioisomers are offered.
Carbocation rearrangements (HX and acid-catalysed hydration only)
  If a 1,2-hydride shift or 1,2-methyl shift gives a more stable carbocation, ONLY the rearranged
  product is offered (it is the major one). Oxymercuration-demercuration and hydroboration never
  rearrange, which is why they exist.
Stereochemistry
  Not modelled (syn/anti addition, R/S), with one exception: Lindlar gives the cis alkene and
  Na/NH3(l) the trans alkene from an internal alkyne.
Ozonolysis
  Each fragment is a separate product. Reductive work-up (DMS) gives aldehydes/ketones, oxidative
  (H2O2) gives carboxylic acids/ketones. A terminal =CH2 becomes CO2 under oxidative work-up
  and is dropped.
"""
from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import AllChem

SINGLE = Chem.BondType.SINGLE
DOUBLE = Chem.BondType.DOUBLE
TRIPLE = Chem.BondType.TRIPLE
_SP2 = Chem.HybridizationType.SP2
_SP = Chem.HybridizationType.SP
_SP3 = Chem.HybridizationType.SP3


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _is_carbonyl_carbon(atom) -> bool:
    return any(b.GetBondType() == DOUBLE and b.GetOtherAtom(atom).GetAtomicNum() == 8 for b in atom.GetBonds())


def cation_score(atom, ignore=()) -> int:
    """How well carbon `atom` stabilises a positive charge: carbon neighbours, +1 if benzylic/allylic.
    Neighbours listed in `ignore` still count as substituents but do not give resonance stabilisation."""
    score, stabilised = 0, False
    for n in atom.GetNeighbors():
        if n.GetAtomicNum() != 6:
            continue
        score += 1
        if n.GetIdx() in ignore or _is_carbonyl_carbon(n):
            continue
        if n.GetIsAromatic() or n.GetHybridization() in (_SP2, _SP):
            stabilised = True
    return score + (1 if stabilised else 0)


def _has_heteroatom_substituent(atom, partner) -> bool:
    return any(n.GetIdx() != partner.GetIdx() and n.GetAtomicNum() not in (1, 6) for n in atom.GetNeighbors())


def _next_to_carbonyl(atom, partner) -> bool:
    return any(n.GetIdx() != partner.GetIdx() and n.GetAtomicNum() == 6 and _is_carbonyl_carbon(n)
               for n in atom.GetNeighbors())


def _multiple_bonds(mol, order):
    """C=C or C#C bonds of ordinary alkenes/alkynes. Skipped: enols, enol ethers and vinyl halides (the
    heteroatom governs the regiochemistry) and alkenes conjugated to a C=O (they react by conjugate/Michael
    addition, not by the rules here). These cases are not modelled."""
    for bond in mol.GetBonds():
        if bond.GetBondType() == order and not bond.GetIsAromatic():
            a, b = bond.GetBeginAtom(), bond.GetEndAtom()
            if a.GetAtomicNum() == 6 and b.GetAtomicNum() == 6 \
                    and not _has_heteroatom_substituent(a, b) and not _has_heteroatom_substituent(b, a) \
                    and not _next_to_carbonyl(a, b) and not _next_to_carbonyl(b, a):
                yield a, b

def _orientations(a, b, markovnikov: bool):
    """(site, other) pairs: `site` is the carbon that receives the nucleophile."""
    sa = cation_score(a, {b.GetIdx()})
    sb = cation_score(b, {a.GetIdx()})
    if sa == sb:
        return [(a, b), (b, a)]
    high, low = (a, b) if sa > sb else (b, a)
    return [(high, low)] if markovnikov else [(low, high)]


def _attach(mol, atom_idx: int, fragment, order=SINGLE):
    """Bond `fragment` (one '*' attachment point) to atom `atom_idx`; returns a new Mol."""
    combined = Chem.RWMol(Chem.CombineMols(mol, fragment))
    dummy = next(a.GetIdx() for a in fragment.GetAtoms() if a.GetAtomicNum() == 0) + mol.GetNumAtoms()
    neighbour = combined.GetAtomWithIdx(dummy).GetNeighbors()[0].GetIdx()
    combined.AddBond(atom_idx, neighbour, order)
    combined.RemoveAtom(dummy)
    return combined.GetMol()


def _frag(smiles: str):
    return Chem.MolFromSmiles(smiles)


def _dedupe(products):
    seen, out = set(), []
    for prod in products:
        key = Chem.MolToSmiles(prod)
        if key not in seen:
            seen.add(key)
            out.append((prod,))
    return out


def _carbocation_shifts(site, other):
    """1,2-shifts that make the carbocation at `site` more stable.
    Returns [("H", n)] or [("Me", n, methyl)], with n the carbon that ends up positive."""
    here = cation_score(site, {other.GetIdx()})
    best, options = here, []
    for n in site.GetNeighbors():
        if n.GetIdx() == other.GetIdx() or n.GetAtomicNum() != 6 or n.GetHybridization() != _SP3:
            continue
        candidates = []
        if n.GetTotalNumHs() > 0:  # hydride shift
            candidates.append((cation_score(n, {site.GetIdx()}), ("H", n.GetIdx())))
        else:                      # methyl shift (n loses a methyl)
            for m in n.GetNeighbors():
                if m.GetIdx() != site.GetIdx() and m.GetAtomicNum() == 6 and m.GetDegree() == 1:
                    candidates.append((cation_score(n, {site.GetIdx()}) - 1, ("Me", n.GetIdx(), m.GetIdx())))
        for score, option in candidates:
            if score > best:
                best, options = score, [option]
            elif score == best and options:
                options.append(option)
    return options


# ---------------------------------------------------------------------------
# alkene addition
# ---------------------------------------------------------------------------
class AlkeneAddition:
    """H-Nu (or E-Nu) across C=C with Markovnikov / anti-Markovnikov regiochemistry."""

    def __init__(self, nucleophile: str, electrophile: str | None = None,
                 markovnikov: bool = True, rearranges: bool = False):
        self.nu = _frag(nucleophile)
        self.el = _frag(electrophile) if electrophile else None  # None: the other carbon just gets H
        self.markovnikov = markovnikov
        self.rearranges = rearranges

    def RunReactants(self, reactants):
        mol = reactants[0]
        products = []
        for a, b in _multiple_bonds(mol, DOUBLE):
            for site, other in _orientations(a, b, self.markovnikov):
                shifts = _carbocation_shifts(site, other) if self.rearranges else []
                for shift in (shifts or [None]):
                    products.append(self._build(mol, site, other, shift))
        return _dedupe(products)

    def _build(self, mol, site, other, shift):
        rw = Chem.RWMol(mol)
        bond = rw.GetBondBetweenAtoms(site.GetIdx(), other.GetIdx())
        bond.SetBondType(SINGLE)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        target = site.GetIdx()
        if shift:
            target = shift[1]
            if shift[0] == "Me":
                rw.RemoveBond(target, shift[2])
                rw.AddBond(site.GetIdx(), shift[2], SINGLE)
        product = _attach(rw.GetMol(), target, self.nu)
        if self.el is not None:
            product = _attach(product, other.GetIdx(), self.el)
        Chem.SanitizeMol(product)
        return product


# ---------------------------------------------------------------------------
# alkyne reactions
# ---------------------------------------------------------------------------
class AlkyneAddition:
    """Change C#C to a double or single bond and put groups on the two carbons.

    on_site / on_other are lists of (fragment SMILES, bond order). With `markovnikov` set to
    True/False the "site" carbon is the Markovnikov / anti-Markovnikov one; with None both
    carbons simply get their lists (the two lists should then be identical)."""

    def __init__(self, new_order, on_site=(), on_other=(), markovnikov: bool | None = True):
        self.new_order = new_order
        self.on_site = [(_frag(s), o) for s, o in on_site]
        self.on_other = [(_frag(s), o) for s, o in on_other]
        self.markovnikov = markovnikov

    def RunReactants(self, reactants):
        mol = reactants[0]
        products = []
        for a, b in _multiple_bonds(mol, TRIPLE):
            pairs = [(a, b)] if self.markovnikov is None else _orientations(a, b, self.markovnikov)
            for site, other in pairs:
                rw = Chem.RWMol(mol)
                rw.GetBondBetweenAtoms(site.GetIdx(), other.GetIdx()).SetBondType(self.new_order)
                product = rw.GetMol()
                for frag, order in self.on_site:
                    product = _attach(product, site.GetIdx(), frag, order)
                for frag, order in self.on_other:
                    product = _attach(product, other.GetIdx(), frag, order)
                Chem.SanitizeMol(product)
                products.append(product)
        return _dedupe(products)


def _slash(rw, frm: int, to: int, up: bool) -> None:
    """Mark bond frm->to as '/' (up=True) or '\\' (up=False), as read from `frm` towards `to`."""
    bond = rw.GetBondBetweenAtoms(frm, to)
    forward = bond.GetBeginAtomIdx() == frm
    bond.SetBondDir(Chem.BondDir.ENDUPRIGHT if up == forward else Chem.BondDir.ENDDOWNRIGHT)


class AlkyneToAlkene:
    """Partial reduction: cis (Lindlar) or trans (Na, NH3(l)). Terminal alkynes only react with Lindlar."""

    def __init__(self, cis: bool):
        self.cis = cis

    def RunReactants(self, reactants):
        mol = reactants[0]
        products = []
        for a, b in _multiple_bonds(mol, TRIPLE):
            rest_a = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() != b.GetIdx()]
            rest_b = [n.GetIdx() for n in b.GetNeighbors() if n.GetIdx() != a.GetIdx()]
            internal = len(rest_a) == 1 and len(rest_b) == 1
            in_ring = mol.GetBondBetweenAtoms(a.GetIdx(), b.GetIdx()).IsInRing()
            if in_ring or (not internal and not self.cis):
                continue
            rw = Chem.RWMol(mol)
            rw.GetBondBetweenAtoms(a.GetIdx(), b.GetIdx()).SetBondType(DOUBLE)
            if internal:
                # SMILES-style directions: F/C=C/F is trans, F/C=C\\F is cis
                _slash(rw, rest_a[0], a.GetIdx(), True)
                _slash(rw, b.GetIdx(), rest_b[0], not self.cis)
            product = rw.GetMol()
            Chem.SanitizeMol(product)
            Chem.AssignStereochemistry(product, cleanIt=True, force=True)
            products.append(product)
        return _dedupe(products)


# ---------------------------------------------------------------------------
# ozonolysis
# ---------------------------------------------------------------------------
class Ozonolysis:
    """Cleave C=C (or C#C) completely. Every fragment is returned as its own product."""

    def __init__(self, oxidative: bool, alkyne: bool = False):
        self.oxidative = oxidative or alkyne  # alkynes always give carboxylic acids
        self.alkyne = alkyne

    def RunReactants(self, reactants):
        mol = reactants[0]
        results = []
        for a, b in _multiple_bonds(mol, TRIPLE if self.alkyne else DOUBLE):
            results.extend(self._cleave(mol, a.GetIdx(), b.GetIdx()))
        return _dedupe(results)

    def _cleave(self, mol, ia, ib):
        # Read what we need from the untouched molecule (bond edits make cached H counts stale).
        carbons = [ia, ib]
        terminal = {i: mol.GetAtomWithIdx(i).GetDegree() == 1 for i in carbons}   # only bonded to its partner
        has_h = {i: mol.GetAtomWithIdx(i).GetTotalNumHs() > 0 for i in carbons}

        rw = Chem.RWMol(mol)
        rw.RemoveBond(ia, ib)
        dropped = []
        for i in carbons:
            if self.oxidative and terminal[i]:
                dropped.append(i)          # =CH2 or #CH would end up as CO2
                continue
            rw.AddBond(i, rw.AddAtom(Chem.Atom(8)), DOUBLE)           # C=O
            if self.oxidative and (has_h[i] or self.alkyne):          # aldehyde -> acid; alkyne carbons -> acids
                rw.AddBond(i, rw.AddAtom(Chem.Atom(8)), SINGLE)       # C(=O)OH
        for i in sorted(dropped, reverse=True):
            rw.RemoveAtom(i)

        out = []
        for frag in Chem.GetMolFrags(rw.GetMol(), asMols=True, sanitizeFrags=False):
            try:
                Chem.SanitizeMol(frag)
            except Exception:
                continue
            out.append(frag)
        return out


# ---------------------------------------------------------------------------
# small helpers for combining SMARTS reactions
# ---------------------------------------------------------------------------
class AnyOf:
    """Union of several SMARTS reactions (the engine only looks at one pattern per reaction)."""

    def __init__(self, *smarts: str):
        self.reactions = [AllChem.ReactionFromSmarts(s) for s in smarts]

    def RunReactants(self, reactants):
        out = []
        for rxn in self.reactions:
            out.extend(rxn.RunReactants(reactants))
        return out


def _smarts(text: str):
    return AllChem.ReactionFromSmarts(text)


# ---------------------------------------------------------------------------
# reaction table entries
# ---------------------------------------------------------------------------
_ACETYLIDE_FORBIDDEN = [
    "[CX3]=[OX1]", "[OX2H]", "[NX3;H1,H2]", "[SX2H]", "[CX4][Cl,Br,I]",
]

ACETYLIDE_ALKYLATING_AGENTS = [  # (formula shown, group put on the alkyne carbon)
    ("CH3I", "C"),
    ("CH3CH2Br", "CC"),
    ("CH3CH2CH2Br", "CCC"),
]


def _entry(kind: str, reagent: str, rxn, forbidden=(), exhaustive: str = "no") -> dict:
    return {
        "type": kind,
        "reagent": reagent,
        "exhaustive": exhaustive,
        "forbidden": list(forbidden),
        "selectivity": "none",
        "rxn": [rxn],
    }


def build_alkene_alkyne_reactions() -> dict:
    r: dict = {}

    # ----- alkenes: addition of H-X and water -----------------------------------
    for hx, x in (("HCl", "Cl"), ("HBr", "Br")):
        r[f"{hx} Addition"] = _entry(
            "Alkenes", hx, AlkeneAddition(f"*{x}", markovnikov=True, rearranges=True))
    r["HBr Addition, Peroxides"] = _entry(
        "Alkenes", "HBr, ROOR", AlkeneAddition("*Br", markovnikov=False))
    # Oxymercuration is defined before acid hydration so that, where both give the same
    # product, the simpler H3O+ is the one shown; oxymercuration shows up where they differ
    # (i.e. where a carbocation rearrangement would otherwise happen).
    r["Oxymercuration-Demercuration"] = _entry(
        "Alkenes", r"1. Hg(OAc)2, H2O \  2. NaBH4", AlkeneAddition("*O", markovnikov=True))
    for alcohol, group in (("CH3OH", "*OC"), ("CH3CH2OH", "*OCC")):
        r[f"Alkoxymercuration-Demercuration, {alcohol}"] = _entry(
            "Alkenes", rf"1. Hg(OAc)2, {alcohol} \  2. NaBH4", AlkeneAddition(group, markovnikov=True))
    r["Hydration"] = _entry(
        "Alkenes", "H3O+", AlkeneAddition("*O", markovnikov=True, rearranges=True))
    r["Hydroboration-Oxidation"] = _entry(
        "Alkenes", r"1. BH3, THF \  2. H2O2, NaOH", AlkeneAddition("*O", markovnikov=False))
    for x in ("Br", "Cl"):
        r[f"Halohydrin Formation, {x}2"] = _entry(
            "Alkenes", f"{x}2, H2O", AlkeneAddition("*O", electrophile=f"*{x}", markovnikov=True))

    # ----- halohydrin + base closes to an epoxide (this is why E2 is not offered on halohydrins) -----
    r["Epoxide Formation from Halohydrin"] = _entry(
        "Epoxides", "NaOH", _smarts("[C;X4:1]([OX2H1])-[C;X4:2]-[Cl,Br,I]>>[C:1]1O[C:2]1"))

    # ----- alkenes: cleavage ---------------------------------------------------------------
    r["Ozonolysis, Reductive"] = _entry("Alkenes", r"1. O3 \  2. DMS", Ozonolysis(oxidative=False))
    r["Ozonolysis, Oxidative"] = _entry("Alkenes", r"1. O3 \  2. H2O2", Ozonolysis(oxidative=True))

    # ----- alkynes: reduction ----------------------------------------------------------
    r["Alkyne Hydrogenation"] = _entry(
        "Alkynes", "H2/Pd", _smarts("[C:1]#[C:2]>>[C:1][C:2]"), exhaustive="yes")
    r["Lindlar"] = _entry("Alkynes", "H2/Lindlar", AlkyneToAlkene(cis=True))
    r["Dissolving Metal Reduction"] = _entry("Alkynes", "Na, NH3(l)", AlkyneToAlkene(cis=False))

    # ----- alkynes: addition ----------------------------------------------------------
    for hx, x in (("HCl", "Cl"), ("HBr", "Br")):
        r[f"{hx} Addition to Alkyne, 1 equiv"] = _entry(
            "Alkynes", f"{hx} (1 equiv)", AlkyneAddition(DOUBLE, [(f"*{x}", SINGLE)], markovnikov=True))
        r[f"{hx} Addition to Alkyne, 2 equiv"] = _entry(
            "Alkynes", f"{hx} (2 equiv)",
            AlkyneAddition(SINGLE, [(f"*{x}", SINGLE), (f"*{x}", SINGLE)], markovnikov=True))
    r["HBr Addition to Alkyne, Peroxides"] = _entry(
        "Alkynes", "HBr, ROOR", AlkyneAddition(DOUBLE, [("*Br", SINGLE)], markovnikov=False))
    for x in ("Br", "Cl"):
        r[f"{x}2 Addition to Alkyne, 1 equiv"] = _entry(
            "Alkynes", f"{x}2 (1 equiv)",
            AlkyneAddition(DOUBLE, [(f"*{x}", SINGLE)], [(f"*{x}", SINGLE)], markovnikov=None))
        r[f"{x}2 Addition to Alkyne, 2 equiv"] = _entry(
            "Alkynes", f"{x}2 (2 equiv)",
            AlkyneAddition(SINGLE, [(f"*{x}", SINGLE)] * 2, [(f"*{x}", SINGLE)] * 2, markovnikov=None))

    # ----- alkynes: hydration (to ketones / aldehydes) ------------------------------------
    r["Alkyne Hydration"] = _entry(
        "Alkynes", "H2SO4, H2O, HgSO4", AlkyneAddition(SINGLE, [("*O", DOUBLE)], markovnikov=True))
    r["Alkyne Hydroboration-Oxidation"] = _entry(
        "Alkynes", r"1. Sia2BH \  2. H2O2, NaOH", AlkyneAddition(SINGLE, [("*O", DOUBLE)], markovnikov=False))

    # ----- alkynes: cleavage and C-C bond formation ---------------------------------------
    r["Ozonolysis of Alkyne"] = _entry("Alkynes", r"1. O3 \  2. H2O", Ozonolysis(oxidative=True, alkyne=True))
    for formula, group in ACETYLIDE_ALKYLATING_AGENTS:
        r[f"Acetylide Alkylation, {formula}"] = _entry(
            "Alkynes", rf"1. NaNH2 \  2. {formula}",
            _smarts(f"[C:1]#[CH:2]>>[C:1]#[C:2]{group}"), _ACETYLIDE_FORBIDDEN)
    r["Double Dehydrohalogenation"] = _entry(
        "Alkynes", r"1. NaNH2 (excess) \  2. H2O", AnyOf(
            "[C;X4;H1,H2:1]([Cl,Br,I])-[C;X4;H1,H2:2]-[Cl,Br,I]>>[C:1]#[C:2]",       # vicinal dihalide
            "[C;X4;H1,H2:1]([Cl,Br,I])([Cl,Br,I])-[C;X4;H1,H2,H3:2]>>[C:1]#[C:2]"),  # geminal dihalide
        ["[CX3]=[OX1]", "[C;R][Cl,Br,I]"])  # no cycloalkynes
    return r


def build_optional_reactions() -> dict:
    """Implemented and tested, but NOT in the default table: each one multiplies the number of
    molecules the generator can reach (together they roughly double it), because their products
    are new substituted alkenes that every other reaction then acts on.
    To switch them on: REACTIONS.update(build_optional_reactions()) in reactions.py."""
    r: dict = {}
    r["Simmons-Smith Cyclopropanation"] = _entry(
        "Alkenes", "CH2I2, Zn(Cu)", _smarts("[C:1]=[C:2]>>[C:1]1[C:2][CH2]1"))
    r["Dichlorocarbene Addition"] = _entry(
        "Alkenes", "CHCl3, KOH", _smarts("[C:1]=[C:2]>>[C:1]1[C:2]C1(Cl)Cl"))
    r["Allylic Bromination"] = _entry(
        "Alkenes", "NBS, hν", AnyOf(
            "[C;X4;!H0:3]-[C:1]=[C:2]>>[C:3](Br)-[C:1]=[C:2]",
            "[C;X4;!H0:3]-[C:1]=[C:2]>>[C:3]=[C:1]-[C:2]Br"))
    return r
