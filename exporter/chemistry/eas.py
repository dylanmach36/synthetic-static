"""Electrophilic aromatic substitution (EAS) with directing-group logic.

Plain SMARTS reactions cannot say "put the new group ortho/para to the OH but meta to
the NO2", so EAS is done in Python. `AreneSubstitution` looks like an RDKit reaction
(it has RunReactants), so it plugs into the same REACTIONS table and engine.

RULES (textbook, simplified; this is the part to review as a chemist)
---------------------------------------------------------------------
Scope
  * Only isolated (non-fused) benzene rings. Naphthalene, heteroarenes etc. are skipped.
  * The ring may carry at most 2 substituents before reacting (so at most 3 afterwards).
  * Any substituent this module cannot classify -> no reaction (it never guesses).
  * Molecules with non-aromatic C=C / C#C, aliphatic alcohols or free amines anywhere are
    excluded by each reaction's `forbidden` list (they would react with the reagents).
    So anilines must be protected as amides first (Ac2O), then deprotected (H3O+).

Directing groups (strength: higher = stronger activator)
  ortho/para:  3 NH2, NHR, NR2, OH, OR     2 NHCOR, OCOR     1 alkyl, aryl     0 F, Cl, Br, I
  meta:        NO2, C=O (aldehyde, ketone, acid, ester, amide), CN, SO3H, CF3/CCl3, NR3+, N2+

Choosing positions on a ring that already has substituents
  1. A ring with a meta director reacts only at positions both groups agree on (ortho/para to
     the o/p director AND meta to the meta director, e.g. ortho to CH3 in p-toluenesulfonic acid).
     If they disagree, or there are two meta directors, there is no reaction.
  2. Otherwise the strongest activator decides. If several tie, positions favoured by all of
     them are used; if there are none, positions favoured by any of them, preferring para.
  3. A position flanked by two substituents (between them) is too hindered: excluded.
  4. tert-Butyl blocks its ortho positions.
  5. Bulky electrophiles (tert-alkyl and acyl groups in Friedel-Crafts) avoid the positions next
     to an existing substituent when any other position is available (so mostly para).
  Otherwise ortho and para products are both offered (each is a valid answer).

Friedel-Crafts (alkylation and acylation) additionally fails on rings carrying amines,
amides, OH, or any meta director (strongly deactivated). Reactions that use a Lewis acid
(Friedel-Crafts, FeBr3/AlCl3 halogenation) are not offered if the molecule has an alkyl halide.
"""
from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem import AllChem

_HALOGENS = {9, 17, 35, 53}


@dataclass(frozen=True)
class Group:
    name: str
    directs: str          # "op" = ortho/para, "m" = meta
    strength: int         # activating strength (halogens 0, deactivators negative)
    fc_ok: bool = True    # ring may still undergo Friedel-Crafts?
    bulky: bool = False   # blocks ortho positions


def _is_carbonyl_carbon(atom) -> bool:
    return any(
        b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom).GetAtomicNum() == 8
        for b in atom.GetBonds()
    )


def classify(ring_atom: int, sub) -> Group | None:
    """Classify the substituent whose first atom is `sub`, attached to ring atom `ring_atom`."""
    z = sub.GetAtomicNum()
    others = [n for n in sub.GetNeighbors() if n.GetIdx() != ring_atom]

    if z in _HALOGENS:
        return Group("halogen", "op", 0)

    if z == 7:
        if sub.GetFormalCharge() == 1:  # nitro, ammonium, diazonium
            nitro = any(n.GetAtomicNum() == 8 for n in others)
            return Group("nitro" if nitro else "cationic N", "m", -2 if nitro else -1, fc_ok=False)
        if any(n.GetAtomicNum() == 6 and _is_carbonyl_carbon(n) for n in others):
            return Group("amide", "op", 2, fc_ok=False)
        if any(n.GetAtomicNum() in (7, 8, 16) for n in others):
            return None  # hydrazine, hydroxylamine, sulfonamide ...
        return Group("amine", "op", 3, fc_ok=False)

    if z == 8:
        if sub.GetFormalCharge() == -1 or sub.GetTotalNumHs() == 1:
            return Group("hydroxy", "op", 3, fc_ok=False)
        if len(others) == 1 and others[0].GetAtomicNum() == 6:
            if _is_carbonyl_carbon(others[0]):
                return Group("acyloxy", "op", 2, fc_ok=False)
            return Group("alkoxy", "op", 3)
        return None

    if z == 6:
        if sub.GetIsAromatic():
            return Group("aryl", "op", 1)
        if _is_carbonyl_carbon(sub):
            return Group("carbonyl", "m", -1, fc_ok=False)
        if any(b.GetBondType() == Chem.BondType.TRIPLE and b.GetOtherAtom(sub).GetAtomicNum() == 7
               for b in sub.GetBonds()):
            return Group("nitrile", "m", -1, fc_ok=False)
        if sub.GetHybridization() == Chem.HybridizationType.SP3:
            if sum(1 for n in others if n.GetAtomicNum() in _HALOGENS) >= 3:
                return Group("trihalomethyl", "m", -1, fc_ok=False)
            tert = len(others) == 3 and all(
                n.GetAtomicNum() == 6 and n.GetHybridization() == Chem.HybridizationType.SP3 for n in others
            )
            return Group("tert-alkyl" if tert else "alkyl", "op", 1, bulky=tert)
        return None

    if z == 16:
        if sum(1 for n in others if n.GetAtomicNum() == 8 and
               mol_bond_is_double(sub, n)) >= 2:
            return Group("sulfonyl", "m", -1, fc_ok=False)
        return None

    return None


def mol_bond_is_double(a, b) -> bool:
    bond = a.GetOwningMol().GetBondBetweenAtoms(a.GetIdx(), b.GetIdx())
    return bond is not None and bond.GetBondType() == Chem.BondType.DOUBLE


def benzene_rings(mol):
    """Isolated six-membered all-carbon aromatic rings, atom indices in ring order."""
    info = mol.GetRingInfo()
    for ring in info.AtomRings():
        if len(ring) != 6:
            continue
        if not all(mol.GetAtomWithIdx(i).GetIsAromatic() and mol.GetAtomWithIdx(i).GetAtomicNum() == 6
                   for i in ring):
            continue
        if any(info.NumAtomRings(i) != 1 for i in ring):  # fused ring system
            continue
        yield ring


def _dist(a: int, b: int) -> int:
    d = abs(a - b) % 6
    return min(d, 6 - d)  # 1 ortho, 2 meta, 3 para


def _unhindered(positions: set[int], subs: dict[int, Group]) -> set[int]:
    """Rules 3 and 4: drop positions squeezed between two substituents or next to a tert-butyl."""
    keep = {j for j in positions if not ((j - 1) % 6 in subs and (j + 1) % 6 in subs)}
    for k, g in subs.items():
        if g.bulky:
            keep = {j for j in keep if _dist(k, j) != 1}
    return keep


def substitution_positions(mol, ring, friedel_crafts: bool = False) -> list[int]:
    """Atom indices of the ring C-H positions where an electrophile may attach."""
    subs: dict[int, Group] = {}
    free: list[int] = []
    for k, idx in enumerate(ring):
        atom = mol.GetAtomWithIdx(idx)
        exo = [n for n in atom.GetNeighbors() if n.GetIdx() not in ring]
        if not exo:
            if atom.GetTotalNumHs() != 1:
                return []
            free.append(k)
        elif len(exo) == 1:
            group = classify(idx, exo[0])
            if group is None:
                return []
            subs[k] = group
        else:
            return []

    if not free or len(subs) > 2:
        return []
    if friedel_crafts and any(not g.fc_ok for g in subs.values()):
        return []
    if not subs:
        return [ring[k] for k in free]

    deactivators = [k for k, g in subs.items() if g.directs == "m"]
    if deactivators:
        if len(deactivators) == 2:
            return []
        k_meta = deactivators[0]
        meta_positions = {j for j in free if _dist(k_meta, j) == 2}
        if len(subs) == 1:
            return [ring[j] for j in sorted(meta_positions)]
        k_op = next(k for k in subs if k != k_meta)
        agreed = meta_positions & {j for j in free if _dist(k_op, j) in (1, 3)}  # rule 1
        return [ring[j] for j in sorted(_unhindered(agreed, subs))]

    top = max(g.strength for g in subs.values())
    dominant = [k for k, g in subs.items() if g.strength == top]
    favoured = [{j for j in free if _dist(k, j) in (1, 3)} for k in dominant]
    chosen = set.intersection(*favoured)
    used_union = False
    if not chosen:
        chosen = set.union(*favoured)
        used_union = True

    chosen = _unhindered(chosen, subs)
    if used_union and len(dominant) > 1:
        para = {j for j in chosen if any(_dist(k, j) == 3 for k in subs)}
        chosen = para or chosen
    return [ring[j] for j in sorted(chosen)]


def _next_to_substituent(mol, ring, atom_idx: int) -> bool:
    """True if a ring neighbour of `atom_idx` carries a substituent (i.e. the position is ortho to one)."""
    k = ring.index(atom_idx)
    return any(
        n.GetIdx() not in ring
        for nb in (ring[(k - 1) % 6], ring[(k + 1) % 6])
        for n in mol.GetAtomWithIdx(nb).GetNeighbors()
    )


def attach(mol, ring_atom: int, fragment):
    """Replace the H on `ring_atom` by `fragment` (a molecule with one '*' attachment point)."""
    combined = Chem.RWMol(Chem.CombineMols(mol, fragment))
    offset = mol.GetNumAtoms()
    dummy = next(a.GetIdx() for a in fragment.GetAtoms() if a.GetAtomicNum() == 0) + offset
    neighbour = combined.GetAtomWithIdx(dummy).GetNeighbors()[0].GetIdx()
    combined.AddBond(ring_atom, neighbour, Chem.BondType.SINGLE)
    combined.RemoveAtom(dummy)
    product = combined.GetMol()
    Chem.SanitizeMol(product)
    return product


class AreneSubstitution:
    """Quacks like an RDKit ChemicalReaction (RunReactants) but applies directing rules."""

    def __init__(self, fragment_smiles: str, friedel_crafts: bool = False, bulky: bool | None = None):
        self.fragment = Chem.MolFromSmiles(fragment_smiles)
        self.friedel_crafts = friedel_crafts
        if bulky is None:  # tert-alkyl groups are bulky: the attachment atom has three other carbons
            dummy = next(a for a in self.fragment.GetAtoms() if a.GetAtomicNum() == 0)
            first = dummy.GetNeighbors()[0]
            bulky = first.GetDegree() == 4 and first.GetAtomicNum() == 6
        self.bulky = bulky

    def RunReactants(self, reactants):
        mol = reactants[0]
        results, seen = [], set()
        for ring in benzene_rings(mol):
            positions = substitution_positions(mol, ring, self.friedel_crafts)
            if self.bulky:  # rule 5
                positions = [i for i in positions if not _next_to_substituent(mol, ring, i)] or positions
            for idx in positions:
                product = attach(mol, idx, self.fragment)
                key = Chem.MolToSmiles(product)
                if key not in seen:
                    seen.add(key)
                    results.append((product,))
        return results


# ---------------------------------------------------------------------------
# Reaction table entries
# ---------------------------------------------------------------------------

# Present anywhere in the molecule -> reaction is not offered.
_SENSITIVE = [
    "[CX3]=[CX3]",                      # alkene (not aromatic)
    "[CX2]#[CX2]",                      # alkyne
    "[CX4][OX2H]",                      # aliphatic alcohol
    "[OX2r3]",                          # epoxide (opened by strong acid / AlCl3)
    "[SX2]",                            # thiol or sulfide (oxidized / complexed)
    "[NX3;!$(N-C=[O,S]);!$(N-S(=O)=O);!$([N+]);!$(N=*);!$(N-[O,N])]",  # free amine
]
_LEWIS_ACID_FORBIDDEN = _SENSITIVE + ["[CX4][Cl,Br,I]"]  # alkyl halide + AlCl3/FeBr3 would react
_FRIEDEL_CRAFTS_FORBIDDEN = _LEWIS_ACID_FORBIDDEN

# (name, formula shown to the student, group put on the ring, what happens to the carbocation)
ALKYL_HALIDES = [
    ("chloromethane", "CH3Cl", "*C", None),
    ("chloroethane", "CH3CH2Cl", "*CC", None),
    ("2-chloropropane", "CH3CHClCH3", "*C(C)C", None),
    ("1-chloropropane", "CH3CH2CH2Cl", "*C(C)C", "1,2-hydride shift -> isopropyl"),
    ("2-chloro-2-methylpropane", "(CH3)3CCl", "*C(C)(C)C", None),
    ("1-chloro-2-methylpropane", "(CH3)2CHCH2Cl", "*C(C)(C)C", "1,2-hydride shift -> tert-butyl"),
    ("1-chlorobutane", "CH3CH2CH2CH2Cl", "*C(C)CC", "1,2-hydride shift -> sec-butyl"),
    ("1-chloro-2,2-dimethylpropane", "(CH3)3CCH2Cl", "*C(C)(C)CC", "1,2-methyl shift -> tert-pentyl"),
]

ACYL_CHLORIDES = [
    ("acetyl chloride", "CH3COCl", "*C(=O)C"),
    ("propanoyl chloride", "CH3CH2COCl", "*C(=O)CC"),
    ("benzoyl chloride", "C6H5COCl", "*C(=O)c1ccccc1"),
]


def _entry(kind: str, reagent: str, rxn, forbidden, exhaustive: str = "no") -> dict:
    return {
        "type": kind,
        "reagent": reagent,
        "exhaustive": exhaustive,
        "forbidden": forbidden,
        "selectivity": "none",
        "rxn": [rxn],
    }


def build_eas_reactions() -> dict:
    """All aromatic-substitution entries (and the helper steps typical EAS syntheses need)."""
    r: dict = {}

    # --- substitution with directing-group logic -----------------------------------
    r["Nitration"] = _entry("EAS", "HNO3/H2SO4", AreneSubstitution("*[N+](=O)[O-]"), _SENSITIVE)
    r["Aromatic Bromination"] = _entry("EAS", "Br2/FeBr3", AreneSubstitution("*Br"), _LEWIS_ACID_FORBIDDEN)
    r["Aromatic Chlorination"] = _entry("EAS", "Cl2/AlCl3", AreneSubstitution("*Cl"), _LEWIS_ACID_FORBIDDEN)
    r["Sulfonation"] = _entry("EAS", "SO3, H2SO4", AreneSubstitution("*S(=O)(=O)O"), _SENSITIVE)

    # --- Friedel-Crafts alkylation: carbocation rearrangements are built in ---------
    for name, formula, group, _note in ALKYL_HALIDES:
        r[f"Friedel-Crafts Alkylation, {name}"] = _entry(
            "EAS", f"{formula}, AlCl3",
            AreneSubstitution(group, friedel_crafts=True), _FRIEDEL_CRAFTS_FORBIDDEN)

    # --- Friedel-Crafts acylation: no rearrangement, no over-reaction -------------
    for name, formula, group in ACYL_CHLORIDES:
        r[f"Friedel-Crafts Acylation, {name}"] = _entry(
            "EAS", f"{formula}, AlCl3",
            AreneSubstitution(group, friedel_crafts=True, bulky=True), _FRIEDEL_CRAFTS_FORBIDDEN)

    # --- reversing / controlling EAS -------------------------------------------------
    r["Desulfonation"] = _entry(
        "EAS", r"H3O+, \Delta",
        AllChem.ReactionFromSmarts("[c:1]-[SX4](=O)(=O)[OX2H1]>>[c:1]"), [])
    r["Amide Protection of Aniline"] = _entry(
        "EAS", "Ac2O, pyridine",
        AllChem.ReactionFromSmarts("[c:1]-[NX3;H2:2]>>[c:1]-[NH:2]C(=O)C"), [])
    r["Hydrolysis of Acetanilide"] = _entry(
        "EAS", r"H3O+, \Delta",
        AllChem.ReactionFromSmarts("[c:1]-[NX3;H1:2]C(=O)[CH3]>>[c:1]-[NH2:2]"), [])

    # --- side-chain chemistry that turns an ortho/para director into a meta director
    #     (and lets Friedel-Crafts acylation + reduction make straight-chain alkylarenes) ---
    r["Clemmensen Reduction"] = _entry(
        "Reduction", "Zn(Hg), HCl",
        AllChem.ReactionFromSmarts("[c:1][CX3:2](=O)[#6:3]>>[c:1][CH2:2][#6:3]"),
        ["[N+](=O)[O-]"])
    r["Benzylic Oxidation"] = _entry(
        "Oxidation", r"1. KMnO4, NaOH, \Delta \  2. H3O+",
        AllChem.ReactionFromSmarts("[c:1]-[CX4;!R;!H0:2]>>[c:1]C(=O)O"),
        ["[CX3]=[CX3]", "[CX2]#[CX2]", "[c][OX2H]", "[SX2]",
         "[NX3;!$(N-C=[O,S]);!$(N-S(=O)=O);!$([N+]);!$(N=*);!$(N-[O,N])]"],
        exhaustive="yes")
    return r
