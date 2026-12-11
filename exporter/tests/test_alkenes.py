"""Textbook checks for alkene and alkyne reactions."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from chemistry.alkenes import build_optional_reactions  # noqa: E402
from chemistry.engine import _compute_products, _is_unstable, canonicalize  # noqa: E402
import chemistry.engine as engine_module  # noqa: E402
import chemistry.reactions as reactions  # noqa: E402


def run(smiles: str, reaction: str) -> set[str]:
    start = canonicalize(smiles)
    return set(_compute_products(start, reaction)) - {start}


def canon(*smiles: str) -> set[str]:
    return {canonicalize(s) for s in smiles}


# ---------------- Markovnikov additions ----------------
def test_hx_is_markovnikov():
    assert run("CC=C", "HBr Addition") == canon("CC(C)Br")
    assert run("CC=C", "HCl Addition") == canon("CC(C)Cl")
    assert run("C=C(C)C", "HBr Addition") == canon("CC(C)(C)Br")
    assert run("CC1=CCCCC1", "HBr Addition") == canon("CC1(Br)CCCCC1")
    assert run("C=Cc1ccccc1", "HBr Addition") == canon("CC(Br)c1ccccc1")        # benzylic


def test_equally_substituted_alkene_gives_both_regioisomers():
    assert run("CC=CCC", "HBr Addition") == canon("CC(Br)CCC", "CCC(Br)CC")
    assert run("CC=CC", "HBr Addition") == canon("CC(Br)CC")


def test_hydration_and_oxymercuration_are_markovnikov():
    assert run("CC=C", "Hydration") == canon("CC(C)O")
    assert run("CC=C", "Oxymercuration-Demercuration") == canon("CC(C)O")
    assert run("CC=C", "Alkoxymercuration-Demercuration, CH3OH") == canon("COC(C)C")
    assert run("CC=C", "Alkoxymercuration-Demercuration, CH3CH2OH") == canon("CCOC(C)C")


# ---------------- carbocation rearrangements (the point of oxymercuration) ----------------
def test_hydride_shift():
    assert run("C=CC(C)C", "HBr Addition") == canon("CCC(C)(C)Br")          # 2-bromo-2-methylbutane
    assert run("C=CC(C)C", "Hydration") == canon("CCC(C)(C)O")              # 2-methyl-2-butanol
    assert run("C=CC(C)C", "Oxymercuration-Demercuration") == canon("CC(C)C(C)O")   # no rearrangement


def test_methyl_shift():
    assert run("C=CC(C)(C)C", "HCl Addition") == canon("CC(C)C(C)(C)Cl")    # 2-chloro-2,3-dimethylbutane
    assert run("C=CC(C)(C)C", "Hydration") == canon("CC(C)C(C)(C)O")
    assert run("C=CC(C)(C)C", "Oxymercuration-Demercuration") == canon("CC(O)C(C)(C)C")


def test_no_rearrangement_when_cation_is_already_stable():
    assert run("C=C(C)C", "HBr Addition") == canon("CC(C)(C)Br")
    assert run("CC=C(C)C", "HBr Addition") == canon("CC(C)(Br)CC")         # tertiary already


# ---------------- anti-Markovnikov ----------------
def test_hbr_peroxides():
    assert run("CC=C", "HBr Addition, Peroxides") == canon("CCCBr")
    assert run("C=C(C)C", "HBr Addition, Peroxides") == canon("CC(C)CBr")
    assert run("CC1=CCCCC1", "HBr Addition, Peroxides") == canon("CC1CCCCC1Br")


def test_hydroboration_oxidation():
    assert run("CC=C", "Hydroboration-Oxidation") == canon("CCCO")
    assert run("C=C(C)C", "Hydroboration-Oxidation") == canon("CC(C)CO")
    assert run("CC1=CCCCC1", "Hydroboration-Oxidation") == canon("CC1CCCCC1O")
    assert run("C=Cc1ccccc1", "Hydroboration-Oxidation") == canon("OCCc1ccccc1")
    assert run("C=CC(C)(C)C", "Hydroboration-Oxidation") == canon("OCCC(C)(C)C")   # no rearrangement


# ---------------- halohydrins, carbenes, allylic, cleavage ----------------
def test_halohydrin():
    assert run("CC=C", "Halohydrin Formation, Br2") == canon("CC(O)CBr")
    assert run("CC1=CCCCC1", "Halohydrin Formation, Cl2") == canon("CC1(O)CCCCC1Cl")


def test_ozonolysis_fragments():
    assert run("CC=C(C)C", "Ozonolysis, Reductive") == canon("CC=O", "CC(C)=O")
    assert run("CC=C(C)C", "Ozonolysis, Oxidative") == canon("CC(=O)O", "CC(C)=O")
    assert run("CC=C", "Ozonolysis, Reductive") == canon("CC=O", "C=O")
    assert run("CC=C", "Ozonolysis, Oxidative") == canon("CC(=O)O")           # =CH2 -> CO2, dropped
    assert run("C1=CCCCC1", "Ozonolysis, Reductive") == canon("O=CCCCCC=O")   # ring opens to one molecule
    assert run("C1=CCCCC1", "Ozonolysis, Oxidative") == canon("OC(=O)CCCCC(=O)O")      # adipic acid
    assert run("C=Cc1ccccc1", "Ozonolysis, Reductive") == canon("O=Cc1ccccc1", "C=O")


# ---------------- alkynes ----------------
def test_alkyne_reductions():
    assert run("CC#CC", "Alkyne Hydrogenation") == canon("CCCC")
    assert run("CC#CC", "Lindlar") == canon("C/C=C\\C")                       # cis
    assert run("CC#CC", "Dissolving Metal Reduction") == canon("C/C=C/C")     # trans
    assert run("CC#CC", "Lindlar") != run("CC#CC", "Dissolving Metal Reduction")
    assert run("CCC#C", "Lindlar") == canon("CCC=C")
    assert run("CCC#C", "Dissolving Metal Reduction") == set()                 # terminal: not offered
    assert run("CC#CCC", "Lindlar") == canon("C/C=C\\CC")


def test_alkyne_hx_and_halogens():
    assert run("CC#C", "HBr Addition to Alkyne, 1 equiv") == canon("C=C(C)Br")
    assert run("CC#C", "HBr Addition to Alkyne, 2 equiv") == canon("CC(C)(Br)Br")     # geminal
    assert run("CC#C", "HBr Addition to Alkyne, Peroxides") == canon("CC=CBr")
    assert run("CC#C", "Br2 Addition to Alkyne, 1 equiv") == canon("CC(Br)=CBr")
    assert run("CC#C", "Br2 Addition to Alkyne, 2 equiv") == canon("CC(Br)(Br)C(Br)Br")
    assert run("CC#CC", "Cl2 Addition to Alkyne, 1 equiv") == canon("CC(Cl)=C(Cl)C")


def test_alkyne_hydration_vs_hydroboration():
    # HgSO4: Markovnikov -> ketone;  Sia2BH: anti-Markovnikov -> aldehyde from a terminal alkyne
    assert run("CC#C", "Alkyne Hydration") == canon("CC(C)=O")
    assert run("CC#C", "Alkyne Hydroboration-Oxidation") == canon("CCC=O")
    assert run("CCC#C", "Alkyne Hydration") == canon("CCC(C)=O")
    assert run("CCC#C", "Alkyne Hydroboration-Oxidation") == canon("CCCC=O")
    assert run("CC#CC", "Alkyne Hydration") == canon("CCC(C)=O")
    assert run("CC#CC", "Alkyne Hydroboration-Oxidation") == canon("CCC(C)=O")
    assert run("CC#CCC", "Alkyne Hydration") == canon("CCCC(C)=O", "CCC(=O)CC")      # mixture
    assert run("C#C", "Alkyne Hydration") == canon("CC=O")                            # acetylene -> acetaldehyde


def test_alkyne_ozonolysis():
    assert run("CC#CC", "Ozonolysis of Alkyne") == canon("CC(=O)O")
    assert run("CCC#C", "Ozonolysis of Alkyne") == canon("CCC(=O)O")                  # =CH -> CO2, dropped
    assert run("CC#CCC", "Ozonolysis of Alkyne") == canon("CC(=O)O", "CCC(=O)O")


def test_acetylide_alkylation():
    assert run("CC#C", "Acetylide Alkylation, CH3CH2Br") == canon("CC#CCC")
    assert run("C#C", "Acetylide Alkylation, CH3I") == canon("CC#C")
    assert run("CC#CC", "Acetylide Alkylation, CH3I") == set()                        # no terminal C-H
    assert run("C#CCO", "Acetylide Alkylation, CH3I") == set()                        # acidic OH present


def test_alkyne_from_dihalides():
    assert run("BrCC(C)Br", "Double Dehydrohalogenation") == canon("CC#C")           # vicinal
    assert run("CCC(Br)Br", "Double Dehydrohalogenation") == canon("CC#C")           # geminal
    assert run("CC(Br)C(Br)C", "Double Dehydrohalogenation") == canon("CC#CC")
    assert run("BrC1CCCCC1Br", "Double Dehydrohalogenation") == set()                # no cycloalkynes
    assert run("CC(C)(Br)C(C)(C)Br", "Double Dehydrohalogenation") == set()          # no H to lose


def test_halohydrin_closes_to_epoxide_and_does_not_eliminate():
    assert run("CC(O)CBr", "Epoxide Formation from Halohydrin") == canon("CC1CO1")
    assert run("OC1CCCCC1Br", "Epoxide Formation from Halohydrin") == canon("C1CCC2OC2C1")
    assert run("CCBr", "Epoxide Formation from Halohydrin") == set()           # needs an adjacent OH
    assert run("CC(O)CBr", "E2 Non Bulky Base") == set()
    assert run("CC(O)CBr", "E2 Bulky Base") == set()
    assert run("CCCBr", "E2 Bulky Base") != set()                              # ordinary E2 unaffected
    assert run("CC(C)Br", "E2 Non Bulky Base") != set()


def test_vinyl_halides_do_not_eliminate_and_halohydrins_do_not_substitute():
    assert run("CC=C(C)Br", "E2 Non Bulky Base") == set()
    assert run("CC=C(C)Br", "E2 Bulky Base") == set()
    assert run("CC(O)CI", "SN2 with NaOH") == set()
    assert run("CCCI", "SN2 with NaOH") == canon("CCCO")                       # ordinary SN2 unaffected


def test_heteroatom_substituted_alkenes_are_left_alone():
    assert run("C=C(Br)C", "HBr Addition") == set()                            # vinyl bromide
    assert run("C=C(Br)C", "Halohydrin Formation, Br2") == set()
    assert run("C=COC", "Hydroboration-Oxidation") == set()                    # enol ether
    assert run("BrC#CC", "Alkyne Hydration") == set()
    assert run("CC=C", "Hydration") != set()


def test_unstable_species_are_recognised():
    for bad in ("OC(Br)C", "OC(O)C", "OC=C", "BrC#CC", "OC(S)C", "C=C=CC"):
        assert _is_unstable(canonicalize(bad)), bad
    for good in ("OCCBr", "CC=O", "CC(=O)O", "OC1CC1", "C=C(Br)C", "COC(C)OC"):
        assert not _is_unstable(canonicalize(good)), good


def test_existing_alkene_reactions_still_work():
    assert run("CC=C", "Br2 Addition") == canon("CC(Br)CBr")
    assert run("CC=C", "Epoxidation") == canon("CC1CO1")
    assert run("CC=C", "Syn Dihydroxylation") == canon("CC(O)CO")
    assert run("CC=C", "Hydrogenation") == canon("CCC")


def test_default_table_leaves_out_the_optional_reactions():
    for name in build_optional_reactions():
        assert name not in reactions.REACTIONS


def test_optional_reactions_work_when_switched_on():
    optional = build_optional_reactions()
    reactions.REACTIONS.update(optional)
    for name in optional:  # the engine reads the forbidden patterns once at import
        engine_module._FORBIDDEN[name] = []
    try:
        assert run("CC=C", "Simmons-Smith Cyclopropanation") == canon("CC1CC1")
        assert run("C1=CCCCC1", "Dichlorocarbene Addition") == canon("ClC1(Cl)C2CCCCC12")
        assert run("C1=CCCCC1", "Allylic Bromination") == canon("BrC1C=CCCC1")
        assert run("CC=C", "Allylic Bromination") == canon("C=CCBr")
    finally:
        for name in optional:
            reactions.REACTIONS.pop(name, None)
            engine_module._FORBIDDEN.pop(name, None)
