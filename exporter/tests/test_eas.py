"""Textbook checks for the aromatic chemistry (directing groups, Friedel-Crafts, helper steps)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from chemistry.engine import _compute_products, canonicalize  # noqa: E402


def run(smiles: str, reaction: str) -> set[str]:
    """Products the graph would get as edges (an unchanged molecule is not a reaction)."""
    start = canonicalize(smiles)
    return set(_compute_products(start, reaction)) - {start}


def canon(*smiles: str) -> set[str]:
    return {canonicalize(s) for s in smiles}


NO2 = "[N+](=O)[O-]"
FC_ALKYL = "Friedel-Crafts Alkylation, "
FC_ACYL = "Friedel-Crafts Acylation, "


# ---------------- directing groups ----------------
def test_benzene_has_one_product():
    assert run("c1ccccc1", "Nitration") == canon(f"c1ccccc1{NO2}")


def test_alkyl_is_ortho_para():
    assert run("Cc1ccccc1", "Nitration") == canon(f"Cc1ccccc1{NO2}", f"Cc1ccc({NO2})cc1")


def test_halogen_is_ortho_para():
    assert run("Clc1ccccc1", "Aromatic Bromination") == canon("Clc1ccccc1Br", "Clc1ccc(Br)cc1")


def test_alkoxy_and_acetamide_are_ortho_para():
    assert run("COc1ccccc1", "Nitration") == canon(f"COc1ccccc1{NO2}", f"COc1ccc({NO2})cc1")
    assert run("CC(=O)Nc1ccccc1", "Nitration") == canon(f"CC(=O)Nc1ccccc1{NO2}", f"CC(=O)Nc1ccc({NO2})cc1")


def test_meta_directors_give_only_meta():
    assert run(f"c1ccccc1{NO2}", "Aromatic Bromination") == canon(f"Brc1cccc({NO2})c1")
    assert run("OC(=O)c1ccccc1", "Nitration") == canon(f"OC(=O)c1cccc({NO2})c1")
    assert run("CC(=O)c1ccccc1", "Aromatic Chlorination") == canon("CC(=O)c1cccc(Cl)c1")
    assert run("O=Cc1ccccc1", "Nitration") == canon(f"O=Cc1cccc({NO2})c1")
    assert run("FC(F)(F)c1ccccc1", "Nitration") == canon(f"FC(F)(F)c1cccc({NO2})c1")
    assert run("N#Cc1ccccc1", "Sulfonation") == canon("N#Cc1cccc(S(=O)(=O)O)c1")


def test_tert_butyl_blocks_ortho():
    assert run("CC(C)(C)c1ccccc1", "Nitration") == canon(f"CC(C)(C)c1ccc({NO2})cc1")


def test_strongest_activator_wins_on_disubstituted_rings():
    assert run("Cc1ccc(Br)cc1", "Nitration") == canon(f"Cc1ccc(Br)cc1{NO2}")      # ortho to CH3, not to Br
    assert run("Oc1ccc(C)cc1", "Aromatic Bromination") == canon("Oc1ccc(C)cc1Br")  # ortho to OH


def test_cooperative_and_hindered_positions():
    assert run("Cc1cccc(C)c1", "Nitration") == canon(f"Cc1ccc({NO2})c(C)c1")      # never between the methyls
    assert run("Cc1ccccc1C", "Nitration") == canon(f"Cc1ccc({NO2})cc1C")          # para to a methyl
    assert run("Brc1ccc(Br)cc1", "Nitration") == canon(f"Brc1ccc(Br)c({NO2})c1")


def test_meta_director_plus_other_group_reacts_only_where_they_agree():
    # p-toluenesulfonic acid: ortho to CH3 is also meta to SO3H -> the blocking-group strategy works
    assert run("Cc1ccc(cc1)S(=O)(=O)O", "Nitration") == canon(f"Cc1ccc(S(=O)(=O)O)cc1{NO2}")
    assert run(f"Cc1ccc({NO2})cc1", "Aromatic Bromination") == canon(f"Cc1ccc({NO2})cc1Br")
    assert run(f"Clc1ccc({NO2})cc1", "Nitration") == canon(f"Clc1ccc({NO2})cc1{NO2}")  # 2,4-dinitrochlorobenzene
    # groups disagree, or two meta directors: no reaction
    assert run(f"Brc1cccc({NO2})c1", "Nitration") == set()
    assert run(f"Cc1cccc({NO2})c1", "Aromatic Bromination") == set()
    assert run(f"O=[N+]([O-])c1cccc(c1)[N+](=O)[O-]", "Nitration") == set()


def test_blocking_group_synthesis_of_ortho_nitrotoluene():
    sulfonated = run("Cc1ccccc1", "Sulfonation")
    para = canonicalize("Cc1ccc(cc1)S(=O)(=O)O")
    assert para in sulfonated
    nitrated = run(para, "Nitration")
    assert canonicalize(f"Cc1ccc(S(=O)(=O)O)cc1{NO2}") in nitrated
    assert canonicalize(f"Cc1ccccc1{NO2}") in {p for n in nitrated for p in run(n, "Desulfonation")}


def test_unsuitable_molecules_do_not_react():
    assert run("Nc1ccccc1", "Nitration") == set()          # free amine: protect first
    assert run("C=Cc1ccccc1", "Aromatic Bromination") == set()   # alkene would react
    assert run("OCc1ccccc1", "Nitration") == set()         # aliphatic alcohol
    assert run("c1ccc2ccccc2c1", "Nitration") == set()     # fused ring: out of scope
    assert run("c1ccncc1", "Nitration") == set()           # heteroarene: out of scope
    assert run("c1ccc(cc1)C1CO1", "Nitration") == set()    # epoxide would open
    assert run("SCc1ccccc1", "Aromatic Chlorination") == set()   # thiol
    assert run("CCSCc1ccccc1", FC_ACYL + "acetyl chloride") == set()  # sulfide


# ---------------- sulfonation / blocking group ----------------
def test_sulfonation_and_desulfonation():
    assert run("c1ccccc1", "Sulfonation") == canon("OS(=O)(=O)c1ccccc1")
    assert run("Cc1ccccc1", "Sulfonation") == canon("Cc1ccccc1S(=O)(=O)O", "Cc1ccc(cc1)S(=O)(=O)O")
    assert run("Cc1ccc(cc1)S(=O)(=O)O", "Desulfonation") == canon("Cc1ccccc1")
    assert run("Cc1ccccc1", "Desulfonation") == set()


# ---------------- Friedel-Crafts alkylation: rearrangements ----------------
def test_alkylation_without_rearrangement():
    assert run("c1ccccc1", FC_ALKYL + "chloroethane") == canon("CCc1ccccc1")
    assert run("c1ccccc1", FC_ALKYL + "2-chloro-2-methylpropane") == canon("CC(C)(C)c1ccccc1")


def test_primary_halides_rearrange():
    assert run("c1ccccc1", FC_ALKYL + "1-chloropropane") == canon("CC(C)c1ccccc1")        # not n-propyl
    assert run("c1ccccc1", FC_ALKYL + "1-chlorobutane") == canon("CCC(C)c1ccccc1")        # sec-butyl
    assert run("c1ccccc1", FC_ALKYL + "1-chloro-2-methylpropane") == canon("CC(C)(C)c1ccccc1")  # t-Bu
    assert run("c1ccccc1", FC_ALKYL + "1-chloro-2,2-dimethylpropane") == canon("CCC(C)(C)c1ccccc1")  # methyl shift


def test_alkylation_directing_and_limits():
    assert run("Cc1ccccc1", FC_ALKYL + "chloroethane") == canon("CCc1ccccc1C", "CCc1ccc(C)cc1")
    assert run("Clc1ccccc1", FC_ALKYL + "chloromethane") == canon("Cc1ccccc1Cl", "Cc1ccc(Cl)cc1")
    assert run("CC(C)(C)c1ccccc1", FC_ALKYL + "2-chloro-2-methylpropane") == canon("CC(C)(C)c1ccc(cc1)C(C)(C)C")
    for deactivated_or_complexing in (f"c1ccccc1{NO2}", "Nc1ccccc1", "Oc1ccccc1",
                                      "CC(=O)Nc1ccccc1", "CC(=O)c1ccccc1", "OC(=O)c1ccccc1"):
        assert run(deactivated_or_complexing, FC_ALKYL + "chloroethane") == set()
        assert run(deactivated_or_complexing, FC_ACYL + "acetyl chloride") == set()


def test_acylation():
    assert run("c1ccccc1", FC_ACYL + "acetyl chloride") == canon("CC(=O)c1ccccc1")
    assert run("c1ccccc1", FC_ACYL + "propanoyl chloride") == canon("CCC(=O)c1ccccc1")
    assert run("c1ccccc1", FC_ACYL + "benzoyl chloride") == canon("O=C(c1ccccc1)c1ccccc1")
    assert run("COc1ccccc1", FC_ACYL + "acetyl chloride") == canon("COc1ccc(cc1)C(C)=O")   # para (bulky acylium)
    assert run("Cc1ccccc1", FC_ACYL + "propanoyl chloride") == canon("CCC(=O)c1ccc(C)cc1")


def test_bulky_alkyl_groups_go_para_but_use_ortho_if_nothing_else_is_free():
    assert run("Cc1ccccc1", FC_ALKYL + "2-chloro-2-methylpropane") == canon("Cc1ccc(cc1)C(C)(C)C")
    assert run("Cc1ccc(C)cc1", FC_ALKYL + "2-chloro-2-methylpropane") == canon("Cc1ccc(C)c(c1)C(C)(C)C")  # only ortho left


def test_lewis_acid_reactions_refuse_alkyl_halides():
    assert run("BrCCc1ccccc1", "Aromatic Chlorination") == set()
    assert run("BrCCc1ccccc1", "Nitration") != set()      # nitration uses no Lewis acid


# ---------------- helper steps ----------------
def test_clemmensen():
    assert run("CC(=O)c1ccccc1", "Clemmensen Reduction") == canon("CCc1ccccc1")
    assert run("CCC(=O)c1ccccc1", "Clemmensen Reduction") == canon("CCCc1ccccc1")   # n-propyl via acylation
    assert run(f"CC(=O)c1ccc({NO2})cc1", "Clemmensen Reduction") == set()
    assert run("CC(=O)C", "Clemmensen Reduction") == set()                          # aryl ketones only


def test_benzylic_oxidation():
    assert run("CCc1ccccc1", "Benzylic Oxidation") == canon("OC(=O)c1ccccc1")
    assert run("CCCc1ccccc1", "Benzylic Oxidation") == canon("OC(=O)c1ccccc1")
    assert run("Cc1ccc(C)cc1", "Benzylic Oxidation") == canon("OC(=O)c1ccc(cc1)C(=O)O")
    assert run("CC(C)(C)c1ccccc1", "Benzylic Oxidation") == set()                    # no benzylic H
    assert run("C1CCCCC1c1ccccc1", "Benzylic Oxidation") == set()                    # ring carbon
    assert run("Cc1ccc(O)cc1", "Benzylic Oxidation") == set()                        # phenol would oxidize
    assert run("CCSCc1ccccc1", "Benzylic Oxidation") == set()                        # sulfide would oxidize


def test_nitro_reduction_keeps_other_substituents():
    assert run(f"Cc1ccc({NO2})cc1", "Reduction of Nitroarene") == canon("Cc1ccc(N)cc1")
    assert run(f"Brc1cccc({NO2})c1", "Reduction of Nitroarene") == canon("Brc1cccc(N)c1")
    assert run(f"c1ccccc1{NO2}", "Reduction of Nitroarene") == canon("Nc1ccccc1")


def test_amide_protection_cycle():
    assert run("Nc1ccccc1", "Amide Protection of Aniline") == canon("CC(=O)Nc1ccccc1")
    assert run("Nc1ccc(Br)cc1", "Amide Protection of Aniline") == canon("CC(=O)Nc1ccc(Br)cc1")
    assert run("CC(=O)Nc1ccc(Br)cc1", "Hydrolysis of Acetanilide") == canon("Nc1ccc(Br)cc1")
    assert run("CCN", "Amide Protection of Aniline") == set()                       # aryl amines only


def test_classic_syntheses_are_reachable():
    """p-bromoaniline from aniline (protect, brominate, deprotect) and m-bromonitrobenzene."""
    step1 = run("Nc1ccccc1", "Amide Protection of Aniline")
    step2 = {p for s in step1 for p in run(s, "Aromatic Bromination")}
    assert canonicalize("CC(=O)Nc1ccc(Br)cc1") in step2
    assert canonicalize("Nc1ccc(Br)cc1") in {p for s in step2 for p in run(s, "Hydrolysis of Acetanilide")}
    assert canonicalize(f"Brc1cccc({NO2})c1") in {p for s in run("c1ccccc1", "Nitration")
                                                    for p in run(s, "Aromatic Bromination")}
