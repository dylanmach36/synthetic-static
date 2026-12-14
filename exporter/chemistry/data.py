"""Starting molecules and the R-group tables used to generate reagents.

Copied from the original Streamlit page (app_pages/Synthesis.py); only the
seed list was renamed to SEED_MOLECULES.
"""

SEED_MOLECULES = [

    # Alkanes
    "C",                # methane
    "CC",               # ethane
    "CCC",              # propane
    "CCCC",             # butane
    "CCCCC",            # pentane
    "CC(C)C",           # isobutane
    "CC(C)(C)C",        # neopentane
    "C1CCC1",           # cyclobutane
    "C1CCCC1",          # cyclopentane
    "C1CCCCC1",         # cyclohexane

    # Alkenes
    "C=C",              # ethene
    "CC=C",             # propene
    "CCC=C",            # 1-butene
    "CC=CC",            # 2-butene
    "C=CCCC",           # 1-pentene 
    "CC=CCC",           # 2-pentene
    "C1C=C1",           # cyclopropene
    "C1C=CC1",          # cyclobutene
    "C1CC=CC1",         # cyclopentene
    "C1CCC=CC1",        # cyclohexene
    "C1CCC=CCC1",       # cycloheptene
    "c1ccccc1C=C",      # styrene

    # Alkynes
    "C#C",              # acetylene
    "CC#C",             # propyne
    "CCC#C",            # 1-butyne
    "c1ccccc1C#C",      # phenylacetylene

    # Alcohols
    "CO",               # methanol
    "CCO",              # ethanol
    "CCCO",             # 1-propanol
    "CCCCO",            # 1-butanol
    "CC(O)C",           # isopropanol
    "CC(C)O",           # 2-butanol
    "CC(C)(C)O",        # tert-butanol
    "Oc1ccccc1",        # phenol

    # Alkyl halides
    "CBr",              # bromomethane
    "CCBr",             # bromoethane
    "CCCBr",            # 1-bromopropane
    "CC(C)Br",          # 2-bromopropane
    "CCl",              # chloromethane
    "CCCl",             # chloroethane

    # Aldehydes
    "C=O",              # formaldehyde
    "CC=O",             # acetaldehyde
    "c1ccccc1C=O",      # benzaldehyde

    # Ketones
    "CC(=O)C",          # acetone
    "CCC(=O)C",         # 2-butanone
    "CC(=O)c1ccccc1",   # acetophenone

    # Carboxylic acids
    "C(=O)O",           # formic acid
    "CC(=O)O",          # acetic acid
    "c1ccccc1C(=O)O",   # benzoic acid

    # Esters
    "CC(=O)OC",         # methyl acetate
    "CC(=O)OCC",        # ethyl acetate

    # Amines
    "CN",               # methylamine
    "CCN",              # ethylamine
    "c1ccccc1N",        # aniline

    # Ethers
    "COC",              # dimethyl ether
    "CCOCC",            # diethyl ether

    # Epoxide
    "C1CO1",            # ethylene oxide
    "CC1CO1",           # propylene oxide

    # Other Aromatics
    "c1ccccc1",         # benzene
    "c1ccc(cc1)N",      # aniline,
    # --- added for alkene/alkyne chemistry (regiochemistry, rearrangements, internal alkynes)
    'C=C(C)C',          # 2-methylpropene
    'CC=C(C)C',         # 2-methyl-2-butene
    'C=CC(C)C',         # 3-methyl-1-butene (hydride shift)
    'C=CC(C)(C)C',      # 3,3-dimethyl-1-butene (methyl shift)
    'CC1=CCCCC1',       # 1-methylcyclohexene
    'CC#CC',            # 2-butyne
    'CC#CCC',           # 2-pentyne
    # --- added for alpha-carbon chemistry
    'CCOC(=O)CC(=O)OCC',  # diethyl malonate
    'CC(=O)CC(=O)OCC',    # ethyl acetoacetate
    'C=CC(C)=O',          # methyl vinyl ketone

    # --- added for carbonyl chemistry
    'CC(=O)OC(C)=O'      # acetic anhydride
]

GRIGNARD_GROUPS = {
    "MeMgBr": "C",
    "EtMgBr": "CC",
    "PrMgBr": "CCC",
    "BuMgBr": "CCCC",
    "PentMgBr": "CCCCC",
    "HexMgBr": "CCCCCC",
    "PhMgBr": "c1ccccc1"
}

SULFIDE_GROUPS = {
    "NaSMe": "C",
    "NaSEt": "CC",
    "NaSPr": "CCC",
    "NaSiPr": "C(C)C"
}
