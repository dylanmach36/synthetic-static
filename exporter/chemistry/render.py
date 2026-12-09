"""Molecule drawing (server-side SVG via RDKit)."""
from functools import lru_cache

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D


@lru_cache(maxsize=4096)
def mol_to_svg(smiles: str, size: int = 300) -> str:
    mol = Chem.MolFromSmiles(smiles)
    drawer = rdMolDraw2D.MolDraw2DSVG(size, size)
    drawer.drawOptions().clearBackground = False  # transparent background
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    return svg.split("?>", 1)[-1].lstrip() if svg.startswith("<?xml") else svg
