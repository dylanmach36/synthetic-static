import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from export_site_data import build  # noqa: E402


def test_export_is_self_consistent():
    graph, svgs = build()
    n = len(graph["smiles"])
    assert n == 794 and len(svgs) == n and len(set(graph["smiles"])) == n
    assert all(s.startswith("<svg") for s in svgs)
    assert all(0 <= i < n for i in graph["seeds"])
    for mol, entries in graph["expansions"].items():
        assert 0 <= int(mol) < n
        assert [e[0] for e in entries] == sorted(e[0] for e in entries)  # REACTIONS order
        for rxn, products in entries:
            assert 0 <= rxn < len(graph["reactions"])
            assert products and all(0 <= p < n and p != int(mol) for p in products)
    assert all(0 <= r[1] < len(graph["classes"]) for r in graph["reactions"])
