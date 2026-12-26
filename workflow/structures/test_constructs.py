import pytest

from workflow.structures.constructs import classify, norm


def test_supplier_aliases_and_lot_boundaries():
    assert norm("PKC-β2") == norm("PKC.beta2")
    assert norm("LYNA") != norm("LYNB")
    assert classify("14-616", "2-end", "related SKU 14-616M") == "related_only"
    assert classify("PV4210", "809-1153 +9", "GST") == "catalog"
    assert classify("40611", "unresolved", "invalid length") == "conflict"
    assert classify("P2251", "", "") == "identity_only"
    with pytest.raises(ValueError):
        classify("", "", "")
