from family_control import extend


def test_family():
    f = ["A", "A", "B", "", "C", "A"]
    assert extend([0.2, 1], f, 0, [1, 2, 3, 4, 5]) == [0.2, 0.4, 0.8, 1]
    assert extend([0.2, 0], f, 3, [0, 1, 2, 4, 5]) == [0.2, 0, 0, 0]
