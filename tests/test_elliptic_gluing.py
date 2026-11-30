"""Small-matrix controls for the two new elliptic traits."""

import pytest

from dissect.utils.elliptic_gluing import (
    anti_symplectic_centralizer_count,
    degree_two_self_isogeny_possible,
    frobenius_matrix_mod_three,
    matrix_order_mod_three,
)


@pytest.mark.parametrize("trace,field_size,degrees,order,anti_maps", [
    (1, 1, [1, 1, 1, 1], 2, 24),
    (1, 1, [1, 3], 6, 0),
    (1, 2, [4], 8, 4),
    (0, 1, [2, 2], 4, 4),
])
def test_frobenius_classes_recover_gluing_counts(trace, field_size, degrees, order, anti_maps):
    matrix = frobenius_matrix_mod_three(trace, field_size, degrees)
    assert matrix_order_mod_three(matrix) == order
    assert anti_symplectic_centralizer_count(matrix) == anti_maps


def test_division_pattern_checks_trace_and_determinant():
    with pytest.raises(ValueError, match="disagree"):
        frobenius_matrix_mod_three(1, 1, [4])
    with pytest.raises(ValueError, match="disagree"):
        frobenius_matrix_mod_three(0, 1, [1, 1, 1, 1])


def test_level_two_self_isogeny_special_j_values():
    for j in (1728, 8000, -3375):
        assert degree_two_self_isogeny_possible(j, 101)
    assert not degree_two_self_isogeny_possible(0, 101)
