"""End-to-end curve controls; run with sage -python -m pytest."""

import json
from pathlib import Path

import pytest

pytest.importorskip("sage.all")

from dissect.traits import TRAITS
from dissect.utils.curve_factory import curve_from_dict


ROOT = Path(__file__).resolve().parents[1]
NIST = json.loads((ROOT / "examples/nist_gluing_curves.json").read_text())["curves"]


@pytest.mark.parametrize("record,degrees,kernels,maps,extension", [
    (NIST[0], [4], 0, 4, 8),
    (NIST[1], [1, 1, 1, 1], 4, 24, 2),
    (NIST[2], [1, 3], 1, 0, 6),
    (NIST[3], [4], 0, 4, 8),
    (NIST[4], [2, 2], 0, 4, 4),
])
def test_all_five_nist_curves(record, degrees, kernels, maps, extension):
    curve = curve_from_dict(record)
    result = TRAITS["elliptic_gluing"](curve)
    assert result["status"] == "ok"
    assert result["two_division_factor_degrees"] == [3]
    assert result["two_cyclic_self_gluing_maps"] == 2
    assert result["two_cyclic_smooth_genus_two"] == 1
    assert result["three_division_factor_degrees"] == degrees
    assert result["rational_three_isogeny_kernels"] == kernels
    assert result["rational_three_anti_symplectic_maps"] == maps
    assert result["full_three_torsion_extension_degree"] == extension
    assert result["degree_two_self_isogeny_possible"] == 0
    assert result["smooth_three_self_gluings_certified"] == maps


def test_nist_prym_models_are_constructed_without_claiming_an_uncomputed_score():
    for record in NIST:
        curve = curve_from_dict(record)
        result = TRAITS["elliptic_prym_covers"](curve, compute_score=0)
        assert result["status"] == "ok"
        assert result["score_status"] == "not_requested"
        assert result["score"] is None
        assert result["cover_count"] == result["smooth_cover_count"] == 8
        assert all(row["cover_genus"] == 3 and row["prym_quotient_genus"] == 2
                   for row in result["covers"])


def test_exact_one_cover_score_on_small_curve():
    curve = curve_from_dict({
        "name": "small-prym-control", "category": "gluing_examples", "form": "Weierstrass",
        "field": {"type": "Prime", "p": 11, "bits": 4},
        "params": {"a": {"raw": "-3"}, "b": {"raw": "1"}},
        "order": 17, "cofactor": 1,
    })
    result = TRAITS["elliptic_prym_covers"](curve, d_start=1, d_count=1)
    assert result["status"] == "ok"
    assert result["score_status"] == "exact"
    assert result["smooth_cover_count"] == 1
    # Independent counts of D_1 over F_11 and F_121 are 11 and 157.
    # They give a squarefree mod-3 Weil polynomial with 3-torsion degree 20;
    # E[3] has degree 8, so the full cover degree is lcm(8,20)=40.
    assert result["score"] == result["score_lower_bound"] == result["score_upper_bound"] == 40

    unresolved = TRAITS["elliptic_prym_covers"](curve, d_start=0, d_count=1)
    assert unresolved["status"] == "partial"
    assert unresolved["score_status"] == "ambiguous_module"
    assert unresolved["score"] is None
    assert unresolved["score_lower_bound"] == 8
    assert unresolved["score_upper_bound"] == 24


def test_large_field_retains_models_and_marks_score_uncomputed():
    curve = curve_from_dict(NIST[2])
    result = TRAITS["elliptic_prym_covers"](curve, d_count=1)
    assert result["status"] == "partial"
    assert result["score_status"] == "resource_limit"
    assert result["score"] is None
    assert result["covers"][0]["smooth"] == 1


def test_j_zero_cyclic_two_gluings_are_reducible():
    curve = curve_from_dict({
        "name": "j-zero-control", "category": "gluing_examples", "form": "Weierstrass",
        "field": {"type": "Prime", "p": 13, "bits": 4},
        "params": {"a": {"raw": "0"}, "b": {"raw": "2"}},
        "order": 19, "cofactor": 1,
    })
    result = TRAITS["elliptic_gluing"](curve)
    assert result["two_division_factor_degrees"] == [3]
    assert result["two_cyclic_self_gluing_maps"] == 2
    assert result["two_cyclic_smooth_genus_two"] == 0
