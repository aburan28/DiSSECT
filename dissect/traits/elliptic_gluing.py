"""Rational 2-torsion self-gluing and 3-torsion anti-isometries."""

from dissect.traits import Trait
from dissect.utils.elliptic_gluing import (
    anti_symplectic_centralizer_count,
    degree_two_self_isogeny_possible,
    frobenius_matrix_mod_three,
    matrix_order_mod_three,
)


class EllipticGluingTrait(Trait):
    NAME = "elliptic_gluing"
    DESCRIPTION = "Division-factor patterns and rational 2- and 3-self-gluing conditions."
    OUTPUT = {
        "status": (str, "ok or unsupported"),
        "reason": (str, "Reason when unsupported"),
        "two_division_factor_degrees": (list, "Frobenius orbits of nonzero geometric 2-torsion"),
        "two_cyclic_self_gluing_maps": (int, "Two nonidentity 2-torsion self-maps when the cubic is irreducible"),
        "two_cyclic_smooth_genus_two": (int, "A cyclic 2-gluing gives a smooth genus-two Jacobian; excludes j=0"),
        "three_division_factor_degrees": (list, "Frobenius orbits of cyclic order-three subgroups"),
        "rational_three_isogeny_kernels": (int, "Number of rational cyclic order-three subgroups"),
        "frobenius_matrix_mod_three": (list, "Representative of Frobenius on E[3]"),
        "full_three_torsion_extension_degree": (int, "Exact order of Frobenius on E[3]"),
        "rational_three_anti_symplectic_maps": (int, "Frobenius-commuting anti-isometries of E[3]"),
        "degree_two_self_isogeny_possible": (int, "Whether Phi_2(j,j) vanishes in the base field"),
        "smooth_three_self_gluings_certified": (int, "All counted maps when Phi_2(j,j) is nonzero; null otherwise"),
    }

    def compute(self, curve, params):
        result = dict.fromkeys(self.OUTPUT)
        if not curve.is_over_prime() or int(curve.q()) <= 3:
            return dict(result, status="unsupported", reason="Requires a prime field of characteristic greater than three")

        from sage.all import PolynomialRing

        elliptic = curve.ec()
        a1, a2, a3, a, b = elliptic.a_invariants()
        if a1 or a2 or a3:
            return dict(result, status="unsupported", reason="Requires a short Weierstrass model")
        field = curve.field()
        ring = PolynomialRing(field, "x")
        x = ring.gen()
        two_factors = sorted(int(factor.degree()) for factor, multiplicity in
                             (x**3 + a*x + b).factor() for _ in range(int(multiplicity)))
        three_factors = sorted(int(factor.degree()) for factor, multiplicity in
                               elliptic.division_polynomial(3).factor() for _ in range(int(multiplicity)))
        trace = int(curve.trace())
        if int(curve.q()) + 1 - trace != int(curve.cardinality()):
            raise ValueError("Curve trace and order metadata disagree")
        frobenius = frobenius_matrix_mod_three(trace, curve.q(), three_factors)
        anti_maps = anti_symplectic_centralizer_count(frobenius)
        j = int(elliptic.j_invariant())
        self_two = degree_two_self_isogeny_possible(j, curve.q())
        cyclic_two = two_factors == [3]
        result.update({
            "status": "ok", "reason": None,
            "two_division_factor_degrees": two_factors,
            "two_cyclic_self_gluing_maps": 2 if cyclic_two else 0,
            "two_cyclic_smooth_genus_two": int(cyclic_two and j != 0),
            "three_division_factor_degrees": three_factors,
            "rational_three_isogeny_kernels": three_factors.count(1),
            "frobenius_matrix_mod_three": [list(row) for row in frobenius],
            "full_three_torsion_extension_degree": matrix_order_mod_three(frobenius),
            "rational_three_anti_symplectic_maps": anti_maps,
            "degree_two_self_isogeny_possible": int(self_two),
            "smooth_three_self_gluings_certified": 0 if anti_maps == 0 else (None if self_two else anti_maps),
        })
        return result
