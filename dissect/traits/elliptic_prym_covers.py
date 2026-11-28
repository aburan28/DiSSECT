"""Explicit genus-three double covers of an elliptic curve and Prym data."""

from math import lcm

from dissect.traits import Trait
from dissect.utils.elliptic_gluing import semisimple_torsion_degree


class EllipticPrymCoversTrait(Trait):
    NAME = "elliptic_prym_covers"
    DESCRIPTION = "Explicit genus-three double covers, genus-two Prym quotients, and certified 3-torsion field-degree score."
    INPUT = {
        "d_start": (int, "First cover parameter"),
        "d_count": (int, "Number of consecutive cover parameters"),
        "compute_score": (int, "1 to compute the 3-torsion score when feasible"),
        "max_field_size": (int, "Largest field for genus-two zeta arithmetic"),
        "max_point_work": (int, "Largest q-squared point-count budget"),
    }
    DEFAULT_PARAMS = {"d_start": [0], "d_count": [8], "compute_score": [1],
                      "max_field_size": [4096], "max_point_work": [2000000]}
    OUTPUT = {
        "status": (str, "ok, partial, or unsupported"),
        "reason": (str, "Reason for incomplete score or unsupported model"),
        "model_a": (int, "Short Weierstrass a coefficient in the supplied model"),
        "model_b": (int, "Short Weierstrass b coefficient in the supplied model"),
        "elliptic_full_three_torsion_degree": (int, "Exact Frobenius order on E[3]"),
        "cover_count": (int, "Number of requested cover parameters"),
        "smooth_cover_count": (int, "Number of smooth genus-three and genus-two model pairs"),
        "covers": (list, "Exact H and complementary D equations and per-cover torsion bounds"),
        "score": (int, "Sum of exact full J(H)[3] degrees, or null if unproved"),
        "score_lower_bound": (int, "Sum of divisibility lower bounds when all covers are smooth and counted"),
        "score_upper_bound": (int, "Sum of certified upper bounds when all covers are smooth and counted"),
        "score_status": (str, "exact, ambiguous_module, resource_limit, singular_cover, or not_requested"),
    }

    def compute(self, curve, params):
        result = dict.fromkeys(self.OUTPUT)
        if not curve.is_over_prime() or int(curve.q()) <= 3:
            return dict(result, status="unsupported", reason="Requires a prime field of characteristic greater than three")
        d_start = params.get("d_start", 0)
        d_count = params.get("d_count", 8)
        compute_score = params.get("compute_score", 1)
        max_field_size = params.get("max_field_size", 4096)
        max_point_work = params.get("max_point_work", 2000000)
        if not isinstance(d_start, int) or d_start < 0 or not isinstance(d_count, int) or not 1 <= d_count <= 64:
            raise ValueError("d_start must be nonnegative and d_count must be between 1 and 64")
        if compute_score not in (0, 1) or max_field_size < 1 or max_point_work < 1:
            raise ValueError("Invalid score flag or resource bound")

        from sage.all import GF, PolynomialRing
        from dissect.traits.elliptic_gluing import EllipticGluingTrait
        from dissect.utils.curve_factory import curve_from_dict
        from dissect.utils.curve_analysis import l_polynomial

        elliptic = curve.ec()
        a1, a2, a3, a, b = elliptic.a_invariants()
        if a1 or a2 or a3:
            return dict(result, status="unsupported", reason="Requires a short Weierstrass model")
        field = curve.field()
        ring = PolynomialRing(field, "u")
        u = ring.gen()
        t_ring = PolynomialRing(field, "t")
        t = t_ring.gen()
        q = int(curve.q())
        elliptic_degree = None
        if compute_score:
            gluing = EllipticGluingTrait()(curve)
            if gluing["status"] != "ok":
                return dict(result, status="unsupported", reason=gluing["reason"])
            elliptic_degree = gluing["full_three_torsion_extension_degree"]

        rows, lower_sum, upper_sum = [], 0, 0
        score_state = "exact" if compute_score else "not_requested"
        for d in range(d_start, d_start + d_count):
            delta = field(d)
            F = (u + delta)**3 + a*(u + delta)*(u - 1)**2 + b*(u - 1)**3
            H = (t**2 - 1) * ((t**2 + delta)**3
                                 + a*(t**2 + delta)*(t**2 - 1)**2
                                 + b*(t**2 - 1)**3)
            D = u*(u - 1)*F
            smooth = (F.degree() == 3 and H.degree() == 8 and D.degree() == 5
                      and H.is_squarefree() and D.is_squarefree())
            row = {"d": d, "smooth": int(smooth),
                   "cover_f": [int(c) for c in H],
                   "prym_quotient_f": [int(c) for c in D],
                   "cover_genus": 3 if smooth else None,
                   "prym_quotient_genus": 2 if smooth else None,
                   "product_isogeny_degree": 8 if smooth else None,
                   "torsion_status": None, "full_three_torsion_degree": None,
                   "degree_lower_bound": None, "degree_upper_bound": None}
            if not smooth:
                row["torsion_status"] = "singular_cover"
                score_state = "singular_cover"
            elif not compute_score:
                row["torsion_status"] = "not_requested"
            elif q > max_field_size or q*q > max_point_work:
                row["torsion_status"] = "resource_limit"
                if score_state == "exact":
                    score_state = "resource_limit"
            else:
                model = {"name": "%s-prym-%d" % (curve.name(), d), "category": curve.category(),
                         "form": "Hyperelliptic", "field": {"type": "Prime", "p": q, "bits": q.bit_length()},
                         "params": {"f": [int(c) for c in D]}}
                prym_quotient = curve_from_dict(model)
                L = l_polynomial(prym_quotient, {"max_field_size": max_field_size,
                                                 "max_genus": 2, "max_point_work": max_point_work})
                reduced = PolynomialRing(GF(3), "T")([int(c) for c in reversed(list(L))])
                semisimple, upper = semisimple_torsion_degree(reduced)
                lower_degree = lcm(elliptic_degree, semisimple)
                upper_degree = lcm(elliptic_degree, upper)
                row.update(degree_lower_bound=lower_degree, degree_upper_bound=upper_degree,
                           torsion_status="exact" if lower_degree == upper_degree else "ambiguous_module",
                           full_three_torsion_degree=lower_degree if lower_degree == upper_degree else None)
                lower_sum += lower_degree
                upper_sum += upper_degree
                if lower_degree != upper_degree and score_state == "exact":
                    score_state = "ambiguous_module"
            rows.append(row)

        complete_bounds = all(row["degree_lower_bound"] is not None for row in rows)
        result.update({"status": "ok" if score_state in ("exact", "not_requested") else "partial",
                       "reason": None if score_state in ("exact", "not_requested") else score_state,
                       "model_a": int(a), "model_b": int(b),
                       "elliptic_full_three_torsion_degree": elliptic_degree,
                       "cover_count": d_count, "smooth_cover_count": sum(row["smooth"] for row in rows),
                       "covers": rows, "score": lower_sum if score_state == "exact" else None,
                       "score_lower_bound": lower_sum if complete_bounds else None,
                       "score_upper_bound": upper_sum if complete_bounds else None,
                       "score_status": score_state})
        return result
