"""Small-prime Frobenius calculations for elliptic self-gluing.

The matrix helpers deliberately use ordinary integers, so their conclusions
can be tested independently of Sage's elliptic-curve implementation.
"""

from math import lcm


def _mul(left, right):
    return tuple(tuple(sum(left[i][k] * right[k][j] for k in range(2)) % 3
                       for j in range(2)) for i in range(2))


def matrix_order_mod_three(matrix):
    """Order of an element of GL(2,3); 48 is the group order."""
    identity = ((1, 0), (0, 1))
    power = identity
    for degree in range(1, 49):
        power = _mul(power, matrix)
        if power == identity:
            return degree
    raise ValueError("The supplied matrix is not invertible over F_3")


def projective_cycle_degrees(matrix):
    """Cycle degrees of Frobenius on the four lines of F_3 squared."""
    lines = ((1, 0), (0, 1), (1, 1), (1, 2))
    permutation = []
    for x, y in lines:
        a = (matrix[0][0] * x + matrix[0][1] * y) % 3
        b = (matrix[1][0] * x + matrix[1][1] * y) % 3
        image = (1, b * pow(a, -1, 3) % 3) if a else (0, 1)
        permutation.append(lines.index(image))
    seen, degrees = set(), []
    for start in range(4):
        if start in seen:
            continue
        current, length = start, 0
        while current not in seen:
            seen.add(current)
            length += 1
            current = permutation[current]
        degrees.append(length)
    return sorted(degrees)


def frobenius_matrix_mod_three(trace, field_size, factor_degrees):
    """Recover the mod-3 conjugacy class from trace and 3-isogeny kernels.

    A characteristic polynomial with repeated root cannot distinguish a
    scalar from a Jordan block. All four projective lines are fixed exactly
    in the scalar case; the 3-division factor degrees resolve that ambiguity.
    """
    trace, field_size = int(trace) % 3, int(field_size) % 3
    if field_size == 0:
        raise ValueError("Characteristic three has non-etale 3-torsion")
    if sorted(factor_degrees) == [1, 1, 1, 1]:
        eigenvalue = 2 * trace % 3
        if eigenvalue * eigenvalue % 3 != field_size:
            raise ValueError("Scalar Frobenius disagrees with the field size")
        matrix = ((eigenvalue, 0), (0, eigenvalue))
    else:
        matrix = ((0, -field_size % 3), (1, trace))
    if projective_cycle_degrees(matrix) != sorted(factor_degrees):
        raise ValueError("3-division factors disagree with the supplied trace")
    return matrix


def anti_symplectic_centralizer_count(frobenius):
    """Count rational anti-isometries E[3] -> E[3].

    In dimension two the Weil-pairing multiplier is the determinant, so
    anti-symplectic means determinant -1 = 2 modulo three.
    """
    count = 0
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    matrix = ((a, b), (c, d))
                    if (a * d - b * c) % 3 == 2 and _mul(matrix, frobenius) == _mul(frobenius, matrix):
                        count += 1
    return count


def degree_two_self_isogeny_possible(j, characteristic):
    """Evaluate the classical level-two modular polynomial at (j,j)."""
    j = int(j) % int(characteristic)
    value = (-j**4 + 2978*j**3 + 40449375*j**2
             + 17496000000*j - 157464000000000)
    return value % int(characteristic) == 0


def semisimple_torsion_degree(polynomial, ell=3):
    """Return the semisimple order and a certified full-module upper bound.

    ``polynomial`` is the Frobenius characteristic polynomial over F_ell.
    Its characteristic polynomial alone may not determine Jordan blocks.
    """
    if ell != 3:
        raise ValueError("Only 3-torsion is used by the cover trait")
    from dissect.utils.jacobian_profiles import polynomial_power_mod

    factors = list(polynomial.factor())
    order = lcm(*(ell**int(f.degree()) - 1 for f, _ in factors))
    variable = polynomial.parent().gen()
    radical = polynomial.parent().one()
    for factor, _ in factors:
        radical *= factor
    for prime in _prime_divisors(order):
        while order % prime == 0 and polynomial_power_mod(variable, order // prime, radical) == 1:
            order //= prime
    max_multiplicity = max(int(multiplicity) for _, multiplicity in factors)
    unipotent_bound = 1
    while unipotent_bound < max_multiplicity:
        unipotent_bound *= ell
    return order, order * unipotent_bound


def _prime_divisors(number):
    result, divisor = [], 2
    while divisor * divisor <= number:
        if number % divisor == 0:
            result.append(divisor)
            while number % divisor == 0:
                number //= divisor
        divisor += 1
    if number > 1:
        result.append(number)
    return result
