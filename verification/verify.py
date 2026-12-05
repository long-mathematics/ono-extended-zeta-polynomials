"""Exact checks for the proof of Ono's extended zeta-polynomial conjecture.

Run with Python 3.11+ and SymPy 1.14.0. No floating-point roots are used.
"""

from math import factorial

from sympy import I, Poly, QQ, QQ_I, Rational, resultant, symbols

x, a, z = symbols("x a z")


def weight(m, k):
    return Rational(factorial(3*m-k) * factorial(m+k),
                    factorial(3*m) * factorial(m))


def original_coefficients(m, alpha):
    """Ono's introductory factorial sum, with its nonnegative index bounds."""
    result = []
    for k in range(2*m + 1):
        terms = sum(
            Rational(3**(k-2*j), factorial(j)*factorial(k-2*j)*factorial(m-k+j))
            * alpha**j
            for j in range(max(0, k-m), k//2 + 1)
        )
        result.append(Rational(factorial(3*m-k)*factorial(m+k), factorial(3*m))
                      * terms)
    return result


def trace_polynomial(coefficients, m, scale, variable):
    """Use S_j=(1/T)^j+(scale*T)^j in the variable 1/T+scale*T."""
    previous = variable.one.mul_ground(2)
    current = variable
    result = variable.one * coefficients[m]
    for j in range(1, m+1):
        result += current * coefficients[m-j]
        previous, current = current, variable * current - scale * previous
    return result


def check_parameter_equation(m):
    variable = Poly(x, x, a, domain=QQ)
    parameter = Poly(a, x, a, domain=QQ)
    input_polynomial = Poly((1+a*z+z**2)**m, z)
    coefficients = [
        Poly(weight(m, k)*input_polynomial.nth(k), x, a, domain=QQ)
        for k in range(2*m+1)
    ]
    assert coefficients == coefficients[::-1], m
    q = trace_polynomial(coefficients, m, 1, variable)
    derivative = q.diff(x)
    lhs = (2*m+1)*(parameter**2-4)*q.diff(a)
    rhs = ((variable-parameter)*(variable**2-4)*derivative.diff(x)
           + ((m+2)*variable**2-parameter*variable-4*(m+1))*derivative
           + m*(2*m+1)*(parameter-variable)*q)
    assert lhs == rhs, f"parameter equation, m={m}"
    assert q.degree(x) == m and q.coeff_monomial(x**m) == 1, m
    assert all((i+j-m) % 2 == 0 for (i, j), _ in q.terms()), m


def check_endpoint(m):
    """Compare two full polynomials over Q(i), allowing an overall scalar."""
    u = Poly(x, x, domain=QQ_I)
    denominator = 1 - 2*u + 2*u**2  # D(sqrt(2)*u)
    numerator = u.one
    pole_order = 1
    for shift in range(1, 4*m+2):
        if shift % 4 == 1:
            continue
        assert 2*pole_order - numerator.degree() >= shift, (m, shift)
        numerator = ((u*numerator.diff() + shift*numerator)*denominator
                     - pole_order*u*numerator*denominator.diff())
        pole_order += 1
    assert pole_order == 3*m+1 and numerator.gcd(denominator).degree() == 0

    # At alpha=2, T = ((1+i)/2 - u) / (1-(1+i)*u).
    upper = u.one.mul_ground((1+I)/2) - u
    lower = 1 - u.mul_ground(1+I)
    transformed = u.zero
    for k, coefficient in enumerate(original_coefficients(m, 2)):
        transformed += (upper**k * lower**(2*m-k)).mul_ground(coefficient)
    assert not transformed.is_zero and not numerator.is_zero
    assert numerator.monic() == transformed.monic(), f"endpoint, m={m}"


def closed_interval_count(polynomial, left, right):
    """Count real roots in a closed rational interval with multiplicity."""
    total = 0
    for factor, multiplicity in polynomial.sqf_list()[1]:
        endpoints = 0
        for boundary in (left, right):
            if factor.eval(boundary) == 0:
                factor = factor.exquo(Poly(x-boundary, x, domain=QQ))
                endpoints += 1
        interior = factor.count_roots(left, right) if factor.degree() > 0 else 0
        total += multiplicity * (endpoints + interior)
    return total


def check_circle_by_sturm(coefficients, m, scale):
    """The conjugate-product trick keeps the critical endpoints rational."""
    u = Poly(x, x, domain=QQ)
    assert all(coefficients[m+j] == scale**j * coefficients[m-j]
               for j in range(m+1))
    q = trace_polynomial(coefficients, m, scale, u)
    product = q * q.compose(-u)
    assert all(k % 2 == 0 for (k,), _ in product.terms())
    squared = Poly.from_dict({(k//2,): c for (k,), c in product.terms()},
                             x, domain=QQ)
    assert squared.degree() == m
    # Each root s of q gives a root s^2, with multiplicities accumulated.
    # 0 <= s^2 <= 4*scale is equivalent to s real, |s| <= 2*sqrt(scale).
    return closed_interval_count(squared, 0, 4*scale)


def check_whole_positive_range(m):
    """Certify the entire alpha half-line by elimination in a fixed degree."""
    alpha = symbols("alpha")
    coefficient_ring = QQ.poly_ring(alpha)
    variable = Poly(x, x, domain=coefficient_ring)
    coefficients = original_coefficients(m, alpha)
    q = trace_polynomial(coefficients, m, alpha, variable)
    assert q.degree() == m and q.LC() == 1
    collision = Poly(q.discriminant(), alpha, domain=QQ)
    boundary = Poly(resultant(q.as_expr(), x**2-4*alpha, x), alpha, domain=QQ)
    # At alpha=2 all m trace roots lie in the interval. Each obstruction
    # has one strict coefficient sign in the variable alpha-2.
    assert check_circle_by_sturm(original_coefficients(m, 2), m, 2) == m
    for obstruction in (collision, boundary):
        shifted = obstruction.shift(2).monic()
        assert all(value > 0 for value in shifted.all_coeffs()), m


def check_original_scaling(m):
    # Use alpha=b^2 with b indeterminate, so the comparison is symbolic.
    b = a
    raw = Poly((1+3*z+b**2*z**2)**m, z)
    normalized = Poly((1+3*z/b+z**2)**m, z)
    for k, original in enumerate(original_coefficients(m, b**2)):
        assert (original-weight(m, k)*raw.nth(k)).expand() == 0
        assert (original-weight(m, k)*normalized.nth(k)*b**k).expand() == 0


def main():
    for m in range(15):
        check_parameter_equation(m)
    print("Parameter equation, degree and symmetry: m = 0..14, symbolic a.")
    for m in range(9):
        check_original_scaling(m)
    print("Ono's original coefficients and symbolic rescaling: m = 0..8.")
    for m in range(1, 13):
        check_endpoint(m)
    print("Type I Cayley numerator versus Euler product: m = 1..12, exact Q(i).")

    parameters = (2, Rational(20001, 10000), Rational(41, 20), Rational(17, 8),
                  Rational(11, 5), Rational(22499, 10000), Rational(9, 4), 3, 9, 100)
    for m in range(1, 17):
        for alpha in parameters:
            count = check_circle_by_sturm(original_coefficients(m, alpha), m, alpha)
            assert count == m, (m, alpha, count)
        raw = Poly((1+z**2)**m, z)
        zero_parameter = [weight(m, k)*raw.nth(k) for k in range(2*m+1)]
        assert check_circle_by_sturm(zero_parameter, m, 1) == m
    print("Exact circle counts: 160 positive-alpha cases and 16 cases at a = 0.")

    for m in range(1, 13):
        check_whole_positive_range(m)
    print("Whole half-line alpha >= 2: discriminant and boundary certificates, m = 1..12.")

    u = Poly(x, x, domain=QQ)
    assert closed_interval_count(u**2*(u-4)**3*(u-2)*(u+1), 0, 4) == 6
    assert check_circle_by_sturm(original_coefficients(1, 1), 1, 1) == 1
    assert check_circle_by_sturm(original_coefficients(1, Rational(1, 2)),
                                 1, Rational(1, 2)) == 0
    assert original_coefficients(1, -2) == [1, 2, -2]
    negative_example = 1 + 2*u - 2*u**2
    assert negative_example.count_roots(-1, 0) == 1
    assert negative_example.count_roots(1, 2) == 1
    print("Controls passed: multiplicities, boundary roots, failure beyond range, alpha = -2.")


if __name__ == "__main__":
    main()
