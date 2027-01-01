"""Exact linear spin-two equations on a null-dust pp wave, no dependencies.

Use coordinates (u,v,x,y), ds² = -du dv + dx² + dy² + H(u,x,y) du².
A and B denote the transverse perturbations h_xx and h_xy, including a
common small parameter and exp(lambda v), lambda = i omega != 0.
Products of two perturbations vanish in the first-order algebra. H and
the fixed dust density are independent of v and need not be small.

Compute the full coordinate Ricci tensor of the perturbed metric. No
equation of motion or harmonicity of H is imposed on the formal derivatives.
Compare the result with the divergence completion of two scalar operators.
"""
from fractions import Fraction as Q
from itertools import product

U, V, X, Y = range(4)
ALL = range(4)
SCREEN = (X, Y)
HALF = Q(1, 2)


def linear(factors):
    return any(name in ("A", "B") for name, _ in factors)


class Poly(dict):
    """Map (power of lambda, sorted differentiated fields) to rational coefficients."""

    def add(self, power, factors, value):
        key = power, tuple(sorted(factors))
        total = self.get(key, 0) + value
        if total:
            self[key] = total
        else:
            self.pop(key, None)

    def __add__(self, other):
        result = Poly(self)
        for (p, f), c in polynomial(other).items():
            result.add(p, f, c)
        return result

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        result = Poly()
        for (p, f), c in self.items():
            for (q, g), d in polynomial(other).items():
                if not (linear(f) and linear(g)):
                    result.add(p + q, f + g, c * d)
        return result

    __rmul__ = __mul__


def polynomial(value):
    if isinstance(value, Poly):
        return value
    if not isinstance(value, (int, Q)):
        raise TypeError("expected exact rational coefficient")
    return Poly({(0, ()): Q(value)}) if value else Poly()


def field(name):
    return Poly({(0, ((name, ()),)): Q(1)})


def derivative(i, value):
    ans = Poly()
    for (power, factors), coeff in polynomial(value).items():
        if i == V:
            if linear(factors):
                ans.add(power + 1, factors, coeff)
            continue
        for j, (name, indices) in enumerate(factors):
            jet = name, tuple(sorted(indices + (i,)))
            ans.add(power, factors[:j] + (jet,) + factors[j+1:], coeff)
    return ans


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def matrix(entry):
    return [[polynomial(entry(i, j)) for j in ALL] for i in ALL]


def complete(a, b):
    """h_v* = 0. Solve 2 lambda h_u* = sum_i partial_i h_i*."""
    h = matrix(lambda i, j: 0)
    h[X][X], h[Y][Y] = a, -a
    h[X][Y] = h[Y][X] = b
    inv = Poly({(-1, ()): HALF})
    for j in (X, Y, U):
        h[U][j] = h[j][U] = inv * sum(derivative(i, h[i][j]) for i in SCREEN)
    return h


def divergence(tensor, inverse, gamma, j):
    return sum(inverse[a][b] * (
        derivative(a, tensor[b][j]) - sum(
            gamma[c][a][b]*tensor[c][j] + gamma[c][a][j]*tensor[b][c]
            for c in ALL)) for a, b in product(ALL, repeat=2))


def main():
    H, A, B, density = map(field, ("H", "A", "B", "rho"))
    h = complete(A, B)
    base = [[H, -HALF, 0, 0], [-HALF, 0, 0, 0],
            [0, 0, 1, 0], [0, 0, 0, 1]]
    background_inverse = matrix(
        lambda i, j: -2 if (i, j) in ((U, V), (V, U)) else int(i == j and i in SCREEN))
    background_inverse[V][V] = -4*H
    g = matrix(lambda i, j: h[i][j] + base[i][j])
    inv = matrix(lambda i, j: background_inverse[i][j] - sum(
        background_inverse[i][a]*h[a][b]*background_inverse[b][j]
        for a, b in product(ALL, repeat=2)))
    for i, j in product(ALL, repeat=2):
        check(sum(inv[i][k]*g[k][j] for k in ALL) == polynomial(int(i == j)),
              "metric inverse")
    gamma = [matrix(lambda i, j: HALF * sum(inv[a][k] * (
        derivative(i, g[k][j]) + derivative(j, g[k][i]) - derivative(k, g[i][j]))
        for k in ALL)) for a in ALL]
    dust = matrix(lambda i, j: density if i == j == U else 0)
    check(not sum(inv[i][j]*h[i][j] for i, j in product(ALL, repeat=2)), "trace")
    check(not inv[U][U], "dust covector must remain null")
    for j in ALL:
        check(not divergence(h, inv, gamma, j), "divergence of perturbation")
        check(not divergence(dust, inv, gamma, j), "fixed dust conservation")
    print("Exact metric inverse, trace, divergence and fixed null dust conservation passed.")

    ric = matrix(lambda i, j: sum(
        derivative(a, gamma[a][i][j]) - derivative(j, gamma[a][i][a])
        + sum(gamma[a][a][b]*gamma[b][i][j] - gamma[a][j][b]*gamma[b][i][a]
              for b in ALL) for a in ALL))
    scalar = sum(inv[i][j]*ric[i][j] for i, j in product(ALL, repeat=2))
    check(not scalar, "scalar curvature")

    def lap(f):
        return sum(derivative(i, derivative(i, f)) for i in SCREEN)

    def residual(f):
        wave = lap(f) - 4*derivative(U, derivative(V, f)) - 4*H*derivative(V, derivative(V, f))
        return -HALF*wave

    expected = complete(residual(A), residual(B))
    expected[U][U] -= HALF*lap(H)
    for i, j in product(ALL, repeat=2):
        check(ric[i][j] == expected[i][j], f"Ricci residual at {(i, j)}")
    print("All 16 Ricci components agree off shell. Scalar curvature is zero.")
    print("Background Ric_uu = -Laplacian(H)/2. Each transverse residual is -Box(h)/2.")
    # Explicit presence checks ensure that gradient and second-derivative terms
    # did not disappear by assuming a constant or vacuum background.
    check(any(("H", (X,)) in f for _, f in ric[U][X]), "missing gradient coupling")
    check(any(("H", (X, X)) in f and linear(f) for _, f in ric[U][U]),
          "missing Hessian coupling")
    check(any(("H", ()) in f for _, f in ric[X][Y]), "missing mode potential")
    print("Gradient, Hessian and mode-potential terms present. Nonzero v frequency only.")


if __name__ == "__main__":
    main()
