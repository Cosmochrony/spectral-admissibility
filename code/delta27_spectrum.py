"""Exact spectrum of the declared six-generator Cayley graph of Heis_3(F_3).

Run from any directory: python code/delta27_spectrum.py
Only SymPy is required. No randomness, external data, or output files are used.
"""

from itertools import product

import sympy as sp


def multiply(g, h):
    a, b, c = g
    u, v, w = h
    return ((a + u) % 3, (b + v) % 3, (c + w + a * v) % 3)


def inverse(g):
    a, b, c = g
    return (-a % 3, -b % 3, (-c + a * b) % 3)


def main():
    vertices = list(product(range(3), repeat=3))
    index = {g: i for i, g in enumerate(vertices)}
    x, y = (1, 0, 0), (0, 1, 0)
    xy = multiply(x, y)
    generators = {x, inverse(x), y, inverse(y), xy, inverse(xy)}
    assert len(generators) == 6
    assert {inverse(s) for s in generators} == generators
    conjugacy_stable = all(
        multiply(multiply(h, s), inverse(h)) in generators
        for h in vertices for s in generators
    )
    assert not conjugacy_stable
    adjacency = sp.zeros(27)
    for g in vertices:
        for s in generators:
            adjacency[index[g], index[multiply(g, s)]] += 1
    assert adjacency == adjacency.T
    t = sp.Symbol("t")
    pa = adjacency.charpoly(t).as_expr()
    pl = (6 * sp.eye(27) - adjacency).charpoly(t).as_expr()
    expected_a = t**6 * (t - 6) * (t + 3)**2 * (t**3 - 9*t - 9)**6
    expected_l = t * (t - 9)**2 * (t - 6)**6 * (t**3 - 18*t**2 + 99*t - 153)**6
    assert sp.expand(pa - expected_a) == 0
    assert sp.expand(pl - expected_l) == 0
    # The nine one-dimensional characters account for all linear factors.
    abelian = []
    for a, b in product(range(3), repeat=2):
        mu = sp.simplify(sum(2 * sp.cos(2 * sp.pi * k / 3) for k in (a, b, a + b)))
        abelian.append(mu)
        print(f"abelian ({a},{b}): adjacency {mu}, Laplacian {6-mu}")
    assert sorted(abelian) == [-3, -3, 0, 0, 0, 0, 0, 0, 6]
    # The two conjugate three-dimensional blocks are isospectral (real symmetric operator).
    # Each block is repeated three times in the regular representation.
    print("Conjugacy invariant:", conjugacy_stable)
    print("Adjacency characteristic polynomial:", sp.factor(pa))
    print("Laplacian characteristic polynomial:", sp.factor(pl))
    print("Three-dimensional block adjacency roots:", sp.nroots(t**3 - 9*t - 9))
    print("Three-dimensional block Laplacian roots:", sp.nroots(t**3 - 18*t**2 + 99*t - 153))
    print("Exact regular-spectrum checks passed.")


if __name__ == "__main__":
    main()
