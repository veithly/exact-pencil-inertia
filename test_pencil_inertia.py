"""The oracle expands the polynomials, then diagonalizes their Bezoutian."""

import itertools
import random
import unittest
from fractions import Fraction

from pencil_inertia import Counts, halfplanes, reflection_profile


def coefficients(roots):
    p = [Fraction(1)]
    for root in roots:
        p = [x - root * y for x, y in zip([0] + p, p + [0])]
    return p


def bezout(a, b):
    # (B(X)A(Y)-A(X)B(Y))/(X-Y) has these coefficients.
    d = len(a)
    p, q = coefficients(a), coefficients(b)
    z = [[Fraction(0)] * d for _ in range(d)]
    for i in range(d - 1, -1, -1):
        for j in range(d):
            z[i][j] = q[i + 1] * p[j] - p[i + 1] * q[j]
            if i + 1 < d and j > 0:
                z[i][j] += z[i + 1][j - 1]
    assert all(z[i][j] == z[j][i] for i in range(d) for j in range(d))
    up = down = 0
    while z:
        ids = range(len(z))
        k = next((i for i in ids if z[i][i]), None)
        if k is not None:
            pivot = z[k][k]
            up += pivot > 0
            down += pivot < 0
            rest = [i for i in ids if i != k]
            z = [[z[i][j] - z[i][k] * z[k][j] / pivot
                  for j in rest] for i in rest]
        else:
            ij = next(((i, j) for i in ids for j in ids if z[i][j]), None)
            if ij is None:
                break
            k, m = ij
            up += 1
            down += 1
            rest = [i for i in ids if i not in ij]
            z = [[z[i][j] - (z[i][k] * z[m][j] + z[i][m] * z[k][j]) / z[k][m]
                  for j in rest] for i in rest]
    return Counts(up, down, len(z))


class Tests(unittest.TestCase):
    def test_orientation(self):
        self.assertEqual(halfplanes([], []), Counts(0, 0, 0))
        self.assertEqual(halfplanes([0], [1]), Counts(1, 0, 0))
        self.assertEqual(halfplanes([1], [0]), Counts(0, 1, 0))
        self.assertEqual(halfplanes([0, 2, 4], [1, 3, 5]), Counts(3, 0, 0))

    def test_multiplicity(self):
        self.assertEqual(halfplanes([1] * 9, [1] * 9), Counts(0, 0, 9))
        self.assertEqual(halfplanes([2] * 4, [2] * 2 + [3] * 2), Counts(1, 1, 2))
        self.assertEqual(halfplanes([3] * 5, [3] * 2 + [2] * 3), Counts(1, 2, 2))
        x = 10**1000
        self.assertEqual(halfplanes([x], [Fraction(x*x+1, x)]), Counts(1, 0, 0))

    def test_bad_inputs(self):
        with self.assertRaises(ValueError):
            halfplanes([1], [])
        for x in (0.1, True, "0", complex(1)):
            with self.assertRaises(TypeError):
                halfplanes([x], [0])
        for bad in (2, -1, 1.0, "1"):
            with self.assertRaises(ValueError):
                reflection_profile([bad])

    def test_exhaustive_oracle(self):
        for degree in range(6):
            rows = list(itertools.combinations_with_replacement((-1, 0, 1), degree))
            for a, b in itertools.product(rows, repeat=2):
                self.assertEqual(halfplanes(reversed(a), iter(b)), bezout(a, b))

    def test_fraction_oracle(self):
        rng = random.Random(4003)
        for _ in range(300):
            d = rng.randrange(1, 10)
            a, b = ([Fraction(rng.randint(-6, 6), rng.randint(1, 5))
                     for _ in range(d)] for _ in range(2))
            self.assertEqual(halfplanes(a, b), bezout(a, b))

    def test_profiles(self):
        for d in range(11):
            for bits in itertools.product(range(2), repeat=d):
                self.assertEqual(len(reflection_profile(bits)), d)
                for k, got in enumerate(reflection_profile(iter(bits))):
                    a = [j for j in range(k + 1) if bits[j]]
                    self.assertEqual(got, halfplanes(a, [k - j for j in a]))

    def test_cell_boundaries(self):
        rng = random.Random(42)
        for d in (63, 64, 65, 16383, 16384, 16385):
            bits = [rng.randrange(2) for _ in range(d)]
            results = reflection_profile(bits)
            for k in (0, d // 2, d - 1):
                a = [j for j in range(k + 1) if bits[j]]
                self.assertEqual(results[k], halfplanes(a, [k - j for j in a]))
            self.assertEqual(reflection_profile([1] * d)[-1], Counts(0, 0, d))


if __name__ == "__main__":
    unittest.main()
