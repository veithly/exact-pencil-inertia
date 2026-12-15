# Exact Pencil Inertia

Count how many roots of **A + i B** lie above, below, or on the real axis.
A and B must be monic real-rooted polynomials of the same degree. Supply
their complete root lists, including multiplicities, as Python integers or
`fractions.Fraction` values. No tolerance, coefficient expansion, or complex
root finder is needed.

Python 3.9+, standard library only. Copy `pencil_inertia.py` into your project.

```pycon
>>> from pencil_inertia import halfplanes, reflection_profile
>>> halfplanes([0, 2, 4], [1, 3, 5])
Counts(upper=3, lower=0, real=0)
>>> halfplanes([2, 2, 2, 2], [2, 2, 3, 3])
Counts(upper=1, lower=1, real=2)
>>> reflection_profile([1, 0, 1, 1])[-1]
Counts(upper=0, lower=1, real=2)

```

## Algorithms

- **Single pencil.** Cancel common roots with their minimum multiplicity.
  In the sorted merge of the remaining lists, give indices 0, 1, 2, ...
  alternating signs +1, -1, +1, ... . The sum of the signs at A positions
  is the upper count minus the lower count. Even-length runs of one label
  contribute zero, so there is no need to expand the sorted residual lists.
  For N input entries and D distinct keys, the algorithm uses O(N + D log D)
  expected operations and O(D) storage, ignoring rational bit costs.
- **Why the sign works.** After cancellation there are no real zeros.
  A continuous argument along the real axis changes by +π per upper root
  and -π per lower root, with multiplicity. At each simple A zero the
  argument crosses π/2 modulo π in the direction of -A′B. The signs of the
  real factors give exactly the alternating convention above. A repeated
  A zero of even order only touches the level; odd orders cross once,
  as obtained by summing their run. The endpoints have the same argument
  modulo π because both polynomials are monic of the same degree.
- **All reflected prefixes.** For each k, take S to be the selected
  indices through k, and the second list to be k-S. The result at index
  k equals `halfplanes(S, [k-j for j in S])`. A pair of integer products
  computes these counts for every k simultaneously. Coefficients are
  stored in byte-aligned cells wider than the largest possible value.
  This uses linear many cells and two multiplications on O(N log N)-bit
  operands. The first results help explain the indexing:
  `reflection_profile([1, 0])` compares [0] with [0], then [0] with [1].

## Verification

```sh
python3 -B -m doctest README.md
python3 -B -m unittest -v
```

The independent oracle constructs a symmetric Bézout matrix from expanded
polynomials and computes its inertia by rational congruence elimination,
including 2×2 pivots. Tests cover 812 exhaustive multiset pairs and 300
seeded rational pairs. All 2,047 bit strings through length 10 and larger
cell-width transitions are also checked.

MIT license.
