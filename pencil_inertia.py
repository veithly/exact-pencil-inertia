"""Exact half-plane inertia for A + i B from the real roots of A and B."""

from collections import Counter
from fractions import Fraction
from typing import Iterable, NamedTuple, Union

Scalar = Union[int, Fraction]


class Counts(NamedTuple):
    """Root counts including algebraic multiplicities."""

    upper: int
    lower: int
    real: int


def _counts(degree: int, common: int, signature: int) -> Counts:
    nonreal = degree - common
    if abs(signature) > nonreal or (nonreal + signature) % 2:
        raise ArithmeticError("inconsistent root signature")
    return Counts((nonreal + signature) // 2, (nonreal - signature) // 2, common)


def halfplanes(a: Iterable[Scalar], b: Iterable[Scalar]) -> Counts:
    """Count roots of A + i B for monic A, B of the same degree.

    Provide the full input root lists, with multiplicity, in any order.
    Integers and fractions.Fraction values are accepted; floats are not.
    """
    net = Counter()
    degree = 0
    for roots, direction in ((a, 1), (b, -1)):
        for x in roots:
            if type(x) not in (int, Fraction):
                raise TypeError("roots must be integers or fractions.Fraction")
            net[x] += direction
            if direction == 1:
                degree += 1
    if sum(net.values()):
        raise ValueError("A and B must have equal degree")
    parity, signature, common = 1, 0, degree
    for x in sorted(net):
        copies = net[x]
        common -= max(copies, 0)
        # Odd residual runs flip the alternating sign; even ones cancel.
        if copies % 2:
            if copies > 0:
                signature += parity
            parity = -parity
    return _counts(degree, common, signature)


def reflection_profile(bits: Iterable[int]) -> list[Counts]:
    """Simultaneous halfplanes(S, k-S) for each prefix ending at k.

    S comprises all selected indices 0 <= j <= k. A selected index has
    bit 1 and all others have bit 0. This uses two packed convolutions,
    not approximate complex arithmetic or polynomial root finding.
    """
    data = list(bits)
    for bit in data:
        if type(bit) not in (int, bool) or bit not in (0, 1):
            raise ValueError("expected a sequence of bits")
    size = len(data)
    if not size:
        return []
    # Coefficients of either product are at most 4*size. The radix
    # strictly exceeds that bound, so no carries cross coefficient cells.
    width = ((4 * size).bit_length() + 7) // 8
    raw, left, right = bytearray(), bytearray(), bytearray()
    sign = 1
    for bit in data:
        raw.extend(int(bit).to_bytes(width, "little"))
        left.extend((1 + bit * sign).to_bytes(width, "little"))
        right.extend((1 + (1 - bit) * sign).to_bytes(width, "little"))
        if bit:
            sign = -sign
    square = int.from_bytes(raw, "little") ** 2
    cross = int.from_bytes(left, "little") * int.from_bytes(right, "little")
    length = 2 * size * width
    common = square.to_bytes(length, "little")
    shifted = cross.to_bytes(length, "little")
    answer = []
    degree, sign, offset = 0, 1, 0
    for k, bit in enumerate(data):
        degree += bit
        offset += 1 + sign
        if bit:
            sign = -sign
        cell = slice(k * width, (k + 1) * width)
        real = int.from_bytes(common[cell], "little")
        signature = sign * (int.from_bytes(shifted[cell], "little") - offset)
        answer.append(_counts(degree, real, signature))
    return answer
