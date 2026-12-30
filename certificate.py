"""Integer lower sum for the Selberg normalisation in the paper.

Run with Python 3.10+ and no dependencies: python -I -S certificate.py
The two routines use different convolution algorithms and integer arithmetic.
"""
from fractions import Fraction

MESH = 400
CAP = 1996
SCALE = 10**12
DEGREE = 3


def tables():
    """Lower masses multiplied by SCALE, rounding outwards at each step."""
    h, k, b = MESH, CAP, SCALE
    small = [0] * (k + 1)
    large = [0] * (k + 1)
    upper = 0
    for i in range(1, 3 * h // 2 + 1):
        if i > h:
            upper += (b + i - 2) // (i - 1)  # ceil(b/(i-1))
        small[i] = (b - upper) // h
    for i in range(h + 1, 4 * h + 1):
        large[i] = b // i
    if min(small + large) < 0:
        raise ArithmeticError("negative mass")
    return small, large


def by_recurrence():
    v, large = tables()
    totals = [sum(v)]
    for _ in range(DEGREE):
        w = [0] * (CAP + 1)
        for i, a in enumerate(v):
            if a:
                for j in range(MESH + 1, min(CAP - i, 4 * MESH) + 1):
                    w[i + j] += a * large[j]
        totals.append(sum(w))
        v = w
    return totals


def by_packing():
    # Build the same data without the recurrence or its running ceiling sum.
    h, b = MESH, SCALE
    base_bits = 256
    if (2 * b) ** (DEGREE + 1) >= 1 << base_bits:
        raise ArithmeticError("digit too narrow")
    u = [0]
    for i in range(1, 3 * h // 2 + 1):
        u.append((b + sum((-b) // t for t in range(h, i))) // h)
    w = [0 if i <= h else b // i for i in range(4 * h + 1)]
    if not (min(u + w) >= 0 and max(sum(u), sum(w)) <= 2 * b):
        raise ArithmeticError("digit bound")

    def pack(a):
        return sum(t << (base_bits * i) for i, t in enumerate(a))

    mask = (1 << base_bits) - 1
    out = []
    for j in range(DEGREE + 1):
        num = pack(u) * pack(w) ** j
        out.append(sum((num >> (base_bits * i)) & mask for i in range(CAP + 1)))
    return out


def main():
    a = by_recurrence()
    if a != by_packing():
        raise ArithmeticError("convolutions disagree")
    print("mesh", MESH, "cutoff", CAP, "scale", SCALE)
    for j, mass in enumerate(a):
        print("j =", j, "integer mass =", mass)
    b = SCALE
    numerator = 6 * b**3 * a[0] + 6 * b**2 * a[1] + 3 * b * a[2] + a[3]
    denominator = 24 * b**4
    bound = Fraction(numerator, denominator)
    print("numerator", numerator)
    print("denominator", denominator)
    print("lower bound", bound)
    if bound <= Fraction(501, 500):
        raise ArithmeticError("insufficient margin")
    print("PASS: strict lower bound > 501/500")


if __name__ == "__main__":
    main()
