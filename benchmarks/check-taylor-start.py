"""Check the real-edge start multiplier using exact integer arithmetic."""
from collections import defaultdict
from math import comb, factorial


def squared_modulus(degree, center):
    """Expand |degree! E(center + x + iy)|^2 in powers of x and y^2."""
    # c[k] is the coefficient of w^k in degree! E(center + w).
    c = [sum(factorial(degree) // factorial(j) * comb(j, k) * center ** (j - k)
             for j in range(k, degree + 1)) for k in range(degree + 1)]
    terms = defaultdict(int)
    for k, a in enumerate(c):
        for l, b in enumerate(c):
            # Multiply (x + iy)^k by (x - iy)^l. Odd powers of y cancel.
            for i in range(k + 1):
                for j in range(i % 2, l + 1, 2):
                    sign = -1 if ((i - j) // 2) % 2 else 1
                    powers = (k + l - i - j, (i + j) // 2)
                    terms[powers] += sign * a * b * comb(k, i) * comb(l, j)
    return terms


if __name__ == "__main__":
    degree, center = 16, 12
    terms = squared_modulus(degree, center)
    expected = sum(factorial(degree) // factorial(j) * center ** j
                   for j in range(degree + 1))
    if terms[0, 0] != expected ** 2 or len(terms) != (degree + 1) ** 2:
        raise ValueError("Incomplete expansion or incorrect constant term")
    if min(terms.values()) < 0:
        raise ValueError("A negative coefficient invalidates this argument")
    print(f"All {len(terms)} coefficients nonnegative. "
          f"|E{degree}(z)| >= E{degree}({center}) for Re(z) >= {center}.")
