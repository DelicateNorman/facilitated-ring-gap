"""Full, unreduced, exact finite gap checks for two FA-1f conventions."""

import json
from pathlib import Path

from flint import fmpz_mat, fmpz_poly

scale = 10**11


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def polynomial(n, c):
    size = 2**n - 1
    H = fmpz_mat(size, size)
    for i in range(1, size + 1):
        for k in range(n):
            left = (i >> ((k - 1) % n)) & 1
            right = (i >> ((k + 1) % n)) & 1
            rate = min(c, left + right) * (n - 1 if (i >> k) & 1 else 1)
            if rate:
                H[i - 1, i - 1] += rate
                H[i - 1, (i ^ (1 << k)) - 1] -= rate
    poly = H.charpoly()
    require(poly[0] == 0 and poly[1] > 0 and poly.degree() == size, "simple zero")
    # Remove the stationary root. The remaining degree is even.
    # Substitute x/scale and clear the common denominator.
    return fmpz_poly([poly[i] * scale ** (size - i) for i in range(1, size + 1)])


def interval(P, n, lower):
    require(type(lower) is int and lower > 0, "input")
    lo = n * lower
    hi = lo + n
    require(P(lo) > 0 and P(hi) != 0, "root bracket")
    # All coefficients positive excludes any positive root in y for P(lo-y).
    shifted = P(fmpz_poly([lo, -1]))
    require(all(x > 0 for x in shifted), "first positive eigenvalue")
    require(
        any(x < 0 for x in P(fmpz_poly([hi, -1]))), "eigenvalue below upper endpoint"
    )


def main():
    records = json.loads(Path(__file__).with_name("roots.json").read_text())
    require(list(records) == [str(i) for i in range(5, 10)], "sizes")
    bad = 0
    for key, values in records.items():
        n = int(key)
        require(len(values) == 2 and values[0] < values[1], "rates")
        for c, x in enumerate(values, 1):
            poly = polynomial(n, c)
            interval(poly, n, x)
            print(
                "N",
                n,
                "c",
                c,
                "degree",
                poly.degree(),
                "gap in",
                (x, x + 1),
                "/",
                scale,
            )
            for wrong in [x - 1, x + 1, values[2 - c], -x]:
                try:
                    interval(poly, n, wrong)
                except ValueError:
                    bad += 1
                else:
                    raise ArithmeticError("invalid input accepted")
    print("altered bounds rejected", bad)


if __name__ == "__main__":
    main()
