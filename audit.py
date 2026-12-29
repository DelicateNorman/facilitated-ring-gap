"""Independent matrix calculations and exact checks of auxiliary formulas."""

import json
from fractions import Fraction as Q
from itertools import pairwise, permutations, product
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from mpmath import mp


def require(x):
    if not x:
        raise ArithmeticError("independent check failed")


def matrices():
    data = json.loads(Path(__file__).with_name("roots.json").read_text())
    for key, pair in data.items():
        n = int(key)
        N = 2**n
        q = 1 / n
        p = 1 - q
        indices = np.arange(N)
        occupied = np.array([(indices >> i) % 2 for i in range(n)])
        refresh = np.array([[q, -sqrt(p * q)], [-sqrt(p * q), p]])
        for c, lo in enumerate(pair, 1):
            # Symmetrized local projections, both zero eigenvalues included.
            H = np.zeros((N, N))
            for k in range(n):
                left = occupied[k - 1]
                right = occupied[(k + 1) % n]
                factor = left + right - (2 - c) * left * right
                H += factor[:, None] * np.kron(
                    np.eye(2 ** (n - 1 - k)), np.kron(refresh, np.eye(2**k))
                )
            spec = np.linalg.eigvalsh(H)
            require(np.max(abs(spec[:2])) < 2e-13)
            require(lo * 1e-11 < spec[2] < (lo + 1) * 1e-11)
        # Void counts, independently formed from every translated interval.
        counts = np.zeros((n + 1, N), int)
        for k in range(n):
            empty = np.ones(N, int)
            for size in range(n + 1):
                counts[size] += empty
                empty *= 1 - occupied[(k + size) % n]
        f = (
            sum(p ** (-l / 2) * np.sin(pi * l / n) * counts[l] for l in range(1, n))
            / n**2
        )
        prob = q ** occupied.sum(axis=0) * p ** (n - occupied.sum(axis=0))
        f[1:] -= prob[1:] @ f[1:] / prob[1:].sum()
        f[0] = 0
        Hf = np.zeros(N)
        for k in range(n):
            a = 1 << k
            b = 1 << ((k + 1) % n)
            loc = indices & ~(a + b)
            cond = (p * f[loc + a] + p * f[loc + b] + q * f[loc + a + b]) / (1 + p)
            Hf += q * (f - cond) * (loc != indices)
        lam = 2 * q * (1 - 2 * sqrt(p) / (1 + p) * np.cos(pi / n))
        require(np.max(abs(Hf - lam * f)) < 3e-15)
        print("full tensor and empty intervals N", n, "configurations", N)


def triples():
    count = 0
    for c in [1, 2]:
        k = Q(2 * c, 2 + c)
        t = Q(3 * c - 2, 4 * c)
        for a, b, P, R, B, Z in product(range(-2, 3), repeat=6):
            s = a + b
            d = a - b
            m = Q(P + R, 2)
            x = B - m
            y = Z - m
            diff = P - R
            raw = (P - Z) ** 2 + (R - Z) ** 2 + c * (B - Z) ** 2
            raw += -a * (P - B) - b * (R - B) + Q(a * a + b * b, 2)
            expanded = Q(a * a + b * b, 2) - s * s / (4 * k)
            expanded += (
                k * (x + s / (2 * k)) ** 2 + (2 + c) * (y - Q(c, 2 + c) * x) ** 2
            )
            expanded += Q((diff - d) ** 2 + d * (diff - d), 2)
            require(raw == expanded)
            # With m=g_S and f_B=f_S-s the displacement is x+s.
            require(x + s - t * s == x + s / (2 * k))
            if s:
                require(x + s - (t - Q(1, 2)) * s != x + s / (2 * k))
            count += 1
    print("exact triple identities", count)


def cells():
    edges = {}
    volume = 0
    for origin in product(range(-2, 4), repeat=3):
        for order in permutations(range(3)):
            v = list(origin)
            chain = [tuple(v)]
            for i in order:
                v[i] += 1
                chain.append(tuple(v))
            if all(a <= b <= c for a, b, c in chain):
                volume += 1
                for u, w in pairwise(chain):
                    edges[u, w] = edges.get((u, w), 0) + 1
                    for a, b, c in (u, w):
                        require((a - 2) + 2 <= b and b + 2 <= c + 2)
    require(max(edges.values()) == 6)
    print(
        "ordered tetrahedra",
        volume,
        "axis edges",
        len(edges),
        "max incidence",
        max(edges.values()),
    )


def angles():
    def theta(a, b):
        return 3 / pi * np.arctan2(sqrt(3) * b, 2 * a + b)

    def phi(z):
        if not z:
            return 0
        return sum(theta(sum(z[:j]), z[j]) for j in range(1, len(z))) + theta(
            sum(z), 100
        )

    cases = 0
    for n in range(7):
        for z in product([1, 2, 5], repeat=n):
            v = phi(z)
            for j in range(n + 1):
                value = phi(z[:j] + (0,) + z[j:])
                require(abs(value - v - int(j == 0)) < 1e-13)
                cases += 1
    print("angle insertion cases", cases)
    for n in (32, 128, 512):
        val = 0
        for r in range(n, 2 * n):
            x = np.arange(2, r - 1, dtype=float)
            y = r - x
            z = theta(x, y)
            for dx, dy in [(-1, 0), (1, -1), (0, 1)]:
                val += np.sum((theta(x + dx, y + dy) - z) ** 2)
        require(abs(val / log(2) - 3 * sqrt(3) / pi) < 8 / n)
        print("angular difference sum / log(2), shell", n, format(val / log(2), ".8f"))


def constants():
    mp.dps = 55
    a = mp.pi**2 + mp.mpf(1) / 4

    def u(x):
        return (
            mp.exp(x / 2) * (mp.sin(mp.pi * x) / 2 - mp.pi * mp.cos(mp.pi * x)) + mp.pi
        ) / a

    # Density of the distances in the three cases zero, one or more points.
    M = mp.quad(lambda x: mp.exp(-x) * u(x) ** 2, [0, 1]) + mp.exp(-1) * u(1) ** 2
    P = mp.exp(-1) * (u(1) ** 2 + mp.quad(lambda x: u(x) * u(1 - x), [0, 1]))
    # Integrate over the simplex using a product Gauss rule.
    pts, w = mp.gauss_quadrature(32, "legendre")
    for i, xi in enumerate(pts):
        x = (1 + xi) / 2
        for j, yj in enumerate(pts):
            y = (1 + yj) * (1 - x) / 2
            P += w[i] * w[j] * (1 - x) / 4 * mp.exp(-x - y) * u(x) * u(y)
    V = (M - P) / a
    C = M / V
    J = (M + P) / (4 * V)
    require(abs(C - 4 * mp.pi**2 - a / (1 + mp.exp(-mp.mpf(1) / 2))) < mp.mpf("1e-46"))
    require(abs(J - 2 * mp.pi**2 - a * mp.tanh(mp.mpf(1) / 4) / 4) < mp.mpf("1e-46"))
    print("Poisson constants C, J", mp.nstr(C, 18), mp.nstr(J, 18))
    print(
        "log coefficient of splitting", mp.nstr(9 * mp.sqrt(3) * a / (16 * mp.pi), 18)
    )


if __name__ == "__main__":
    matrices()
    triples()
    cells()
    angles()
    constants()
