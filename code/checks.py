"""Numerical checks for the paper, with J = 1. Standard library and numpy only.

usage:  python checks.py trees     identity [X*,X] = leaves - cherries and the walk counts
        python checks.py lanczos   radius, b_n and their products (table and figure data)
        python checks.py density   time-domain solution, density and figure data
"""
import math
import os
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "fig")
LEAF = ()


def leaves(tree):
    if tree == LEAF:
        yield ()
        return
    for i, child in enumerate(tree):
        for path in leaves(child):
            yield (i,) + path


def cherries(tree):
    if tree == LEAF:
        return
    if all(child == LEAF for child in tree):
        yield ()
        return
    for i, child in enumerate(tree):
        for path in cherries(child):
            yield (i,) + path


def replace(tree, path, new):
    if not path:
        return new
    i = path[0]
    return tree[:i] + (replace(tree[i], path[1:], new),) + tree[i + 1:]


def nodes(tree):
    return 0 if tree == LEAF else 1 + sum(nodes(c) for c in tree)


def apply_x(vec, q):
    out = {}
    for tree, a in vec.items():
        for path in leaves(tree):
            new = replace(tree, path, (LEAF,) * (q - 1))
            out[new] = out.get(new, 0) + a
    return out


def apply_x_star(vec):
    out = {}
    for tree, a in vec.items():
        for path in cherries(tree):
            new = replace(tree, path, LEAF)
            out[new] = out.get(new, 0) + a
    return out


def combine(a, b, sign):
    out = dict(a)
    for key, value in b.items():
        out[key] = out.get(key, 0) + sign * value
    return {k: v for k, v in out.items() if v}


def check_trees():
    for q, top in ((4, 5), (6, 3), (8, 3)):
        level, count, bad = {LEAF}, 0, 0
        for _ in range(top + 1):
            for tree in level:
                v = {tree: 1}
                comm = combine(apply_x_star(apply_x(v, q)), apply_x(apply_x_star(v), q), -1)
                value = sum(1 for _ in leaves(tree)) - sum(1 for _ in cherries(tree))
                bad += comm != {tree: value}
                count += 1
            level = set(apply_x({t: 1 for t in level}, q))
        print(f"q={q}: {count} trees, {bad} failures of the commutation identity")
    for q, half in ((4, 5), (6, 4)):
        vec, moments = {LEAF: 1}, []
        for step in range(1, 2 * half + 1):
            vec = combine(apply_x(vec, q), apply_x_star(vec), 1)
            vec = {t: a for t, a in vec.items() if nodes(t) <= min(half, 2 * half - step)}
            if step % 2 == 0:
                moments.append(vec.get(LEAF, 0))
        print(f"q={q}: closed walks {moments}")


def taylor(q, order):
    """m_n = n-th derivative of M at 0, from M' = M^(q-1) * M."""
    m = [1] + [0] * order
    powers = [[1] + [0] * order for _ in range(q - 1)]
    for n in range(order):
        powers[0][n] = m[n]
        for j in range(1, q - 1):
            powers[j][n] = sum(math.comb(n, i) * powers[j - 1][i] * m[n - i] for i in range(n + 1))
        m[n + 1] = sum(powers[q - 2][i] * m[n - 1 - i] for i in range(n))
    return m


def radius(q, m, points=8):
    """Richardson extrapolation of ratios of Taylor coefficients."""
    getcontext().prec = 60
    top = len(m) // 2 - 1
    g = Decimal(2) / Decimal(q - 2)
    a = [Decimal(m[2 * n]) / Decimal(math.factorial(2 * n)) for n in range(top + 1)]
    ns = [top - 3 * i for i in range(points)]
    xs = [Decimal(1) / n for n in ns]
    values = [(a[n - 1] / a[n]) * (1 + (g - 1) / n) for n in ns]
    for k in range(1, points):
        values = [(xs[i + k] * values[i] - xs[i] * values[i + 1]) / (xs[i + k] - xs[i])
                  for i in range(points - k)]
    return float(values[0].sqrt())


def lanczos(m, count):
    """b_1^2..b_count^2 from the moments, in exact arithmetic."""
    mu = [Fraction(x) for x in m[:2 * count + 1]]
    prev, cur, out, last = [Fraction(0)] * len(mu), mu[:], [], Fraction(0)
    for k in range(1, count + 1):
        new = [Fraction(0)] * len(mu)
        for j in range(k, 2 * count - k + 1):
            new[j] = cur[j + 1] - last * prev[j]
        b2 = new[k] / cur[k - 1]
        out.append(b2)
        prev, cur, last = cur, new, b2
    return out


def check_lanczos():
    os.makedirs(FIG, exist_ok=True)
    columns = {}
    for q in (4, 6, 8):
        m = taylor(q, 170)
        r = radius(q, m)
        g = 2 / (q - 2)
        c = (g * (g + 1)) ** (1 / (q - 2))
        alpha = math.pi / (2 * r)
        b2 = lanczos(m, 50)
        log_e, ratios = 0.0, []
        print(f"q={q}: R={r:.6f} alpha={alpha:.6f}")
        for n in range(1, 51):
            log_e += math.log(b2[n - 1].numerator) - math.log(b2[n - 1].denominator)
            ratio = math.sqrt(float(b2[n - 1])) / (alpha * math.sqrt(n * (n - 1 + g)))
            pred = (math.log(c * alpha ** g) + 2 * n * math.log(alpha)
                    + math.lgamma(n + 1) + math.lgamma(n + g) - math.lgamma(g))
            ratios.append((math.sqrt(float(b2[n - 1])) / n, alpha))
            if n in (10, 50):
                print(f"   n={n}: b_n ratio {ratio:.6f}, product ratio {math.exp(log_e - pred):.4f}")
        columns[q] = ratios
    with open(os.path.join(FIG, "bn.dat"), "w", encoding="utf-8") as out:
        out.write("n r4 a4 r6 a6 r8 a8\n")
        for n in range(1, 51):
            row = [f"{x:.6f}" for q in (4, 6, 8) for x in columns[q][n - 1]]
            out.write(f"{n} " + " ".join(row) + "\n")
    with open(os.path.join(FIG, "radius.dat"), "w", encoding="utf-8") as out:
        out.write("q value lower upper\n")
        for q in (4, 6, 8, 10, 12, 14, 16, 18, 20):
            r = radius(q, taylor(q, 130))
            s = math.sqrt(2 * q) / math.pi
            beta = math.exp(math.lgamma(0.5 - 1 / q) + math.lgamma(0.5) - math.lgamma(1 - 1 / q))
            out.write(f"{q} {r * s:.6f} {s * math.pi / math.sqrt(2 * (q - 2)):.6f} "
                      f"{s * beta / math.sqrt(2 * q):.6f}\n")


def check_density():
    import numpy as np

    os.makedirs(FIG, exist_ok=True)
    omegas = [0.25 * k for k in range(1, 41)]
    table = {}
    for q, r in ((4, 1.781861), (6, 1.188117)):
        step, end = 0.005, 40.0
        n = int(end / step)
        c = np.zeros(n + 1)
        p = np.zeros(n + 1)
        c[0] = p[0] = 1.0

        def rhs(k):
            total = np.dot(p[k::-1], c[:k + 1]) - 0.5 * (p[k] * c[0] + p[0] * c[k])
            return -step * total

        slope = 0.0
        for k in range(n):
            c[k + 1] = c[k] + step * slope
            p[k + 1] = c[k + 1] ** (q - 1)
            for _ in range(2):
                c[k + 1] = c[k] + step * (slope + rhs(k + 1)) / 2
                p[k + 1] = c[k + 1] ** (q - 1)
            slope = rhs(k + 1)
        t = np.arange(n + 1) * step
        w = np.full(n + 1, step)
        w[0] = w[-1] = step / 2
        g = 2 / (q - 2)
        limit = (g * (g + 1)) ** (1 / (q - 2)) / math.gamma(g)
        print(f"q={q}: integral of C^2 over the line {2 * np.sum(w * c * c):.4f}, predicted constant {limit:.4f}")
        column = []
        for om in omegas:
            rho = np.sum(w * c * np.cos(om * t)) / math.pi
            conv = np.sum(w * p * np.cos(om * t)) / math.pi
            gval = np.sum(w * c * np.exp(1j * om * t))
            scaled = rho * math.exp(r * om) * om ** (1 - g)
            column.append((scaled, limit))
            if om in (1.0, 3.0, 6.0, 10.0):
                print(f"   omega={om}: rho={rho:.5e}, |G|^2 rho^*(q-1)={abs(gval) ** 2 * conv:.5e}, scaled={scaled:.4f}")
        table[q] = column
    with open(os.path.join(FIG, "density.dat"), "w", encoding="utf-8") as out:
        out.write("w s4 c4 s6 c6\n")
        for i, om in enumerate(omegas):
            row = [f"{x:.6f}" for q in (4, 6) for x in table[q][i]]
            out.write(f"{om} " + " ".join(row) + "\n")


if __name__ == "__main__":
    {"trees": check_trees, "lanczos": check_lanczos, "density": check_density}[sys.argv[1]]()
