"""Exact replay of Theorem 2 (four-step scalar obstruction and the planar comparison).

Usage: python3 -I -B -O obstruction.py [obstruction.json]. Standard library only.
"""

from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import json
import sys

STEPS = (Q(2), Q(5, 2), Q(1), Q(7, 10))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rat(s):
    require(type(s) is str, "rational must be a string")
    return Q(s)


def unit(i, m):
    return tuple(Q(int(i == j)) for j in range(m))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def scale(c, a):
    return tuple(c * x for x in a)


def sites(h):
    """Linear forms in (x0, g0, ..., gN), with * appended to the sites."""
    m = len(h) + 2
    g = [unit(i, m) for i in range(1, m + 1)]
    x = [unit(0, m)]
    for i, t in enumerate(h):
        x.append(sub(x[-1], scale(t, g[i])))
    x.append(unit(m, m))
    return x, g


def cone(rows, target):
    """Find a nonnegative rational representation by a phase I simplex.

    A returned combination is checked from scratch. Failure to find a
    representation, including a pivot limit, is a verification failure.
    """
    m, n = len(target), len(rows)
    # Choose the artificial basis after flipping equations with negative RHS.
    tab = []
    for j, b in enumerate(target):
        sign = -1 if b < 0 else 1
        tab.append([sign * r[j] for r in rows] + list(unit(j, m)) + [abs(b)])
    basis = list(range(n, n + m))
    cost = [Q(0)] * n + [Q(1)] * m + [Q(0)]
    for row in tab:
        cost = sub(cost, row)
    for _ in range(500):
        if cost[-1] == 0:
            break
        enter = next((i for i, z in enumerate(cost[:-1]) if z < 0), None)
        require(enter is not None, "missing scalar implication")
        eligible = [
            (r[-1] / r[enter], basis[j], j) for j, r in enumerate(tab) if r[enter] > 0
        ]
        require(eligible, "no pivot")
        _, _, j = min(eligible)
        basis[j] = enter
        pivot = scale(1 / tab[j][enter], tab[j])
        tab[j] = pivot
        for k, r in enumerate(tab):
            if k != j and r[enter]:
                tab[k] = sub(r, scale(r[enter], pivot))
        cost = sub(cost, scale(cost[enter], pivot))
    else:
        raise ValueError("pivot limit")
    coefs = [Q(0)] * n
    for k, i in enumerate(basis):
        if i < n:
            coefs[i] = tab[k][-1]
    require(min(coefs) >= 0, "negative scalar multiplier")
    for j, b in enumerate(target):
        require(
            sum(c * r[j] for c, r in zip(coefs, rows, strict=True)) == b,
            "scalar identity failed",
        )


def scalar_upper(h, bound):
    """x0 >= 0 by reflection. Enumerate all site orders with * before 0."""
    x, g = sites(h)
    m = len(x)
    y = [sub(a, b) for a, b in zip(x, g, strict=True)]
    checked = 0
    for order in permutations(range(m)):
        if order.index(m - 1) > order.index(0):
            continue
        # Nondecreasing g and x-g along the sorted sites.
        rows = [sub(f[j], f[i]) for i, j in zip(order, order[1:]) for f in (g, y)]
        for sign in [-1, 1]:
            try:
                cone(rows, sub(scale(bound, x[0]), scale(sign, g[-2])))
            except ValueError as err:
                raise ValueError(
                    f"scalar N={m - 2}, order {order}, sign {sign}: {err}"
                ) from err
            checked += 1
    require(checked == {3: 120, 4: 720}[len(h)], "scalar order count")
    print(f"scalar N={len(h)}: {checked} signed cone identities, bound {bound}")


def trace(h, start, gradient):
    x = [start]
    for t in h:
        x.append(x[-1] - t * gradient(x[-1]))
    return x


def witnesses(s, h):
    v, c, w = map(rat, (s["bound"], s["breakpoint"], s["mass_B"]))
    require(0 < v < c and 0 < w < 1, "witness parameters")
    require(v > 1 / (1 + sum(h)) == Q(5, 36), "benchmark comparison")
    require(Q(2, 3) <= h[3] <= 1 and Q(1, 6) < v, "tail conditions")

    def a(x):
        return min(x, v)

    def b(x):
        return min(x, v) + max(0, x - c)

    A, B = trace(h, Q(-1), a), trace(h, Q(1), b)
    require(A == list(map(rat, s["A"])), "trajectory A")
    require(B == list(map(rat, s["B"])), "trajectory B")
    require(a(A[-1]) == b(B[-1]) == v, "endpoint attainment")
    require(A[2:] == B[2:] == [c, Q(17, 52), v], "shared tail")
    require(c - v == (1 + sum(h[3:])) * v, "subdivision identity")
    margins = [(1 - w) * p + w * q - v for p, q in zip(A, B, strict=True)]
    require(margins[-1] == 0 and min(margins[:-1]) > 0, "simplex separation")
    require(margins[:2] == [Q(7, 2262)] * 2, "first two margins")
    # For a plateau increase delta, the x2 sensitivities are -h1 (A)
    # and -h0*(1-h1) (B). Later steps add at most their length.
    worst = max(h[1], h[0] * (h[1] - 1)) + sum(h[2:])
    require(
        1 + worst < 6
        and max(margins) <= c - v
        and min(margins[:-1]) / 6 == Q(7, 13572),
        "quantitative penalty",
    )
    require((v, c, w) == (Q(5, 26), Q(27, 52), Q(52, 87)), "reported data")
    require(
        trace(h[:3], Q(1), lambda x: min(x, Q(1))) == [1, -1, Q(3, 2), Q(1, 2)],
        "prefix equality",
    )
    print("scalar witnesses: simplex margins", ", ".join(map(str, margins)))
    return v


def psd(matrix):
    """Exact symmetric elimination, rejecting nonzero rows at a zero pivot."""
    A = matrix
    pivots = []
    while A:
        p = A[0][0]
        require(p >= 0, "negative PSD pivot")
        if p == 0:
            require(not any(A[0]), "nonzero row at zero pivot")
        pivots.append(p)
        A = [
            [A[i][j] - (A[i][0] * A[0][j] / p if p else 0) for j in range(1, len(A))]
            for i in range(1, len(A))
        ]
    return pivots


def dual(h, cert):
    x, g = sites(h)
    m = len(x)
    T = rat(cert["T"])
    A = [[Q(0)] * m for _ in range(m)]
    A[0][0], A[-1][-1] = T, Q(-1)
    flow = [Q(0)] * m
    seen = set()
    for i, j, value in cert["edges"]:
        require(
            type(i) is int
            and type(j) is int
            and 0 <= i < m
            and 0 <= j < m
            and i != j
            and (i, j) not in seen,
            "invalid edge",
        )
        seen.add((i, j))
        t = rat(value)
        require(t > 0, "multiplier sign")
        flow[i] += t
        flow[j] -= t
        dx, dg = sub(x[i], x[j]), sub(g[i], g[j])
        for a in range(m):
            for b in range(m):
                A[a][b] += t * (dx[a] * g[j][b] + dx[b] * g[j][a] + dg[a] * dg[b])
    require(not any(flow), "function values do not cancel")
    pivots = psd(A)
    print(f"dual N={len(h)}: T={T}, pivots", ", ".join(map(str, pivots)))
    return T


def planar(h, T):
    # Coordinates in the orthogonal basis p,r.
    k = Q(3, 2) / (1 + sum(h[2:]))
    D = (1 - k) * (Q(3, 2) - k)
    require(0 < k < 1 and D > 0, "projection geometry")

    def dot(a, b):
        return (a[0] * b[0] + D * a[1] * b[1]) / (1 + D)

    e, neg, tip = (Q(1), Q(1)), (Q(-1), Q(0)), (k, Q(0))
    vertices = [(Q(0), Q(0)), e, neg, tip]
    x = e
    require(dot(x, x) == 1, "initial norm")
    for i in range(len(h) + 1):
        g = [e, neg][i] if i < 2 else tip
        for w in vertices:
            require(dot(sub(x, g), sub(w, g)) <= 0, "projection inequality")
        if i < len(h):
            x = sub(x, scale(h[i], g))
    require(x == (k, -1) and dot(tip, tip) == T, "planar attainment")
    print(f"planar N={len(h)}: all vertex inequalities, squared norm {T}")


def check(data):
    h = tuple(map(rat, data["steps"]))
    require(h == STEPS, "step mismatch")
    v = witnesses(data["scalar"], h)
    cert = data["higher"]
    one = dual([Q(4, 3)], cert["1"])
    require(one == Q(9, 49) and Q(8, 15) * h[1] == Q(4, 3), "shortening")
    for n, expected in [(3, Q(9, 19)), (4, Q(5, 23))]:
        T = dual(h[:n], cert[str(n)])
        planar(h[:n], T)
        require(T == expected and T > one, "reported higher-dimensional result")
    scalar_upper(h[:3], Q(1, 2))
    scalar_upper(h, v)


if __name__ == "__main__":
    try:
        require(len(sys.argv) <= 2, "usage: obstruction.py [obstruction.json]")
        path = (
            Path(sys.argv[1])
            if len(sys.argv) == 2
            else Path(__file__).with_name("obstruction.json")
        )
        check(json.loads(path.read_text(encoding="utf-8")))
    except Exception as exc:
        sys.exit(f"FAIL: {exc}")
    print("PASS")
