"""Two algebraic visibility arrays. Exact identities and rank witnesses."""

from itertools import combinations, permutations
from math import isqrt
import sympy as sp

p = 503
root = 196
t = sp.Symbol("t")
poly = t**4 + 2 * t**2 - 7
rt2 = (t**2 + 1) / 2
edges = list(permutations(range(5), 2))
squares = [
    (i, j, k, last)
    for i, k in combinations(range(5), 2)
    for j, last in combinations(sorted(set(range(5)) - {i, k}), 2)
]
points = [None, (1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
identity = (1, 0, 0, 0)


def need(condition, label):
    if not condition:
        raise ValueError(label)


def mul(x, y):
    a, b, c, d = x
    z, h, j, k = y
    return (
        a * z - b * h - c * j - d * k,
        a * h + b * z + c * k - d * j,
        a * j - b * k + c * z + d * h,
        a * k + b * j - c * h + d * z,
    )


def star(x):
    a, b, c, d = x
    return (a, -b, -c, -d)


def product(seq):
    v = identity
    for q in seq:
        v = mul(v, q)
    return v


def make(case):
    g = {(0, j): identity for j in range(1, 5)}
    pairs = list(combinations(range(1, 5), 2))
    if case in (-1, 1):
        for i, j in pairs:
            u, v = points[i], points[j]
            cross = mul((0, *u), (0, *v))[1:]
            # Multiply all tetrahedral chords by 8 before normalization.
            g[i, j] = (
                8,
                *(
                    2 * case * t * (x - y) - (3 + t * t) * z
                    for x, y, z in zip(u, v, cross, strict=True)
                ),
            )
    else:
        g.update(
            dict(
                zip(
                    pairs,
                    [
                        (1, 1, 0, 0),
                        (-1, 1, 0, 0),
                        (0, 0, 1, 0),
                        (0, 0, -1, 0),
                        (0, 0, 0, 1),
                        (1, -1, 0, 0),
                    ],
                    strict=True,
                )
            )
        )
    g.update({(j, i): star(a) for (i, j), a in g.items()})
    return g


def reduce(x):
    return sp.rem(sp.expand(x), poly, t)


def closed(g, order):
    return product([g[i, j] for i, j in zip(order, order[1:] + order[:1], strict=True)])


def test_identities(g, case):
    for i, j in edges:
        norm = (
            1
            if i * j == 0
            else 64 * (2 + 2 * rt2)
            if case
            else (2 if set((i, j)) in ({1, 2}, {1, 3}, {3, 4}) else 1)
        )
        need(reduce(mul(g[i, j], star(g[i, j]))[0] - norm) == 0, "norm")
        need(g[j, i] == star(g[i, j]), "reverse")
    for path in squares:
        need(reduce(closed(g, path)[0]) == 0, "square")
    nonzero = []
    for path in combinations(range(5), 3):
        sq = closed(g, path)[0] ** 2
        prod = 1
        for i, j in zip(path, path[1:] + path[:1], strict=True):
            prod *= mul(g[i, j], g[j, i])[0]
        if not case and reduce(sq) == 0:
            continue
        factor = (rt2 - 1) / 2 if case else sp.Rational(1, 2)
        need(reduce(sq - factor * prod) == 0, "triangle")
        nonzero.append("".join(map(str, path)))
    need(len(nonzero) == (10 if case else 5), "triangle count")
    return nonzero


def matrix(g):
    # Multiply each row by fixed nonzero normalizing denominators.
    q = {
        ij: tuple(int(sp.sympify(v).subs(t, root)) % p for v in u)
        for ij, u in g.items()
    }
    need(all(mul(v, star(v))[0] % p for v in q.values()), "norm mod p")
    rows = []
    for i, j, k, last in squares:
        factors = [q[i, j], q[j, k], q[k, last], q[last, i]]
        row = [0] * 60
        for e, slot, sign in (
            ((i, j), 0, 1),
            ((k, j), 2, -1),
            ((k, last), 2, 1),
            ((i, last), 0, -1),
        ):
            a = product(factors[slot:] + factors[:slot])
            col = 3 * edges.index(e)
            row[col : col + 3] = [(-sign * v) % p for v in a[1:]]
        rows.append(row)
    return rows


def pivots(rows):
    rows = [r[:] for r in rows]
    result = []
    for j in range(len(rows[0])):
        k = len(result)
        index = next((i for i in range(k, len(rows)) if rows[i][j] % p), None)
        if index is None:
            continue
        rows[k], rows[index] = rows[index], rows[k]
        u = pow(rows[k][j], -1, p)
        rows[k] = [(v * u) % p for v in rows[k]]
        for i in range(k + 1, len(rows)):
            rows[i] = [
                (v - rows[i][j] * w) % p for v, w in zip(rows[i], rows[k], strict=True)
            ]
        result.append(j)
    need(len(result) == 30, "rank")
    return result


if __name__ == "__main__":
    need(all(p % n for n in range(2, isqrt(p) + 1)), "prime")
    need(int(poly.subs(t, root)) % p == 0, "field")
    for case in [1, -1, 0]:
        g = make(case)
        print(
            "case",
            case,
            "30 square identities; nonzero triangles",
            test_identities(g, case),
        )
        print("pivots mod", p, pivots(matrix(g)))


TREE = {(0, 1), (0, 2), (0, 3), (0, 4), (1, 0), (1, 2), (2, 3), (3, 2), (4, 2)}
CUTS = [(1, 3), (1, 4), (4, 3)]


def coefficient():
    from collections import defaultdict

    connected = {0}
    for _ in range(9):
        for i, j in TREE:
            if i in connected or 5 + j in connected:
                connected.update((i, 5 + j))
    need(len(connected) == 10 and len(TREE) == 9, "tree")
    chords = sorted(set(edges) - TREE)
    need(len(set(CUTS)) == 3 and set(CUTS) <= set(chords), "cuts")
    cap = tuple(3 - (e in CUTS) for e in chords)
    boxes = [{(i, j), (k, j), (k, last), (i, last)} - TREE for i, j, k, last in squares]
    counts = {(0,) * 11: 1}
    for box in sorted(boxes, key=len):
        nxt = defaultdict(int)
        for choice in box:
            a = chords.index(choice)
            for state, mult in counts.items():
                if state[a] < cap[a]:
                    nxt[state[:a] + (state[a] + 1,) + state[a + 1 :]] += mult
        counts = nxt
    return counts[cap]


if __name__ == "__main__":
    b = coefficient()
    need(b == 3166, "coefficient")
    print(
        "coefficient", b, "bound after 11 quadrics and slice degree 8:", b * 2**11 // 8
    )
