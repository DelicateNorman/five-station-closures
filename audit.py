"""Physical tangent ranks by two-channel matrices over another field."""

from itertools import combinations, permutations
from functools import lru_cache
import numpy as np
import sympy as sp
import verify

p = 137
ii = 37
z = 38
rt = (z * z + 1) * pow(2, -1, p) % p


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


need(sp.isprime(p) and (ii * ii + 1) % p == 0 and (rt * rt - 2) % p == 0, "field")
station = range(5)
chords = list(combinations(range(1, 5), 2))
paths = [a for a in permutations(station, 4) if a[0] == min(a) and a[1] < a[3]]
identity = np.eye(2, dtype=np.int64)
J = np.array([[ii, 0], [0, -ii]], dtype=np.int64)
K = np.array([[0, 1], [-1, 0]], dtype=np.int64)
basis = (J, K, J @ K)


def inv(a):
    x, y, u, v = map(int, a.ravel())
    return np.array([[v, -y], [-u, x]]) * pow(x * v - u * y, -1, p) % p


def source(sign):
    g = {(0, i): identity for i in range(1, 5)}
    if not sign:
        g.update(
            dict(
                zip(
                    chords,
                    [identity + J, -identity + J, K, -K, J @ K, identity - J],
                    strict=True,
                )
            )
        )
    else:
        pts = {
            i: np.array(x)
            for i, x in enumerate([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], 1)
        }
        for i, j in chords:
            u, v = pts[i], pts[j]
            a = sign * z * (u - v) - (1 + rt) * np.cross(u, v)
            g[i, j] = (
                4 * identity + sum(x * b for x, b in zip(a, basis, strict=True))
            ) % p
    # Unit rescaling is unnecessary: ordered traces get fixed nonzero factors.
    for (i, j), x in list(g.items()):
        g[j, i] = (np.trace(x) * identity - x) % p
    return g


def derivative(g, d, path):
    A = identity
    B = 0 * identity
    i, j, k, last = path
    for e, reverse in [
        ((i, j), False),
        ((k, j), True),
        ((k, last), False),
        ((i, last), True),
    ]:
        v = g[e]
        w = d.get(e, 0 * identity)
        if reverse:
            v = inv(v)
            w = (-v @ w @ v) % p
        B = (B @ v + A @ w) % p
        A = (A @ v) % p
    need(np.trace(A) % p == 0, "zero value")
    return int(np.trace(B) % p)


def ranks(g):
    ans = []
    for parity in [-1, 1]:
        # Right increments J and iJ. For the second, remove i globally.
        vectors = []
        for i, j in chords:
            for m in basis:
                d = {(i, j): g[i, j] @ m % p, (j, i): parity * m @ g[j, i] % p}
                vectors.append([derivative(g, d, a) for a in paths])
        r = sp.polys.matrices.DomainMatrix.from_list(vectors, sp.GF(p)).rank()
        need(r == 15, "physical rank")
        ans.append(r)
    return ans


for sign in (1, -1, 0):
    print(
        "representative",
        sign,
        "unitary and complementary ranks mod 137",
        ranks(source(sign)),
    )


def count_slices():
    # Independent expansion by partition of the 30 squares.
    # Backtrack on available slots, choosing a required edge first.
    rows = [
        {(i, j), (k, j), (k, last), (i, last)}
        for i, k in combinations(station, 2)
        for j, last in combinations(station, 2)
        if len({i, j, k, last}) == 4
    ]
    rest = sorted(set.union(*rows) - verify.TREE)
    avail = tuple(sum(1 << i for i, s in enumerate(rows) if e in s) for e in rest)
    full = (1 << len(rows)) - 1
    cap = tuple(2 if e in verify.CUTS else 3 for e in rest)

    @lru_cache(None)
    def visit(todo, open_edges):
        if not open_edges:
            return int(todo == 0)
        j = min(open_edges, key=lambda x: (todo & avail[x]).bit_count() - cap[x])
        candidates = [i for i in range(len(rows)) if (todo & avail[j]) >> i & 1]
        left = tuple(i for i in open_edges if i != j)
        return sum(
            visit(todo ^ sum(1 << i for i in pick), left)
            for pick in combinations(candidates, cap[j])
        )

    return visit(full, tuple(range(len(rest))))


def reject(label, fn, *args):
    try:
        fn(*args)
    except ValueError as e:
        if str(e) != label:
            raise
        print("rejected:", label)
        return
    raise ArithmeticError("did not reject " + label)


number = count_slices()
need(number == 3166, "grouped degree")
print("square assignments by filling edge slots", number)
bad = verify.make(0)
bad[1, 2] = verify.star(bad[1, 2])
reject("reverse", verify.test_identities, bad, 0)
bad[2, 1] = verify.star(bad[1, 2])
reject("square", verify.test_identities, bad, 0)
bad = verify.make(0)
bad[1, 2] = (1, 0, 0, 0)
reject("norm", verify.test_identities, bad, 0)
jac = verify.matrix(verify.make(1))
jac[-1] = jac[0][:]
reject("rank", verify.pivots, jac)
