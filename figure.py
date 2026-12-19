"""Two uses of graphs in counting the closure-trace ambiguity."""

from itertools import combinations
import numpy as np
from matplotlib import pyplot as plt
from verify import TREE, CUTS

navy = "#173653"
teal = "#007868"
rust = "#ad4a20"
fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 3.55))
for a in (ax, bx):
    a.set_aspect("equal")
    a.axis("off")
    a.set_title(
        "Type B  /  complementary pairs"
        if a is ax
        else "Upper bound  /  directed labels",
        color=navy,
        weight="bold",
        size=11,
    )


def node(a, x, y, k):
    a.scatter([x], [y], s=345, c=navy, zorder=4)
    a.text(
        x,
        y,
        str(k),
        color="white",
        ha="center",
        va="center",
        zorder=5,
        weight="bold",
        size=9,
    )


points = {
    v: np.exp(1j * (np.pi / 2 - k * 2 * np.pi / 5))
    for k, v in enumerate([0, 1, 2, 4, 3])
}
active = {(3, 4), (2, 4), (1, 2), (0, 3), (0, 1)}
for i, j in combinations(range(5), 2):
    z = np.array([points[i], points[j]])
    on = (i, j) in active
    ax.plot(z.real, z.imag, color=teal if on else "#bed0d9", lw=3 if on else 1)
for i, z in points.items():
    node(ax, z.real, z.imag, i)
ax.set(xlim=(-1.6, 1.6), ylim=(-1.34, 1.29))
ax.text(
    0,
    -1.18,
    "Colored edge = nonzero opposite triangle",
    ha="center",
    size=9,
    color=teal,
)
for i in range(5):
    for x in (0, 3):
        node(bx, x, 4 - i, i)
    for j in range(5):
        e = (i, j)
        if e in TREE or e in CUTS:
            bx.plot(
                [0, 3],
                [4 - i, 4 - j],
                color=teal if e in TREE else rust,
                lw=1.9,
                ls="-" if e in TREE else "--",
            )
bx.set(xlim=(-1.55, 4.55), ylim=(-0.9, 4.5))
bx.text(
    1.5,
    -0.65,
    "Solid: tree     /     Dashed: three slice edges",
    ha="center",
    size=9,
    color=navy,
)
bx.text(-0.4, 2, "Row", ha="right", size=9, color=navy)
bx.text(3.4, 2, "Column", size=9, color=navy)
fig.tight_layout()
fig.savefig("arrays.png", bbox_inches="tight", pad_inches=0.06, dpi=175)
