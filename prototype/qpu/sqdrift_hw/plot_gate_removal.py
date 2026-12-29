"""Schematic of the exact gate removal of SqDRIFT circuits that start from a determinant (Sec. III B, hwlib.simplify),
2026-12-16, two panels (Werner: no superposition, no labels above the terms). Since 2026-12-29 the terms are judged as in
the circuits (Sec. II B): a kept term leaves its spin orbitals neither certainly occupied nor certainly empty, so that
later terms on them have to stay; the omitted terms of (a) are therefore drawn before the first kept one:

(a) N2, RHF determinant: bonding orbitals (sigma, pi) occupied, antibonding (sigma*, pi*) empty. Terms that move
    electrons from bonding to antibonding orbitals act.
(b) Fe2S2, open-shell determinant in localized orbitals, two d orbitals per iron atom: all alpha spin orbitals of Fe1
    and all beta spin orbitals of Fe2 occupied. Terms that only count electrons dominate the drawn terms (96 % in
    localized, 84 % in canonical orbitals, 83 % for N2) and give only a phase; terms that move an electron within one
    atom find its shell of each spin full or empty; only terms between the atoms act.

One wire per spin orbital (alpha chain above the beta chain, as in the Jordan-Wigner order of the circuits). Squares:
term that moves electrons, circles: term that only counts electrons (products of number operators). Filled: kept,
open and dashed: left out.

Usage: python plot_gate_removal.py -> notes/figures/sqdrift_gate_removal.{pdf,png}
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "prototype" / "study_a"))
import plot_study_a_paper as P  # noqa: E402  (rcParams, CM)

DEEP = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860", "#DA8BC3", "#8C8C8C", "#CCB974", "#64B5CD"]
LEGEND_BOX = dict(frameon=True, fancybox=True, shadow=True, edgecolor="black", framealpha=1.0)
OCC, EMPTY = ("0.1", 1.6), ("0.72", 0.7)  # wire colour, width
KEPT, LEFT = DEEP[1], "0.55"

# wires: (label, start occupation); terms: ("move", annihilated wires, created wires, label) or ("count", wires, label)
N2 = dict(
    title="(a) N$_2$, RHF determinant",
    wires=[(r"$\sigma$", 1), (r"$\pi$", 1), (r"$\sigma^*$", 0), (r"$\pi^*$", 0),
           (r"$\sigma$", 1), (r"$\pi$", 1), (r"$\sigma^*$", 0), (r"$\pi^*$", 0)],
    terms=[("count", (0, 4)),
           ("move", (0,), (1,)),  # sigma -> pi, both occupied
           ("count", (1, 6)),
           ("move", (1, 5), (3, 7)),  # pi -> pi* (both spins); no omitted term on these orbitals after it
           ("move", (4,), (6,)),  # sigma -> sigma* (beta)
           ("move", (0,), (2,))])  # sigma -> sigma* (alpha)
FE = dict(
    title="(b) Fe$_2$S$_2$, open-shell determinant",  # localized orbitals: caption
    wires=[("Fe$_1$", 1), ("Fe$_1$", 1), ("Fe$_2$", 0), ("Fe$_2$", 0),
           ("Fe$_1$", 0), ("Fe$_1$", 0), ("Fe$_2$", 1), ("Fe$_2$", 1)],
    terms=[("count", (0, 6)),
           ("move", (0,), (1,)),  # within Fe1, alpha: both occupied
           ("count", (1, 7)),
           ("move", (4,), (5,)),  # within Fe1, beta: both empty
           ("move", (0,), (2,)),  # between the atoms
           ("count", (1, 6))])


def y(w):
    return -(w + (0.45 if w >= 4 else 0.0))  # gap between the alpha and the beta chain


def can_act(term, state):
    """True if the term changes the state: a counting term on a spin orbital in superposition, a moving term whose
    annihilated spin orbitals may be occupied and created ones may be empty (or the reverse, h.c.)."""
    if term[0] == "count":
        return any(state[w] is None for w in term[1])
    _, ann, cre = term
    fwd = all(state[w] in (1, None) for w in ann) and all(state[w] in (0, None) for w in cre)
    bwd = all(state[w] in (1, None) for w in cre) and all(state[w] in (0, None) for w in ann)
    return fwd or bwd


def panel(ax, spec):
    wires, terms = spec["wires"], spec["terms"]
    x0, dx = 0.0, 0.95
    xs = [x0 + 0.95 + dx * k for k in range(len(terms))]
    xend = xs[-1] + 0.5
    state = [s for _, s in wires]
    for w in range(len(wires)):
        c, lw = OCC if state[w] else EMPTY
        ax.plot([x0, xend], [y(w)] * 2, color=c, lw=lw, solid_capstyle="butt", zorder=1)
    for x, t in zip(xs, terms):
        kp = can_act(t, state)
        if kp and t[0] == "move":  # from here on these spin orbitals are no longer certainly occupied or empty
            for w in t[1] + t[2]:
                state[w] = None
        ws = t[1] + t[2] if t[0] == "move" else t[1]
        lo, hi = min(ws, key=y), max(ws, key=y)
        c = KEPT if kp else LEFT
        ax.plot([x, x], [y(lo), y(hi)], color=c, lw=1.1 if kp else 0.8, ls="-" if kp else (0, (2, 1.5)), zorder=2)
        mk = "s" if t[0] == "move" else "o"
        ax.plot([x] * len(ws), [y(w) for w in ws], ls="none", marker=mk, ms=4, color=c, mfc=c if kp else "white",
                mec="black" if kp else c, mew=0.5 if kp else 0.9, zorder=3)
    for w, (lab, s) in enumerate(wires):  # start determinant and wire labels
        ax.plot([x0 + 0.3], [y(w)], ls="none", marker="o", ms=3.2, color="0.1" if s else "white", mec="0.1", mew=0.6,
                zorder=4)
        ax.text(x0 - 0.12, y(w), lab, ha="right", va="center", fontsize=5.8)
    for lab, ws in ((r"$\alpha$", (0, 3)), (r"$\beta$", (4, 7))):
        ya, yb = y(ws[0]), y(ws[1])
        ax.plot([x0 - 0.8] * 2, [ya + 0.15, yb - 0.15], color="0.2", lw=0.8)
        ax.text(x0 - 0.95, 0.5 * (ya + yb), lab, ha="right", va="center", fontsize=7)
    ax.set_title(spec["title"], fontsize=7, loc="left", pad=1.5)
    ax.set_xlim(x0 - 1.35, xend + 0.1)
    ax.set_ylim(-7.75, 0.35)
    ax.axis("off")


def main(draft=False):
    """One column, (a) above (b) (Werner 2026-12-16); the legend explains wires and term shapes, kept (filled) and
    left out (open, dashed) are explained in the caption."""
    fig, axes = plt.subplots(2, 1, figsize=(7.9 * P.CM, 5.2 * P.CM))  # 5.2 cm since 2026-12-21 (room below the legend)
    panel(axes[0], N2)
    panel(axes[1], FE)
    h = [Line2D([], [], color=OCC[0], lw=OCC[1], label="occupied"),
         Line2D([], [], color=EMPTY[0], lw=EMPTY[1] + 0.3, label="empty"),
         Line2D([], [], ls="none", marker="s", ms=4, mfc="white", mec="0.15", mew=0.8, label="moves electrons"),
         Line2D([], [], ls="none", marker="o", ms=4, mfc="white", mec="0.15", mew=0.8, label="counts electrons")]
    fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 0.995), ncol=4, fontsize=6.0, handlelength=1.5,
               columnspacing=0.7, handletextpad=0.3, borderpad=0.3, **LEGEND_BOX)
    fig.tight_layout(pad=0.1, h_pad=0.5, rect=(0, 0, 1, 0.85))
    out = (HERE / "hw" / "gate_removal_draft") if draft else (ROOT / "notes" / "figures" / "sqdrift_gate_removal")
    for ext in ("pdf", "png"):
        fig.savefig(f"{out}.{ext}", dpi=300)
    print(f"{out}.png")


if __name__ == "__main__":
    main(draft="--draft" in sys.argv)
