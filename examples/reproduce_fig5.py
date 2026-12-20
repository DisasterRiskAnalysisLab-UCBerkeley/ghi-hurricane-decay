"""Reproduce Fig. 5 of Ceferino, Lin & Xi (2022): the fitted f4 decay functions
for distances normalized by ROCI, RMW, R0 and R34.

Run:  python examples/reproduce_fig5.py   (writes examples/fig5_decay_functions.png)
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import ghidecay

# Categorical palette, fixed order (validated for adjacent lines).
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
LABELS = ["TS", "Cat 1", "Cat 2", "Cat 3", "Cat 4", "Cat 5"]
TEXT, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

# x-range per normalizing radius (the range used for fitting)
PANELS = [("ROCI", 2.0), ("RMW", 20.0), ("R0", 1.0), ("R34", 4.0)]


def main(model: str = "f4") -> Path:
    plt.rcParams.update({
        "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT,
        "xtick.color": MUTED, "ytick.color": MUTED,
    })
    fig, axes = plt.subplots(2, 2, figsize=(8, 6.2), sharey=True)
    for ax, (radius, xmax) in zip(axes.flat, PANELS):
        R = np.linspace(0, xmax, 801)
        for c, (color, label) in enumerate(zip(COLORS, LABELS)):
            f = ghidecay.reduction_factor(R, c, model=model, radius=radius)
            ax.plot(R, f, color=color, lw=2, label=label, solid_capstyle="round")
        aic = ghidecay.get_parameters(model, radius).aic
        ax.set_title(f"R = d / {radius}   (AIC {aic:,.0f})", fontsize=10, color=TEXT, loc="left")
        ax.set_xlim(0, xmax)
        ax.set_ylim(-2.5, 0.25)
        ax.set_xlabel(f"R = d / {radius}")
        ax.grid(True, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    for ax in axes[:, 0]:
        ax.set_ylabel(f"${model[0]}_{model[1]}(R, C)$")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, title="Category C", loc="lower center", ncol=6,
               frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.suptitle(f"Fitted GHI decay functions, {model}", x=0.02, ha="left",
                 fontsize=12, color=TEXT)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    out = Path(__file__).with_name("fig5_decay_functions.png")
    fig.savefig(out, dpi=200, facecolor="white")
    return out


if __name__ == "__main__":
    print(f"wrote {main()}")
