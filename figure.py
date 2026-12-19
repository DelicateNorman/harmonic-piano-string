"""Finite tuned masses, restricted minimum and single-spike response."""

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from verify import X, Y

navy, green, orange, gray = "#153A56", "#007564", "#B24916", "#4E6373"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titleweight": "bold",
        "axes.titlecolor": navy,
        "text.color": navy,
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.labelcolor": gray,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#C6D1D6",
    }
)
fig, axs = plt.subplots(3, 1, figsize=(7, 8.3), layout="constrained")
for ax in axs:
    ax.grid(True, axis="y", color="#E6EBEF")
    ax.set_axisbelow(True)
ax = axs[0]
x = np.array(X) * 1e-4
y = np.array(Y) * 1e-9
ax.vlines(x, 0.06, y, color=navy, lw=1.4)
ax.scatter(x, y, s=21, color=green, zorder=4)
ax.set(
    xlim=(0, 0.5),
    yscale="log",
    ylim=(0.06, 4.5),
    xlabel="Fraction of string length",
    ylabel="Added mass per thousand",
)
ax.set_yticks([0.1, 0.2, 0.5, 1, 2, 4], ["0.1", "0.2", "0.5", "1", "2", "4"])
ax.set_title("Sixteen tuned partials  /  loaded half of the string", loc="left")
ax = axs[1]
m = np.linspace(0.025, 0.19, 300)
h = 1 / (6 * m) - np.pi * np.sqrt(m / 2)
cost = m + np.maximum(0, h) / 30
lin = m + 1 / (180 * m)
ax.plot(m, lin, color=orange, label="Without feedback term")
ax.plot(m, cost, color=green, label="With feedback term")
a = 0.0799536464602797
ax.scatter([a], [0.1285004692], s=28, color=navy, zorder=4)
ax.annotate(
    "0.12850",
    (a, 0.1285),
    (0.093, 0.135),
    color=navy,
    arrowprops={"arrowstyle": "-", "color": navy},
)
ax.set(
    xlim=(m[0], m[-1]),
    ylim=(0.118, 0.23),
    xlabel="End mass coefficient m",
    ylabel="Total mass coefficient",
)
ax.set_title("Cost in the restricted class", loc="left")
ax.legend(frameon=False, loc="upper center")
ax = axs[2]
data = np.array(
    [
        list(map(float, row.split()[2:]))
        for row in Path("audit_output.txt").read_text().splitlines()
        if row.startswith("last-mode")
    ]
)
for i, c, y, label in [
    (1, orange, 1 / (6 * a), "Diagonal only"),
    (2, green, h[0], "All other modes included"),
]:
    y = y if i == 1 else 1 / (6 * a) - np.pi * np.sqrt(a / 2)
    ax.axhline(y, lw=1, ls=":", color=c)
    ax.plot(np.log2(data[:, 0]), data[:, i], color=c, marker="o", ms=4, label=label)
ax.set(
    xlim=(3, 41),
    ylim=(1.4, 2.15),
    xlabel=r"$\log_2 N$",
    ylabel="Scaled last-mode deficit",
)
ax.set_title("One end mass before the bulk correction", loc="left")
ax.legend(frameon=True, facecolor="white", edgecolor="none", loc="center right")
fig.savefig("partials.png", dpi=200)
