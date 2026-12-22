"""Plot the files written by a run.

    python plot_run.py PREFIX

PREFIX is the 'output' setting of the run. Makes PREFIX_orbits.png (positions
and orbits seen from above) and PREFIX_history.png (eccentricities and the energy error).
Needs numpy and matplotlib.
"""
import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BLUE, INK, GREY, GRID = "#257de0", "#191919", "#666666", "#e7e7e7"
plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": GREY, "xtick.color": GREY,
                     "ytick.color": GREY, "axes.edgecolor": "#c2c2c2", "axes.titlecolor": INK,
                     "axes.spines.top": False, "axes.spines.right": False})


def load(prefix):
    bodies = {}
    with open(prefix + "_orbits.csv") as f:
        rows = csv.reader(f)
        next(rows)
        for row in rows:
            bodies.setdefault(row[1], []).append([float(row[0])] + [float(x) for x in row[2:]])
    conserved = np.genfromtxt(prefix + "_conserved.csv", delimiter=",", skip_header=1, ndmin=2)
    return {name: np.array(data) for name, data in bodies.items()}, conserved


def ellipse(row):
    """Points around the orbit described by one row of elements."""
    a, e = row[4:6]
    inc, node, peri = np.radians(row[6:9])
    ea = np.linspace(0, 2 * np.pi, 400)
    p, q = a * (np.cos(ea) - e), a * np.sqrt(1 - e * e) * np.sin(ea)
    x = p * np.cos(peri) - q * np.sin(peri)
    y = p * np.sin(peri) + q * np.cos(peri)
    return x * np.cos(node) - y * np.cos(inc) * np.sin(node), x * np.sin(node) + y * np.cos(inc) * np.cos(node)


def plot_orbits(bodies, prefix):
    # Bodies that end up unbound would squash everything else, so leave them out of the scale
    size = {n: np.abs(d[:, 1:3]).max() for n, d in bodies.items() if d[-1, 4] > 0} or \
           {n: np.abs(d[:, 1:3]).max() for n, d in bodies.items()}
    full = max(size.values())
    inner = [s for s in size.values() if s < full / 8]
    limits = [full] + ([max(inner)] if inner else [])
    fig, axes = plt.subplots(1, len(limits), figsize=(6 * len(limits), 6), squeeze=False)
    for ax, limit in zip(axes[0], limits):
        limit *= 1.12
        for name, d in bodies.items():
            if d[-1, 4] > 0:
                ax.plot(*ellipse(d[-1]), color="#c2c2c2", lw=0.8, zorder=1)
            ax.plot(d[:, 1], d[:, 2], ".", ms=2, color=BLUE, alpha=0.5, mew=0)
            # Label each orbit once, at its last position, if it is big enough to read here
            if limit / 12 < size.get(name, 0) <= limit:
                ax.plot(d[-1, 1], d[-1, 2], "o", ms=7, color=BLUE, mec="white", mew=1.5)
                ax.annotate(name, d[-1, 1:3], xytext=(6, 6), textcoords="offset points",
                            bbox=dict(fc="white", ec="none", pad=0.8, alpha=0.8))
        ax.plot(0, 0, "+", color=INK)
        ax.set(xlim=(-limit, limit), ylim=(-limit, limit), aspect="equal", xlabel="x (AU)", ylabel="y (AU)")
    axes[0][0].set_title("Recorded positions (dots) and final orbits (lines), from above", loc="left")
    if len(limits) > 1:
        axes[0][1].set_title("Inner region", loc="left")
    fig.tight_layout()
    fig.savefig(prefix + "_orbits.png", dpi=200)


def plot_history(bodies, conserved, prefix):
    names = list(bodies)[:12]
    cols = min(3, len(names))
    rows = -(-len(names) // cols)
    fig = plt.figure(figsize=(10, 1.7 * rows + 2.6))
    grid = fig.add_gridspec(rows + 1, cols, height_ratios=[1] * rows + [1.3])
    for k, name in enumerate(names):
        ax = fig.add_subplot(grid[k // cols, k % cols])
        ax.plot(bodies[name][:, 0], bodies[name][:, 5], color=BLUE, lw=0.8)
        ax.set_title(name, loc="left", fontsize=9)
        ax.set_ylim(0, 1.15 * max(bodies[name][:, 5].max(), 1e-12))
        ax.grid(axis="y", color=GRID, lw=0.6)
        if k % cols == 0:
            ax.set_ylabel("eccentricity")
    ax = fig.add_subplot(grid[rows, :])
    ax.plot(conserved[:, 0], conserved[:, 1], color=BLUE, lw=0.8)
    ax.set_title("Relative energy error", loc="left", fontsize=9)
    ax.set_xlabel("time (years)")
    ax.grid(axis="y", color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(prefix + "_history.png", dpi=200)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    all_bodies, energy = load(sys.argv[1])
    plot_orbits(all_bodies, sys.argv[1])
    plot_history(all_bodies, energy, sys.argv[1])
    print("Wrote", sys.argv[1] + "_orbits.png and", sys.argv[1] + "_history.png")
