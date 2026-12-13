"""Plot measured gaps and a separately evaluated Pfaffian cut without interpolation."""

import json
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from model_figures import OUT, BLUE, RED

HERE = Path(__file__).resolve().parent


def main():
    data = json.loads((HERE / "bismuth-map.json").read_text())
    line = json.loads((HERE / "bismuth-line.json").read_text())
    for key in ("sha256", "kappa_hartree_per_bohr", "midpoint_hartree"):
        assert data[key] == line[key]
    atoms = np.array(data["atom_positions_angstrom"])
    gap = np.array(data["gap_hartree"]) * 1000
    x, y = map(np.array, (data["x_angstrom"], data["y_angstrom"]))
    assert atoms.shape == (96, 3) and gap.shape == (len(y), len(x)) == (21, 31)
    cut = line["points"]
    q = np.array([p["x_angstrom"] for p in cut])
    g = np.array([p["gap_hartree"] for p in cut]) * 1000
    index = np.array([p["index"] for p in cut])
    assert np.isin(x, q).all() and np.all(np.diff(q) > 0)
    assert np.max(abs(g[np.searchsorted(q, x)] - gap[y == 0])) < 1e-8
    assert max(data["max_residual_hartree"], max(v["residual"] for v in cut)) < 2e-13
    ref_error = max(
        abs(
            gap[y == v["xy_angstrom"][1], :][:, x == v["xy_angstrom"][0]].item() / 1000
            - v["gap_hartree"]
        )
        for v in data["direct"]
    )
    assert ref_error < 1e-12
    print(
        "Direct discrepancy (Ha)",
        ref_error,
        "centroid (mHa)",
        gap[10, 15],
        "map minimum (mHa)",
        np.min(gap),
        "inversion deviation (Ha)",
        abs(gap - gap[::-1, ::-1]).max() / 1000,
    )
    print(
        "Pfaffian changes:", [(q[j], q[j + 1]) for j in np.flatnonzero(np.diff(index))]
    )
    fig, (a, b) = plt.subplots(
        1,
        2,
        figsize=(7.25, 2.77),
        layout="constrained",
        gridspec_kw={"width_ratios": [1.25, 1], "wspace": 0.035},
    )
    im = a.pcolormesh(
        x,
        y,
        gap,
        cmap="viridis",
        norm=LogNorm(0.02, 32),
        shading="nearest",
        edgecolors="face",
        linewidth=0.1,
    )
    a.set_aspect("equal")
    a.axhline(0, color="white", lw=0.8, ls="--")
    a.scatter(
        atoms[:, 0], atoms[:, 1], s=7, c="white", edgecolors="#172529", linewidths=0.5
    )
    a.set(
        xlabel=r"$x$ ($\mathrm{\AA}$)",
        ylabel=r"$y$ ($\mathrm{\AA}$)",
        xticks=[-20, -10, 0, 10, 20],
        yticks=[-15, -10, -5, 0, 5, 10, 15],
    )
    a.set_title("(a)  Localizer gap", loc="left")
    cb = fig.colorbar(im, ax=a, shrink=0.86, pad=0.028, aspect=20)
    cb.set_ticks(
        [0.03, 0.1, 0.3, 1, 3, 10, 30],
        labels=["0.03", "0.1", "0.3", "1", "3", "10", "30"],
    )
    cb.ax.minorticks_off()
    cb.set_label("Millihartree")
    for value, color, shape in [(1, RED, "o"), (0, BLUE, "s")]:
        mask = index == value
        b.semilogy(
            q[mask],
            g[mask],
            marker=shape,
            ms=3.4,
            ls="none",
            mec=color,
            mew=0.8,
            mfc=color if value else "none",
            label=rf"$\nu={value}$",
        )
    b.set(
        xlabel=r"$x$ ($\mathrm{\AA}$)",
        ylabel=r"$\mu$ (millihartree)",
        xticks=[-20, -10, 0, 10, 20],
        ylim=(0.009, 35),
        xlim=(-24, 24),
    )
    b.set_title(r"(b)  Cut through $y=0$", loc="left")
    b.grid(axis="y", color=".87", lw=0.55)
    b.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 0.04),
        handlelength=0.9,
        handletextpad=0.3,
    )
    fig.savefig(OUT / "bismuth-map.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
