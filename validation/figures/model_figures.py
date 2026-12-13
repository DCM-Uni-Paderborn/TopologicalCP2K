"""Chern windows, finite-temperature Hall response and localizer comparisons."""

from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np

PROJECT = Path(__file__).resolve().parents[2]
OUT = PROJECT / "figures"
SI = (PROJECT / "supporting_information.tex").read_text()
BLUE, RED, GREY = "#086989", "#ac2145", "#535c68"
mpl.rcParams.update(
    {
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.titlepad": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.75,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "mathtext.default": "it",
        "pdf.fonttype": 42,
        "axes.axisbelow": True,
    }
)


def lattice(m, n=9):
    """Two orbitals per site, open boundaries along x and y, half filling."""
    sx = np.array([[0, 1], [1, 0]])
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.diag([1, -1])
    shift = np.diag(np.ones(n - 1), 1)
    hops = np.kron(np.kron(np.eye(n), shift), (sz - 1j * sx) / 2) + np.kron(
        np.kron(shift, np.eye(n)), (sz - 1j * sy) / 2
    )
    h = np.kron(np.eye(n * n), m * sz) + hops + hops.conj().T
    e, vec = np.linalg.eigh(h)
    assert e[n * n - 1] < 0 < e[n * n]
    occ = vec[:, : n * n]
    # At a site, sum the two orbital contributions per unit physical area.
    p = occ @ occ.conj().T
    y, x = np.indices((n, n)) - n // 2
    x, y = [np.repeat(a.flatten(), 2) for a in (x, y)]
    xp = (x[:, None] - x[None, :]) * p
    yp = (y[:, None] - y[None, :]) * p
    c = 2 * np.pi * np.diag(p @ (xp @ yp - yp @ xp)).imag.reshape(n, n, 2).sum(axis=2)
    # Independent evaluation in terms of occupied-space position matrices.
    px = occ.conj().T @ (x[:, None] * occ)
    py = occ.conj().T @ (y[:, None] * occ)
    alt = (
        4
        * np.pi
        * np.diag(occ @ px @ py @ occ.conj().T).imag.reshape(n, n, 2).sum(axis=2)
    )
    np.testing.assert_allclose(c, alt, atol=1e-12, rtol=0)
    return c


def chern():
    results = (
        PROJECT / "validation/development/real-space-chern/serial.out"
    ).read_text()
    ref = [
        list(map(float, s.split(":")[-1].split()))
        for s in results.splitlines()
        if s.startswith("Real-space Chern mass /")
    ]
    assert len(ref) == 3
    fig, (a, b) = plt.subplots(
        1,
        2,
        figsize=(7.1, 2.96),
        layout="constrained",
        gridspec_kw={"width_ratios": [1, 1.13], "wspace": 0.08},
    )
    for (m, cw, wilson, full, _), color, shape in zip(ref, [RED, BLUE, GREY], "os^"):
        c = lattice(m)
        w = [c[4 - i : 5 + i, 4 - i : 5 + i].mean() for i in range(5)]
        print(m, w, "extrema", c.min(), c.max(), "full sum", c.sum())
        assert abs(cw - w[1]) < 6e-11 and abs(full - w[-1]) < 1e-12
        if m == -1:
            t = max(abs(c.min()), abs(c.max()))
            im = a.imshow(
                c,
                origin="lower",
                cmap="RdBu_r",
                vmin=-t,
                vmax=t,
                extent=(-4.5, 4.5, -4.5, 4.5),
                interpolation="none",
            )
            a.add_patch(
                Rectangle((-1.5, -1.5), 3, 3, fill=False, lw=1.3, edgecolor="#141b20")
            )
            a.set(
                xticks=[-4, -2, 0, 2, 4],
                yticks=[-4, -2, 0, 2, 4],
                xlabel="Site $x$",
                ylabel="Site $y$",
            )
            a.set_title(r"(a)  Local Chern marker, $m=-1$", loc="left")
            fig.colorbar(im, ax=a, shrink=0.88, pad=0.03, aspect=22)
        b.plot(
            [1, 3, 5, 7, 9],
            w,
            lw=1.1,
            marker=shape,
            markersize=4.8,
            color=color,
            label=rf"$m={int(m):+d},\quad C_1={int(round(wilson)):+d}$".replace(
                "+0", "0"
            ),
            markeredgewidth=0.8,
            markeredgecolor=color,
            markerfacecolor="white" if m == 3 else color,
            zorder=5 if m == -1 else 4,
        )
    b.set_title("(b)  Centered square windows", loc="left")
    b.set(
        xticks=[1, 3, 5, 7, 9],
        yticks=[-1, -0.5, 0, 0.5, 1],
        xlabel="Window side (sites)",
        ylabel=r"Window average $C_w$",
        ylim=(-1.19, 1.19),
    )
    b.grid(axis="y", color=".87", linewidth=0.6)
    b.legend(
        loc="upper left", bbox_to_anchor=(0, 0.83), borderpad=0.15, labelspacing=0.24
    )
    fig.savefig(OUT / "chern-windows.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def table(name):
    block = SI.split(r"\label{tab:" + name + "}")[0].rsplit(r"\midrule", 1)[1]
    return [
        [v.strip().replace("$", "").replace(r"^{\dagger}", "") for v in row.split("&")]
        for row in block.split(r"\bottomrule")[0].split(r"\\")
        if "&" in row
    ]


def localizers():
    bands = []
    for label, n, scale, nu, gap in table("si-stanene-flattening"):
        if label == "DZVP/200 Ry" and float(scale) in (1, 1.25):
            bands.append((int(n), float(scale), int(nu), float(gap)))
    for label, _, g1, g2, _ in table("si-stanene-large-torus"):
        if label.startswith("DZVP"):
            n = int(label.split("=")[1])
            bands.extend([(n, 1, 1, float(g1)), (n, 1.25, 1, float(g2))])
    bi = np.array(table("bi96-bases"), float)
    assert len(bands) == 16 and bi.shape == (9, 5)
    print("Stanene:", bands)
    print("Bi disagreement:", bi[bi[:, 2] != bi[:, 4]])
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(7.2, 3.2), layout="constrained", gridspec_kw={"wspace": 0.025}
    )
    for i, (scale, color, shape) in enumerate([(1, BLUE, "o"), (1.25, RED, "s")]):
        sample = np.array([r for r in bands if r[1] == scale])
        for ax, x, y, indices, label in [
            (a, sample[:, 0], sample[:, 3], sample[:, 2], rf"$\eta/\Delta={scale}$"),
            (
                b,
                bi[:, 0] * 1000,
                bi[:, 1 + 2 * i],
                bi[:, 2 + 2 * i],
                ["DZVP", "TZVP"][i],
            ),
        ]:
            ax.plot([], [], c=color, marker=shape, ms=5, lw=0, label=label)
            for value in (0, 1):
                k = indices == value
                ax.plot(
                    x[k],
                    y[k],
                    lw=0,
                    marker=shape,
                    ms=5,
                    mec=color,
                    mew=1.1,
                    mfc=color if value else "white",
                )
    a.set_title("(a)  Stanene, flattened spectrum", loc="left")
    b.set_title("(b)  96-atom Bi flake", loc="left")
    a.set(
        xlabel=r"Torus size $N$ ($N\times N$)",
        ylabel=r"Localizer gap / $\Delta$",
        xticks=[3, 6, 9, 12, 15, 18, 21],
        ylim=(0, 0.7),
    )
    b.set(
        xlabel=r"$\kappa$ (millihartree/bohr)",
        ylabel="Localizer gap (millihartree)",
        xticks=[0.5, 1, 1.5, 2, 2.5, 3, 3.5],
        ylim=(-0.22, 7.3),
    )
    for ax, loc in [(a, "upper right"), (b, "upper left")]:
        ax.legend(loc=loc, handletextpad=0.3)
        ax.grid(axis="y", color=".87", lw=0.6)
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                lw=0,
                marker="o",
                ms=5,
                mec="k",
                mfc="k" if v else "white",
                label=rf"$\nu={v}$",
            )
            for v in (1, 0)
        ],
        loc="outside lower center",
        ncol=2,
        handletextpad=0.1,
    )
    fig.savefig(OUT / "localizer-indices.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def hall(masses, n, kbt, gamma, offset=0.5):
    """Two-band Kubo response at mu=0, in e^2/h. Integrate one quadrant by reflection."""
    if offset == 0:
        k = 2 * np.pi * np.arange(n) / n
    else:
        assert n % 2 == 0 and offset == 0.5
        k = 2 * np.pi * (np.arange(n // 2) + 0.5) / n
    c = np.cos(k)
    total = c[:, None] + c
    product = c[:, None] * c
    # Positive form avoids cancellation at the Dirac points.
    sine2 = np.sin(k) ** 2
    transverse = sine2[:, None] + sine2
    values = []
    for m in masses:
        r2 = transverse + (m + total) ** 2
        r = np.sqrt(r2)
        sigma = (
            -2
            * (total + m * product)
            * np.tanh(r / (2 * kbt))
            / (r * (4 * r2 + gamma**2))
        )
        values.append(2 * np.pi * sigma.mean())
    return np.array(values)


def hall_figure():
    text = (PROJECT / "validation/development/real-space-chern/serial.out").read_text()
    ref = np.array(
        [
            list(map(float, s.split(":")[-1].split()))
            for s in text.splitlines()
            if s.startswith("Hall Chern model mass")
        ]
    )
    np.testing.assert_allclose(
        hall(ref[:, 0], 48, 0.01, 0.001, 0), ref[:, 1], rtol=0, atol=6e-12
    )
    # Half-step meshes exclude isolated band touchings; the curves describe finite broadening.
    ms = np.linspace(-3, 3, 241)
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(7.1, 2.95),
        layout="constrained",
        gridspec_kw={"width_ratios": [1.52, 1]},
    )
    for gamma, color, style in [(0.5, BLUE, "--"), (0.1, RED, "-")]:
        values = hall(ms, 384, 0.05, gamma)
        refined = hall(ms, 768, 0.05, gamma)
        print(
            "Hall",
            gamma,
            "mesh discrepancy",
            abs(values - refined).max(),
            "oddness",
            abs(refined + refined[::-1]).max(),
            "sigma(1)",
            refined[160],
        )
        assert abs(refined + refined[::-1]).max() < 1e-12
        for ax in axes:
            ax.plot(ms, refined, c=color, ls=style, lw=1.6, label=rf"$\Gamma={gamma}$")
    a, b = axes
    for ax in axes:
        ax.axhline(0, color=".65", lw=0.6, zorder=0)
        ax.set_xlabel(r"Mass $m$")
        ax.set(ylim=(-1.12, 1.12), yticks=[-1, -0.5, 0, 0.5, 1])
    for m in [-2, 0, 2]:
        a.axvline(m, ls=":", color=".45", lw=0.8, zorder=0)
    a.set(xlim=(-3, 3), ylabel=r"$\sigma^A_{xy}$  ($e^2/h$)")
    b.legend(loc="upper left", handlelength=1.9)
    b.set(xlim=(-0.5, 0.5), xticks=[-0.5, -0.25, 0, 0.25, 0.5])
    a.set_title("(a)  Hall plateaus", loc="left")
    b.set_title("(b)  Response near zero mass", loc="left")
    fig.savefig(OUT / "hall-mass.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    hall_figure()
    chern()
    localizers()
