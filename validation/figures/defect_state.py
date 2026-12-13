"""A single attractive site and an exactly known, exponentially decaying state."""

import matplotlib.pyplot as plt
import numpy as np

from model_figures import OUT, BLUE, RED


def scan(n, potential, kappa, xquery, energies):
    sites = np.arange(-n, n + 1)
    h = -np.diag(np.ones(2 * n), 1)
    h += h.T
    h[n, n] = -potential
    gap = np.empty((len(energies), len(xquery)))
    shift = (kappa * (xquery[:, None] - sites)) ** 2
    for i, e in enumerate(energies):
        a = h - e * np.eye(len(h))
        normal = np.broadcast_to(a @ a, (len(xquery), len(h), len(h))).copy()
        normal[:, np.arange(len(h)), np.arange(len(h))] += shift
        gap[i] = np.sqrt(np.linalg.eigvalsh(normal)[:, 0])
    return sites, h, gap


def main():
    q = np.linspace(-12, 12, 97)
    e = np.linspace(-2.9, -1.3, 129)
    k = 0.08
    j, h, gap = scan(30, 1.5, k, q, e)
    _, _, large = scan(40, 1.5, k, q[::4], e[::4])
    print("81 vs 61", abs(large - gap[::4, ::4]).max())
    _, _, clean = scan(30, 0, k, np.array([0]), np.array([-2.5]))
    energy, v = np.linalg.eigh(h)
    psi = np.sqrt(0.6) * (0.5 ** abs(j))
    assert abs(energy[0] + 2.5) < 1e-12
    a = h + 2.5 * np.eye(len(j))
    operator = np.vstack((a, k * np.diag(j)))
    _, sing, vh = np.linalg.svd(operator, full_matrices=False)
    u = vh[-1]
    ge = gap[32, len(q) // 2]
    assert abs(ge - sing[-1]) < 1e-12 and abs(psi @ v[:, 0]) ** 2 > 1 - 1e-12
    print(
        "E exact, quadratic gap, pristine, overlap squared, energy and weighted position residuals",
        energy[0],
        ge,
        clean[0, 0],
        abs(psi @ u) ** 2,
        np.linalg.norm(a @ u),
        k * np.linalg.norm(j * u),
    )
    # Independent generalized eigenvalue check in a nonorthogonal basis.
    f = np.eye(len(j)) + 0.15 * np.diag(np.ones(len(j) - 1), 1)
    s = f.T @ f
    normal = sum(
        b @ np.linalg.solve(s, b) for b in (f.T @ a @ f, k * f.T @ np.diag(j) @ f)
    )
    inv = np.linalg.inv(np.linalg.cholesky(s))
    assert abs(np.linalg.eigvalsh(inv @ normal @ inv.T)[0] - ge**2) < 1e-12
    fig, (ax, b) = plt.subplots(
        1,
        2,
        figsize=(7.1, 2.95),
        layout="constrained",
        gridspec_kw={"width_ratios": [1.12, 1]},
    )
    im = ax.pcolormesh(q, e, gap, shading="nearest", cmap="magma_r", rasterized=True)
    cb = fig.colorbar(im, ax=ax, pad=0.02)
    cb.set_label("Quadratic gap / $t$")
    ax.axhline(-2, c="white", linestyle="--", lw=1)
    ax.plot(0, -2.5, "o", ms=6, mfc="none", mec="k", mew=0.9)
    ax.set(
        xticks=[-12, -6, 0, 6, 12],
        yticks=[-2.8, -2.5, -2, -1.5],
        xlabel="Query position $x/a$",
        ylabel="Energy $E/t$",
    )
    ax.set_title("(a)  Position and energy", loc="left")
    keep = abs(j) <= 6
    b.semilogy(j[keep], psi[keep] ** 2, c=BLUE, ls="-", lw=1.3, label="Bound state")
    b.semilogy(j[keep], u[keep] ** 2, "o", ms=4, c=RED, label="Minimizer")
    b.set(
        xlabel="Site $j$",
        ylabel="Probability",
        xticks=[-6, -3, 0, 3, 6],
        ylim=(1e-5, 1.3),
    )
    b.grid(axis="y", color=".86", lw=0.6)
    b.legend(loc="lower center", handlelength=1.3)
    b.set_title("(b)  State at the defect", loc="left")
    fig.savefig(OUT / "defect-state.pdf", dpi=400, metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
