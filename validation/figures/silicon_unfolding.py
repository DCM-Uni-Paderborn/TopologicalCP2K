"""Unfold supercell eigenstates using the exact order-three continuum translation."""

import hashlib
import io
import tarfile
import numpy as np
import matplotlib.pyplot as plt

from model_figures import OUT, PROJECT, RED, BLUE

ARCHIVE = (
    PROJECT / "validation/development/silicon-defect-frozen-density-records.tar.gz"
)
EV = 27.2113838565563
N = 102


def matrix(text, label, n):
    """Read CP2K's AO matrix printout, as in check_gaussian_translation.py."""
    out = np.full((n, n), np.nan)
    cols = []
    for line in text.rsplit(" " + label, 1)[1].splitlines():
        p = line.split()
        if p and all(i.isdigit() for i in p):
            cols = [int(i) - 1 for i in p]
        elif cols and len(p) == len(cols) + 4 and p[0].isdigit():
            row = int(p[0]) - 1
            out[row, cols] = list(map(float, p[4:]))
            if row == n - 1 and cols[-1] == n - 1:
                break
    assert np.isfinite(out).all() and np.max(abs(out - out.T)) < 1e-10
    return out


def read_data():
    assert (
        hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()
        == "ee47ea30ace7122343dcf91db6d2dccecfb96aadb2f71a2b136e673ad15825ac"
    )
    prefix = "build-mpi/silicon-translation-projector-tight/"
    names = ["pristine", "displaced-0.1-supercell", "displaced-0.1-ghost"]
    with tarfile.open(ARCHIVE, "r:gz") as ar:
        logs = [
            ar.extractfile(prefix + name + "/output.out").read().decode()
            for name in names
        ]
        folded = np.loadtxt(
            io.BytesIO(ar.extractfile(prefix + "folded-bands.csv").read()),
            delimiter=",",
        )
    ghost = matrix(logs[-1], "OVERLAP MATRIX", 2 * N)
    for i, log in enumerate(logs[:2]):
        s = matrix(log.split(" *** SCF run converged")[0], "OVERLAP MATRIX", N)
        h = matrix(log, "KOHN-SHAM MATRIX", N)
        if i:
            assert (
                max(
                    np.max(abs(ghost[start : start + N, start : start + N] - s))
                    for start in (0, N)
                )
                < 1e-10
            )
            t = ghost[:N, N:]
        else:
            t = s @ np.kron(np.roll(np.eye(3), -1, axis=0), np.eye(N // 3))
        native = np.array(
            [
                float(line.split(":")[-1])
                for line in log.splitlines()
                if "QUADRATIC_PSEUDOSPECTRUM| Gap [hartree]:" in line
            ]
        )
        yield h, s, t, folded, native


def unfold(h, s, t, folded, native, pristine):
    l = np.linalg.cholesky(s)
    r = np.linalg.solve(l, np.eye(len(h)))
    h0 = r @ h @ r.T
    t0 = r @ t @ r.T
    e, v = np.linalg.eigh(h0)
    # Check the continuum normal Gram against the stored native results.
    ref = []
    for q in (-0.5, -1 / 3, 0, 1 / 3, 0.5):
        phase = np.exp(-2j * np.pi * q)
        norm = 2 * np.eye(N) - phase * t0 - phase.conjugate() * t0.T
        for energy in (-0.5, -0.3, -0.1, 0, 0.1, 0.3, 0.5):
            a = h0 - energy * np.eye(N)
            ref.extend(np.linalg.eigvalsh(a @ a + 0.3**2 * norm)[:3])
    print("Native quadratic comparison", np.max(abs(ref - native**2)))
    assert len(native) == 105 and max(abs(ref - native**2)) < 5e-10
    # T is a compression. The inverse term is its adjoint, not T S^{-1} T.
    phases = np.exp(-2j * np.pi * np.array([0, 1 / 3, -1 / 3]))
    w = np.array([(np.eye(N) + z * t0 + z.conjugate() * t0.T) / 3 for z in phases])
    assert np.max(abs(w.sum(axis=0) - np.eye(N))) < 1e-12
    assert np.min(np.linalg.eigvalsh(w)) > -1e-10
    weights = np.diagonal(v.T @ w @ v, axis1=-2, axis2=-1).real
    print("Sum rule residual", np.max(abs(weights.sum(axis=0) - 1)))
    assert np.max(abs(weights.sum(axis=0) - 1)) < 1e-11
    # Sum over whole multiplets for gauge-independent spectral weights.
    groups = np.split(np.arange(N), np.where(np.diff(e) > 1e-8)[0] + 1)
    summary = []
    for g in groups:
        partial = weights[:, g].sum(axis=1)
        if pristine:
            expected = np.sum(abs(folded - e[g].mean()) < 1e-8, axis=1)
            assert np.max(abs(partial - expected)) < 1e-8
        summary.append([e[g].mean(), len(g), *partial])
    print(
        "min/max weight",
        weights.min(),
        weights.max(),
        "total Gamma below gap",
        weights[0, :12].sum(),
    )
    print(
        "Valence manifold",
        [
            (round(float((u - e[11]) * EV), 4), int(n), round(float(g / n), 7))
            for u, n, g, _, _ in summary
            if -1.75 < (u - e[11]) * EV < 0.01
        ],
    )
    return np.array(summary), e[11]


def main():
    spectra = [unfold(*data, i == 0) for i, data in enumerate(read_data())]
    fig, axes = plt.subplots(
        1, 2, figsize=(7.1, 2.95), layout="constrained", sharey=True
    )
    energy = np.linspace(-1.85, 2.7, 2201)
    width = 0.035
    for ax, (bands, ev), title in zip(
        axes, spectra, ["(a)  Pristine Si", r"(b)  Si displaced by 0.1 $\mathrm{\AA}$"]
    ):
        diff = energy[:, None] - (bands[:, 0] - ev) * EV
        kernel = np.exp(-0.5 * (diff / width) ** 2) / (np.sqrt(2 * np.pi) * width)
        ax.semilogy(
            energy,
            np.maximum(1e-8, kernel @ bands[:, 2]),
            c=BLUE,
            label=r"$q=0$",
            lw=1.35,
        )
        ax.semilogy(
            energy,
            np.maximum(1e-8, kernel @ bands[:, 3:].sum(axis=1)),
            c=RED,
            label=r"$q=\pm 1/3$",
            lw=1.35,
            linestyle="--",
        )
        ax.set(
            xlim=(energy[0], energy[-1]),
            ylim=(0.001, 100),
            xlabel=r"$E-E_{\mathrm{v}}$ (eV)",
        )
        ax.set_title(title, loc="left")
        ax.grid(axis="y", color=".87", lw=0.55)
    axes[0].set_ylabel(r"Spectral weight (eV$^{-1}$)")
    axes[0].legend(
        loc="upper center",
        bbox_to_anchor=(0.56, 0.99),
        handlelength=1.4,
        handletextpad=0.4,
    )
    fig.savefig(OUT / "silicon-unfolding.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
