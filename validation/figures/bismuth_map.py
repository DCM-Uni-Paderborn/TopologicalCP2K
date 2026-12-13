"""Spatial localizer gaps from the complete Bi96 DZVP spinor export in S16."""

import argparse
import hashlib
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import eigvalsh, lu_factor, lu_solve
from scipy.sparse.linalg import LinearOperator, eigsh

KAPPA = 0.001
DIGEST = "daf4c80eff844bfb026e6b19c850e39a2d086d0b33a2cca63092b34ccc9dcfc7"


def shifted(x, y):
    # Moving the query adds a four-by-four Clifford matrix times the AO identity.
    b = -KAPPA * (x - 1j * y) / bohr
    z = np.eye(2) * b
    change = skew(np.block([[0 * z, z], [z.conj().T, 0 * z]]))[0]
    a = a0.copy(order="F")
    n = len(a) // 4
    idx = np.arange(n)
    for i, j in zip(*np.nonzero(change)):
        a[i * n + idx, j * n + idx] += change[i, j]
    return a


def query(task):
    index, x, y = task
    a = shifted(x, y)
    lu = lu_factor(a, overwrite_a=True, check_finite=False)

    def inverse_gram(v):
        return lu_solve(
            lu, lu_solve(lu, v, check_finite=False), trans=1, check_finite=False
        )

    op = LinearOperator(a.shape, matvec=inverse_gram, dtype=float)
    v0 = np.random.default_rng(index + 210).normal(size=len(a))
    val, vec = eigsh(op, k=1, which="LA", tol=1e-12, ncv=12, v0=v0)
    gap = 1 / np.sqrt(val[0])
    left = vec[:, 0]
    right = gap * lu_solve(lu, left, check_finite=False)
    del lu, a
    a = shifted(x, y)
    res = max(
        np.linalg.norm(a @ right - gap * left), np.linalg.norm(a.T @ left - gap * right)
    )
    if not (
        np.isfinite(gap)
        and gap > 0
        and res < 1e-9
        and abs(np.linalg.norm(right) - 1) < 1e-9
    ):
        raise ArithmeticError((x, y, gap, res))
    return index, gap, res


def direct(pt):
    x, y = pt
    # Independent complex Hermitian calculation, before the real skew transform.
    z = b - KAPPA * (x - 1j * y) * np.eye(len(h)) / bohr
    l = np.block([[h, z], [z.conj().T, -h]])
    values = eigvalsh(l, overwrite_a=True, driver="evd", check_finite=False)
    return float(np.min(np.abs(values)))


def line_point(x):
    from check_bloch_localizer import skew_sign

    _, gap, res = query((int(round(100 * x)) + 3200, x, 0.0))
    if gap <= 1e-9:
        raise ArithmeticError("Unresolved gap")
    sign = skew_sign(shifted(x, 0.0))
    return dict(
        x_angstrom=float(x),
        gap_hartree=float(gap),
        residual=float(res),
        index=(1 - sign * reference_sign) // 2,
    )


def main():
    global h, b, skew, a0, bohr
    global reference_sign
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "archive", type=Path, help="Extracted bismuth-size96 archive root"
    )
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--line",
        action="store_true",
        help="Include Pfaffian signs on the central line instead of the 2D scan",
    )
    args = parser.parse_args()
    base = args.archive.resolve()
    sys.path.insert(0, str(base))
    import analyze_bismuth_flakes as ao
    from gaussian_states import read_snapshot, primitive_integrals
    from check_bloch_localizer import aii_skew

    bohr = ao.BOHR_ANGSTROM
    skew = aii_skew
    case = base / "flake96-spectrum"
    src = case / "bismuth.topology"
    with src.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == DIGEST
    meta = json.loads((case / "analysis.json").read_text())
    for module in (
        ao,
        sys.modules["gaussian_states"],
        sys.modules["check_bloch_localizer"],
    ):
        file = Path(module.__file__)
        assert (
            hashlib.sha256(file.read_bytes()).hexdigest() == meta["methods"][file.name]
        )
    data = read_snapshot(src)
    cache = case / "independent-ao-moments.npz"
    if cache.exists():
        with np.load(cache, allow_pickle=False) as npz:
            assert str(npz["snapshot_sha256"]) == DIGEST
            moments = npz["moments"]
    else:
        moments = ao.moments(data, primitive_integrals)
    h, xyz, diagnostics = ao.operators(data, moments)
    assert h.shape == (2496, 2496)
    r0 = data.positions.mean(axis=0)
    positions = (data.positions - r0) * bohr
    e0 = float(data.energies[0, 479:481].mean())
    assert abs(e0 - meta["midpoint_hartree"]) < 1e-12
    ident = np.eye(len(h))
    h = h - e0 * ident
    b = KAPPA * (xyz[0] - 1j * xyz[1] - (r0[0] - 1j * r0[1]) * ident)
    a0, remainder = skew(np.block([[h, b], [b.conj().T, -h]]))
    assert max(remainder, np.max(abs(a0 + a0.T))) < 1e-11
    a0 = np.asfortranarray(a0)
    del data, moments, xyz, ident
    x = np.arange(-15, 16) * 1.5
    y = np.arange(-10, 11) * 1.5
    points = np.array([(u, v) for v in y for u in x])
    center = len(points) // 2
    expected = next(
        q["gap_hartree"] for q in meta["queries"] if q["kappa_hartree_bohr"] == KAPPA
    )
    t0 = time.monotonic()
    _, central, res = query((center, 0, 0))
    print(
        "Center, reference, residual, seconds",
        central,
        expected,
        res,
        time.monotonic() - t0,
        flush=True,
    )
    assert abs(central - expected) < 1e-10
    if args.line:
        from check_bloch_localizer import skew_sign

        n = len(h)
        reference_sign = skew_sign(
            skew(np.diag(np.r_[np.ones(n), -np.ones(n)]).astype(complex))[0]
        )
        samples = np.unique(
            np.r_[x, np.arange(90, 121, 2) / 10, -np.arange(90, 121, 2) / 10]
        )
        with mp.get_context("fork").Pool(args.workers) as pool:
            line = pool.map(line_point, samples, chunksize=1)
        assert line[len(line) // 2]["index"] == 1
        print(
            "Index changes",
            [(a, b) for a, b in zip(line, line[1:]) if a["index"] != b["index"]],
        )
        with args.output.open("x") as f:
            json.dump(
                dict(
                    sha256=DIGEST,
                    kappa_hartree_per_bohr=KAPPA,
                    midpoint_hartree=e0,
                    reference_sign=reference_sign,
                    points=line,
                ),
                f,
                indent=2,
                allow_nan=False,
            )
            f.write("\n")
        return
    gaps = np.full(len(points), np.nan)
    residuals = np.full_like(gaps, np.nan)
    tasks = [(i, u, v) for i, (u, v) in enumerate(points)]
    # Fork read-only matrices on Linux. Run with one BLAS thread per worker.
    with mp.get_context("fork").Pool(args.workers) as pool:
        for j, (i, g, r) in enumerate(pool.imap_unordered(query, tasks)):
            gaps[i] = g
            residuals[i] = r
            if (j + 1) % 50 == 0:
                print(
                    j + 1,
                    "queries in",
                    round(time.monotonic() - t0, 1),
                    "s",
                    flush=True,
                )
        checks = sorted(set([0, center, int(np.argmin(gaps)), center + 8]))
        exact = pool.map(direct, points[checks])
    err = max(abs(gaps[checks] - exact))
    if not (err < 1e-10 and np.isfinite(gaps).all()):
        raise ArithmeticError(err)
    print(
        "Min, max, max residual, direct error, inversion difference",
        gaps.min(),
        gaps.max(),
        residuals.max(),
        err,
        max(abs(gaps - gaps[::-1])),
        flush=True,
    )
    result = dict(
        sha256=DIGEST,
        kappa_hartree_per_bohr=KAPPA,
        midpoint_hartree=e0,
        atom_positions_angstrom=positions.tolist(),
        x_angstrom=x.tolist(),
        y_angstrom=y.tolist(),
        gap_hartree=gaps.reshape(len(y), len(x)).tolist(),
        max_residual_hartree=float(residuals.max()),
        direct=[
            dict(xy_angstrom=points[i].tolist(), gap_hartree=v)
            for i, v in zip(checks, exact)
        ],
        skew_remainder=float(remainder),
        diagnostics=diagnostics,
        numpy=np.__version__,
        scipy=scipy.__version__,
    )
    with args.output.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
