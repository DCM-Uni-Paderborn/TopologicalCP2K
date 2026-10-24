"""Independent periodic Chern-marker replay for the manuscript model table.

Run with Python, NumPy and SciPy. Prints JSON to standard output.
This recomputes a lattice model, not a Quickstep electronic-structure run.
The hopping and dual-state conventions match the public topology source.
"""

import json

import numpy as np
import scipy
from scipy.linalg import eigh, solve, svdvals


def model(mass, length=9):
    n = 2 * length**2
    h = np.zeros((n, n), dtype=complex)
    tx = np.array([[0.5, -0.5j], [-0.5j, -0.5]])
    ty = np.array([[0.5, -0.5], [0.5, -0.5]])
    xy = np.array([(x, y) for y in range(length) for x in range(length)])
    for site, (x, y) in enumerate(xy):
        block = slice(2 * site, 2 * site + 2)
        h[block, block] = np.diag([mass, -mass])
        neighbors = [(y * length + (x + 1) % length, tx),
                     (((y + 1) % length) * length + x, ty)]
        for neighbor, hopping in neighbors:
            other = slice(2 * neighbor, 2 * neighbor + 2)
            h[block, other] += hopping
            h[other, block] += hopping.conj().T
    twists = [np.diag(np.repeat(np.exp(-2j * np.pi * xy[:, j] / length), 2))
              for j in range(2)]
    displacement = (xy + length // 2) % length - length // 2
    weights = np.exp(-np.sum(displacement**2, axis=1) / 8.0)
    window = np.diag(np.repeat(weights, 2))
    return h, twists, window, float(weights.sum())


def marker(c, s, twists, w, area, window_area):
    q = []
    minimum = 1.0
    for twist in twists:
        products = []
        for e in (twist, twist.conj().T):
            overlap = c.conj().T @ e @ c
            minimum = min(minimum, float(svdvals(overlap)[-1]))
            dual = solve(s, e @ c, assume_a="pos")
            dual = solve(overlap.T, dual.T).T
            products.append(dual @ dual.conj().T @ s)
        q.append(products[0] - products[1])
    projector = c @ c.conj().T @ s
    commutator = q[0] @ q[1] - q[1] @ q[0]
    trace = np.trace(solve(s, w, assume_a="pos") @ commutator @ projector)
    return float(-area * trace.imag / (8 * np.pi * window_area)), minimum


def evaluate(mass, expected):
    h, twists, w, window_area = model(mass)
    n = len(h)
    s = np.eye(n, dtype=complex)
    _, c = eigh(h)
    c = c[:, :n // 2]
    value, minimum = marker(c, s, twists, s, 81.0, 81.0)
    local, _ = marker(c, s, twists, w, 81.0, window_area)
    rng = np.random.default_rng(2602)
    raw = rng.normal(size=(n // 2, n // 2)) + 1j * rng.normal(size=(n // 2, n // 2))
    gauge, _ = np.linalg.qr(raw)
    rotated, _ = marker(c @ gauge, s, twists, w, 81.0, window_area)
    change = np.diag(np.linspace(0.8, 1.2, n).astype(complex))
    change += 0.01j * np.diag(np.ones(n - 1), 1)
    transformed, _ = marker(solve(change, c), change.conj().T @ change,
                            [change.conj().T @ e @ change for e in twists],
                            change.conj().T @ w @ change, 81.0, window_area)
    reversed_plane, _ = marker(c, s, twists[::-1], w, 81.0, window_area)
    time_reversed, _ = marker(c.conj(), s, twists, w, 81.0, window_area)
    shifted, _ = marker(c, s, [twists[0] * np.exp(0.37j),
                               twists[1] * np.exp(-0.29j)], w, 81.0, window_area)
    residuals = {
        "window": abs(local - value),
        "occupied_gauge": abs(rotated - local),
        "nonorthogonal_basis": abs(transformed - local),
        "plane_reversal": abs(reversed_plane + local),
        "time_reversal": abs(time_reversed + local),
        "origin_phase": abs(shifted - local),
    }
    assert abs(value - expected) < 0.01, (mass, value)
    assert max(residuals.values()) < 1e-11, residuals
    return {"mass": mass, "chern_reference": expected, "marker": value,
            "window_marker": local, "minimum_dual_sv": minimum,
            "residuals": residuals}


if __name__ == "__main__":
    print(json.dumps({
        "calculation": "independent lattice-model replay, not a CP2K run",
        "reference": "10.1103/PhysRevB.109.014206, symmetric Eq. (15)",
        "source_reference": {
            "repository": "https://github.com/DCM-Uni-Paderborn/cp2k",
            "revision": "74650205a4c5d8897c1c77b07ca05c986be1f0c6",
            "files": ["src/kubo_unittest.F", "src/topology_real_space.F"],
        },
        "numpy": np.__version__, "scipy": scipy.__version__,
        "length": 9, "orbitals_per_site": 2, "occupied_states": 81,
        "window": "exp(-(dx^2+dy^2)/8), minimum-image integer displacements",
        "cases": [evaluate(m, c) for m, c in [(-1, 1), (1, -1), (3, 0)]],
    }, indent=2))
