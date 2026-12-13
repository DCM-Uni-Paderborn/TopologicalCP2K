"""Recompute the Wilson spectra, minimum singular values and parity in Section S9."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import tarfile
import tempfile

import numpy as np


def circle_distance(a, b):
    a, b = np.sort(np.mod(a, 1.0)), np.sort(np.mod(b, 1.0))
    return min(float(np.max(np.abs(np.mod(a - np.roll(b, i) + 0.5, 1.0) - 0.5)))
               for i in range(len(a)))


def wilson_replay(work):
    native = np.loadtxt(work / "stanene.wilson")
    results = []
    with (work / "stanene.mmn").open() as stream:
        next(stream)
        nb, nk, nn = map(int, next(stream).split())
        assert nb == 8 and nn == 1 and nk % len(native) == 0
        npoint = nk // len(native)
        for loop in range(len(native)):
            product = np.eye(nb, dtype=complex)
            smallest = 1.0
            for point in range(npoint):
                source, target, gx, gy, gz = map(int, next(stream).split())
                assert source == loop*npoint + point+1
                assert target == loop*npoint + (point+1) % npoint+1
                assert (gx, gy, gz) == ((1, 0, 0) if point == npoint-1 else (0, 0, 0))
                values = np.array([list(map(float, next(stream).split())) for _ in range(nb*nb)])
                matrix = (values[:, 0] + 1j*values[:, 1]).reshape((nb, nb), order="F")
                u, s, vh = np.linalg.svd(matrix)
                product = product @ u @ vh
                smallest = min(smallest, float(s[-1]))
            centres = np.mod(np.angle(np.linalg.eigvals(product))/(2*np.pi), 1.0)
            results.append([smallest, *np.sort(centres)])
        assert not stream.read().strip()
    result = np.array(results)
    error = max(circle_distance(a[1:], b[2:]) for a, b in zip(result, native, strict=True))
    sv_error = float(np.max(abs(result[:, 0]-native[:, 1])))
    assert error < 1e-10 and sv_error < 1e-10, (error, sv_error)
    gap_centres = []
    for values in result[:, 1:]:
        widths = np.diff(np.r_[values, values[0]+1])
        i = np.argmax(widths)
        gap_centres.append((values[i]+0.5*widths[i]) % 1.0)
    crossings = 0
    for values, left, right in zip(result[1:, 1:], gap_centres[:-1], gap_centres[1:], strict=True):
        assert min(abs(values-left)) > 1e-12
        crossings += int(np.count_nonzero((values > min(left, right)) & (values < max(left, right))))
    assert crossings % 2 == 1
    return {"loop_points": npoint, "loops": len(native), "bands": nb,
            "numpy_z2": crossings % 2, "maximum_wcc_circle_error": error,
            "minimum_link_singular_value": float(min(result[:, 0])),
            "maximum_link_singular_value_error": sv_error}


def parse_case(work, root):
    source = (work / "input.inp").read_text()
    text = (work / "output.out").read_text()
    assert "PROGRAM ENDED AT" in text and "*** SCF run converged" in text, work
    metadata = json.loads((work / "run.json").read_text())
    assert metadata["returncode"] == 0
    common = {"case": str(work.relative_to(root)),
              "basis": re.search(r"BASIS_SET (\S+)", source)[1],
              "cutoff": int(re.search(r"^\s*CUTOFF (\d+)", source, re.M)[1]),
              "ranks": int(metadata["command"][2]) if metadata["command"][0] == "mpiexec" else 1,
              "elapsed_seconds": metadata["elapsed_seconds"],
              "scf_energy_hartree": float(re.findall(r"Total energy:\s+(\S+)", text)[-1])}
    assert "WILSON_MESH" in source and "Wilson surface sampling converged." in text
    assert "Converged Z2 invariant: 1" in text
    common.update(wilson_replay(work))
    for label, key in (("Maximum selected-band energy", "valence_max_ev"),
                       ("Minimum excluded-band energy", "conduction_min_ev"),
                       ("Sampled indirect gap", "sampled_indirect_gap_ev")):
        common[key] = float(re.findall(re.escape(label) + r" \[eV\]:\s+(\S+)", text)[-1])
    assert common["sampled_indirect_gap_ev"] > 0
    return common


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        with tarfile.open(args.archive) as archive:
            archive.extractall(root, filter="data")
        manifest = json.loads((root / "manifest.json").read_text())
        for name, expected in manifest["files"].items():
            path = root / name
            assert path.is_file() and path.stat().st_size == expected["bytes"], name
            with path.open("rb") as stream:
                assert hashlib.file_digest(stream, "sha256").hexdigest() == expected["sha256"], name
        (source,) = root.rglob("input.inp")
        result = parse_case(source.parent, root)
        assert result["basis"].startswith(manifest["basis"] + "-")
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
