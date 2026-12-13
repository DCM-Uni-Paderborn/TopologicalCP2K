# Stanene in the XY-periodic cell (Section S9)

The electronic reference uses the same geometry as Section S2 but
sets both the cell and Poisson periodicity to XY. The scalar PBE
calculation uses an 8 x 8 x 1 mesh, followed by GTH spin-orbit coupling
in the full scalar space. The Wilson loops use eight occupied spinors.

| Basis and cutoff | Sampled gap (meV) | Minimum link singular value | Z2 |
| --- | ---: | ---: | ---: |
| [DZVP, 200 Ry](stanene-wilson-dzvp.tar.gz) | 73.69 | 0.95248 | 1 |
| [TZVP, 400 Ry](stanene-wilson-tzvp.tar.gz) | 76.57 | 0.95546 | 1 |

Run from this directory with NumPy and Python 3.12 or later:

```sh
python3 replay_stanene_wilson.py stanene-wilson-dzvp.tar.gz
python3 replay_stanene_wilson.py stanene-wilson-tzvp.tar.gz
```

Each archive contains the native input, output, overlaps, eigenvalues,
Wilson spectrum, basis, potential, relevant sources and a checksum manifest.
The script verifies the files and recomputes 193 loops of 192 points each
from the overlaps. The largest circular differences from the native
centers are below 8e-15 in units of a lattice period.

Use the [corrected SOC comparison](stanene-soc-validation.md) for the
finite-torus localizers. Its before-and-after matrices isolate the
atom-block sign change. That correction does not change the Wilson loops.
