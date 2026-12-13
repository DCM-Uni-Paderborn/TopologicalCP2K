# Bloch conductivity (Section S6)

Run the two [Ne inputs](bloch-kubo/) from the directory containing
`neon.inc`. Point `CP2K_DATA_DIR` to the data directory of the
[CP2K source](closing-source/README.txt). The density grid has one
level at 2000 Ry, with a relative cutoff of 40 Ry. Both calculations
use PBE, the UZH DZVP basis and GTH spin-orbit parameters for Ne.

```sh
cd validation/development/bloch-kubo
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_STACKSIZE=128M
cp2k.ssmp -i primitive.inp -o primitive.out
cp2k.ssmp -i supercell.inp -o supercell.out
```

| Cell | Explicit mesh | Original SCF energy (hartree) | Sheet conductivity (S) |
| --- | --- | ---: | ---: |
| Primitive | 3 x 1 x 2 | -34.923548219306689 | 6.21105320e-9 |
| 3 x 1 x 2 | 1 x 1 x 1 | -209.541289276241002 | 6.21105320e-9 |

Divide the second energy by six before comparing the two cells. The
absolute difference is 6.60e-9 hartree per primitive cell. Read the
conductivity directly from `KUBO_TRANSPORT| sigma_iso[S]` without rescaling.

The portable inputs reconstruct the reported settings using the archived
Bloch template. Both select explicit k-point sampling, including Gamma in
the supercell. An independent Linux rerun with the [S14 build](platform-validation/README.txt)
on one MPI rank and two threads reproduced both printed conductivities.
Its energies were -34.923548217472330 and -209.541289303080021 hartree,
a difference of 2.92e-10 hartree per primitive cell.

The [Hall archive](kubo-hall/methods-results.tar.gz) contains the separate
200 Ry PADE controls under `tests/QS/regtest-kubo-transport/`
(`bloch-soc.inp`, `bloch-supercell.inp` and `bloch-common.inc`). Their
conductivities are 6.42389197e-9 and 6.35401974e-9 S, respectively. Both
the functional and grid cutoff differ from the PBE comparison.

## Symmetry controls

The same archive contains the full, K290 and SPGLIB inputs for Bi and
diamond in `tests/QS/regtest-kubo-transport-spglib/`. For a four-rank run
use `mpiexec -n 4 cp2k.psmp` with the thread settings above.

| System with spin-orbit coupling | Representatives / full grid | Isotropic conductivity (S/cm) |
| --- | ---: | ---: |
| Ne | 4 / 8 | 0.107057468 |
| Bi dimer | 6 / 27 | 303.572782 |
| Primitive diamond | 3 / 8 | 996.335574 |

For Bi and diamond the largest tensor differences relative to the
largest full-grid element are 2.71e-15 and 2.21e-11, respectively.
These comparisons test covariance at fixed settings, not convergence
of a material conductivity.
