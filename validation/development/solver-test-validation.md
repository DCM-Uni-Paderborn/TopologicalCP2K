# Periodic localizer and molecular subspace checks

Use [the native benchmark records](z2-solvers/README.md) for the factorization
times and gap-closing controls in S7. The earlier, mixed archive here supports
the Ne mesh/supercell comparison in S7 and the Bi2 subspace check in S8.
Its solver-specific timings are not used in either benchmark table.

## Reproduction

Run `python3 validation/development/summarize_solver_tests.py` from the paper
repository with NumPy available. The script reads `solver-test-records.tar.gz`
without extracting it and regenerates `solver-test-summary.json`. SHA-256
checksums identify the archive and every member. The script also verifies
the extra control records that were produced by the same historical driver.

Extract the archive in an empty directory and run the two torus inputs
from `build-serial/`. The relative includes resolve to `torus-common.inc`
under the archived `tests/` tree. Only the location of that include was
changed. Set `CP2K_DATA_DIR` to the CP2K data directory.

### Periodic localizer

`torus-converged-{kpoints,supercell}.out` compares the same six-cell torus,
constructed from a primitive full mesh or a Gamma supercell. Both Ne/SOC
localizers have order 312 and Z2 index 0. Their generalized gaps differ by
4.27962e-10 Ha and the separately converged total energies, normalized to one
primitive cell, differ by 6.59982e-9 Ha. The latter is not zero and must not be
confused with a raw total-supercell/primitive energy comparison.

### Molecular quadratic states

Both GPW and GAPW are GTH-pseudopotential fixtures, not two independent
all-electron material predictions. Their recorded results coincide at printed
precision. The largest solver-to-solver gap difference is 5.99521e-15 Ha.
The iterative solver takes 145 Ritz steps and reaches a maximum eigenpair
residual of 8.21662e-10 Ha^2; the dense maximum is 2.82115e-15 Ha^2.
Recomputed metric normalization errors are at most 1.08802e-14, and the four
cross-subspace singular values differ from unity by less than 1e-10.
Near-unit singular values do not imply equally precise individual eigenvectors
inside a degenerate Kramers pair. The test compares the whole four-state space.
