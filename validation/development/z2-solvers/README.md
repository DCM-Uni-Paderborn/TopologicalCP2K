# Native localizer benchmarks

Section S7 compares LAPACK on the source rank with native DBCSR on eight
MPI ranks. From this directory run `python3 summarize.py` (standard
library only). It checks the input hashes, both indices, the dense gap
against each native interval, the solve residuals and the nonorthogonal
change of basis before printing Tables S8 and S9. Each time is a single
observation on a shared AMD EPYC node. Do not mix the two timing scopes.

## Spin-mixed model

[model.F90](model.F90) constructs two coupled time-reversed layers.
[models.dat](models.dat) contains the six original `PAIR` lines. They
list trial, mode, real order, two status codes, two indices, dense gap,
lower and upper endpoints, relative solve residual, seconds for the
metric and gap, seconds for the Pfaffian, factorization count, skew
panel entries and buffer bytes, input and factor entries, dense
seconds, metric ratio and basis label. The stored percentage counts
the union of the lower triangles of the two matrices including the
diagonal. The times exclude matrix construction and input conversion.

Use the [native CP2K source](https://github.com/DCM-Uni-Paderborn/cp2k/tree/c3af75c465252ba832421f822be238a4e3ad953a)
and its data directory. In a separate build, place the driver in
`src` and add the following target to `src/CMakeLists.txt`:

```cmake
add_executable(localizer_pair model.F90)
target_link_libraries(localizer_pair PRIVATE cp2k)
target_compile_options(localizer_pair PRIVATE -ffree-line-length-none)
```

Build with MPI, DBCSR and GNU Fortran. The runs used GNU Fortran 15.2,
Open MPI 5.0.10 and OpenBLAS with `OMP_NUM_THREADS=1` and
`OPENBLAS_NUM_THREADS=1`. Run `mpiexec -n 8 ./localizer_pair N` for
N = 8, 12 and 16. The [crossing control](crossing.dat) is the sequence
of five `two-sided gap crossing` lines from the same build's
`spectral_localizer_sparse_unittest` on eight ranks. Its gap, lower
and upper columns distinguish an unresolved interval from an exact zero.

## Stanene

[stanene.dat](stanene.dat) contains the relevant original output lines
for each [input](inputs). A RUN header gives the mesh size, solver and
SHA-256 of the input. Take the last (maximum total) column of the CP2K
timer `qs_scf_post_localizer`. It includes assembly but not the SCF
cycle. The metric and Pfaffian timers are components, not extra time.
The 2 × 2 × 1 SCF mesh, energy, position and scale are fixed. Only
the property mesh and corresponding AO limit change with size.
Flattening is off. These are not the flattened systems of Section S9.

For new calculations with the native source above, remove the redundant
`GAP_SOLVER DBCSR` line from a working copy of each native input.
`SOLVER DBCSR` selects both native steps. Keep the archived inputs
unchanged. Set `CP2K_DATA_DIR` to the CP2K data directory, use the
same thread limits as above and run `mpiexec -n 8 cp2k.psmp -i input.inp`
in a distinct directory for each case.

For the measured configurations the original inputs apply as supplied.
The dense references use the localizer sources for
[7, 9 and 10](https://github.com/DCM-Uni-Paderborn/cp2k/tree/4cdc9ef5ca700730659cb7d39c77f98ff22b11a6)
and [8](https://github.com/DCM-Uni-Paderborn/cp2k/tree/3e56c09ea885af8ac0de7fbe63a4e9d4a6a071a6).
The complete native series used the
[blocked factorization](https://github.com/DCM-Uni-Paderborn/cp2k/tree/bd787c7bf2f8e1df9fe3c673b9a36c02cf9794c7)
with [the recorded metric routine](stanene-metric.patch). Apply the
patch with `git apply` at that source root. The resulting
`src/wf_topology/localizer_sparse_inertia.F` has SHA-256
`30e35d15346a200f8e3219ec4cecf5176a4adf5c2196abc69f9bfc8261c3b3e2`.
The four native measurements precede the later reuse of symbolic fill.
They are not reruns of the final model build.

| CP2K data file | SHA-256 |
| --- | --- |
| `BASIS_MOLOPT_UZH` | `4d0ca385c8d0b2411ac668d90c02ac1b06089148c79b60df431aab0ea0322ef8` |
| `GTH_SOC_POTENTIALS` | `cb8671959ad5dd1c0f403786a69af3f155157ed1af8e5701e63de23ec4b0742e` |
