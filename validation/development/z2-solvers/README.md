# Native localizer benchmarks

Section S7 compares the dense solver on the source rank with native
DBCSR on eight MPI ranks. From this directory run `python3 summarize.py` (standard
library only). It checks the input hashes, both indices, the dense gap
against each native interval, the solve residuals and the nonorthogonal
change of basis before printing Tables S8 and S9. The two tables cover different parts
of the calculation. The model timings are single observations.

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

[Inputs](inputs) use the same scalar 2 × 2 × 1 SCF calculation and
probe energy, position and scale. The property mesh and AO limit vary with size.
Flattening is off, unlike the tests in Section S9. Both solvers use the
same source as the model, including the native symbolic analysis. The
dense reference combines LAPACK and CP2K's own dense Pfaffian routine.

1. In a separate checkout apply [timers.patch](timers.patch) with
   `git apply` before configuring CP2K. The patch measures three dense
   linear algebra steps and the two skew factorizations with
   `SYSTEM_CLOCK`. It changes no matrix operation. Build the MPI
   executable. The measurements used OpenBLAS 0.3.33 and the compiler,
   MPI and thread settings above, with `OMP_STACKSIZE=128M`.
2. Set `CP2K_DATA_DIR` to the source data directory. Use a fresh working
   directory for each run. On Linux, select four disjoint sets A to D of
   eight idle cores each. Use one set per virtual socket. With Open MPI,
   run `mpiexec -n 8 --map-by pe-list=<cores>:ordered --bind-to core cp2k.psmp -i <input>`
   with a comma-separated list of core numbers. The shared virtual machine
   exposed 240 AMD EPYC CPUs, one thread per core.
3. Launch each row below concurrently across core sets. For native runs,
   finish the first row before the second. Start the dense series after
   both native rows. Swap A and B once both dense runs on them finish.
   Leave the first run on D undisturbed. Start the first control on C
   when the dense run there finishes, then the second control once the
   second A/B pair has started.

| Solver and trial | A | B | C | D |
| --- | --- | --- | --- | --- |
| Native 1 | 8 | 9 | 7 | 10 |
| Native 2 | 9 | 8 | 10 | 7 |
| Dense 1 | 8 | 9 | 7 | 10 |
| Dense 2 | 9 | 8 | | |
| Padded 1, 2 | | | 8 | |

For the two controls only, apply [padding.patch](padding.patch) on top
of the timing patch and build separately. Reuse the exact
[8 × 8 dense input](inputs/sn8-dense.inp). The extra eight rows of the
private work array in `localizer_pfaffian_sign` change the stride from
53,248 to 53,312 bytes. At the original stride, corresponding elements of
successive columns have the same offset within a 4096-byte page. The
padding is excluded from all arithmetic, pivoting and checks. The localizer
and skew matrices still have order 6656. Both controls used a separate
core set, so the elapsed time ratio is specific to these measurements.

[stanene.dat](stanene.dat) contains the original output lines plus two
metadata lines per calculation. `RUN` gives mesh size, solver variant,
trial, core set and input SHA-256. `CPU` gives the start offset in seconds,
sampled duration in seconds, mean one-minute system load, clock ticks per
second and the eight process CPU tick increments. Samples span the first
to last observations with all eight ranks present, excluding startup and
shutdown. CPU fractions include MPI busy waits and cannot measure memory
contention. The host was shared.

Table S9 uses the maximum total wall time over ranks (last column of
`qs_scf_post_localizer`), including assembly but excluding SCF. Average
over trials for each mesh and solver, excluding the padding controls.
The native component timers are included in this total.
`DENSE_SECONDS` gives seconds for the metric spectrum, generalized
spectrum, inertia, physical Pfaffian and orientation reference, in order.
The first three measurements include the LAPACK calls. The last two
time CP2K's skew elimination. Neither sum includes assembly.

| CP2K data file | SHA-256 |
| --- | --- |
| `BASIS_MOLOPT_UZH` | `4d0ca385c8d0b2411ac668d90c02ac1b06089148c79b60df431aab0ea0322ef8` |
| `GTH_SOC_POTENTIALS` | `cb8671959ad5dd1c0f403786a69af3f155157ed1af8e5701e63de23ec4b0742e` |
