# Native localizer benchmarks

Section S7 compares the dense solver on the source rank with native
DBCSR on eight MPI ranks. From this directory run `python3 summarize.py` (standard
library only). It checks the input hashes, both indices, both Pfaffian signs, the
dense gaps against each native interval, the solve residuals and the nonorthogonal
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

Use the [native CP2K source](https://github.com/DCM-Uni-Paderborn/cp2k/tree/7d8531d01cff3cd0d44206c28fa9b869d4c61239)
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

1. Use the source above for `current` and `native`. For the dense
   comparison only, use the [unmodified reference](https://github.com/DCM-Uni-Paderborn/cp2k/tree/c3af75c465252ba832421f822be238a4e3ad953a)
   for `reference`. Apply [timers.patch](timers.patch) with `git apply`
   to both dense builds. It adds `SYSTEM_CLOCK` calls and prints the
   signs without changing the arithmetic. The native runs and the model
   use the production build without this patch. Build with OpenBLAS
   0.3.33 and the compiler, MPI and thread settings above. Set
   `OMP_STACKSIZE=128M`.
2. Set `CP2K_DATA_DIR` to the source data directory. Use a fresh working
   directory for each run. The shared virtual machine exposed 240 AMD
   EPYC CPUs, one thread per core. Select eight disjoint sets of eight
   idle cores, two sets on each of four virtual sockets. With Open MPI use
   `mpiexec -n 8 --map-by pe-list=<cores>:ordered --bind-to core cp2k.psmp -i <input>`.
   Substitute a comma-separated list of core numbers and the input file.
3. For each size, launch the two dense executables together on their
   assigned sets with the same input. Exchange core sets on the repeat.
   The first dense trials started together across sizes. The native
   calculations used E and F between the two dense trials at size 7.
   Pair sizes 7 and 8, then 9 and 10, swapping sets on each repeat.

| Mesh size | Dense reference | Dense current | Native |
| --- | --- | --- | --- |
| 7 | E, F | F, E | E, F |
| 8 | A, B | B, A | F, E |
| 9 | C, D | D, C | E, F |
| 10 | G, H | H, G | F, E |

Only the [8 × 8 dense case](inputs/sn8-dense.inp) has a working column
stride divisible by 4096 bytes. The current routine adds eight double
precision values between columns, changing the stride from 53,248 to
53,312 bytes without changing the matrix order of 6656. The other
three sizes serve as unpadded controls. The reported timings are
specific to this node and workload.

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
over the two trials for each mesh in `current` and `native`. The two
native components are included in the total. The `reference` runs
are timing controls and do not enter the table. `DENSE_SIGNS`
records the physical and orientation Pfaffian signs separately.
`DENSE_SECONDS` gives seconds for the metric spectrum, generalized
spectrum, inertia, physical Pfaffian and orientation reference, in order.
The first three measurements include the LAPACK calls. The last two
time CP2K's skew elimination. Neither sum includes assembly.
For the comparison in S7 we add the two Pfaffian times per trial,
average those sums separately for each version, and report the change
relative to the reference mean. The timing differences on the three
unpadded meshes show that the full reduction at size 8 cannot be
ascribed to the change in stride alone.

| CP2K data file | SHA-256 |
| --- | --- |
| `BASIS_MOLOPT_UZH` | `4d0ca385c8d0b2411ac668d90c02ac1b06089148c79b60df431aab0ea0322ef8` |
| `GTH_SOC_POTENTIALS` | `cb8671959ad5dd1c0f403786a69af3f155157ed1af8e5701e63de23ec4b0742e` |
