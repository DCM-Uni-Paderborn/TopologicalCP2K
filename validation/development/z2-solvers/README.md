# Native localizer benchmarks

Section S7 compares the dense solver with native DBCSR. Run
`python3 summarize.py` here to reproduce Tables S8 and S9 using only
the Python standard library. The script checks the inputs, the indices,
the dense Pfaffian signs, the gap intervals, the solve residuals and
the nonorthogonal change of basis. The model uses a single thread on
one rank for each dense solve and eight MPI ranks for DBCSR. The
stanene comparison allocates eight cores to each solver.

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

## Stanene on eight cores per solver (Table S9)

The [inputs](inputs) share the same scalar 2 × 2 × 1 SCF calculation,
probe energy, position and scale. The property mesh and AO limit vary with
size. There is no spectral flattening. Use the
[CP2K source for Table S9](https://github.com/DCM-Uni-Paderborn/cp2k/tree/ef730b07ae038098820307ec3ba8f5ecc89b1bcb)
and its data directory. Apply the [measurement patch](timers.patch)
with `git apply /absolute/path/to/timers.patch` in the CP2K source root.
Build in release mode with GNU Fortran 15.2, Open MPI 5.0.10, OpenMP,
DBCSR, OpenBLAS 0.3.33 (pthreads) and Libxc 7.1.2.

Both methods use the same executable. Set `CP2K_DATA_DIR` to the CP2K
data directory, `OMP_NUM_THREADS=1`, `OMP_DYNAMIC=FALSE` and
`OMP_STACKSIZE=128M`. The patch records wall and process CPU times and
the two dense signs. It requests eight OpenMP threads only for each
dense Pfaffian and restores the initial setting after each call.
LAPACK uses eight OpenBLAS threads in separate calls. The unpatched
routine respects the caller's OpenMP setting.

Choose disjoint sets A and B of eight idle cores on two different sockets.
Replace A and B below by comma-separated core numbers and N by the mesh
size. Use absolute input paths and separate working directories. Launch
the commands together, wait for both to finish and exchange A and B for
the repeat. Run one size at a time. We ran N = 7, 8, 9 and 10 in sequence.

```sh
OPENBLAS_NUM_THREADS=8 mpiexec -n 1 --map-by pe-list=A --bind-to core cp2k.psmp -i inputs/snN-dense.inp
OPENBLAS_NUM_THREADS=1 mpiexec -n 8 --map-by pe-list=B:ordered --bind-to core cp2k.psmp -i inputs/snN-native.inp
```

The shared AMD EPYC virtual machine exposed 240 logical CPUs, one per core.
We measured the busy fraction of each CPU as one minus its idle fraction
from the first eight counters in `/proc/stat`. Over the 15 s before each
pair, every selected core had to be at most 10% busy and the other 224
cores at most 20% busy on average. We sampled the latter mean every 5 s
until both runs ended. A mean above 25% over the pair or above 30% over
any 12 consecutive samples disqualified the pair. For shorter runs the
window covers all samples. We required at least
95 GiB available before the launch and 35 GiB throughout. These checks do
not exclude contention for memory bandwidth.

[stanene.dat](stanene.dat) contains the selected CP2K output lines with
the following metadata. The [analysis](summarize.py) checks the placement,
starts, occupancy and numerical results before printing the means.

- `RUN`: mesh size, solver, trial and input SHA-256.
- `DENSE_OMP_THREADS`: OpenMP thread limit for the dense Pfaffians.
- `CPU`: launch time in Unix seconds, OpenBLAS threads per rank, peak
  number of active threads and the eight core numbers. A thread was
  counted as active if it used more than 30% of one core in a 3 s sample.
- `HOST` (once per pair): pre-run mean over the 224 other cores, maximum
  use among the 16 selected cores, then background fractions at 5 s intervals.

Use the maximum inclusive wall time over ranks (last column of
`qs_scf_post_localizer`), including assembly but excluding SCF. The native
components use the same column of `localizer_gap_and_metric` and
`localizer_skew_pfaffian`. `DENSE_SECONDS` and `DENSE_CPU_SECONDS` give
wall and CPU seconds for the metric spectrum, generalized spectrum,
inertia, physical Pfaffian and orientation reference, in order. The
first three wall times form the dense linear algebra column. The last
two time the OpenMP Pfaffians. Divide the summed CPU time by the
summed wall time for each group to estimate average CPU use, including
any busy waiting. `DENSE_SIGNS` gives the two signs in the same order.
Component times exclude assembly. All times in Table S9 are means of
the two runs per method and mesh.

[stanene-quiet7.dat](stanene-quiet7.dat) records two more pairs at N = 7
with the same core swap and a tighter limit on mean background load
(11.5% before launch and 12% over each pair). The script reports this
control separately. It does not enter Table S9.

## Separate column-stride control (Section S7)

Only [8 × 8](inputs/sn8-dense.inp) has a working column stride divisible
by 4096 bytes. Adding eight double precision values changes the stride
from 53,248 to 53,312 bytes at fixed order 6656. For this control, use
eight MPI ranks with one OpenBLAS thread each, so the dense calculation
runs on a single rank. Compare the [original routine](https://github.com/DCM-Uni-Paderborn/cp2k/tree/c3af75c465252ba832421f822be238a4e3ad953a)
with the [padded serial version](#spin-mixed-model). These are the
`reference` and `current` versions in the stride test, respectively.
Both predate the OpenMP Pfaffian routine. Apply the same [wall-clock patch](https://github.com/DCM-Uni-Paderborn/TopologicalCP2K/blob/cce792bfede21adc12bedd9564706bdd5070e60b/validation/development/z2-solvers/timers.patch)
to both versions and use the same dense input for each pair.
Launch each pair together on two disjoint eight-core sets on the
same socket and exchange sets on repetition. The first pairs for all
four sizes started together, one pair per socket.

[stride.dat](stride.dat) lists N, version, trial, core-set label, input
SHA-256, relative start time in seconds, two signs and the two Pfaffian
wall times in seconds. Sum those times within a run, then compare the
two-run means. The three unpadded sizes also show timing changes, so
the entire difference at size 8 cannot be attributed to padding.
These controls do not enter Table S9.

| CP2K data file | SHA-256 |
| --- | --- |
| `BASIS_MOLOPT_UZH` | `4d0ca385c8d0b2411ac668d90c02ac1b06089148c79b60df431aab0ea0322ef8` |
| `GTH_SOC_POTENTIALS` | `cb8671959ad5dd1c0f403786a69af3f155157ed1af8e5701e63de23ec4b0742e` |
