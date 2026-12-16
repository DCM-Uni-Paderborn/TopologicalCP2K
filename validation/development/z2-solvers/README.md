# Independent gap and Pfaffian solvers

Section X.E of the article and Section S7.5, Table S10 of the supplement
use the measurements here. Run `python3 summarize.py` in this directory
to check the indices, interval containment and repeat counts and reproduce
the table. Only the Python standard library is needed.

- [models.csv](models.csv) contains the spin-mixed pair records in model
  energy units. The complex order is half the real order printed by the
  driver. Exclude trial 1 (warm-up) separately for each configuration.
  Take the median of the **sum** of the two per-trial wall times.
  The separate Pfaffian times in S7.5 use the same trials.
- [stanene.csv](stanene.csv) contains the finite-torus calculations in
  hartree. The reference gap in each row is from the matching dense run.
  No warm-up is excluded. Use the maximum total wall time across ranks
  for `qs_scf_post_localizer`, not the complete SCF job. The dense and
  native-gap entries are single runs. The MUMPS entries use three runs.
- [inputs.tar.gz](inputs.tar.gz) holds both original Fortran drivers and
  the ten distinct CP2K inputs. Repeated inputs are byte-identical.
  The archive SHA-256 is
  `fade84afff37b11869fb450e83d26383406ec82df982bf650229edf78a4e9bc5`.

## Repeating the calculations

Use [this CP2K source revision](https://github.com/DCM-Uni-Paderborn/cp2k/tree/a416179f23fdf470af4ffec9d7caad0b69261717)
and its `data` directory. The measurements used a shared AMD EPYC node,
GNU Fortran 15.2, Open MPI 5.0.10, OpenBLAS, DBCSR 2.9.1,
[MUMPS 5.9.1](../mumps.md) with PORD and the
[Tacho skew extension](https://github.com/iyamazaki/Trilinos/tree/02ef047cb4e1e16959714ce50462bb09511d0e9a)
with serial Kokkos. See the [Tacho build settings](../tacho.md).
Enable `CP2K_USE_MPI`, `CP2K_USE_MUMPS` and `CP2K_USE_TACHO` for the
complete comparison. Neither external solver is needed for DBCSR alone.

```sh
tar -xzf inputs.tar.gz
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_STACKSIZE=128M
```

Compile each driver separately against the CP2K build with the same
Fortran modules and libraries as `spectral_localizer_sparse_unittest`.
For example, in a disposable build of the source above, place the
drivers in `src` and append these targets to `src/CMakeLists.txt`:

```cmake
foreach(driver compare_z2 compare_pf)
  add_executable(${driver} ${driver}.F90)
  target_link_libraries(${driver} PRIVATE cp2k stdc++)
  target_compile_options(${driver} PRIVATE -ffree-line-length-none)
endforeach()
```

Run `mpiexec -n R ./compare_z2 N` with (N,R) = (6,1), (6,8), (8,8).
Use `compare_pf` for N = 10 and 12 on 1 and 8 ranks. Retain the
`PAIR` lines ending in `AII spin-mixed`. Fields after `PAIR` give the
trial, mode, real order, sparse and dense status, sparse and dense index,
dense gap, lower and upper bounds, probe residual, gap and Pfaffian
times in seconds, then factor and storage statistics. Modes 1–4 are the
four sparse columns of Table S10, from left to right. Both statuses
must be zero.

For stanene set `CP2K_DATA_DIR` to the source data directory. From each
extracted `runs/sn*` directory run `mpiexec -n 8 cp2k.psmp -i input.inp`
in a clean working directory per trial. The directory name gives the
analysis mesh, Pfaffian solver and gap solver. The input explicitly
disables flattening and uses an atomic initial guess for every run.
Keep the full 2 × 2 × 1 SCF mesh separate from the analysis mesh.
These timings do not use the denser SCF mesh of Section S9.1.

| CP2K data file | SHA-256 |
| --- | --- |
| `BASIS_MOLOPT_UZH` | `4d0ca385c8d0b2411ac668d90c02ac1b06089148c79b60df431aab0ea0322ef8` |
| `GTH_SOC_POTENTIALS` | `cb8671959ad5dd1c0f403786a69af3f155157ed1af8e5701e63de23ec4b0742e` |
