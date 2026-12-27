# Electronic topology and transport in CP2K: From topological quantum chemistry to spectral localizers

[Data repository](https://github.com/DCM-Uni-Paderborn/TopologicalCP2K) · [CP2K source branch](https://github.com/DCM-Uni-Paderborn/cp2k/tree/TopologicalCP2K)

Inputs, numerical results and analysis programs for the article and its
supplementary material. The [section index](#data-by-section) maps each
calculation to its records. The [figure guide](#figures-and-numerical-examples)
explains how to reproduce all seven plots.

Thomas D. Kühne, Alexander Cerjan, Vladislav Efremkin,
Hermann Schulz-Baldes and Emil Prodan.
Correspondence to Thomas D. Kühne, <tkuehne@cp2k.org>.

## Scope

The article develops a common nonorthogonal Gaussian-orbital representation
for Kubo transport, Wilson-loop analysis, finite and periodic Chern
markers, topological quantum chemistry, spectral localizers and
the quadratic pseudospectrum.
The supplementary material gives numerical settings, independent reference
calculations and quantitative comparisons. Analytic models test known
topological phases. Electronic-structure calculations, including stanene
and bismuth flakes with up to 96 atoms, test the construction and numerical
treatment of the physical operators.

Implementation validation and material convergence are distinct. Reported
indices and gaps refer to the stated Hamiltonian, basis, geometry and
analysis parameters. The article explains which comparisons test physical
operators, solver agreement, symmetry reconstruction or finite-size effects.

## Data by section

The section numbers refer to the supplementary material. Each link leads
to the relevant data, analysis or instructions for reproducing the result.
Table I of the article draws on the conductivity tests in S6, the
periodic Ne and spin-mixed model tests in S7, and the molecular
subspace comparison in S8. The [operator and solver records](validation/development/solver-test-validation.md)
cover both the Ne localizer and the molecular comparison.

| Section | Tables | Subject | Data and methods |
| --- | --- | --- | --- |
| S1 |  | Numerical conventions | [Source snapshots and dependencies](validation/development/closing-source) |
| S2 |  | Wilson loops | [Neon, stanene and figure data](validation/topology/README.md) · [Plotting script](validation/topology/plot_wilson.py) |
| S3 | S1, S2 | Chern pairings and phasons | [Cross-geometry overlaps and pumps](validation/topology/native-phasons) |
| S4 | S3 | Inversion and orbital signatures | [Parity and inversion tests](validation/topology/inversion-tqc) |
| S5 | S4–S7 | Crystalline representations | [Little groups](validation/development/little-group-validation.md) · [Spin lifts](validation/development/gaussian-spin-lift-validation.md) · [Wyckoff families](validation/development/wyckoff-validation.md) · [See the detailed index below](#crystalline-representations) |
| S6 |  | Bloch conductivity | [2000 Ry Ne inputs](validation/development/bloch-kubo) · [Full and symmetry-reduced response](validation/development/bloch-response-summary.md) |
| S7 | S8, S9 | Localizer factorizations | [Native DBCSR and dense measurements, code and inputs](validation/development/z2-solvers/README.md) · [Native operator checks](validation/development/native-dbcsr) · [Mesh and molecular controls](validation/development/solver-test-validation.md) |
| S8 | S10–S15 | Quadratic states and translations | [Molecular states](validation/development/quadratic_pseudospectrum.md) · [Periodic cells](validation/development/periodic-quadratic-validation.md) · [Model translations](validation/development/translation-quadratic-validation.md) · [Finite Gaussian basis](validation/development/gaussian-translation-validation.md) · [Periodic Gaussian basis](validation/development/torus-translation-validation.md) · [Silicon](validation/development/silicon-translation-validation.md) · [Frozen density](validation/development/defect-density-validation.md) |
| S9 | S16–S21 | Stanene and periodic localizers | [Electronic reference](validation/development/stanene-localizer-validation.md) · [Spin–orbit comparison](validation/development/stanene-soc-validation.md) · [Flattening](validation/development/stanene-flattening-validation.md) · [Native solver](validation/development/native-flattening-validation.md) · [Size](validation/development/stanene-convergence) · [Basis and mesh](validation/development/stanene-separated-controls) |
| S9 |  | Independent complete-band references | [Pivot choices](validation/development/pfaffian-pivot) · [Solve probes](validation/development/pfaffian-probes) · [Delayed pivots](validation/development/pfaffian-delayed) · [Independent replay](validation/development/pfaffian-native) |
| S10 | S22–S24 | Bismuth flakes | [Finite systems](validation/development/bismuth-finite-validation) · [Neutral gap](validation/development/bismuth-neutral-validation) · [Termination](validation/development/bismuth-termination-validation) · [Size and basis](validation/development/bismuth-size-basis-validation) · [48 atoms](validation/development/bismuth-flake48-validation) · [Temperature](validation/development/bismuth-temperature48-validation) |
| S10 |  | Stability regions | [Bounds](validation/development/bismuth-region-validation) · [Counterexample](validation/development/bismuth-region-counterexample) · [48 atoms](validation/development/bismuth-region48-validation) · [Temperature dependence](validation/development/bismuth-temperature-region-validation) |
| S11 | S25 | Symmetry reconstruction | [Eigenframes](validation/development/property-symmetry) · [Links](validation/development/property-links) · [Scalar groups](validation/development/property-groups) · [Spinor groups](validation/development/property-soc-groups) · [Target groups](validation/development/property-target-groups) · [Compatibility](validation/development/tqc-transport) |
| S12 | S26 | Hall response | [Antisymmetric conductivity](validation/development/kubo-hall) |
| S13 | S27, S28 | Real-space Chern marker | [Finite windows](validation/development/real-space-chern) · [Gaussian windows](validation/development/real-space-chern/qs-window) · [Periodic marker](validation/development/real-space-chern/periodic) |
| S14 |  | Independent verification | [Rebuilds and matrix comparisons](validation/development/source-freeze) · [Cross-platform checks and OpenBLAS configuration](validation/development/platform-validation) |
| S15 | S29 | Three-dimensional localizers | [Finite systems](validation/development/localizer-3d-evidence.tar.gz) · [Periodic systems](validation/development/torus-closure-validation) |
| S16 | S30–S32 | 96-atom bismuth flake | [Size comparison](validation/development/bismuth-size96-validation) · [DZVP and TZVP](validation/development/bismuth-basis96-validation) · [Spatial scan](validation/figures/bismuth_map.py) |
| S17 |  | Summary | Synthesis of S2–S16, no additional dataset |

### Crystalline representations

Section S5 combines several independent comparisons.

- Atomic signatures: [Band representations](validation/development/atomic-band-validation.md) · [Signature tests](validation/development/atomic-signature-validation.md) · [Integer constraints](validation/development/integer-signature-validation.md) · [Gaussian calculations](validation/development/gaussian-signature-validation.md).
- Reciprocal geometry: [Fixed sets](validation/development/reciprocal-strata-validation.md) · [Sampling](validation/development/automatic-sampling-validation.md) · [Compatibility](validation/development/compatibility-lattice-validation.md) · [Star transport](validation/development/star-transport-validation.md).
- Representation tables: [Site induction](validation/development/site-induction-validation.md) · [Affine maps](validation/development/affine-reference-validation.md) · [Characters](validation/development/character-reference-validation.md) · [Local axes](validation/development/onsite-reference-validation.md).
- Orbital conventions: [Wyckoff characters](validation/development/wyckoff-character-validation.md) · [Gaussian exports](validation/development/onsite-export-validation.md) · [Elementary band representations](validation/development/ebr-character-validation.md) · [Fourier comparison](validation/development/fourier-character-validation.md).

### Numerical records for S8

[Periodic He and Ne](validation/development/periodic-quadratic-records.tar.gz) · [Model chain](validation/development/translation-quadratic-records.tar.gz) · [Finite Gaussian translations](validation/development/gaussian-translation-records.tar.gz) · [Torus translations](validation/development/torus-translation-records.tar.gz) · [Silicon](validation/development/silicon-translation-records.tar.gz) · [Displaced Si and density transfer](validation/development/silicon-defect-frozen-density-records.tar.gz).

### Figures and numerical examples

Run the scripts from the repository root with Python 3.12 or later,
NumPy and Matplotlib. They write the plots to [figures/](figures/).
Figure 1 maps the localizer gap in the 96-atom Bi flake from Section S16.
Figure 4a compares two scales in DZVP stanene (Section S9). Figure 4b
compares two basis sets for the same Bi flake (Table S30 in Section S16).
The CSV files include the units in their column names.

| Figures | Calculation or data | Command |
| --- | --- | --- |
| 1 | Bi [gap map](validation/figures/bismuth-map.json) and [Pfaffian cut](validation/figures/bismuth-line.json) | `python3 validation/figures/plot_bismuth.py` |
| 2 | [Neon and stanene Wilson spectra](validation/topology/README.md) | `python3 validation/topology/plot_wilson.py` |
| 3, 4 and S3 | [Open lattice and Hall response](validation/development/real-space-chern/serial.out), [stanene](validation/figures/stanene-localizer.csv) and [Bi](validation/figures/bismuth-localizer.csv) localizer data | `python3 validation/figures/model_figures.py` |
| S1 | Bound state and quadratic gap of a chain with one defect | `python3 validation/figures/defect_state.py` |
| S2 | Momentum weights from the retained Si translation matrices | `python3 validation/figures/silicon_unfolding.py` |

To recompute Fig. 1 from the electronic structure, follow the
[96-atom replay instructions](validation/development/bismuth-size96-validation/README.txt).
Set `BI` to the resulting directory containing `flake96-spectrum/` and
the analysis scripts. On Linux with SciPy, the following commands
recompute the 651 gaps and the 59 positions with Pfaffian signs.
Use a fresh output directory and limit the worker count to the
available memory. No new self-consistent calculation is needed.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p .build/bi-scan
python3 validation/figures/bismuth_map.py "$BI" .build/bi-scan/map.json --workers 4
python3 validation/figures/bismuth_map.py "$BI" .build/bi-scan/line.json --workers 4 --line
```

### Platform checks for S14

The [platform records](validation/development/platform-validation/README.txt)
include the matched-wavefunction comparison for the 48-atom Bi flake and a
standalone complex dot-product test. On the tested ARM64 system with
OpenBLAS 0.3.26, automatic kernel selection produced an incorrect conjugated
dot product. Setting `OPENBLAS_CORETYPE=ARMV8` for those test processes
restored the analytic result. This setting is specific to that configuration.

## Reproduce the numerical comparisons

Use the basis sets and potentials named in each input. When they are
not bundled, set `CP2K_DATA_DIR` to the matching CP2K `data` directory.
Run each input from its own directory so relative includes resolve correctly.

For a new calculation with the archived S11 helium inputs, copy
[helium.nnkp](validation/topology/inversion-tqc/regression/helium.nnkp)
into the run directory and set `NNKP_FILE helium.nnkp` in a working copy
of the input. The original inputs record the location on the machine
used for the calculation. Replaying the stored results needs no edits.

For S8, keep the two silicon archives together. The pristine supercell
output is stored once in the displaced-Si archive and verified by both
[replays](validation/development/silicon-translation-validation.md).
For S9, the [stanene replay](validation/development/stanene-separated-controls/README.md#reproduction)
regenerates Table S21 from the archived numerical results and checks it
against the published checksum. For the matched Bi restart in S14, see
the [wavefunction source](validation/development/platform-validation/README.txt).

NumPy and SciPy are used by most independent matrix readers,
Matplotlib by the plotting scripts, and SymPy by selected
exact-integer checks. Z2Pack is optional for the external Wilson comparison.
These analysis dependencies are separate from CP2K runtime dependencies.

Exact software revisions, compiler and numerical-library identities,
checksums and parameter settings are stored in manifests and source
bundles. Archive-only replay recomputes observables from retained matrices;
it does not repeat the electronic-structure calculation. Fresh calculations
require the corresponding source snapshot, dependencies and input files.
Historical snapshots are retained separately from the consolidated source.

The [localizer benchmarks](validation/development/z2-solvers/README.md)
compare native DBCSR with LAPACK and CP2K's dense Pfaffian routine.
Run `python3 validation/development/z2-solvers/summarize.py` to verify
the inputs, signs, indices, gap intervals and timing records and
reproduce Tables S8 and S9. The spin model excludes assembly. The
stanene comparison includes assembly after SCF and uses eight cores
per solver. One rank uses eight OpenBLAS threads for LAPACK and eight
OpenMP threads for each dense Pfaffian. DBCSR uses eight single-threaded
MPI ranks. The low-load repeat at 7 × 7 and an earlier test of column
padding in the serial Pfaffian routine are separate controls in S7.
The complete-band replays in S9 and the earlier operator checks in S8
and S10 retain their original software records. They are not timing
measurements of the native solver.

## Software and provenance

[CP2K](https://github.com/cp2k/cp2k) is distributed under the GNU General
Public License, version 2 or later.
The source bundles and pinned revisions, rather than the moving branch, define the
implementations used for the reported calculations. Availability here does
not imply inclusion in an upstream CP2K release.

File-level notices and external-library licenses are retained with their
respective sources. This repository does not impose a common license on
third-party datasets or code with different provenance.

TopoHSE-DB and the generative-predictive discovery study are cited as
materials-science applications. Their original VASP-based workflows are
not presented as CP2K calculations or as additional validation of the
methods developed here. The companion k-point study likewise retains its
own calculation provenance.
