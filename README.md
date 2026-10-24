# Topological Systems with CP2K

Manuscript, Supporting Information and reproducibility data for
*Topological Systems with CP2K*, prepared for **Computer Physics Communications**.

Thomas D. Kuehne, Alexander Cerjan, Vladislav Efremkin,
Hermann Schulz-Baldes and Emil Prodan.
Correspondence to Thomas D. Kuehne, <tkuehne@cp2k.org>.

## Article

- [Main article](main.pdf)
- [Supporting Information](supporting_information.pdf)

The article develops a common nonorthogonal Gaussian-orbital representation
for Kubo transport, Wilson-loop analysis, finite and periodic Chern
markers, crystalline band representations, spectral localizers and
the quadratic pseudospectrum.
The Supporting Information gives numerical settings, independent reference
calculations and quantitative comparisons. Analytic models test known
topological phases. Electronic-structure calculations, including stanene
and bismuth flakes with up to 96 atoms, test the construction and numerical
treatment of the physical operators.

Implementation validation and material convergence are distinct. Reported
indices and gaps refer to the stated Hamiltonian, basis, geometry and
analysis parameters. The article explains which comparisons test physical
operators, solver agreement, symmetry reconstruction or finite-size effects.

## Contents

| Location | Contents |
| --- | --- |
| `main.tex`, `sections/`, `references.tex` | Article sources and bibliography |
| `supporting_information.tex` | Supporting Information source |
| `figures/` | Article figures |
| `validation/topology/` | Wilson, inversion and parameter-space calculations, including figure data |
| `validation/development/` | Operator comparisons, model and material calculations, source snapshots and independent analysis programs |
| `validation/development/closing-source/` | Consolidated implementation snapshot and exact source-tree verification |
| `validation/development/native-dbcsr/` | Native distributed inertia, metric-solution and Pfaffian comparisons |
| `validation/development/platform-validation/` | Linux architecture and matched-restart comparisons |
| `validation/development/torus-closure-validation/` | Three-dimensional periodic localizer comparisons |
| `validation/development/bismuth-basis96-validation/` | Fixed-geometry 96-atom DZVP/TZVP comparison |

The name `validation/development/` is retained to preserve published file
references. It contains the evidence underlying the article, not a current
development task list. Older comparison implementations and rejected
controls are retained where they establish a convention, demonstrate a
failure condition or support an independent numerical comparison. Their
original source identities are not reassigned to later implementations.

## Build the documents

Use a TeX Live installation with `latexmk`, `pdflatex`, `elsarticle` and
the standard mathematics, graphics, table and hyperlink packages.
From the repository root, run

```sh
make check
```

This builds both PDFs and checks the LaTeX logs for errors, undefined or
multiply defined references and overfull boxes. Auxiliary files stay in
the ignored `.build/` directory. On Overleaf, select `main.tex` for the
article or `supporting_information.tex` for the Supporting Information.

## Reproduce the numerical comparisons

The Supporting Information identifies the dataset and analysis program for
each reported comparison. Bundle-level README files give the exact replay
commands and required archives. NumPy and SciPy are used by most independent
matrix readers, Matplotlib by the Wilson figure script, and SymPy by selected
exact-integer checks. Z2Pack is optional for the external Wilson comparison.
These analysis dependencies are separate from CP2K runtime dependencies.

Exact software revisions, compiler and numerical-library identities,
checksums and parameter settings are stored in manifests and source
bundles. Archive-only replay recomputes observables from retained matrices;
it does not repeat the electronic-structure calculation. Fresh calculations
require the corresponding source snapshot, dependencies and input files.
Historical snapshots are retained separately from the consolidated source.

The native DBCSR inertia, metric-solution and Pfaffian algorithms do not
require MUMPS or Tacho. Selected independent comparisons use those optional
libraries and retain their own build and dependency records. Kernel timings
and numerical-buffer measurements are not whole-application or multi-node
scaling benchmarks.

## Software and provenance

[CP2K](https://github.com/cp2k/cp2k) is distributed under the GNU General
Public License, version 2 or later. The consolidated topology implementation
is also maintained in the
[TopologicalCP2K source branch](https://github.com/DCM-Uni-Paderborn/cp2k/tree/TopologicalCP2K).
The exact source bundles, rather than the moving branch, define the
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
