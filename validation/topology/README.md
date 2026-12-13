# Wilson loops for Fig. 1 and Section S2

The `neon/` and `stanene/` directories contain CP2K inputs, outputs,
Wilson spectra and plot data. Independent Z2Pack, geometry and operator
checks are in `checks/`. The modules in `source-inspection/` document
conventions but do not by themselves identify the original executable.

From the repository root, run

```sh
python3 validation/topology/plot_wilson.py
```

The script verifies the spectra and writes the figure, numerical tables
and checksums in `figure-summary.json`. Both endpoints of the transverse
line from (0, 0, 0) to (0, 0.5, 0) are retained. The winding is (1, 0, 0).
Neon has five loops of eight points and stanene has 193 loops of 192 points.
Both sets contain eight occupied spinor states.

For the comparison in Section S14, use the [archived overlaps and adaptive
lines](../development/source-freeze/wilson-overlap-evidence.tar.gz) and
the [reproduction instructions](../development/source-freeze/README.md).
Agreement on identical overlaps tests the loop algebra. The independent
calculations also test the choice of scalar subspace before spin-orbit coupling.
