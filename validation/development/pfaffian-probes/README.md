# Solve probes on archived matrices

These records test factor solves on reconstructed skew matrices. They preserve the ordering and residuals used to screen pivot choices.

Use [the record index](index.json), [the archived methods and results](methods-results.tar.gz)
and [the replay script](../replay_pfaffian_probes.py). The
[original instructions](https://github.com/DCM-Uni-Paderborn/TopologicalCP2K/blob/3f1cdeb0218880fbb12bf533dc81a9422be28aa2/validation/development/pfaffian-probes/README.md)
specify the exact historical build and replay commands. Keep the four
reference directories together because the replays check each other's hashes.

For the distributed DBCSR calculations in S7 use the
[separate benchmark inputs and measurements](../z2-solvers/README.md).
