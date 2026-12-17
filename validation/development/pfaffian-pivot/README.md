# Pivot selection on archived matrices

The pivot controls preserve the original permutations and accepted or unresolved signs. They provide the inputs for the subsequent solve probes.

Use [the record index](index.json), [the archived methods and results](methods-results.tar.gz)
and [the replay script](../replay_pfaffian_pivot.py). The
[original instructions](https://github.com/DCM-Uni-Paderborn/TopologicalCP2K/blob/3f1cdeb0218880fbb12bf533dc81a9422be28aa2/validation/development/pfaffian-pivot/README.md)
specify the exact historical build and replay commands. Keep the four
reference directories together because the replays check each other's hashes.

For the distributed DBCSR calculations in S7 use the
[separate benchmark inputs and measurements](../z2-solvers/README.md).
