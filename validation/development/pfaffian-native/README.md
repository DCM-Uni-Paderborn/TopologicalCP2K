# Complete-band replay on archived matrices

The earlier CP2K implementation independently checked the skew factors on complete-band exports. The directory name denotes that archived implementation. It does not identify the later DBCSR solver.

Use [the record index](index.json), [the archived methods and results](methods-results.tar.gz)
and [the replay script](../replay_pfaffian_native.py). The
[original instructions](https://github.com/DCM-Uni-Paderborn/TopologicalCP2K/blob/3f1cdeb0218880fbb12bf533dc81a9422be28aa2/validation/development/pfaffian-native/README.md)
specify the exact historical build and replay commands. Keep the four
reference directories together because the replays check each other's hashes.

For the distributed DBCSR calculations in S7 use the
[separate benchmark inputs and measurements](../z2-solvers/README.md).
