"""Verify the records for the two localizer tables in S7. Standard library only."""

from hashlib import sha256
from math import isfinite, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_gap(gap, lower, upper, residual, width, limit):
    require(0 < lower <= gap <= upper, "Reference outside positive gap interval")
    require(upper - lower < width, "Gap bracket too wide")
    require(0 <= residual < limit, "Excessive Pfaffian solve residual")


def check_crossing():
    rows = (HERE / "crossing.dat").read_text().splitlines()
    expected = [5e-7, 5e-13, 0.0, 5e-13, 5e-7]
    require(len(rows) == len(expected), "Missing gap-closing control")
    for row, gap in zip(rows, expected):
        value, lo, hi = map(float, row.split()[-8:-5])
        require(value == gap and lo <= gap <= hi, "Bad crossing interval")
        require((lo > 0) == (gap == 5e-7), "Unexpected resolution of the gap")


def model_table():
    names = {
        "AII spin-mixed": "Orthonormal",
        "AII complex nonorthogonal": "Transformed",
    }
    seen = {}
    print("N basis order stored(%) gap dense(s) metric+gap(s) Pfaffian(s) native(s)")
    for row in (HERE / "models.dat").read_text().splitlines():
        fields = row.split(maxsplit=21)
        require(fields[:3] == ["PAIR", "1", "1"], "Unexpected trial")
        order, status, dense_status, idx, ref = map(int, fields[3:8])
        require(status == dense_status == 0 and idx == ref == 1, "Invalid model index")
        n = isqrt(order // 16)
        name = names[fields[21]]
        require(order == 16 * n * n and (n, name) not in seen, "Invalid model grid")
        gap, lo, hi, residual, metric, pf = map(float, fields[8:14])
        check_gap(gap, lo, hi, residual, 9.32e-11, 2.54e-15)
        seen[n, name] = gap
        stored = 200 * int(fields[17]) / (order * (order + 1))
        dense = float(fields[19])
        require(0 < stored <= 100, "Invalid lower triangle")
        require(all(0 < t and isfinite(t) for t in (metric, pf, dense)), "Invalid time")
        print(
            f"{n} {name} {order} {stored:.2f} {gap:.6f} {dense:.3f} "
            f"{metric:.3f} {pf:.3f} {metric + pf:.3f}"
        )
    require(
        set(seen) == {(n, b) for n in (8, 12, 16) for b in names.values()},
        "Incomplete model series",
    )
    for n in (8, 12, 16):
        require(
            abs(seen[n, "Orthonormal"] - seen[n, "Transformed"]) < 1e-14,
            "Nonorthogonal congruence changed the dense gap",
        )


def stanene_table():
    runs = {}
    for block in (HERE / "stanene.dat").read_text().split("RUN ")[1:]:
        header, *lines = block.splitlines()
        mesh, mode, digest = header.split()
        n = int(mesh)
        input_file = HERE / "inputs" / f"sn{n}-{mode}.inp"
        require(sha256(input_file.read_bytes()).hexdigest() == digest, input_file)
        require((n, mode) not in runs, "Duplicate run")
        values = {}
        for line in lines:
            if "|" in line:
                item = line.split("|", 1)[1].strip()
                key, value = item.split(":", 1) if ":" in item else item.rsplit(None, 1)
                values[key] = value.strip()
            else:
                # Maximum wall time over ranks, including callees.
                values[line.split()[0]] = float(line.split()[-1])
        require(
            int(values["Total number of message passing processes"]) == 8,
            "Wrong MPI size",
        )
        require(int(values["Number of threads for this process"]) == 1, "Thread count")
        require(int(values["Localizer dimension"]) == 104 * n * n, "Unexpected order")
        runs[n, mode] = values
    require(
        set(runs) == {(n, m) for n in range(7, 11) for m in ("dense", "native")},
        "Incomplete stanene series",
    )
    print("N order index gap(1e-4 Ha) dense(s) native(s) metric+gap(s) Pfaffian(s)")
    for n in range(7, 11):
        dense, native = runs[n, "dense"], runs[n, "native"]
        idx = int(native["Z2 index"])
        require(
            idx == int(dense["Z2 index"]) == int(n < 10), "Unexpected stanene index"
        )
        gap = float(dense["Gap [hartree]"])
        lo, hi = map(float, native["Gap bracket [hartree]"].split())
        check_gap(
            gap, lo, hi, float(native["Pfaffian solve residual"]), 9.01e-11, 6.54e-13
        )
        require(lo == float(native["Gap [hartree]"]), "Reported gap is not lower bound")
        ref = dense["qs_scf_post_localizer"]
        total = native["qs_scf_post_localizer"]
        metric = native["localizer_gap_and_metric"]
        pf = native["localizer_skew_pfaffian"]
        require(
            0 < ref
            and isfinite(ref)
            and 0 < max(metric, pf) <= total
            and min(metric, pf) > 0
            and isfinite(total),
            "Invalid wall time",
        )
        print(
            f"{n} {104 * n * n} {idx} {gap * 1e4:.5f} {ref:.1f} "
            f"{total:.1f} {metric:.1f} {pf:.1f}"
        )


if __name__ == "__main__":
    check_crossing()
    model_table()
    stanene_table()
