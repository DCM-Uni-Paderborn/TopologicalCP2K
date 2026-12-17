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
    placement = {
        "reference": {7: "EF", 8: "AB", 9: "CD", 10: "GH"},
        "current": {7: "FE", 8: "BA", 9: "DC", 10: "HG"},
        "native": {7: "EF", 8: "FE", 9: "EF", 10: "FE"},
    }
    expected = {
        (n, mode, trial): lane
        for mode, sizes in placement.items()
        for n, lanes in sizes.items()
        for trial, lane in enumerate(lanes, 1)
    }
    for block in (HERE / "stanene.dat").read_text().split("RUN ")[1:]:
        header, cpu, *lines = block.splitlines()
        mesh, mode, trial, lane, digest = header.split()
        n = int(mesh)
        key = n, mode, int(trial)
        require(key not in runs and expected.get(key) == lane, "Unexpected run")
        source = "native" if mode == "native" else "dense"
        inp = HERE / "inputs" / f"sn{n}-{source}.inp"
        require(sha256(inp.read_bytes()).hexdigest() == digest, inp)
        tag, start, span, load, hz, *ticks = cpu.split()
        require(tag == "CPU" and len(ticks) == 8 and float(span) > 0, "Bad CPU data")
        duty = [int(x) / (int(hz) * float(span)) for x in ticks]
        require(0 < min(duty) <= max(duty) < 1.02, "Bad CPU fraction")
        values = {"start": float(start), "duty": min(duty), "load": float(load)}
        for line in lines:
            if line.startswith("DENSE_SECONDS "):
                times = list(map(float, line.split()[1:]))
                require(
                    len(times) == 5 and all(0 < t and isfinite(t) for t in times),
                    "Bad dense timings",
                )
                values["linear"] = sum(times[:3])
                values["pf"] = sum(times[3:])
            elif line.startswith("DENSE_SIGNS "):
                values["signs"] = tuple(map(int, line.split()[1:]))
            elif "|" in line:
                item = line.split("|", 1)[1].strip()
                field, value = item.split(":", 1) if ":" in item else item.rsplit(None, 1)
                values[field] = value.strip()
            else:
                # Maximum wall time over ranks, including callees.
                values[line.split()[0]] = float(line.split()[-1])
        require(int(values["Total number of message passing processes"]) == 8, "MPI size")
        require(int(values["Number of threads for this process"]) == 1, "Thread count")
        require(int(values["Localizer dimension"]) == 104 * n * n, "Unexpected order")
        require(int(values["Z2 index"]) == int(n < 10), "Unexpected stanene index")
        total = values["qs_scf_post_localizer"]
        if mode == "native":
            values["linear"] = values["localizer_gap_and_metric"]
            values["pf"] = values["localizer_skew_pfaffian"]
        else:
            sign, orientation = values["signs"]
            require(abs(sign) == abs(orientation) == 1, "Invalid Pfaffian sign")
            require(
                1 - sign * orientation == 2 * int(values["Z2 index"]),
                "Inconsistent Pfaffian orientation",
            )
        for component in ("linear", "pf"):
            require(0 < values[component] < total and isfinite(total), "Timing error")
        runs[key] = values
    require(runs.keys() == expected.keys(), "Incomplete stanene series")
    energies = [float(v["Total FORCE_EVAL ( QS ) energy [hartree]"]) for v in runs.values()]
    require(max(energies) - min(energies) < 1e-10, "Different scalar SCF results")
    for n in range(7, 11):
        for t in (1, 2):
            before, after = runs[n, "reference", t], runs[n, "current", t]
            require(abs(before["start"] - after["start"]) < 1, "Unpaired timing")
            require(before["signs"] == after["signs"], "Changed Pfaffian sign")

    def average(group, name):
        return sum(v[name] for v in group) / len(group)

    print("N order index gap(1e-4 Ha) dense(s) native(s) metric+gap(s) Pfaffian(s)")
    for n in range(7, 11):
        dense = [runs[n, "current", t] for t in (1, 2)]
        native = [runs[n, "native", t] for t in (1, 2)]
        gap = float(dense[0]["Gap [hartree]"])
        for v in native:
            lo, hi = map(float, v["Gap bracket [hartree]"].split())
            require(lo == float(v["Gap [hartree]"]), "Reported gap is not lower bound")
            for (k, mode, _), ref in runs.items():
                if k == n and mode != "native":
                    reference = float(ref["Gap [hartree]"])
                    require(abs(reference - gap) < 1e-14, "Inconsistent dense gap")
                    check_gap(
                        reference,
                        lo,
                        hi,
                        float(v["Pfaffian solve residual"]),
                        9.01e-11,
                        6.54e-13,
                    )
        print(
            f"{n} {104 * n * n} {dense[0]['Z2 index']} {gap * 1e4:.5f} "
            f"{average(dense, 'qs_scf_post_localizer'):.1f} "
            f"{average(native, 'qs_scf_post_localizer'):.1f} "
            f"{average(native, 'linear'):.1f} {average(native, 'pf'):.1f}"
        )
    print("N variant trial set load minCPU(%) total(s) dense linear algebra(s) Pfaffians(s)")
    for (n, mode, trial), v in runs.items():
        if mode != "native":
            print(
                f"{n} {mode} {trial} {expected[n, mode, trial]} {v['load']:.1f} "
                f"{100 * v['duty']:.1f} {v['qs_scf_post_localizer']:.1f} "
                f"{v['linear']:.1f} {v['pf']:.1f}"
            )
    print("N variant mean total(s) mean Pfaffians(s)")
    for n in range(7, 11):
        for mode in ("reference", "current"):
            group = [runs[n, mode, t] for t in (1, 2)]
            print(
                f"{n} {mode} {average(group, 'qs_scf_post_localizer'):.1f} "
                f"{average(group, 'pf'):.1f}"
            )


if __name__ == "__main__":
    check_crossing()
    model_table()
    stanene_table()
