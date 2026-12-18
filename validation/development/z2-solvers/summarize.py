"""Verify the records for the two localizer tables in S7. Standard library only."""

from hashlib import sha256
from math import isfinite, isqrt
from pathlib import Path
from statistics import mean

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


def verify_input(n, mode, digest):
    inp = HERE / "inputs" / f"sn{n}-{mode}.inp"
    require(sha256(inp.read_bytes()).hexdigest() == digest, inp)


def read_run(block, quiet=False):
    header, cpu, *lines = block.splitlines()
    mesh, mode, trial, digest = header.split()
    n = int(mesh)
    verify_input(n, mode, digest)
    dense = mode == "dense"
    tag, start, threads, active, *cores = cpu.split()
    require(tag == "CPU" and int(threads) == (8 if dense else 1), "BLAS threads")
    cpus = set(map(int, cores))
    require(len(cores) == len(cpus) == int(active) == 8, "Unexpected core use")
    require(cpus <= set(range(240)), "Invalid processor number")
    data = {"start": float(start), "cores": cpus}
    if dense:
        tag, baseline, peak, *fractions = lines.pop(0).split()
        limit = 0.115 if quiet else 0.20
        require(tag == "HOST" and 0 <= float(baseline) <= limit, "Host not idle")
        require(0 <= float(peak) <= 0.10, "Busy selected core")
        loads = list(map(float, fractions))
        require(loads and all(0 <= x <= 1 for x in loads), "CPU samples")
        data["mean"] = mean(loads)
        width = min(len(loads), 12)
        data["peak"] = max(
            mean(loads[k : k + width]) for k in range(len(loads) - width + 1)
        )
        limit = 0.12 if quiet else 0.25
        require(data["mean"] <= limit and data["peak"] <= 0.30, "High background load")
    for line in lines:
        if line.startswith("DENSE_SIGNS "):
            data["signs"] = tuple(map(int, line.split()[1:]))
        elif line.startswith(("DENSE_SECONDS ", "DENSE_CPU_SECONDS ")):
            key, *raw = line.split()
            times = list(map(float, raw))
            require(len(times) == 5 and all(0 < t and isfinite(t) for t in times), key)
            data[key] = times
        elif "|" in line:
            item = line.split("|", 1)[1].strip()
            key, value = item.split(":", 1) if ":" in item else item.rsplit(None, 1)
            data[key] = value.strip()
        else:
            # CP2K inclusive wall time, maximum over ranks.
            data[line.split()[0]] = float(line.split()[-1])
    ranks = int(data["Total number of message passing processes"])
    require(ranks == (1 if dense else 8), "MPI size")
    require(int(data["Number of threads for this process"]) == 1, "Initial OpenMP threads")
    require(int(data["Localizer dimension"]) == 104 * n * n, "Unexpected order")
    require(int(data["Z2 index"]) == int(n < 10), "Unexpected stanene index")
    total = data["qs_scf_post_localizer"]
    if dense:
        check_signs(n, data["signs"])
        times = data["DENSE_SECONDS"]
        cpu = data["DENSE_CPU_SECONDS"]
        data["linear"] = sum(times[:3])
        data["pf"] = sum(times[3:])
        require(sum(times) <= total, "Dense timers exceed wall time")
        data["active"] = sum(cpu[:3]) / data["linear"]
        require(data.get("DENSE_OMP_THREADS") == 8, "Pfaffian thread setting")
        data["pf_cores"] = sum(cpu[3:]) / data["pf"]
        require(1 < data["active"] <= 8.1, "LAPACK CPU/wall time")
        for used, wall in zip(cpu[3:], times[3:]):
            require(1 < used / wall <= 8.1, "Pfaffian CPU/wall time")
        require(len(loads) * 5 + 2 >= total, "Truncated host observations")
    else:
        data["linear"] = data["localizer_gap_and_metric"]
        data["pf"] = data["localizer_skew_pfaffian"]
    for component in ("linear", "pf"):
        require(0 < data[component] < total and isfinite(total), "Timing error")
    return (n, mode, int(trial)), data


def check_signs(n, signs):
    require(signs == ((-1, 1) if n < 10 else (1, 1)), "Changed Pfaffian sign")


def stanene_table(quiet=False):
    sizes = (7,) if quiet else range(7, 11)
    filename = "stanene-quiet7.dat" if quiet else "stanene.dat"
    runs = {}
    for block in (HERE / filename).read_text().split("RUN ")[1:]:
        key, data = read_run(block, quiet)
        require(key not in runs, "Duplicate run")
        runs[key] = data
    expected = {
        (n, mode, t)
        for n in sizes
        for mode in ("dense", "native")
        for t in (1, 2)
    }
    require(runs.keys() == expected, "Incomplete stanene series")
    energy_key = "Total FORCE_EVAL ( QS ) energy [hartree]"
    energies = [float(v[energy_key]) for v in runs.values()]
    require(max(energies) - min(energies) < 1e-10, "Different scalar SCF results")
    print("N order index gap(1e-4 Ha) dense(s) LAPACK(s) Pf(s) "
          "native(s) metric+gap(s) Pf(s)")
    for n in sizes:
        dense = [runs[n, "dense", t] for t in (1, 2)]
        native = [runs[n, "native", t] for t in (1, 2)]
        gap = float(dense[0]["Gap [hartree]"])
        for i, v in enumerate(native):
            require(abs(v["start"] - dense[i]["start"]) < 1, "Unpaired timing")
            require(not v["cores"] & dense[i]["cores"], "Shared processor")
            require(v["cores"] == dense[1 - i]["cores"], "Missing core swap")
            lo, hi = map(float, v["Gap bracket [hartree]"].split())
            require(lo == float(v["Gap [hartree]"]), "Reported gap is not lower bound")
            for ref in dense:
                reference = float(ref["Gap [hartree]"])
                require(abs(reference - gap) < 1e-14, "Inconsistent dense gap")
                residual = float(v["Pfaffian solve residual"])
                check_gap(reference, lo, hi, residual, 9.01e-11, 6.54e-13)
        times = [
            f"{mean(v[k] for v in group):.1f}"
            for group in (dense, native)
            for k in ("qs_scf_post_localizer", "linear", "pf")
        ]
        print(f"{n} {104*n*n} {dense[0]['Z2 index']} {gap*1e4:.5f}", *times)
    print("N trial background(%) peak_window(%) LAPACK(CPUs) Pf(CPUs) dense(s) native(s)")
    for n in sizes:
        for t in (1, 2):
            d, v = runs[n, "dense", t], runs[n, "native", t]
            print(f"{n} {t} {100*d['mean']:.2f} {100*d['peak']:.2f} "
                  f"{d['active']:.2f} {d['pf_cores']:.2f} "
                  f"{d['qs_scf_post_localizer']:.3f} {v['qs_scf_post_localizer']:.3f}")


def stride_control():
    pairs = {}
    lanes = {7: "EF", 8: "AB", 9: "CD", 10: "GH"}
    for row in (HERE / "stride.dat").read_text().splitlines():
        mesh, mode, trial, lane, digest, start, sign, orient, t1, t2 = row.split()
        n, t = int(mesh), int(trial)
        verify_input(n, "dense", digest)
        check_signs(n, (int(sign), int(orient)))
        key = n, mode, t
        require(mode in ("reference", "current") and key not in pairs, "Bad stride run")
        order = lanes[n] if mode == "reference" else lanes[n][::-1]
        require(t in (1, 2) and lane == order[t - 1], "Incorrect stride placement")
        require(all(0 < float(x) < float("inf") for x in (t1, t2)), "Invalid time")
        pairs[key] = float(start), float(t1) + float(t2)
    require(len(pairs) == 16, "Missing stride controls")
    print("N reference(s) current(s) decrease(%)")
    for n in lanes:
        for t in (1, 2):
            require(abs(pairs[n, "reference", t][0] - pairs[n, "current", t][0]) < 1,
                    "Unpaired stride control")
        a, b = [
            mean(pairs[n, m, t][1] for t in (1, 2))
            for m in ("reference", "current")
        ]
        print(f"{n} {a:.2f} {b:.2f} {100*(1-b/a):.1f}")


if __name__ == "__main__":
    check_crossing()
    model_table()
    stanene_table()
    print("Separate low-load 7 x 7 control (excluded from Table S9)")
    stanene_table(quiet=True)
    stride_control()
