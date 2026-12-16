"""Reproduce the elapsed times and numerical checks of Table S10."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
PAIRS = [(gap, pf) for gap in ("DBCSR", "MUMPS") for pf in ("DBCSR", "TACHO")]
DENSE = ("LAPACK", "DENSE")


def summarize(model):
    name = "models" if model else "stanene"
    suffix = "" if model else "_Ha"
    groups = defaultdict(lambda: defaultdict(dict))
    widths = []
    with (HERE / f"{name}.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            size = int(row["side"]) if model else row["mesh"]
            ranks = int(row["ranks"])
            key = (size, ranks, int(row["order"]))
            pair = row["gap_solver"], row["pfaffian_solver"]
            trial = int(row["trial"])
            gap = float(row["dense_gap" + suffix])
            if int(row["index"]) != int(model) or (model and row["dense_index"] != "1"):
                raise ValueError(f"Incorrect index for {key}, {pair}")
            if pair != DENSE:
                low, high = (float(row[s + suffix]) for s in ("lower", "upper"))
                if not low <= gap <= high:
                    raise ValueError(f"Gap outside interval for {key}, {pair}")
                widths.append(high - low)
            if trial in groups[key][pair]:
                raise ValueError(f"Duplicate trial for {key}, {pair}")
            pf_time = float(row.get("pfaffian_s", 0))
            seconds = float(row["gap_s"]) + pf_time if model else float(row["localizer_max_s"])
            groups[key][pair][trial] = (seconds, gap, pf_time)

    if len(groups) != (7 if model else 2):
        raise ValueError(f"Unexpected number of {name} rows")
    for (size, ranks, order), runs in sorted(groups.items()):
        if model:
            expected = PAIRS[2:] if size >= 10 else PAIRS
            reference = runs[expected[0]][1][1]
        else:
            expected = PAIRS + [DENSE]
            reference = runs[DENSE][1][1]
        if set(runs) != set(expected):
            raise ValueError(f"Missing or unexpected combinations for {size}, {ranks}")
        times = []
        for pair in PAIRS + [DENSE]:
            if pair not in runs:
                times.append("--")
                continue
            trials = runs[pair]
            if model:
                count = 6 if size >= 10 else 4
            else:
                count = 3 if pair[0] == "MUMPS" else 1
            if set(trials) != set(range(1, count + 1)) or any(
                gap != reference for _, gap, _ in trials.values()
            ):
                raise ValueError(f"Check trials and reference for {size}, {ranks}, {pair}")
            # Only the model drivers include a warm-up. Sum before taking medians.
            selected = range(2 if model else 1, count + 1)
            times.append(f"{median(trials[t][0] for t in selected):.3g}")
            if (size, ranks) == (12, 1):
                print("Pfaffian alone (s)", pair[1], median(trials[t][2] for t in selected))
        print(size, order, ranks, *times)
    print(name, "maximum gap interval width:", max(widths))


if __name__ == "__main__":
    print("Size Order Ranks DBCSR/DBCSR DBCSR/Tacho MUMPS/DBCSR MUMPS/Tacho Dense")
    summarize(True)
    summarize(False)
