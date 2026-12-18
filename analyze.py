import csv
from math import isfinite
from pathlib 
folder = Path(__file__).resolve().parent
scale = {"nM": 1, "uM": 1000}
kd, sd = {}, {}
with (folder / "binding.csv").open(encoding="utf-8-sig") as file:
    for row in csv.DictReader(file):
        name = row["variant"]
        factor = scale[row["unit"]]
        k = float(row["kd"]) * factor
        s = float(row["sd"]) * factor
        if name in kd or not isfinite(k) or k <= 0:
            raise ValueError("중복 또는 잘못된 KD: " + name)
        if not isfinite(s) or s < 0:
            raise ValueError("잘못된 표준편차: " + name)
        kd[name], sd[name] = k, s

base = kd["parent"]
with (folder / "rank.csv").open("w", newline="") as file:
    out = csv.writer(file)
    out.writerow(["variant", "KD_nM", "SD_nM", "parent_over_KD"])
    for name in sorted(kd, key=kd.get):
        fold = base / kd[name]
        out.writerow([name, kd[name], sd[name], f"{fold:.5g}"])

expected = kd["N2A"] * kd["L7F"] / base
observed = kd["double"]
difference = 100 * (observed - expected) / expected

results = {
    "expected_nM": expected,
    "observed_nM": observed,
    "difference_percent": difference,
    "parent_over_double": base / observed,
}
with (folder / "comparison.csv").open("w", newline="") as file:
    out = csv.writer(file)
    out.writerow(["metric", "value"])
    for label, value in results.items():
        out.writerow([label, f"{value:.4f}"])
        print(f"{label}: {value:.4f}")
