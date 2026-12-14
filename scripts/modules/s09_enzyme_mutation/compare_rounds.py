"""Compare matched output tables from two disulfide sensitivity runs."""
import argparse
import csv
import json
import math
from pathlib import Path


def load(path):
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            name = row["pair"].strip()
            if not name or name in rows:
                raise ValueError("Missing or duplicate pair identifier")
            values = [float(row[k]) for k in ("delta_stability", "chi3_deg", "SS_A")]
            if not all(map(math.isfinite, values)):
                raise ValueError(f"Missing or nonfinite measurement for {name}")
            score, angle, length = values
            rows[name] = (score, angle, length, 1.9 <= length <= 2.2 and abs(abs(angle) - 90) <= 30)
    if not rows:
        raise ValueError("No modeled pairs to compare")
    return rows


def main():
    p = argparse.ArgumentParser(description="Schrödinger · compare two 02 CSV files")
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--steps", type=int, nargs=2, required=True, help="Step limits, in file order")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.first.samefile(a.second) or len(set(a.steps)) != 2 or min(a.steps) < 1:
        p.error("Expected two separate files and two distinct positive step limits")
    left, right = load(a.first), load(a.second)
    if left.keys() != right.keys():
        p.error("Different candidate sets. Check structure, ligand selection and identifiers.")
    records = []
    for name, other in right.items():
        pair = left[name], other
        row = {"pair": name}
        for i, field in enumerate(("score", "chi3", "SS", "geometry")):
            for steps, vals in zip(a.steps, pair):
                row[f"{field}_{steps}"] = vals[i]
        row["sign_change"] = pair[0][0] * pair[1][0] < 0
        row["both_good"] = all(v[3] and v[0] < 0 for v in pair)
        records.append(row)
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        p.error("Use an empty comparison directory")
    with (a.out / "04_minimization_sensitivity.csv").open("x", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    summary = {"step_limits": a.steps, "pairs": len(records),
               "both_good": [r["pair"] for r in records if r["both_good"]]}
    (a.out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
    (a.out / "结果汇总.md").write_text(
        "# 二硫键双轮复核\n\n"
        f"最小化步数上限分别为 {a.steps[0]} 和 {a.steps[1]}。核对 {len(records)} 对同名候选，"
        f"其中 {len(summary['both_good'])} 对在两轮中均满足几何条件且预测评分变化为负。"
        "见 [双轮表](04_minimization_sensitivity.csv)。步数上限不代表实际收敛步数。"
        "需另核对输入来源与模型条件，不能推断实验稳定性。\n", encoding="utf8")


if __name__ == "__main__":
    main()
