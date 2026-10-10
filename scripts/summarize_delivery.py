#!/usr/bin/env python3
"""Combine explicitly selected test reports without relabelling their outcomes."""
from collections import Counter
from pathlib import Path
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import workbench


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", nargs="+", help="Completed reports in explicit override order")
    parser.add_argument("--output", default="reports/delivery/combined-results.json")
    args = parser.parse_args()
    rows, inputs = {}, []
    for name in args.reports:
        data = json.loads(Path(name).read_text())
        if not data.get("finished_utc") or set(data["selected_packages"]) != set(data["results"]):
            raise SystemExit("Incomplete report: " + name)
        inputs.append({"report": name, "environment": data["environment"],
                       "started_utc": data["started_utc"], "finished_utc": data["finished_utc"]})
        for package, row in data["results"].items():
            rows[package] = dict(row, source_report=name)
    if set(rows) != set(workbench.catalog()):
        raise SystemExit("Reports must account for exactly the 50 registered packages")
    summary = {"schema": 1, "scope": "Combined evidence across the explicitly listed environments; not one all-engines run.",
               "input_reports": inputs, "counts": dict(Counter(r["status"] for r in rows.values())),
               "all_selected_pass_without_notices": all(r["status"] == "PASS" for r in rows.values()),
               "results": rows}
    workbench.atomic_json(args.output, summary)
    print(json.dumps(summary["counts"], indent=2))


if __name__ == "__main__":
    main()
