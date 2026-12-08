"""Run the complete protocol on fabricated references and assay calls."""

import argparse
from pathlib import Path

import compare


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="new run directory")
    args = parser.parse_args()
    compare.freeze(compare.HERE / "demo_study.json", compare.HERE / "demo_candidates.json", args.run)
    receipt = compare.digest(args.run / "lab/freeze_receipt.json")
    lab_list = compare.load(args.run / "lab/assay_list.json")
    returned = compare.load(args.run / "lab/results_template.json")
    ref_by_id = {unit["blind_id"]: unit["unit_ref"] for unit in lab_list["units"]}
    statuses = {2: "positive", 4: "positive", 5: "failed", 8: "not_tested",
                9: "indeterminate", 12: "positive", 14: "positive"}
    for row in returned["results"]:
        ref = ref_by_id[row["blind_id"]]
        status = statuses.get(int(ref.rsplit("-", 1)[1]), "negative")
        row["status"] = status
        row["assay_batch_ref"] = None if status == "not_tested" else "DEMO-BATCH"
        row["reason_code"] = None if status in compare.INTERPRETABLE else "DEMO-" + status
    path = args.run / "demo_returned_results.json"
    compare.atomic_json(path, returned)
    compare.lock_results(args.run, receipt, path)
    lock = compare.digest(args.run / "private/results_lock.json")
    compare.analyze(args.run, receipt, lock)


if __name__ == "__main__":
    main()
