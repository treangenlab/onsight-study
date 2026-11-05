"""Raw data of the supplementary first-call table: when onsight called each present target.

One row per present target and dataset: labeled reads, called or not, the read of the call, minutes since the run started
(simulated sets: Squigulator's read times; mocks: the run's clock) and the target's own reads up to the call. D6322 has no
read truth, so its labeled reads are counts of its SRA labels and it has no own-read count.

    python scripts/analysis/supp_first_calls.py

Out: results/tables/supp_first_calls.tsv. Reads fig_calls.tsv, so run fig_calls.py first.
"""
from collections import Counter

import config as C


def main():
    calls = [r for r in C.tsv(C.TABLES / "fig_calls.tsv") if r["tool"] == "onsight" and r["result"] in ("TP", "FN")]
    rows = []
    for d in C.DATASETS:
        run = C.run_table(d)
        sra = Counter(C.label_of(r["species"]) for r in C.tsv(C.TEST / d / "truth/labels.tsv")) if run["labels"] is None else {}
        for r in (x for x in calls if x["dataset"] == d):
            k = int(r["first_call_read"]) if r["first_call_read"] else None
            own = sum(x == r["target"] for x in run["labels"][:k]) if k and run["labels"] else ""
            rows.append(dict(dataset=d, group=C.GROUP[d], target=r["target"], labeled_reads=r["labelled_reads"] or sra.get(r["target"], ""),
                             called=r["called"], first_call_read=k or "",
                             first_call_minutes=round(float(r["first_call_hours"]) * 60, 2) if k else "", own_reads_at_call=own))
    C.write(C.TABLES / "supp_first_calls.tsv", rows)


if __name__ == "__main__":
    main()
