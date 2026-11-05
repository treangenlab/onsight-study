"""All results, one row per tool, dataset and read set: sample level (TP, FP, FN, TN, F1, missed and false targets), read level (read recall, read
precision, off-panel reads called), latency (first call median and max) and cost. Reads fig_calls.tsv and fig_cost.tsv, so run those first.

Read recall: share of the present targets' reads called as their own target. Read precision: share of all read calls that are right. Off-panel
reads called: share of the reads of species outside the panel that get a read call, a read-level false positive rate. D6322 has no read truth,
and sylph has no read calls. onsight: read calls at p at most 1e-3 kept by the near-neighbor check, on the simulated sets only: the
mocks' runs skip the check once a target is called, so they have no read level (that needs --neighbor-check-all).

    python scripts/analysis/supp_results.py

Out: results/tables/supp_results.tsv
"""
import statistics as st

import config as C


def read_level(calls, labels, pres):
    own = [(c, x) for c, x in zip(calls, labels) if x in pres]
    made = [(c, x) for c, x in zip(calls, labels) if c]
    off = [c for c, x in zip(calls, labels) if x == "off-panel species"]
    return dict(read_recall=round(sum(c == x for c, x in own) / len(own), 4) if own else "",
                read_precision=round(sum(c == x for c, x in made) / len(made), 4) if made else "",
                off_panel_reads_called=round(sum(1 for c in off if c) / len(off), 6) if off else "")


def main():
    calls = C.tsv(C.TABLES / "fig_calls.tsv")
    cost = {(r["tool"], r["dataset"], r["reads"]): r for r in C.tsv(C.TABLES / "fig_cost.tsv")}
    tax = C.Taxonomy()
    keys = list(dict.fromkeys((r["tool"], r["dataset"], r["reads"]) for r in calls))
    rows, runs = [], {}
    for tool, d, reads in keys:
        rs = [r for r in calls if (r["tool"], r["dataset"], r["reads"]) == (tool, d, reads)]
        n = {k: sum(r["result"] == k for r in rs) for k in ("TP", "FP", "FN", "TN")}
        first = sorted(float(r["first_call_hours"]) for r in rs if r["result"] == "TP" and r["first_call_hours"])
        row = dict(tool=tool, dataset=d, group=C.GROUP[d], reads=reads, **n,
                   F1=round(2 * n["TP"] / (2 * n["TP"] + n["FP"] + n["FN"]), 4) if n["TP"] + n["FP"] + n["FN"] else "",
                   first_call_median_min=round(st.median(first) * 60, 2) if first else "", first_call_max_min=round(first[-1] * 60, 2) if first else "",
                   missed="; ".join(r["target"] for r in rs if r["result"] == "FN"), false_targets="; ".join(r["target"] for r in rs if r["result"] == "FP"))
        run = runs.setdefault(d, C.run_table(d))
        if run["labels"] and tool != "sylph":
            if tool == "onsight":
                x = C.onsight_reads(d, run)
                cl = None if x["skipped"] else C.onsight_calls(x, True)
            else:
                cl = C.per_read_calls(tool, d, reads, run, tax)
            if cl is not None:
                row.update(read_level(cl, run["labels"], C.present(d, run)))
        c = cost.get((tool, d, reads), {})
        row.update({k: c.get(k, "") for k in ("cpu_h", "wall_h", "peak_gb", "cores_keep_pace", "pipeline_cores", "pipeline_peak_gb")})
        rows.append(row)
        print(tool, d, reads, row.get("read_recall", ""), flush=True)
    C.write(C.TABLES / "supp_results.tsv", rows)


if __name__ == "__main__":
    main()
