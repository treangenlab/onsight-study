"""Raw data of the target calls figure, and every false or missed target.

One row per tool, dataset, read set and target: was it called, at which read and hour, and TP, FP, FN or TN. Each tool keeps its own rule:
onsight its target call; RawHash2, Sigmap, Kraken2 and Centrifuger a call at the first read on a target; sylph its default profile, with
first calls at its checkpoints. Hours are when the read of the call ended. D6322's source FASTQ has no run order, so it has no first calls.

    python scripts/analysis/fig_calls.py [dataset ...]

Out: results/tables/fig_calls.tsv, fig_calls_failures.tsv. Runs that have not finished are skipped and listed.
"""
import sys

import config as C


def first_reads(calls):
    """Target -> first read (1-based) called as it."""
    first = {}
    for i, t in enumerate(calls, 1):
        if t and t not in first:
            first[t] = i
    return first


def calls_of(tool, d, reads, run, tax):
    """Target -> first read, or None when the read set has no run order."""
    if tool == "onsight":
        return C.onsight_targets(d)
    if tool == "sylph":
        if reads == "source" and d == "tier2_d6322_whole_run":
            return dict.fromkeys(C.called_targets(tool, d, reads, tax))
        return C.sylph_first_calls(d, reads, len(run["ids"]), tax)
    calls = C.per_read_calls(tool, d, reads, run, tax)
    return dict.fromkeys(C.called_targets(tool, d, reads, tax)) if calls is None else first_reads(calls)


def finished(tool, d, reads):
    f = C.run_folder(tool, d, reads)
    if tool == "Sigmap":
        return C.sigmap_done(d)
    return (f / "done").exists() and (f / "out").exists()


def main():
    tax = C.Taxonomy()
    rows, skipped = [], []
    for d in sys.argv[1:] or C.DATASETS:
        run, labelled = C.run_table(d), {}
        for x in run["labels"] or []:
            labelled[x] = labelled.get(x, 0) + 1
        pres = C.present(d, run)
        for tool in C.TOOLS:
            if tool == "Sigmap" and d.endswith("r10"):
                continue                 # no R10.4.1 support
            for reads in C.read_sets(tool, d):
                if not finished(tool, d, reads):
                    skipped.append(f"{tool} {d} {reads}")
                    continue
                first = calls_of(tool, d, reads, run, tax)
                for t in C.PANEL:
                    k, r = first.get(t), t in first
                    rows.append(dict(tool=tool, dataset=d, group=C.GROUP[d], reads=reads, target=t,
                                     expected="present" if t in pres else "absent", labelled_reads=labelled.get(t, ""),
                                     called="yes" if r else "no", first_call_read=k or "",
                                     first_call_hours=round(run["hours"][k - 1], 5) if k else "",
                                     result=("TP" if r else "FN") if t in pres else ("FP" if r else "TN")))
                c = [x["result"] for x in rows[-len(C.PANEL):]]
                print(f"{tool:12s}{d:26s}{reads:11s}TP {c.count('TP')} FP {c.count('FP')} FN {c.count('FN')} TN {c.count('TN')}", flush=True)
    C.write(C.TABLES / "fig_calls.tsv", rows)
    C.write(C.TABLES / "fig_calls_failures.tsv", [r for r in rows if r["result"] in ("FP", "FN")])
    for s in skipped:
        print("not finished:", s)


if __name__ == "__main__":
    main()
