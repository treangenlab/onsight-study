"""Raw data of the target calls figure, and every false, missed or unchecked call.

One row per pipeline, dataset and target: expected (present or absent, from the x86 benchmark's truth; on the Spike only the spiked target is
known, and its calls are only listed, not judged), called, TP, FP, FN, TN or 'no truth'. onsight: its target call (read p-value and near-neighbor check, averaged test), with the read and
hour of the first call on the sequencing clock, and the x86 run of the same version for comparison. Dorado + sylph: sylph's default profile of
all reads; its reads are in Dorado's order, not the run's, so it has no first call.

    python scripts/analysis/fig_calls.py

Out: results/tables/fig_calls.tsv, fig_calls_failures.tsv. Runs not finished are left out and listed.
"""
import pandas as pd

import config as C


def truth(ds):
    """Target -> 'present', 'absent', 'spiked' or 'unknown'; target -> labelled reads (empty without read truth); the run table or None."""
    if C.PAPER[ds] is None:
        return {t: "unknown" for t in C.PANEL}, {}, None
    d = C.PAPER[ds]
    run = C.nots.run_table(d)
    pres = C.nots.present(d, run)
    counts = pd.Series(run["labels"]).value_counts().to_dict() if run["labels"] else {}
    return {t: "present" if t in pres else "absent" for t in C.PANEL}, counts, run


def result(expected, called):
    if expected in ("present", "spiked"):
        return "TP" if called else "FN"
    if expected == "absent":
        return "FP" if called else "TN"
    return "no truth"


def spike_hours(folder, first):
    """Hour the read of each first call ended, from the read's name. Positions count from 0, first calls in reads from 1."""
    names = {}
    for r in C.tsv(folder / "read_calls.tsv"):
        k = int(r["position"]) + 1
        if k in first.values():
            names.setdefault(k, r["read"])
    ends = pd.read_parquet(C.SPIKE_READS, columns=["read", "end_s"]).set_index("read").end_s
    return {t: ends[names[k]] / 3600 for t, k in first.items() if k in names}


def sylph_note(t):
    """The spiked target is the only known one."""
    return "spiked" if t in C.SPIKED else ""


def main():
    tax = C.nots.Taxonomy()
    rows, skipped = [], []
    for ds in C.DATASETS:
        expected, labelled, run = truth(ds)
        base = lambda t: dict(dataset=ds, label=C.LABEL[ds], target=t, expected=expected[t], labelled_reads=labelled.get(t, ""))
        x86_done = C.PAPER[ds] and (C.nots.RUNS / "onsight" / C.PAPER[ds] / "done").exists()
        if C.onsight_done(ds):
            folder, source = C.ONSIGHT_RUNS / ds, "board"
        else:
            folder = source = None
        if source:
            first = C.onsight_targets(folder)
            hours = {t: run["hours"][k - 1] for t, k in first.items()} if run else spike_hours(folder, first)
            x86 = C.nots.onsight_targets(C.PAPER[ds]) if x86_done and source == "board" else None
            for t in C.PANEL:
                rows.append(dict(pipeline=C.ONSIGHT, source=source, **base(t), called="yes" if t in first else "no", result=result(expected[t], t in first),
                                 first_call_read=first.get(t, ""), first_call_hours=round(hours[t], 4) if t in hours else "",
                                 x86_called=("yes" if t in x86 else "no") if x86 is not None else "", x86_first_call_read=(x86 or {}).get(t, ""),
                                 note=sylph_note(t) if C.PAPER[ds] is None and t in first else ""))
        else:
            skipped.append(f"onsight {ds}")
        prof = C.sylph_all_reads(ds, tax)
        for t in C.PANEL:
            ani, ab = prof.get(t, ("", ""))
            rows.append(dict(pipeline=C.TOGETHER, source="board", **base(t), called="yes" if t in prof else "no", result=result(expected[t], t in prof),
                             sylph_ani=ani, sylph_abundance=round(ab, 4) if ab != "" else "",
                             note=sylph_note(t) if C.PAPER[ds] is None and t in prof else ""))
    C.write(C.TABLES / "fig_calls.tsv", rows)
    C.write(C.TABLES / "fig_calls_failures.tsv", [r for r in rows if r["result"] in ("FP", "FN") or (r["result"] == "no truth" and r["called"] == "yes")])
    for s in skipped:
        print("not finished:", s)


if __name__ == "__main__":
    main()
