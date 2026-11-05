"""Raw data of the near-neighbor check table, on the six simulated sets, with the check off and on. Per target: reads of other species called
as it, its own reads called, and removal controls: sets in which it is still called after its own reads are taken out, for a present target;
sets in which it is called at all, for an absent one. Read calls are the averaged test's, p at most 1e-3; with the check on, those it
keeps, tested with max(p, neighbor_p). Read tables from runs/onsight-checkall, where every read call is checked.

    python scripts/analysis/table_check.py

Out: results/tables/table_check.tsv, one row per target, then the sums of present and absent targets.
"""
from collections import Counter

import config as C


def main():
    sum_ = {t: Counter() for t in C.PANEL}
    sources = {t: Counter() for t in C.PANEL}
    present_in = Counter()
    for d in C.SIMS:
        run = C.run_table(d)
        pres = C.present(d, run)
        x = C.onsight_reads(d, run)
        assert not x["skipped"], f"{d}: {x['skipped']} read calls not checked"
        labels = run["labels"]
        for check, tag in ((False, "off"), (True, "on")):
            calls = C.onsight_calls(x, check)
            p = x["q"] if check else x["p"]
            first = C.target_test(calls, p)
            if check:
                engine = C.onsight_targets(d)
                assert first == engine, (d, first, engine)      # the test here gives the engine's own target calls
            for t in C.PANEL:
                own = [c == t and lab == t for c, lab in zip(calls, labels)]
                other = [c == t and lab != t for c, lab in zip(calls, labels)]
                sum_[t][f"own_{tag}"] += sum(own)
                sum_[t][f"other_{tag}"] += sum(other)
                if t in pres:
                    keep = [i for i, lab in enumerate(labels) if lab != t]
                    without = C.target_test([calls[i] for i in keep], p[keep])
                    sum_[t][f"removal_{tag}"] += t in without
                else:
                    sum_[t][f"removal_{tag}"] += t in first
                if not check:
                    for c, s in zip(calls, run["species"]):
                        if c == t and C.label_of(s) != t:
                            sources[t]["background" if s in C.BACKGROUND else C.SHORT.get(s, s)] += 1
        present_in.update(pres)
    keys = ["other_off", "other_on", "own_off", "own_on", "removal_off", "removal_on"]
    rows = []
    for t in sorted(C.PANEL, key=lambda t: (not present_in[t], -sum_[t]["other_off"])):
        rows.append(dict(target=t, sets_present=present_in[t], **{k: sum_[t][k] for k in keys},
                         top_sources="; ".join(f"{a} ({b})" for a, b in sources[t].most_common(2))))
    for name, pick in (("all present targets", lambda t: present_in[t]), ("all absent targets", lambda t: not present_in[t])):
        rows.append(dict(target=name, sets_present="", **{k: sum(sum_[t][k] for t in C.PANEL if pick(t)) for k in keys}))
    C.write(C.TABLES / "table_check.tsv", rows)


if __name__ == "__main__":
    main()
