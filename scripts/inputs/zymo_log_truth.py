#!/usr/bin/env python3
"""Truth for the Zymo D6310 Log run (GridION, R9.4, Nicholls et al. 2019; synthetic): the reads' run order and their
species from the run's live basecalls.

order:  every sequencing_summary_*.txt -> run_order.tsv: reads sorted by end time (start_time + duration, seconds from
        the run's start; ties by channel), with rank, single-read FAST5 file name, length and mean qscore.
labels: minimap2 PAF of the basecalls (map-ont, --paf-no-hit) against the 10 Zymo genomes (contigs named
        "<file stem>|<contig>" by d6331_truth.py reference) -> labels.tsv (one row per read, in run order) and
        composition.csv.
        - species: that of the read's best alignment (primary or supplementary, most matching bases) when its MAPQ is
          at least --min-mapq, else "unassigned"; "no_basecall" when the read is not in the PAF.
        - species_all: every species with a primary or supplementary alignment at MAPQ >= --min-mapq. A chimeric read
          has two; a removal control drops a read when the removed species is in it (as negctrl_chimera_aware.py).
        - species_any: every species with any alignment, secondaries and low MAPQ included (a diagnostic).
        - identity: matching bases / alignment length of the best alignment.
        - aligned_share: the share of the read that the best alignment covers.
        - species_half: species, but only when aligned_share >= 0.5 (else "unassigned"). Added 10-23: 68 of the 91 reads
          that species calls C. neoformans align only 100-250 bases to tiny conserved contigs of its draft genome
          (S. cerevisiae reads hit the same contigs); other species lose 1.3-1.6% of their reads.

    conda activate squiggle
    python3 zymo_log_truth.py order --summaries <dir> --out <dir>
    python3 zymo_log_truth.py labels --paf <paf> --order <run_order.tsv> --out <dir>
"""
import argparse
import csv
import statistics
from collections import defaultdict
from pathlib import Path


def species_of(contig: str) -> str:
    return " ".join(contig.split("|")[0].split("_")[:2])


def order(summaries: Path, out: Path) -> None:
    rows = []
    for f in sorted(summaries.glob("sequencing_summary_*.txt"), key=lambda p: int(p.stem.rsplit("_", 1)[1])):
        for r in csv.DictReader(open(f), delimiter="\t"):
            start, dur = float(r["start_time"]), float(r["duration"])
            rows.append((start + dur, int(r["channel"]), r["read_id"], r["filename"], start, dur,
                         r["sequence_length_template"], r["mean_qscore_template"], r["passes_filtering"], f.name))
    rows.sort()
    n_ids = len({r[2] for r in rows})
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "run_order.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["rank", "read", "fast5_file", "channel", "start_time", "duration", "end_time", "end_hours",
                    "length", "qscore", "passes_filtering", "summary_file"])
        for i, (end, ch, read, fn, start, dur, length, q, ok, sf) in enumerate(rows, 1):
            w.writerow([i, read, fn, ch, f"{start:.3f}", f"{dur:.3f}", f"{end:.3f}", f"{end / 3600:.4f}",
                        length, q, ok, sf])
    print(f"{len(rows)} reads ({n_ids} distinct ids) from the summaries; last read ends at {rows[-1][0] / 3600:.2f} h")


def labels(paf: Path, order_tsv: Path, out: Path, min_mapq: int) -> None:
    best, length = {}, {}
    sp_all, sp_any = defaultdict(set), defaultdict(set)
    for line in open(paf):
        f = line.split("\t", 12)
        read = f[0]
        length[read] = int(f[1])
        if f[5] == "*":
            continue
        sp, mapq, nmatch, block = species_of(f[5]), int(f[11]), int(f[9]), int(f[10])
        sp_any[read].add(sp)
        if "tp:A:P" not in f[12]:
            continue
        if mapq >= min_mapq:
            sp_all[read].add(sp)
        if read not in best or nmatch > best[read][2]:
            best[read] = (sp, mapq, nmatch, block, (int(f[3]) - int(f[2])) / int(f[1]))
    per = defaultdict(lambda: dict(reads=0, bases=0, lengths=[], ident=[], first=None, first_h=None, in_all=0,
                                   half=0, half_first=None))
    out.mkdir(parents=True, exist_ok=True)
    n, found = 0, 0
    with open(out / "labels.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["rank", "read", "end_hours", "length", "species", "species_half", "mapq", "matching_bases",
                    "identity", "aligned_share", "species_all", "species_any"])
        for r in csv.DictReader(open(order_tsv), delimiter="\t"):
            read, n = r["read"], n + 1
            found += read in length
            b = best.get(read)
            if read not in length:
                sp, half, row = "no_basecall", "no_basecall", ["", "", "", ""]
            elif b is None:
                sp, half, row = "unassigned", "unassigned", ["", "", "", ""]
            else:
                sp = b[0] if b[1] >= min_mapq else "unassigned"
                half = sp if b[4] >= 0.5 else "unassigned"
                row = [b[1], b[2], f"{b[2] / b[3]:.4f}", f"{b[4]:.3f}"]
            w.writerow([r["rank"], read, r["end_hours"], length.get(read, ""), sp, half, *row,
                        ";".join(sorted(sp_all[read])), ";".join(sorted(sp_any[read]))])
            per[half]["half"] += 1
            if per[half]["half_first"] is None:
                per[half]["half_first"] = int(r["rank"])
            s = per[sp]
            s["reads"] += 1
            s["bases"] += length.get(read, 0)
            s["lengths"].append(length.get(read, 0))
            if b is not None and sp not in ("unassigned", "no_basecall"):
                s["ident"].append(b[2] / b[3])
            if s["first"] is None:
                s["first"], s["first_h"] = int(r["rank"]), float(r["end_hours"])
            for x in sp_all[read]:
                per[x]["in_all"] += 1
    a_reads = sum(s["reads"] for k, s in per.items() if k not in ("unassigned", "no_basecall"))
    a_bases = sum(s["bases"] for k, s in per.items() if k not in ("unassigned", "no_basecall"))
    with open(out / "composition.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["species", "reads", "bases", "pct_reads", "pct_assigned_reads", "pct_assigned_bases",
                    "median_length", "median_identity", "reads_with_alignment_mapq20", "reads_half_aligned",
                    "first_rank", "first_hours", "first_rank_half_aligned"])
        for sp, s in sorted(per.items(), key=lambda kv: -kv[1]["bases"]):
            assigned = sp not in ("unassigned", "no_basecall")
            w.writerow([sp, s["reads"], s["bases"], round(100 * s["reads"] / n, 6),
                        round(100 * s["reads"] / a_reads, 6) if assigned else "",
                        round(100 * s["bases"] / a_bases, 6) if assigned else "",
                        int(statistics.median(s["lengths"])) if s["lengths"] else "",
                        round(statistics.median(s["ident"]), 4) if s["ident"] else "",
                        s["in_all"] if assigned else "", s["half"], s["first"], s["first_h"], s["half_first"]])
    print(f"{n} reads in run order, {found} of them in the PAF; {len(length) - found} PAF reads not in the summaries; "
          f"{a_reads} assigned (MAPQ >= {min_mapq})")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("order", "labels"))
    ap.add_argument("--summaries", type=Path)
    ap.add_argument("--paf", type=Path)
    ap.add_argument("--order", type=Path)
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    if a.what == "order":
        order(a.summaries, a.out)
    else:
        labels(a.paf, a.order, a.out, a.min_mapq)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
