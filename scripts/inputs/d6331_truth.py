#!/usr/bin/env python3
"""Truth for a Zymo D6331 run: a read's species is that of its best alignment (most
matching bases) against the D6331 genomes when the alignment's MAPQ is at least --min-mapq, else "unassigned". The five
E. coli strains count as E. coli. D6331's E. coli strains are near-identical, so their reads get a low MAPQ; a read is
therefore also given a species when all its alignments (minimap2's default secondaries, -p 0.8) are to that species.

    conda activate squiggle
    python3 d6331_truth.py reference --genomes <D6331 genome folder> --out <fasta>   # contigs named <file stem>|<contig>
    python3 d6331_truth.py fastq --fast5 <folder> --out <fastq>     # MinKNOW's live basecalls stored in the FAST5 files
    python3 d6331_truth.py labels --paf <paf> --out <dir>           # labels.tsv and composition.csv
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

FIX = {"Candida albican": "Candida albicans"}


def species_of(stem: str) -> str:
    name = " ".join(stem.split("_")[:2])
    return FIX.get(name, name)


def reference(genomes: Path, out: Path) -> None:
    with open(out, "w") as fo:
        for f in sorted(genomes.glob("*.fasta")):
            for line in open(f):
                fo.write(f">{f.stem}|{line[1:].split()[0]}\n" if line.startswith(">") else line)


def fastq(folder: Path, out: Path) -> None:
    import h5py
    n = 0
    with open(out, "w") as fo:
        for f in sorted(folder.rglob("*.fast5")):
            with h5py.File(f, "r") as h:
                for key in h:
                    g = h[key].get("Analyses/Basecall_1D_000/BaseCalled_template/Fastq")
                    if g is None:
                        continue
                    lines = g[()].decode().strip().split("\n")
                    fo.write(f"@{key.removeprefix('read_')}\n{lines[1]}\n+\n{lines[3]}\n")
                    n += 1
    print(f"{n} reads written to {out}")


def labels(paf: Path, out: Path, min_mapq: int) -> None:
    best, species_hit = {}, defaultdict(set)
    for line in open(paf):
        f = line.split("\t", 12)
        hit = (int(f[1]), None, 0, 0) if f[5] == "*" else (int(f[1]), f[5], int(f[11]), int(f[9]))
        if f[5] != "*":
            species_hit[f[0]].add(species_of(f[5].split("|")[0]))
        if f[0] not in best or hit[3] > best[f[0]][3]:
            best[f[0]] = hit
    out.mkdir(parents=True, exist_ok=True)
    lengths = defaultdict(list)
    with open(out / "labels.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["read", "length", "species", "mapq", "matching_bases"])
        for read, (length, contig, mapq, nmatch) in best.items():
            sp = species_of(contig.split("|")[0]) if contig and (mapq >= min_mapq or len(species_hit[read]) == 1) \
                else "unassigned"
            lengths[sp].append(length)
            w.writerow([read, length, sp, mapq, nmatch])
    reads = sum(len(v) for v in lengths.values())
    bases = sum(sum(v) for v in lengths.values())
    a_reads = sum(len(v) for k, v in lengths.items() if k != "unassigned")
    a_bases = sum(sum(v) for k, v in lengths.items() if k != "unassigned")
    with open(out / "composition.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["species", "reads", "bases", "pct_reads", "pct_assigned_reads", "pct_assigned_bases",
                    "median_length"])
        for sp, v in sorted(lengths.items(), key=lambda kv: -sum(kv[1])):
            s = sorted(v)
            w.writerow([sp, len(v), sum(v), round(100 * len(v) / reads, 4),
                        round(100 * len(v) / a_reads, 4) if sp != "unassigned" else "",
                        round(100 * sum(v) / a_bases, 4) if sp != "unassigned" else "", s[len(s) // 2]])
    print(f"{reads} reads, {bases} bases; {a_reads} assigned")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("reference", "fastq", "labels"))
    ap.add_argument("--genomes", type=Path)
    ap.add_argument("--fast5", type=Path)
    ap.add_argument("--paf", type=Path)
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    if a.what == "reference":
        reference(a.genomes, a.out)
    elif a.what == "fastq":
        fastq(a.fast5, a.out)
    else:
        labels(a.paf, a.out, a.min_mapq)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
