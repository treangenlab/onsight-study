"""Paths, datasets, targets and readers shared by the paper's analysis scripts.

Rank is the key across files: rank N in a dataset's POD5 run order (runs/dorado/<dataset>/lists/all.ids) is the read at rank N of its
reads table. Only D6331's names differ: its POD5 names are renumbered, and its source FASTQ keeps the original ones.
"""
import csv
import re
import sys
from pathlib import Path

import numpy as np

from target_call import T_MAX, levels_mixture  # noqa: E402  the averaged test of target calls

B = Path("/dodo/eh58/squiggle/benchmark-nots")
RUNS = B / "runs"
TEST = B / "data/test"
REFSETS = B / "data/ref/sets_panel24"
REFSEQ = B / "data/ref/refseq03032025"
TABLES = B / "results/tables"
FIGURES = B / "results/figures"

SIMS = [f"tier1_sim_sample{i}_r{p}" for p in (9, 10) for i in (1, 2, 3)]
MOCKS = ["tier3_d6331_control_run", "tier2_d6322_whole_run", "tier4_zymo_log"]
DATASETS = SIMS + MOCKS
GROUP = {d: f"Simulated R{'10.4.1' if d.endswith('r10') else '9.4.1'}" for d in SIMS}
GROUP.update(tier3_d6331_control_run="D6331", tier2_d6322_whole_run="D6322", tier4_zymo_log="Log")
SEQUENCING_HOURS = {"tier3_d6331_control_run": 0.994, "tier2_d6322_whole_run": 48.0, "tier4_zymo_log": 46.75}

SIGNAL_TOOLS = ["onsight", "RawHash2", "Sigmap"]
SEQUENCE_TOOLS = ["Kraken2", "Centrifuger", "sylph"]
TOOLS = SIGNAL_TOOLS + SEQUENCE_TOOLS

# target -> (NCBI taxon, species name in the labels). M. tuberculosis is its complex
PANEL = {"A. baumannii": (470, "Acinetobacter baumannii"), "Enterobacter": (547, "Enterobacter"),
         "E. faecium": (1352, "Enterococcus faecium"), "K. pneumoniae": (573, "Klebsiella pneumoniae"),
         "P. aeruginosa": (287, "Pseudomonas aeruginosa"), "S. aureus": (1280, "Staphylococcus aureus"),
         "L. monocytogenes": (1639, "Listeria monocytogenes"), "E. coli": (562, "Escherichia coli"),
         "S. enterica": (28901, "Salmonella enterica"), "E. faecalis": (1351, "Enterococcus faecalis"),
         "C. neoformans": (5207, "Cryptococcus neoformans"), "M. tuberculosis": (77643, "Mycobacterium tuberculosis"),
         "N. gonorrhoeae": (485, "Neisseria gonorrhoeae"), "S. pyogenes": (1314, "Streptococcus pyogenes"),
         "S. agalactiae": (1311, "Streptococcus agalactiae"), "S. pneumoniae": (1313, "Streptococcus pneumoniae"),
         "H. influenzae": (727, "Haemophilus influenzae"), "C. difficile": (1496, "Clostridioides difficile"),
         "C. jejuni": (197, "Campylobacter jejuni"), "B. pertussis": (520, "Bordetella pertussis"),
         "M. genitalium": (2097, "Mycoplasmoides genitalium"), "C. auris": (498019, "Candidozyma auris"),
         "C. albicans": (5476, "Candida albicans"), "A. fumigatus": (746128, "Aspergillus fumigatus")}
ALSO = {620: "E. coli", 197575: "H. influenzae"}          # Shigella; H. aegyptius, in the target as in the signature sets
SHORT = {full: t for t, (_, full) in PANEL.items()}
BY_TAXON = {taxon: t for t, (taxon, _) in PANEL.items()} | ALSO
NO_LABEL = ("unassigned", "no basecall", "no label")
ONSIGHT_RULE, ONSIGHT_TEST = "read_pvalue+neighbor_check", "averaged"
T_MIN, ALPHA_RUN = 1e-8, 0.01                             # onsight v0.1.0 defaults, as in v0.0.3
BACKGROUND = {"Bacteroides difficilis", "Faecalibacterium prausnitzii"}   # the simulated sets' background species


def write(path, rows):
    """Write dict rows as a TSV in results/tables."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", restval="")
        w.writeheader()
        w.writerows(rows)
    print(f"{path}: {len(rows)} rows")


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def csv_rows(path):
    return list(csv.DictReader(open(path)))


def sigmap_batches():
    """Sigmap's batches: dataset, file, index set."""
    return [x.split() for x in (B / "scripts/run/sigmap_queue.txt").read_text().splitlines()]


def gnu_time(path):
    """CPU hours, wall hours and peak GB (kB / 1048576) from a /usr/bin/time -v file; None while the run has no times."""
    t = {}
    for line in open(path):
        k, _, v = line.strip().rpartition(": ")
        t[k] = v
    if "Maximum resident set size (kbytes)" not in t:
        return None
    wall = [float(x) for x in t["Elapsed (wall clock) time (h:mm:ss or m:ss)"].split(":")]
    return dict(cpu_h=(float(t["User time (seconds)"]) + float(t["System time (seconds)"])) / 3600,
                wall_h=sum(x * 60 ** i for i, x in enumerate(reversed(wall))) / 3600,
                peak_gb=int(t["Maximum resident set size (kbytes)"]) / 1048576)


def label_of(raw):
    """A panel target's short name, 'unassigned', 'no basecall', or 'off-panel species'."""
    s = SHORT.get(raw, raw)
    return s if s in PANEL or s in NO_LABEL else "off-panel species"


def _reads_table(d):
    if d in SIMS:
        return tsv(TEST / d / "error_free_reads/reads.tsv")
    if d == "tier2_d6322_whole_run":
        return tsv(TEST / d / "basecalls_cpu_run_order/reads.tsv")
    return tsv(TEST / d / "basecalls_run_order/reads.tsv")


def run_table(d):
    """A dataset in run order: POD5 names, source names, hours each read had ended by, labels (None on D6322, which has no read truth)."""
    ids = (RUNS / "dorado" / d / "lists/all.ids").read_text().split()
    rows = sorted(_reads_table(d), key=lambda r: int(r["rank"]))
    assert len(rows) == len(ids), (d, len(rows), len(ids))
    if d != "tier3_d6331_control_run":
        assert all(r["read"] == i for r, i in zip(rows, ids)), f"{d}: POD5 order is not the reads table's order"
    hours, last = [], 0.0
    for r in rows:                 # simulated reads do not end in order: a read's hour is the latest end among reads up to it
        last = max(last, float(r["end_hours"]))
        hours.append(last)
    labels = None if d == "tier2_d6322_whole_run" else [label_of(r["label"]) for r in rows]
    return dict(ids=ids, source=[r["read"] for r in rows], hours=hours, labels=labels, species=[r["label"] for r in rows])


def read_sizes(d):
    """End time (s) and signal samples of every read, in run order."""
    if d in SIMS:
        rows = tsv(TEST / d / "reads.tsv")
    elif d == "tier3_d6331_control_run":
        rows = tsv("/dodo/eh58/squiggle/data/test/zymo_d6331_control_run/full/zymoD6331R9control_full.reads.tsv")
    else:
        rows = [r for f in sorted((TEST / d / "chunk_lists").glob("c*.reads.tsv")) for r in tsv(f)]
    if d not in SIMS:
        rows.sort(key=lambda r: float(r["end_s"]))
    return np.array([float(r["end_s"]) for r in rows]), np.array([float(r["samples"]) for r in rows])


def present(d, run=None):
    """Targets with a labelled read in the dataset. D6322 has no read truth: from the labels of its SRA reads."""
    if d == "tier2_d6322_whole_run":
        return {label_of(r["species"]) for r in tsv(TEST / d / "truth/labels.tsv")} & set(PANEL)
    return set((run or run_table(d))["labels"]) & set(PANEL)


def read_sets(tool, d):
    """The read sets a tool ran on: raw signal, or the source FASTQ or error-free reads, our CPU basecalls and the V100 basecalls (calls only)."""
    if tool in SIGNAL_TOOLS:
        return ["signal"]
    return ["error_free" if d in SIMS else "source", "basecalls", "gpu_basecalls"]


def _names(d, reads, run):
    """Read names by rank in a read set; None for D6322's source FASTQ, which has no run order."""
    if reads == "source":
        return None if d == "tier2_d6322_whole_run" else run["source"]
    return run["source"] if reads == "error_free" else run["ids"]          # our CPU and the V100 basecalls keep the POD5 names


class Taxonomy:
    """NCBI taxonomy of the unified RefSeq database: the panel target at or above a taxon."""

    def __init__(self):
        self.parent = {}
        for line in open(REFSEQ / "k2_abfv_030325/taxonomy/nodes.dmp"):
            f = [x.strip() for x in line.split("|")]
            self.parent[int(f[0])] = int(f[1])
        self.acc = {}
        for line in open(REFSEQ / "assembly_summary_refseq.txt"):
            if not line.startswith("#"):
                f = line.split("\t")
                self.acc[f[0]] = int(f[5])
        self.memo = {}

    def target(self, taxon):
        if taxon not in self.memo:
            x, hit = taxon, None
            while x in self.parent:
                if x in BY_TAXON:
                    hit = BY_TAXON[x]
                    break
                if self.parent[x] == x:
                    break
                x = self.parent[x]
            self.memo[taxon] = hit
        return self.memo[taxon]


def paf_calls(paths, refset):
    """Read name -> target, from PAF files. Contig names start with the species; the reference set's table gives its target."""
    target_of = {r["species"]: r["target"] for r in tsv(REFSETS / f"{refset}.tsv")}
    calls = {}
    for p in paths:
        for line in open(p):
            f = line.split("\t", 7)
            if f[5] != "*":
                calls[f[0]] = target_of[f[5].split("|")[0]]
    return calls


def refset(d):
    return "tier1_sim" if d in SIMS else d


def sigmap_pafs(d):
    return sorted(RUNS.glob(f"sigmap/{d}/*/out/output.paf"))


def sigmap_done(d):
    """Every Sigmap batch of the dataset ended with rc=0."""
    n = sum(1 for x in sigmap_batches() if x[0] == d)
    done = [p for p in RUNS.glob(f"sigmap/{d}/*/done") if p.read_text().startswith("rc=0 ")]
    return n > 0 and len(done) == n


def run_folder(tool, d, reads):
    name = {"RawHash2": "rawhash2", "Sigmap": "sigmap", "onsight": "onsight"}.get(tool, tool.lower())
    return RUNS / name / d if tool in SIGNAL_TOOLS else RUNS / name / d / reads


def per_read_calls(tool, d, reads, run, tax=None):
    """The target each read is called as, by rank, for tools with a call per read; None when the read set has no run order."""
    names = _names(d, reads, run)
    if names is None:
        return None
    if tool == "RawHash2":
        calls = paf_calls([run_folder(tool, d, reads) / "out/output.paf"], refset(d))
    elif tool == "Sigmap":
        calls = paf_calls(sigmap_pafs(d), refset(d))
    elif tool == "Kraken2":
        calls = {}
        for line in open(run_folder(tool, d, reads) / "out/kraken2.tsv"):
            f = line.split("\t")
            if f[0] == "C":
                calls[f[1]] = tax.target(int(f[2]))
    elif tool == "Centrifuger":
        calls = {}
        for line in open(run_folder(tool, d, reads) / "out/centrifuger.tsv"):
            f = line.split("\t")
            if f[0] != "readID" and f[2] != "0":
                calls.setdefault(f[0].split()[0], tax.target(int(f[2])))
    else:
        raise ValueError(tool)
    return [calls.get(r) for r in names]


def called_targets(tool, d, reads, tax):
    """All targets called on a read set, for a read set with no run order: Kraken2, Centrifuger and sylph on D6322's source FASTQ."""
    o = run_folder(tool, d, reads) / "out"
    if tool == "Kraken2":
        return {t for t in (tax.target(int(x.split("\t")[2])) for x in open(o / "kraken2.tsv") if x[0] == "C") if t}
    if tool == "Centrifuger":
        return {t for t in (tax.target(int(x.split("\t")[2])) for x in open(o / "centrifuger.tsv")
                            if not x.startswith("readID") and x.split("\t")[2] != "0") if t}
    return set(next(iter(sylph_profile(o / "sylph.tsv", tax).values()), {}))


def sylph_profile(path, tax):
    """Sample -> {target: (adjusted ANI, sequence abundance %)}."""
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        m = re.search(r"GC[AF]_\d+\.\d+", r["Genome_file"])
        t = tax.target(tax.acc[m.group(0)]) if m and m.group(0) in tax.acc else None
        p = out.setdefault(r["Sample_file"], {})
        if t in PANEL:
            ani, ab = p.get(t, (0.0, 0.0))
            p[t] = (max(ani, float(r["Adjusted_ANI"])), ab + float(r["Sequence_abundance"]))
    return out


def sylph_first_calls(d, reads, n, tax):
    """Target -> reads at the first checkpoint whose profile has it. Called targets come from the profile of all reads."""
    o = run_folder("sylph", d, reads) / "out"
    whole = next(iter(sylph_profile(o / "sylph.tsv", tax).values()), {})
    folder = TEST / d / ("error_free_reads" if reads == "error_free" else "basecalls_run_order")
    if d == "tier2_d6322_whole_run":
        folder = TEST / d / "basecalls_cpu_run_order"
    cuts = [int(r["reads"]) for r in tsv(folder / "checkpoints.tsv")]
    at = {int(k.split("first_")[1].split(".")[0]): v for k, v in sylph_profile(o / "sylph_checkpoints.tsv", tax).items()}
    prof = {c: whole if c == n else at.get(c, {}) for c in cuts}
    return {t: next((c for c in cuts if t in prof[c]), None) for t in whole}


def onsight_reads(d, run):
    """onsight's best read call per read, by rank: p, the p it counts with when the check is on (max(p, neighbor_p)), target,
    kept by the near-neighbor check, and the number of calls left unchecked ('skipped': their target was already called).
    The simulated sets come from runs/onsight-checkall (same binary, --neighbor-check-all), which checks every call."""
    n = len(run["ids"])
    where = {r: i for i, r in enumerate(run["ids"])}
    p, q = np.ones(n), np.ones(n)
    target, check = np.full(n, "", dtype=object), np.full(n, "", dtype=object)
    folder = RUNS / "onsight-checkall" / d
    if not folder.exists():
        folder = RUNS / "onsight" / d
    for r in tsv(folder / "out/read_calls.tsv"):
        i, x = where[r["read"]], float(r["p"])
        if x < 1.0 and x < p[i]:
            p[i], target[i] = x, r["entry"]
            q[i] = x if r["neighbor_p"] in ("-", "") else max(x, float(r["neighbor_p"]))
            check[i] = "" if r["neighbor_check"] in ("-", "") else r["neighbor_check"]
    return dict(p=p, q=q, target=target, kept=check == "kept", skipped=int((check == "skipped").sum()))


def onsight_calls(x, check):
    """The target each read is called as, by rank (p at most 1e-3, the read calls of the averaged test), with the check on or off.
    A kept call has max(p, neighbor_p) at most 1e-3; test it with x["q"]."""
    return [t if q <= T_MAX and (k or not check) and t else None for t, q, k in zip(x["target"], x["p"], x["kept"])]


def target_test(calls, p):
    """Target -> first read of its target call, the averaged test over the reads given."""
    names = sorted(PANEL)
    index = {t: i for i, t in enumerate(names)}
    cand = np.array([index[t] if t else -1 for t in calls])
    return {names[s]: k for s, k in levels_mixture(cand, np.asarray(p), len(names), ALPHA_RUN, T_MIN).items()}


def onsight_targets(d):
    """Target -> first call in reads, for the targets onsight called: its rule and test."""
    out = {}
    for r in tsv(RUNS / "onsight" / d / "out/target_calls.tsv"):
        if r["rule"] == ONSIGHT_RULE and r["test"] == ONSIGHT_TEST and r["called"] == "1":
            out[r["entry"]] = int(r["first_call_reads"])
    return out
