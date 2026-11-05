"""Paths, datasets and readers shared by the Jetson analysis scripts.

Truth, run order and the scoring rules come from the paper's x86 benchmark (benchmark-nots/scripts/analysis/config.py, loaded here as
`nots`), so the board's runs are scored the same way. onsight on the board read the same run-order POD5 files, so read names and ranks match.
Memory in GB is GiB (kB / 1048576, tegrastats MB / 1024), as in the paper's tables.
"""
import importlib.util
import re
from pathlib import Path

import numpy as np
import pandas as pd

B = Path("/dodo/eh58/squiggle/benchmark-Jetson")
RUNS = B / "runs"
TABLES = B / "results/tables"
FIGURES = B / "results/figures"

_spec = importlib.util.spec_from_file_location("nots", "/dodo/eh58/squiggle/benchmark-nots/scripts/analysis/config.py")
nots = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nots)

DATASETS = ["d6331_r9", "d6322", "zymo_log", "pathogen_surveillance_r10"]          # folder names on the board
PAPER = {"d6331_r9": "tier3_d6331_control_run", "d6322": "tier2_d6322_whole_run", "zymo_log": "tier4_zymo_log",
         "pathogen_surveillance_r10": None}                                        # the x86 benchmark's name; the Spike is not in it
LABEL = {"d6331_r9": "D6331 R9.4.1", "d6322": "D6322 R9.4.1", "zymo_log": "D6310 R9.4.1", "pathogen_surveillance_r10": "Spike R10.4.1"}
PANEL = list(nots.PANEL)
ONSIGHT, TOGETHER = "onsight", "Dorado + sylph"
PIPELINES = [ONSIGHT, TOGETHER]

# onsight v0.1.0, 4 threads, sorted POD5. Dorado (GPU) + sylph during basecalling, batch
# 256 on D6331, 128 on the rest.
# The first together runs handed Dorado the POD5 folder, so it read the files in its own order. The rerun hands it the sorted
# files one at a time in run order (runs/together-run-order) and replaces a first run once its Dorado has ended with exit 0.
ONSIGHT_RUNS = RUNS / "onsight-v010"
TOGETHER_ORDER = RUNS / "together-run-order"
TOGETHER_FIRST = {"d6331_r9": RUNS / "mocks/together_b256/d6331_r9", "d6322": RUNS / "mocks/together_b128/d6322",
                 "zymo_log": RUNS / "mocks/together_b128/zymo_log",
                 "pathogen_surveillance_r10": RUNS / "together-pathogen-surveillance/pathogen_surveillance_r10"}

# sylph on all reads, when the board did not: in D6322's first run the memory stop ended sylph, so its reads were profiled on p00
SYLPH_ALL_READS = {"d6322": Path("/dodo/eh58/squiggle/s2s/test/onsight_main_check_20261031/together_b128_d6322/all_reads/all_reads.tsv")}

# the Spike run: per-read end times and signal samples (from its POD5), file order
SPIKE_READS = RUNS / "archive/onsight-pathogen-surveillance/analysis/read_times.parquet"
SPIKED = {"B. pertussis"}
SPIKE_CHECK = {}                  # the Spike has no read-level truth: its calls are listed, not judged

IDLE_W = 6.13                     # board power at idle, MAXN_SUPER, measured 10-31
BOARD_GB = 7485 / 1024            # memory the board reports
# copies to the board during a run, found from CPU use outside sylph's steps: left out of the power
COPIES = {(TOGETHER, "pathogen_surveillance_r10"): [("11-01-2026 10:51:00", "11-01-2026 11:10:00"),
                                                    ("11-01-2026 11:43:00", "11-01-2026 12:06:00")],
         # the Log's results, 0.33 GB, copied to p00 at 11:42:16-11:42:21 by p00's clock; a minute either side for clock skew
         (ONSIGHT, "pathogen_surveillance_r10"): [("11-03-2026 11:41:00", "11-03-2026 11:44:00")]}

write, tsv = nots.write, nots.tsv


def gnu_time(path):
    """CPU hours, wall hours and peak GB from /usr/bin/time -v; None if missing."""
    return nots.gnu_time(path) if Path(path).exists() else None


LINE = re.compile(r"(\S+ \S+) RAM (\d+)/\d+MB.*?CPU \[(.*?)\].*?GR3D_FREQ (\d+)%.*?tj@([\d.]+)C.*?VDD_IN (\d+)mW")


def tegrastats(path, copies=()):
    """One row per second: RAM in use (GB), busy cores, GPU busy (%), hottest temperature (C), board power (W), and whether the
    second is in a copy window. Elapsed time is the line count, not the clock: the clock went back an hour at the end of daylight
    saving time on 11-01, during the D6322 together run."""
    rows = []
    for line in open(path):
        m = LINE.match(line)
        if m:
            cores = sum(int(x.split("%")[0]) for x in m[3].split(",") if "%" in x) / 100
            rows.append((int(m[2]) / 1024, cores, int(m[4]), float(m[5]), int(m[6]) / 1000, any(a <= m[1] <= b for a, b in copies)))
    return pd.DataFrame(rows, columns=["ram_gb", "cores", "gpu_pct", "temp_c", "power_w", "copying"])


def sequencing(ds):
    """Sequencing hours and signal samples of a dataset."""
    if PAPER[ds]:
        return nots.SEQUENCING_HOURS[PAPER[ds]], float(nots.read_sizes(PAPER[ds])[1].sum())
    d = pd.read_parquet(SPIKE_READS, columns=["end_s", "samples"])
    return float(d.end_s.max() / 3600), float(d.samples.sum())


def onsight_done(ds):
    return (ONSIGHT_RUNS / ds / "done").exists()


def onsight_targets(folder):
    """Target -> first call in reads, for the targets onsight called (its rule and test, as on x86)."""
    return {r["entry"]: int(r["first_call_reads"]) for r in tsv(Path(folder) / "target_calls.tsv")
            if r["rule"] == nots.ONSIGHT_RULE and r["test"] == nots.ONSIGHT_TEST and r["called"] == "1"}


def onsight_reads(folder, ids):
    """onsight's best read call per read, by rank, as nots.onsight_reads but from a board folder."""
    where = {r: i for i, r in enumerate(ids)}
    p, target, kept = np.ones(len(ids)), np.full(len(ids), "", dtype=object), np.zeros(len(ids), dtype=bool)
    for r in tsv(Path(folder) / "read_calls.tsv"):
        i, q = where[r["read"]], float(r["p"])
        if q < 1.0 and q < p[i]:
            p[i], target[i], kept[i] = q, r["entry"], r["neighbor_check"] == "kept"
    return dict(p=p, target=target, kept=kept)


def together_run(ds):
    """The in-order rerun if its Dorado ended with exit 0, else the first run."""
    t = TOGETHER_ORDER / ds / "time_dorado.txt"
    return TOGETHER_ORDER / ds if t.exists() and "Exit status: 0" in t.read_text() else TOGETHER_FIRST[ds]


def sylph_all_reads(ds, tax):
    """sylph's targets on all reads of the together run: target -> (adjusted ANI, sequence abundance %)."""
    run = together_run(ds)
    path = SYLPH_ALL_READS.get(ds) if run == TOGETHER_FIRST[ds] else None
    if path is None:
        profiles = sorted((run / "profiles").glob("first_*.tsv"), key=lambda p: int(p.stem.split("_")[1]))
        path = profiles[-1]
    return next(iter(nots.sylph_profile(path, tax).values()), {})
