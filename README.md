# onsight-study

The tables, figures, scripts and data lists behind the onsight paper. The tool is at
https://github.com/treangenlab/onsight.

## What is here

| Path | What it is |
|---|---|
| `results/cluster/` | tables and figures of the runs on our cluster |
| `results/jetson/` | tables and figures of the runs on an NVIDIA Jetson Orin Nano Super |
| `scripts/cluster/`, `scripts/jetson/` | the script that made each table (same name) and the notebook that drew the figures |
| `scripts/inputs/` | the scripts that labeled the reads of the D6331 and D6310 mock communities |
| `data/` | the datasets and their accessions (`datasets.tsv`), the inputs of the 24-target panel, the simulated sets, and the genome lists of the other tools' references |
| `environment/` | tool versions, and the conda environment of the scripts |
| `commands.md` | how the test data, references and runs were made |

The cluster tables:

| Table | What it holds |
|---|---|
| `fig_calls.tsv` | every tool's target calls: called or not, at which read and hour, TP, FP, FN or TN |
| `fig_calls_failures.tsv` | the false and missed targets of `fig_calls.tsv` |
| `fig_cost.tsv` | CPU time, wall time and peak memory of every run |
| `table_check.tsv` | the near-neighbor check on the simulated sets, off and on |
| `supp_first_calls.tsv` | when onsight called each present target |
| `supp_results.tsv` | all results per tool and dataset: sample level, read level, latency and cost |
| `table_datasets.tsv` | the datasets: reads, signal, run hours, targets present and absent |

The Jetson tables (`fig_calls.tsv`, `fig_calls_failures.tsv`, `fig_cost.tsv`) hold the same for onsight on the board's CPU
and Dorado on its GPU with sylph. The Spike R10.4.1 run has truth only for its spiked target, so its other calls are listed,
not judged.

## Large data

On Zenodo, https://zenodo.org/records/23967694:

* `panel24.tar.gz` (2.7 GB): the 24-target panel, the folder given to `onsight --panel-dir`
* `sim_r9.tar.gz` (27 GB) and `sim_r10.tar.gz` (38 GB): the six simulated sets, each with its POD5 in run order,
  squigulator's alignments and the species of every read

The sequenced datasets are public; `data/datasets.tsv` lists their accessions.

## Making the tables and figures again

The scripts are as we ran them. They read run outputs that are not here (`commands.md` makes them), from the paths at the
top of `config.py` and of the notebooks; change those to yours.

```bash
conda env create -f environment/squiggle.yml
conda activate squiggle
python3 scripts/cluster/fig_cost.py
python3 scripts/cluster/fig_calls.py
python3 scripts/cluster/table_check.py
python3 scripts/cluster/supp_first_calls.py       # needs fig_calls.tsv
python3 scripts/cluster/supp_results.py           # needs fig_calls.tsv and fig_cost.tsv
jupyter nbconvert --to notebook --execute scripts/cluster/paper_figures.ipynb    # the figures, from the tables
```

The Jetson scripts in `scripts/jetson/` run the same way (`fig_cost.py`, `fig_calls.py`, then `figures.ipynb`).

## License

GPL-3.0 (`LICENSE`), as onsight. The files on Zenodo are CC BY 4.0.
