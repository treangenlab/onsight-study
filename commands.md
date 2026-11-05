# How the test data, references and runs were made

Tool versions are in `environment/tool_versions.tsv`, and dataset sources and accessions in `data/datasets.tsv`. Paths
here are shortened. The scripts in `scripts/` still have the paths of our machines.

## Test data

### Run order

A read's end time is its start time plus its duration in the raw signal files. For D6310 it comes from the run's
sequencing summaries (`scripts/inputs/zymo_log_truth.py order`). The FAST5 files were converted to POD5, and each POD5
was written again with its reads sorted by end time, so every tool reads the reads in the order the sequencer gave them.
Read names and signal are unchanged.

```bash
pod5 convert fast5 -t 16 -o <dataset>.pod5 <FAST5 files>
```

Sigmap reads BLOW5, made from the same POD5, so the signal is the same: `blue-crab p2s <file>.pod5 -p 8 -o <file>.blow5`.

### Simulated sets

One squigulator run per species and set, with the read counts in `data/simulation/species.tsv`, the genomes in
`data/simulation/genomes.tsv` and a seed from the set's code in `data/simulation/sets.tsv`. The reads were then pooled
and shuffled. The reads themselves are on [Zenodo](https://zenodo.org/records/23967694) (`sim_r9.tar.gz`,
`sim_r10.tar.gz`), because squigulator at 3 threads does not give the same reads twice from one seed.

```bash
squigulator <genome>.fna -x dna-r9-min -n <reads> -t 3 --seed <code x 100 + species number> --ont-friendly=yes \
  -o <species>.blow5 -a <species>.sam            # R10.4.1: -x dna-r10-min
```

The error-free reads for Kraken2, Centrifuger and sylph are the genome stretches the reads were simulated from, taken
from squigulator's alignments (`sim.sam.gz` on Zenodo) and reverse-complemented for reverse-strand reads.

### Labels of the mock communities

The published basecalls were aligned to the Zymo genomes. A read's label is the species of its best alignment at MAPQ at
least 20.

```bash
minimap2 -x map-ont -t 16 --paf-no-hit d6331_genomes.fasta d6331.fastq > d6331.paf                     # D6331
minimap2 -x map-ont -t 8 --secondary=no --paf-no-hit zymo8.fasta SRR11071395.fastq > d6322.paf          # D6322
minimap2 -x map-ont -c -t 4 --paf-no-hit zymo10_rdna.fasta <live basecalls> > d6310.paf                 # D6310
python3 scripts/inputs/d6331_truth.py labels --paf d6331.paf --out <dir>
python3 scripts/inputs/zymo_log_truth.py labels --paf d6310.paf --order run_order.tsv --out <dir>
```

D6331's five *E. coli* strains are nearly identical, so `d6331_truth.py` also labels a read whose alignments all go to
one species. For D6310 one *S. cerevisiae* rDNA unit (S288C chrXII 451,418 to 460,554) was added to the 10 Zymo
genomes, which lack one. D6322's published basecalls lost their read names, so for D6322 we only count reads per
species.

### t_min

We counted the unrelated tests in onsight's read calls, where the read and the target are from different taxonomic
orders. The counts are in `data/chance95_by_dataset.csv`. About 100 million tests give
t_min = 1e-8.

## References

### onsight panel

The panel is on [Zenodo](https://zenodo.org/records/23967694) (`panel24.tar.gz`). It was built with `panel-src` in onsight from `data/panel24/panel24.tsv`. The
other files in `data/panel24/`:

* `seqwin_genomes.tsv`: the genomes given to Seqwin 0.3.1 (stringency 3)
* `near_neighbors.tsv`: the near neighbors
* `target_strains.tsv`: the target strains
* `other_target_strains.tsv`: the other targets' strains
* `enterobacter_near_neighbor_strains.tsv`: the near-neighbor strains of *Enterobacter*
* `signature_sets.tsv`: the signatures per set

### RawHash2 and Sigmap

One FASTA per dataset, from the genomes in `data/references/rawhash2_sigmap/<dataset>.tsv` (accession and md5): Zymo's
genome for each species present and one RefSeq genome for each absent target. Sigmap uses the R9.4.1 sets only.

```bash
rawhash2 -p r94_means_only.txt -k 6 -t 16 -d index.ind <dataset>.fasta      # R10.4.1: -p uncalled_r1041_model_only_means.txt -k 9 --r10
sigmap -i -r <dataset>.fasta -p <Sigmap's R9.4 6-mer model> -o <dataset>.idx
```

### Unified RefSeq database

Kraken2, Centrifuger and sylph use the 69,095 RefSeq genomes of 2025-03-03 listed in
`data/references/unified_refseq_genomes.tsv` (Complete Genome or Chromosome level; bacteria, archaea, viruses and fungi).

```bash
cut -f8 unified_refseq_genomes.tsv | tail -n +2 > file.list
kraken2-build --download-taxonomy --db k2_abfv_030325
xargs -a file.list -I{} -P 40 kraken2-build --add-to-library {} --db k2_abfv_030325
kraken2-build --build --db k2_abfv_030325 --threads 80
centrifuger-build -t 80 --conversion-table k2_abfv_030325/seqid2taxid.map --taxonomy-tree k2_abfv_030325/taxonomy/nodes.dmp \
  --name-table k2_abfv_030325/taxonomy/names.dmp -l file.list -o refseq_abv --build-mem 500G
sylph sketch -l file.list -o sylph_abf_030325/ -t 80 -c 200
```

### sylph 24-target database

The Jetson's 8 GB cannot hold the unified database, so sylph on the Jetson uses the genomes of the unified database at or
below a target, listed in `data/references/sylph_panel24_genomes.txt`.

```bash
sylph sketch --gl sylph_panel24_genomes.txt -o panel24 -c 200 -t 16
```

## Runs on the cluster

The runs used identical nodes (two Intel Xeon Gold 6230, 40 cores), each reserved whole, with threads pinned by
`taskset`. Every run was timed with `/usr/bin/time -v` for CPU time, wall time and peak memory. Each tool read the POD5
or the reads in run order.

```bash
# onsight v0.1.0, 4 threads
onsight -p r94_means_only.txt -k 6 --pore r9 -t 4 --panel panel.tsv --read-calls read_calls.tsv \
  --target-calls target_calls.tsv --neighbor-check regions.lcr r9/index.idx <POD5 files in run order>
#   R10.4.1: -p uncalled_r1041_model_only_means.txt -k 9 --r10 and r10/index.idx
# RawHash2, 32 threads (R10.4.1: -k 9 --r10)
rawhash2 -p r94_means_only.txt -k 6 -x sensitive --depletion -t 32 index.ind <POD5> > output.paf
# Sigmap, 32 threads, one run per BLOW5 file
sigmap -m -r <dataset>.fasta -p <model> -x <dataset>.idx -s <BLOW5 folder> -o output.paf -t 32
# Dorado 0.7.2 on the CPU: 4 processes of 8 threads, each on a part of the reads (a small LD_PRELOAD helper keeps
# Dorado to the cores it is given); on one V100 GPU the same command without -x cpu and --read-ids
dorado basecaller -v -x cpu --emit-fastq --read-ids partNN.ids dna_r9.4.1_e8_fast@v3.4 <POD5 folder> > reads.fastq
#   R10.4.1: dna_r10.4.1_e8.2_400bps_fast@v5.0.0
# Kraken2, Centrifuger and sylph, 32 threads
kraken2 --db k2_abfv_030325 --threads 32 --report kraken2.report --output /dev/stdout <reads> | cut -f1-4 > kraken2.tsv
centrifuger -x refseq_abv -u <reads> -t 32 > centrifuger.tsv
sylph profile database.syldb -r <reads> -t 32 > sylph.tsv
```

onsight skips the near-neighbor check of a read call once its target is called. Read-level tables need every read call
checked, so the six simulated sets also ran with `--neighbor-check-all` added (same binary, on our lab server, not
timed). These runs give the near-neighbor check table and the onsight read level of the simulated sets. Their target
calls are the same as the cluster runs'. The mock communities have no onsight read level.

The sequence-based tools read the error-free reads (simulated sets), the published basecalls (D6331, D6310) or our Dorado
basecalls (D6322, whose published basecalls lost their read names). sylph profiles a whole set of reads, so it also ran
on the reads that had ended by each checkpoint (the first 1,000, 2,000, 5,000 and so on, in run order):
`sylph sketch -r <reads so far> -S first_<n>`, then `sylph profile database.syldb <sketches> -t 32`.

## Runs on the Jetson

The board is an NVIDIA Jetson Orin Nano Super in power mode MAXN SUPER. Every run was timed with `/usr/bin/time -v`,
with `tegrastats` every second for power and memory. One pipeline ran at a time.

```bash
# onsight, CPU only, 4 threads (Spike R10.4.1: --pore r10)
onsight --pore r9 --panel-dir panel24 -o <out> -t 4 <POD5 files in run order>
# Dorado on the GPU (0.9.6 for R9.4.1; 2.1.1 with the fast v5.2.0 model for the Spike), batch size 128 (D6331: 256)
dorado basecaller -v --emit-fastq --device cuda:0 --batchsize 128 dna_r9.4.1_e8_fast@v3.4 <POD5 folder> > reads.fastq
# at the same time, as reads.fastq reaches each checkpoint (4 threads)
sylph sketch -r <first n reads> -S first_<n> -t 4
sylph profile panel24.syldb first_<n>.sylsp -t 4
```

After Dorado ended, sylph profiled all reads. sylph was stopped if the board's free memory fell under 500 MB. That
happened on D6322 at 500,000 reads, so D6322's reads were profiled off the board.
