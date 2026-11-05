"""Raw data of the cost figure: CPU time, wall time and peak memory of every run. Cores to keep pace are CPU hours over the run's sequencing hours.
Dorado: CPU hours summed over its parts, wall the parts' wall over 4 (4 processes side by side), peak the 4 largest processes summed.
Sigmap: CPU and wall summed over its batches, peak of the largest batch. Pipelines add Dorado to a sequence-based tool run on our basecalls:
CPU and cores added, peak memory added, as both run at the same time when keeping pace. Runs that have not finished are left out.
GPU pipelines: Dorado 0.7.2 fast on one V100 (10-31, 8 CPU cores, same Xeon Gold 6230 nodes) plus the tool, whose cost is taken from its run
on our CPU basecalls (same reads; its runs on the V100 basecalls were on part of a node, calls only). Their cores are the host CPU time over the
sequencing hours, with one GPU busy for gpu_busy_share of the run; their memory is the tool's peak plus Dorado's GPU memory. Dorado's host
memory on the GPU node is left out: on D6322 and the Log it grew to the job's 32 GB limit, most likely memory-mapped POD5, not a need.

    python scripts/analysis/fig_cost.py

Out: results/tables/fig_cost.tsv, one row per tool, dataset and read set, and one per Dorado run.
"""
import config as C


GPU = C.B / "data/gpu_basecalling"


def gpu_dorado(d):
    """Dorado on one V100: host CPU hours, wall hours, host peak GB, GPU memory GB; None if the dataset was not run."""
    t = C.gnu_time(GPU / "fast_v100" / d / "logs/time.txt") if (GPU / "fast_v100" / d / "logs/time.txt").exists() else None
    if t is None:
        return None
    row = next((r for r in C.csv_rows(GPU / "fast_v100_summary.csv") if r["dataset"] == d), None)
    return dict(t, gpu_mem_gb=float(row["peak_gpu_mem_gb"]) if row else None)


def parts(folder):
    return [t for t in (C.gnu_time(f) for f in sorted(folder.glob("*/time.txt"))) if t]


def main():
    rows, skipped = [], []
    for d in C.DATASETS:
        run = C.run_table(d)
        seq_h = C.SEQUENCING_HOURS.get(d, run["hours"][-1])
        base = dict(dataset=d, group=C.GROUP[d], sequencing_h=round(seq_h, 3))
        dor = parts(C.RUNS / "dorado" / d)
        n_parts = len(list((C.RUNS / "dorado" / d / "lists").glob("part*.ids")))
        dorado = None
        if len(dor) == n_parts:
            peaks = sorted((t["peak_gb"] for t in dor), reverse=True)
            dorado = dict(cpu_h=sum(t["cpu_h"] for t in dor), wall_h=sum(t["wall_h"] for t in dor) / 4, peak_gb=sum(peaks[:4]))
            rows.append(dict(base, tool="Dorado", reads="signal", parts=n_parts, cpu_h=round(dorado["cpu_h"], 2), wall_h=round(dorado["wall_h"], 2),
                             peak_gb=round(dorado["peak_gb"], 2), largest_process_gb=round(peaks[0], 2), cores_keep_pace=round(dorado["cpu_h"] / seq_h, 3)))
        else:
            skipped.append(f"Dorado {d}: {len(dor)} of {n_parts} parts")
        g = gpu_dorado(d)
        if g:
            rows.append(dict(base, tool="Dorado GPU", reads="signal", cpu_h=round(g["cpu_h"], 3), wall_h=round(g["wall_h"], 3), peak_gb=round(g["peak_gb"], 2),
                             cores_keep_pace=round(g["cpu_h"] / seq_h, 3), gpu_busy_share=round(g["wall_h"] / seq_h, 4), dorado_gpu_mem_gb=g["gpu_mem_gb"]))
        for tool in C.TOOLS:
            if tool == "Sigmap" and d.endswith("r10"):
                continue
            for reads in C.read_sets(tool, d):
                if reads == "gpu_basecalls":
                    continue                 # calls only, run on part of a node: no cost
                folder = C.run_folder(tool, d, reads)
                if tool == "Sigmap":
                    ts = parts(folder)
                    n = len([x for x in C.sigmap_batches() if x[0] == d])
                    t = dict(cpu_h=sum(x["cpu_h"] for x in ts), wall_h=sum(x["wall_h"] for x in ts),
                             peak_gb=max(x["peak_gb"] for x in ts)) if len(ts) == n and n else None
                else:
                    t = C.gnu_time(folder / "time.txt") if (folder / "time.txt").exists() else None
                if t is None:
                    skipped.append(f"{tool} {d} {reads}")
                    continue
                row = dict(base, tool=tool, reads=reads, cpu_h=round(t["cpu_h"], 3), wall_h=round(t["wall_h"], 3), peak_gb=round(t["peak_gb"], 2),
                           cores_keep_pace=round(t["cpu_h"] / seq_h, 3))
                if reads == "basecalls" and dorado:
                    row.update(pipeline_cores=round((t["cpu_h"] + dorado["cpu_h"]) / seq_h, 3), pipeline_peak_gb=round(t["peak_gb"] + dorado["peak_gb"], 2),
                               dorado_cores=round(dorado["cpu_h"] / seq_h, 3), dorado_peak_gb=round(dorado["peak_gb"], 2))
                rows.append(row)
                g = gpu_dorado(d) if reads == "basecalls" else None
                if g:                    # the same tool after Dorado on a V100
                    rows.append(dict(base, tool=tool, reads="gpu_basecalls", cpu_h=round(t["cpu_h"], 3), wall_h=round(t["wall_h"], 3), peak_gb=round(t["peak_gb"], 2),
                                     cores_keep_pace=round(t["cpu_h"] / seq_h, 3), pipeline_cores=round((t["cpu_h"] + g["cpu_h"]) / seq_h, 3),
                                     dorado_cores=round(g["cpu_h"] / seq_h, 3), gpu_busy_share=round(g["wall_h"] / seq_h, 4),
                                     dorado_gpu_mem_gb=g["gpu_mem_gb"], pipeline_peak_gb=round(t["peak_gb"] + g["gpu_mem_gb"], 2)))
    C.write(C.TABLES / "fig_cost.tsv", rows)
    for s in skipped:
        print("not finished:", s)


if __name__ == "__main__":
    main()
