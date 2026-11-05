"""Raw data of the cost figure: time, speed, power, memory and energy of every board run.

onsight: wall and CPU time and its own peak from time.txt; power, board memory, GPU and temperature from its tegrastats.log.
Dorado + sylph: the in-order rerun once it is back, else the first run (config.together_run). Dorado's times from time_dorado.txt
(all files of a rerun; its speed is the dataset's samples over that time, model loading included); the run ends when sylph's last profile (all reads, after Dorado) ends. tegrastats
stopped with Dorado, so power and board memory cover Dorado and the sylph steps beside it, not the last profile, which ran alone.
Seconds when files were copied to the board (config.COPIES) are left out of power, memory, cores, GPU and temperature. Speed is sequencing
time over wall time (above 1 keeps pace). Energy above idle is (mean power - idle) x the hours tegrastats covered, copies included. Board
memory is the most RAM in use on the whole board. On the Jetson, Dorado's own peak (time -v) includes memory it shares with the GPU, so it
can be above the board's. Runs not finished are left out and listed.

    python scripts/analysis/fig_cost.py

Out: results/tables/fig_cost.tsv, one row per pipeline and dataset.
"""
import config as C


def board(path, copies):
    every = C.tegrastats(path, copies)
    t = every[~every.copying]
    return dict(measured_h=round(len(every) / 3600, 3), copy_h=round(every.copying.sum() / 3600, 3), mean_power_w=round(t.power_w.mean(), 3),
                peak_power_w=round(t.power_w.max(), 2), energy_above_idle_wh=round((t.power_w.mean() - C.IDLE_W) * len(every) / 3600, 2),
                board_peak_gb=round(t.ram_gb.max(), 2),
                mean_busy_cores=round(t.cores.mean(), 2), mean_gpu_pct=round(t.gpu_pct.mean(), 1), max_temp_c=round(t.temp_c.max(), 1))


def main():
    rows, skipped = [], []
    for ds in C.DATASETS:
        seq_h, samples = C.sequencing(ds)
        base = dict(dataset=ds, label=C.LABEL[ds], sequencing_h=round(seq_h, 3), samples=int(samples))
        o = C.ONSIGHT_RUNS / ds
        t = C.gnu_time(o / "time.txt") if C.onsight_done(ds) else None
        if t:
            rows.append(dict(pipeline=C.ONSIGHT, source="board", **base, wall_h=round(t["wall_h"], 3), speed=round(seq_h / t["wall_h"], 2),
                             samples_per_s=round(samples / (t["wall_h"] * 3600)), cpu_h=round(t["cpu_h"], 2), process_peak_gb=round(t["peak_gb"], 2),
                             **board(o / "tegrastats.log", C.COPIES.get((C.ONSIGHT, ds), ()))))
        else:
            skipped.append(f"onsight {ds}")
        g = C.together_run(ds)
        t = C.gnu_time(g / "time_dorado.txt")
        if not t:
            skipped.append(f"Dorado + sylph {ds}")
            continue
        steps = C.tsv(g / "checkpoints.tsv")
        dorado_s = t["wall_h"] * 3600
        last = steps[-1] if steps and int(steps[-1]["start_s"]) >= dorado_s else None      # sylph's profile of all reads, after Dorado
        wall_h = max(dorado_s, int(last["end_s"])) / 3600 if last else t["wall_h"]
        beside = [s for s in steps if s is not last]
        avail = [int(x.split("\t")[1]) for x in open(g / "available.tsv")]
        stop = (g / "memory_low").read_text().strip() if (g / "memory_low").exists() else ""
        rows.append(dict(pipeline=C.TOGETHER, source="board", **base, wall_h=round(wall_h, 3), speed=round(seq_h / wall_h, 2),
                         samples_per_s=round(samples / (wall_h * 3600)),
                         **board(g / "tegrastats.log", C.COPIES.get((C.TOGETHER, ds), ())),
                         dorado_wall_h=round(t["wall_h"], 3), dorado_cpu_h=round(t["cpu_h"], 2), dorado_peak_gb=round(t["peak_gb"], 2),
                         dorado_samples_per_s=round(samples / dorado_s), run=str(g.relative_to(C.RUNS)),
                         sylph_steps_beside_dorado=sum(1 for s in beside if s["exit_code"] == "0"),
                         sylph_peak_beside_dorado_gb=round(max(int(s["profile_peak_kb"]) for s in beside if s["profile_peak_kb"]) / 1048576, 2),
                         last_profile_peak_gb=round(int(last["profile_peak_kb"]) / 1048576, 2) if last else "",
                         lowest_available_gb=round(min(avail) / 1048576, 2), memory_stop=stop,
                         all_reads_profile="board" if last else "p00, after the memory stop"))
    C.write(C.TABLES / "fig_cost.tsv", rows)
    for s in skipped:
        print("not finished:", s)


if __name__ == "__main__":
    main()
