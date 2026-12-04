#!/usr/bin/env python3
"""Build results/ from raw/ (stdlib only).

    python3 build/build_results.py

Reads only raw/, writes the chart-ready CSVs in results/. Safe to re-run.
Not written here: results/accuracy/exactness.csv, results/discussion-figures/ and plot_overlap.py (see results/README.md).
Per-run logic mirrors the harness's analyze.py (timed + status ok, outliers in excluded-runs.json
removed, net energy = gross - idle power x window).
"""
from __future__ import annotations

import csv
import json
import math
import re
import shutil
import statistics as st
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent  # repo root
RAW = ROOT / "raw"
OUT = ROOT / "results"
RAILS = ("in", "cg", "soc", "resid")
STAGE_ORDER = ["upstream", "ov_off", "ov_on", "lb_baseline", "lb_best", "spec", "cb_off", "cb_on", "paper_xavier",
               "ov_off_patched", "spec_patched", "spec_patched_paperflags", "ov_on_sameblock"]
CELL_ORDER = ["dna_fast_1k", "dna_fast_20k", "dna_hac_1k", "dna_hac_20k", "dna_fast_500k",
              "rna_fast_1k", "rna_fast_20k", "rna_hac_1k", "rna_hac_20k"]
PREPRINT = {"real_s": 144.4 * 60, "samples": 28_107_529_368, "identity": 0.939837}

# ------------------------------------------------------------------ helpers

def num(v):
    if v in (None, ""):
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def mean(v):
    v = [x for x in v if x is not None]
    return st.mean(v) if v else None


def sd(v):
    v = [x for x in v if x is not None]
    return st.stdev(v) if len(v) > 1 else (0.0 if v else None)


def pct(new, base):
    return (new - base) / base * 100 if (new is not None and base) else None


def ratio(base, new):
    return base / new if (new and base is not None) else None


def r(v, d):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return None
    return round(v, d)


def write(path: Path, rows: list[dict], cols: list[str] | None = None):
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = cols or (list(rows[0].keys()) if rows else [])
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"  {path.relative_to(ROOT)}  ({len(rows)} rows)")


def sort_key(row):
    s = row.get("stage")
    c = row.get("cell")
    return (CELL_ORDER.index(c) if c in CELL_ORDER else 99, STAGE_ORDER.index(s) if s in STAGE_ORDER else 99,
            row.get("mode", ""))

# ------------------------------------------------------------------ per-run loading

SPEC_LINE_RE = re.compile(r"speculative: drafted (\d+), repaired (\d+).*?draft ([\d.]+)s repair ([\d.]+)s")


def last_flag(cmd, flag):
    v = re.findall(rf"(?:^|\s){flag} (\d+)", cmd)
    return int(v[-1]) if v else None


def load_jsonl(name):
    return [json.loads(l) for l in (RAW / "variants" / name).open() if l.strip()]


def tidy_jsonl(recs, source, rename=None):
    """Same columns as runs.csv for timed+ok records; idle power per block."""
    rename = rename or {}
    idle = defaultdict(list)
    for x in recs:
        if x.get("kind") == "idle" and x.get("status") == "ok":
            idle[x["block"]].append(x)
    pidle = {b: {k: st.mean(i[f"Pmean_{k}_W"] for i in v) for k in RAILS} for b, v in idle.items()}
    sizes = {}
    for x in recs:
        if x.get("kind") == "timed" and x.get("status") == "ok" and x.get("mode") == "B" and x.get("reads_out"):
            sizes[(x["stage"], x["cell"])] = (x["reads_out"], x["bases_out"])
    out = []
    for x in recs:
        if x.get("kind") != "timed" or x.get("status") != "ok":
            continue
        cmd = x.get("cmd", "")
        tm = x.get("timings") or {}
        p = pidle.get(x["block"])
        row = {"stage": rename.get(x["stage"], x["stage"]), "commit": x.get("commit"), "dtype": x.get("dtype", "dna"),
               "cell": x["cell"], "config": x.get("config"), "size": x.get("size"), "dataset": x.get("dataset"),
               "mode": x["mode"], "rep": x["rep"], "t_real_s": x["real_s"], "wall_process_s": x.get("wall_process_s"),
               "samples": x.get("samples"), "samples_per_s": x.get("samples_per_s"), "cpu_s": x.get("cpu_s"),
               "peak_ram_gb": x.get("peak_ram_gb"), "t_infer_s": tm.get("inference"), "t_decode_s": tm.get("decode"),
               "window_start_epoch": x.get("window_start_epoch"), "window_s": x["real_s"],
               "idle_source": "block" if p else "none"}
        for k in RAILS:
            e = x.get(f"E_{k}_J")
            row[f"E_{k}_J"] = e
            row[f"Pmean_{k}_W"] = x.get(f"Pmean_{k}_W")
            row[f"P_idle_{k}_W"] = p[k] if p else None
            row[f"E_net_{k}_J"] = (e - p[k] * x["real_s"]) if (p and e is not None) else None
        for k in ("in", "cg", "soc"):
            row[f"Ppeak_{k}_W"] = x.get(f"Ppeak_{k}_W")
        reads, bases = sizes.get((x["stage"], x["cell"]), (x.get("reads_out") or x.get("reads_in"), x.get("bases_out")))
        row["reads"], row["bases"] = reads, bases
        row["J_per_1k_reads"] = x["E_in_J"] / reads * 1000 if (reads and x.get("E_in_J")) else None
        row["J_per_Mbase"] = x["E_in_J"] / (bases / 1e6) if (bases and x.get("E_in_J")) else None
        for k in ("gpu_mhz_mean", "gpu_load_mean_permille", "cpu_util_mean_pct", "ram_used_mb_max", "swap_used_mb_max", "tj_max_C"):
            row[k] = x.get(k)
        row["sync_s"] = x.get("sync_s")
        d, rp = x.get("spec_drafted"), x.get("spec_repaired")
        row["spec_drafted"], row["spec_repaired"] = d, rp
        row["spec_alpha"] = (1 - rp / d) if d else None
        row["spec_draft_s"] = row["spec_repair_s"] = None
        log = RAW / "console" / Path(x.get("console") or "none").name
        if d and log.exists():
            m = SPEC_LINE_RE.search(log.read_text(errors="replace"))
            if m:
                row["spec_draft_s"], row["spec_repair_s"] = float(m.group(3)), float(m.group(4))
        row["flags"] = cmd.split(" basecaller ", 1)[-1].split(" -o ")[0]
        row["C_eff"], row["c_eff"], row["K_eff"] = last_flag(cmd, "-C"), last_flag(cmd, "-c"), last_flag(cmd, "-K")
        row["run_id"], row["block"], row["source"] = x.get("run_id"), x.get("block"), source
        out.append(typed(row))
    return out


TEXT_COLS = {"stage", "commit", "dtype", "cell", "config", "size", "dataset", "mode", "idle_source", "flags", "run_id",
             "block", "source"}
INT_COLS = {"rep", "C_eff", "c_eff", "K_eff", "samples", "reads", "bases", "spec_drafted", "spec_repaired"}


def typed(row):
    out = {}
    for k, v in row.items():
        if k in TEXT_COLS:
            out[k] = v
        else:
            f = num(v)
            out[k] = int(f) if (k in INT_COLS and f is not None) else f
    return out


def load_campaign():
    rows = []
    with (RAW / "campaign" / "runs.csv").open() as f:
        for x in csv.DictReader(f):
            row = typed(x)
            row["C_eff"] = last_flag(x["flags"], "-C")
            row["c_eff"] = last_flag(x["flags"], "-c")
            row["K_eff"] = last_flag(x["flags"], "-K")
            row["run_id"], row["block"], row["source"] = None, None, "campaign"
            rows.append(row)
    return rows

# ------------------------------------------------------------------ accuracy

def load_accuracy():
    acc = {}
    for p in sorted((RAW / "accuracy" / "dna").glob("*.csv")) + sorted((RAW / "accuracy" / "rna").glob("*.csv")):
        for x in csv.DictReader(p.open()):
            m = re.match(r"output_(fast|hac)_(\w+?)-(dna|rna)-(.+)\.fastq", x["fastq"])
            if not m:
                continue
            config, size, dtype, stage = m.groups()
            stage = {"x_barrier": "spec_patched", "x_barrier_paperflags": "spec_patched_paperflags"}.get(stage, stage)
            acc[(stage, f"{dtype}_{config}_{size}")] = {
                "median_identity": float(x["accuracy_median"]), "n_reads": x["n_reads"],
                "n_alignments": x["n_alignments"], "map_rate": x["map_rate"],
                "reference": "hg38noAlt (minimap2 map-ont)" if dtype == "dna" else "GENCODE v40 transcripts (minimap2 splice -uf -k14)",
                "source_file": p.name, "note": ""}
    # outputs shown to be identical to upstream's, so they share its median
    for cell in ("rna_fast_1k", "rna_fast_20k", "rna_hac_1k", "rna_hac_20k"):
        for st_ in ("ov_off", "ov_on_sameblock"):
            acc[(st_, cell)] = dict(acc[("upstream", cell)], note="output read-for-read identical to upstream; upstream's median used",
                                    source_file="(upstream)")
    acc[("ov_off_patched", "dna_fast_500k")] = dict(acc[("upstream", "dna_fast_500k")],
                                                   note="output byte-identical to upstream; upstream's median used",
                                                   source_file="(upstream)")
    return acc

# ------------------------------------------------------------------ aggregation

AGG_COLS = ["stage", "cell", "dtype", "model", "size", "mode", "source", "commit", "n",
            "t_real_mean_s", "t_real_sd_s", "t_real_min_s", "t_real_max_s", "t_real_cv_pct", "wall_process_mean_s",
            "samples_per_s_mean_M", "bases_per_s_mean_k",
            "time_change_vs_ov_off_pct", "speedup_vs_ov_off_x", "time_change_vs_upstream_pct", "speedup_vs_upstream_x",
            "E_gross_mean_J", "E_gross_sd_J", "E_net_mean_J", "P_mean_W", "P_idle_W",
            "E_cpu_gpu_cv_mean_J", "E_soc_mean_J", "E_residual_mean_J", "J_per_1k_reads", "J_per_Mbase",
            "energy_change_vs_ov_off_pct", "net_energy_change_vs_ov_off_pct",
            "energy_change_vs_upstream_pct", "net_energy_change_vs_upstream_pct",
            "median_identity", "identity_change_vs_upstream_pp",
            "spec_alpha_mean", "spec_draft_mean_s", "spec_repair_mean_s",
            "gpu_mhz_mean", "gpu_load_mean_pct", "cpu_util_mean_pct", "peak_ram_mean_gb", "note"]


def aggregate(runs, key=("stage", "cell", "mode")):
    g = defaultdict(list)
    for x in runs:
        g[tuple(x[k] for k in key)].append(x)
    out = {}
    for k, v in g.items():
        t = [x["t_real_s"] for x in v]
        a = {"stage": v[0]["stage"], "cell": v[0]["cell"], "dtype": v[0]["dtype"], "model": v[0]["config"],
             "size": v[0]["size"], "mode": v[0]["mode"], "source": v[0]["source"], "commit": v[0]["commit"], "n": len(v),
             "t_real_mean_s": mean(t), "t_real_sd_s": sd(t), "t_real_min_s": min(t), "t_real_max_s": max(t),
             "wall_process_mean_s": mean([x["wall_process_s"] for x in v]),
             "samples_per_s_mean_M": mean([x["samples_per_s"] / 1e6 if x["samples_per_s"] else None for x in v]),
             "bases_per_s_mean_k": mean([x["bases"] / x["t_real_s"] / 1e3 if x["bases"] else None for x in v]),
             "E_gross_mean_J": mean([x["E_in_J"] for x in v]), "E_gross_sd_J": sd([x["E_in_J"] for x in v]),
             "E_net_mean_J": mean([x["E_net_in_J"] for x in v]), "P_mean_W": mean([x["Pmean_in_W"] for x in v]),
             "P_idle_W": mean([x["P_idle_in_W"] for x in v]),
             "E_cpu_gpu_cv_mean_J": mean([x["E_cg_J"] for x in v]), "E_soc_mean_J": mean([x["E_soc_J"] for x in v]),
             "E_residual_mean_J": mean([x["E_resid_J"] for x in v]),
             "J_per_1k_reads": mean([x["J_per_1k_reads"] for x in v]), "J_per_Mbase": mean([x["J_per_Mbase"] for x in v]),
             "spec_alpha_mean": mean([x["spec_alpha"] for x in v]), "spec_draft_mean_s": mean([x["spec_draft_s"] for x in v]),
             "spec_repair_mean_s": mean([x["spec_repair_s"] for x in v]),
             "gpu_mhz_mean": mean([x["gpu_mhz_mean"] for x in v]),
             "gpu_load_mean_pct": mean([x["gpu_load_mean_permille"] / 10 if x["gpu_load_mean_permille"] is not None else None for x in v]),
             "cpu_util_mean_pct": mean([x["cpu_util_mean_pct"] for x in v]),
             "peak_ram_mean_gb": mean([x["peak_ram_gb"] for x in v])}
        a["t_real_cv_pct"] = a["t_real_sd_s"] / a["t_real_mean_s"] * 100
        out[k] = a
    return out


def add_baselines(agg, acc):
    for (stage, cell, mode), a in agg.items():
        ov = agg.get(("ov_off_patched" if cell == "dna_fast_500k" else "ov_off", cell, mode))
        up = agg.get(("upstream", cell, mode))
        for tag, b in (("ov_off", ov), ("upstream", up)):
            if b:
                a[f"time_change_vs_{tag}_pct"] = pct(a["t_real_mean_s"], b["t_real_mean_s"])
                a[f"speedup_vs_{tag}_x"] = ratio(b["t_real_mean_s"], a["t_real_mean_s"])
                a[f"energy_change_vs_{tag}_pct"] = pct(a["E_gross_mean_J"], b["E_gross_mean_J"])
                a[f"net_energy_change_vs_{tag}_pct"] = pct(a["E_net_mean_J"], b["E_net_mean_J"])
        ac = acc.get((stage, cell))
        if ac:
            a["median_identity"] = ac["median_identity"]
            u = acc.get(("upstream", cell))
            a["identity_change_vs_upstream_pp"] = (ac["median_identity"] - u["median_identity"]) * 100 if u else None


ROUND = {"_s": 3, "_pct": 2, "_x": 3, "_J": 1, "_W": 2, "_M": 3, "_k": 1, "_pp": 3, "_gb": 2, "_reads": 1, "_Mbase": 2}


def rounded(row):
    out = {}
    for k, v in row.items():
        if isinstance(v, float):
            d = next((n for suf, n in ROUND.items() if k.endswith(suf)), None)
            if k == "median_identity":
                d = 6
            elif k in ("spec_alpha_mean", "spec_alpha"):
                d = 3
            elif k in ("gpu_mhz_mean",):
                d = 0
            elif d is None:
                d = 3
            out[k] = r(v, d)
        else:
            out[k] = v
    return out

# ------------------------------------------------------------------ build


def main():
    print("building from", RAW)
    camp = load_campaign()
    rna = tidy_jsonl(load_jsonl("variants-rna-ovoff.jsonl"), "variant block: variants-rna-ovoff",
                     rename={"ov_on": "ov_on_sameblock"})
    p500 = tidy_jsonl(load_jsonl("variants-fix500k.jsonl"), "variant block: variants-fix500k",
                      rename={"x_barrier": "spec_patched", "x_ovoff_barrier": "ov_off_patched"})
    p500 += tidy_jsonl(load_jsonl("variants-fix500k-paperflags.jsonl"), "variant block: variants-fix500k-paperflags",
                       rename={"x_barrier": "spec_patched_paperflags"})
    allruns = camp + rna + p500
    acc = load_accuracy()

    agg = aggregate(allruns)
    add_baselines(agg, acc)
    notes = {
        "upstream": "unmodified release 754a74d; end-to-end context, NOT the headline baseline",
        "ov_off": "headline baseline (7cec6c5, overlap off)",
        "ov_on_sameblock": "RNA ov_on measured in the same block as RNA ov_off (used for the RNA ov_off -> ov_on step)",
        "ov_off_patched": "ov_off + one-line beam-search barrier fix; 500k baseline",
        "spec_patched": "spec + one-line beam-search barrier fix (the campaign spec binary hung at 500k)",
        "spec_patched_paperflags": "spec_patched run with the preprint's flags",
        "paper_xavier": "the preprint's commit 406ab8c and flags",
    }
    for a in agg.values():
        a["note"] = notes.get(a["stage"], "")
        if a["dtype"] == "rna" and a["stage"] in ("lb_best", "spec", "ov_on"):
            a["note"] = "campaign value; RNA change vs ov_off crosses two blocks"
        if a["stage"] == "ov_off" and a["dtype"] == "rna":
            a["note"] = "headline baseline for RNA, measured after the campaign (variants-rna-ovoff)"
        if a["stage"] == "ov_on" and a["cell"] == "dna_fast_20k":
            a["note"] = "n = 2 after the 3 % outlier rule; a replicate block gave 176.5 s (n = 3)"
    summary = sorted(agg.values(), key=sort_key)
    summary.sort(key=lambda a: (a["mode"] != "A", sort_key(a)))
    S = lambda st_, cell, mode="A": agg.get((st_, cell, mode))

    print("all-results")
    write(OUT / "all-results" / "summary.csv", [rounded(a) for a in summary], AGG_COLS)
    run_cols = list(camp[0].keys())
    write(OUT / "all-results" / "runs.csv", sorted(allruns, key=lambda x: (x["mode"] != "A", sort_key(x), x["rep"])), run_cols)

    A = [a for a in summary if a["mode"] == "A"]
    dna4 = ["dna_fast_1k", "dna_fast_20k", "dna_hac_1k", "dna_hac_20k"]
    rna4 = ["rna_fast_1k", "rna_fast_20k", "rna_hac_1k", "rna_hac_20k"]

    def pair(cells, s0, s1, extra=None, s1_rna=None, s0_rna=None):
        rows = []
        for c in cells:
            b = S(s0_rna if (s0_rna and c.startswith("rna")) else s0, c)
            n = S(s1_rna if (s1_rna and c.startswith("rna")) else s1, c)
            if not (b and n):
                continue
            row = {"cell": c, f"{s0}_n": b["n"], f"{s0}_mean_s": b["t_real_mean_s"], f"{s0}_sd_s": b["t_real_sd_s"],
                   f"{s1}_n": n["n"], f"{s1}_mean_s": n["t_real_mean_s"], f"{s1}_sd_s": n["t_real_sd_s"],
                   "time_change_pct": pct(n["t_real_mean_s"], b["t_real_mean_s"]),
                   "speedup_x": ratio(b["t_real_mean_s"], n["t_real_mean_s"]),
                   "energy_change_pct": pct(n["E_gross_mean_J"], b["E_gross_mean_J"]),
                   "net_energy_change_pct": pct(n["E_net_mean_J"], b["E_net_mean_J"]),
                   f"{s0}_median_identity": b.get("median_identity"), f"{s1}_median_identity": n.get("median_identity")}
            if extra:
                row.update(extra(b, n))
            row["note"] = "; ".join(x for x in (b["note"] if c.startswith("rna") else "", n["note"]) if x)
            rows.append(rounded(row))
        return rows

    # ---- overlap-decode
    print("overlap-decode")
    write(OUT / "overlap-decode" / "overlap.csv", pair(dna4 + rna4, "ov_off", "ov_on", s1_rna="ov_on_sameblock"))
    bundle = tidy_jsonl(load_jsonl("variants-bundle.jsonl"), "variants-bundle")
    bagg = aggregate(bundle)
    steps = [("ref_upstream", "754a74d", "upstream release"), ("u_timing", "3403f19", "+ LSTM layer-timing instrumentation"),
             ("v10_off", "e00bada", "+ stream-aware decode and the fork's openfish (not credited)"),
             ("v11_off", "9f8db24", "+ persistent pinned host decode buffers"), ("ref_ov_off", "7cec6c5", "= ov_off (overlap off)")]
    rows = []
    for c in ("dna_fast_1k", "dna_hac_1k", "dna_fast_20k"):
        prev = first = None
        for i, (stg, com, desc) in enumerate(steps):
            a = bagg.get((stg, c, "A"))
            if not a:
                continue
            first = first or a
            rows.append(rounded({"cell": c, "step": i + 1, "stage": stg, "commit": com, "change": desc, "n": a["n"],
                                 "t_real_mean_s": a["t_real_mean_s"], "t_real_sd_s": a["t_real_sd_s"],
                                 "change_vs_previous_step_pct": pct(a["t_real_mean_s"], prev["t_real_mean_s"]) if prev else None,
                                 "cumulative_change_vs_upstream_pct": pct(a["t_real_mean_s"], first["t_real_mean_s"])}))
            prev = a
    write(OUT / "overlap-decode" / "upstream-to-ovoff-by-commit.csv", rows)

    # ---- load-balancing
    print("load-balancing")
    write(OUT / "load-balancing" / "load-imbalance.csv", pair(dna4, "lb_baseline", "lb_best"))
    fs = defaultdict(dict)
    for x in csv.DictReader((RAW / "older-sweeps" / "flush-sweep-timings-with-output.csv").open()):
        fs[int(x["flush"])][x["mode"]] = x
    rows = []
    for fl in sorted(fs):
        n_, f_ = fs[fl].get("narrow"), fs[fl].get("fixedc")
        rows.append(rounded({"flush_threshold": fl, "narrow_batches_real_s": num(n_["real_s"]), "padded_batches_real_s": num(f_["real_s"]),
                             "time_change_pct": pct(num(n_["real_s"]), num(f_["real_s"])), "batches": int(n_["batches"]),
                             "padded_share_of_batch_pct": num(n_["padded_pct"]),
                             "note": "DNA FAST 1k, FASTQ written, older runner, single runs"}))
    write(OUT / "load-balancing" / "streaming-flush-sweep.csv", rows)

    # ---- speculative-decoding
    print("speculative-decoding")

    def spec_extra(b, n):
        return {"spec_accept_rate": n["spec_alpha_mean"], "spec_draft_mean_s": n["spec_draft_mean_s"],
                "spec_repair_mean_s": n["spec_repair_mean_s"],
                "identity_change_vs_lb_best_pp": (n["median_identity"] - b["median_identity"]) * 100,
                "identity_change_vs_upstream_pp": n["identity_change_vs_upstream_pp"]}
    write(OUT / "speculative-decoding" / "speculative-decode.csv", pair(dna4 + rna4, "lb_best", "spec", extra=spec_extra))
    pairing = tidy_jsonl(load_jsonl("variants-pairing.jsonl"), "variants-pairing")
    rows = []
    for c in ("dna_fast_1k", "dna_fast_20k", "dna_hac_1k"):
        for blk, lab in [(b, f"block {i + 1}") for i, b in enumerate(sorted({x["block"] for x in pairing}))] + [(None, "both blocks pooled")]:
            sel = [x for x in pairing if x["cell"] == c and x["mode"] == "A" and (blk is None or x["block"] == blk)]
            off = [x["t_real_s"] for x in sel if x["stage"] == "spec_off"]
            on = [x["t_real_s"] for x in sel if x["stage"] == "spec_on"]
            if off and on:
                rows.append(rounded({"cell": c, "block": lab, "spec_off_n": len(off), "spec_off_mean_s": mean(off), "spec_off_sd_s": sd(off),
                                     "spec_on_n": len(on), "spec_on_mean_s": mean(on), "spec_on_sd_s": sd(on),
                                     "time_change_pct": pct(mean(on), mean(off)),
                                     "note": "same binary 49ac641, --speculative-decode=no vs yes, interleaved"}))
    write(OUT / "speculative-decoding" / "same-binary-check.csv", rows)

    # ---- combined-effect
    print("combined-effect")
    rows = []
    for c in dna4 + rna4:
        chain = ["upstream", "ov_off", "ov_on", "lb_baseline", "lb_best", "spec"] if c.startswith("dna") else \
                ["upstream", "ov_off", "ov_on_sameblock", "lb_best", "spec"]
        base = S("ov_off", c)
        up = S("upstream", c)
        for i, s_ in enumerate(chain):
            a = S(s_, c)
            if not a:
                continue
            rows.append(rounded({"cell": c, "step": i + 1, "stage": "ov_on" if s_ == "ov_on_sameblock" else s_,
                                 "credited_to_author": "no (context)" if s_ == "upstream" else ("baseline" if s_ == "ov_off" else "yes"),
                                 "n": a["n"], "t_real_mean_s": a["t_real_mean_s"], "t_real_sd_s": a["t_real_sd_s"],
                                 "time_change_vs_ov_off_pct": pct(a["t_real_mean_s"], base["t_real_mean_s"]),
                                 "speedup_vs_ov_off_x": ratio(base["t_real_mean_s"], a["t_real_mean_s"]),
                                 "time_change_vs_upstream_pct": pct(a["t_real_mean_s"], up["t_real_mean_s"]),
                                 "speedup_vs_upstream_x": ratio(up["t_real_mean_s"], a["t_real_mean_s"]),
                                 "identity_change_vs_upstream_pp": a.get("identity_change_vs_upstream_pp"),
                                 "note": a["note"]}))
    write(OUT / "combined-effect" / "stage-chain.csv", rows)
    rows = []
    for c in dna4 + rna4:
        base = S("ov_off", c)
        for s_ in ("upstream", "ov_off", "ov_on", "lb_best", "spec"):
            a = S(s_, c)
            if a:
                rows.append(rounded({"cell": c, "stage": s_, "n": a["n"], "samples_per_s_mean_M": a["samples_per_s_mean_M"],
                                     "bases_per_s_mean_k": a["bases_per_s_mean_k"],
                                     "samples_per_s_change_vs_ov_off_pct": pct(a["samples_per_s_mean_M"], base["samples_per_s_mean_M"]),
                                     "note": a["note"]}))
    write(OUT / "combined-effect" / "throughput.csv", rows)
    rows = []
    for a in summary:
        if a["mode"] != "A" or a["source"] != "campaign":
            continue
        b = S(a["stage"], a["cell"], "B")
        if b:
            rows.append(rounded({"cell": a["cell"], "stage": a["stage"], "mode_A_mean_s": a["t_real_mean_s"], "mode_A_n": a["n"],
                                 "mode_B_mean_s": b["t_real_mean_s"], "mode_B_n": b["n"],
                                 "mode_B_vs_A_change_pct": pct(b["t_real_mean_s"], a["t_real_mean_s"])}))
    write(OUT / "combined-effect" / "output-mode-cost.csv", rows)
    mode_cost = [x["mode_B_vs_A_change_pct"] for x in rows]

    # ---- 500k-reads
    print("500k-reads")
    c = "dna_fast_500k"
    desc = {"upstream": ("upstream release", "754a74d"), "ov_off_patched": ("ov_off + barrier fix (500k baseline)", "7cec6c5 + fix"),
            "spec_patched": ("spec + barrier fix, campaign flags", "49ac641 + fix"),
            "spec_patched_paperflags": ("spec + barrier fix, preprint's flags", "49ac641 + fix"),
            "paper_xavier": ("preprint's commit and flags on the Orin Nano", "406ab8c")}
    base, up = S("ov_off_patched", c, "B"), S("upstream", c, "B")
    rows = []
    for s_, (d_, com) in desc.items():
        a = S(s_, c, "B")
        flags = next(x["flags"] for x in allruns if x["stage"] == s_ and x["cell"] == c)
        ac = acc.get((s_, c), {})
        rows.append(rounded({"stage": s_, "description": d_, "commit": com, "device": "Jetson Orin Nano, 25 W", "n": a["n"],
                             "real_time_s": a["t_real_mean_s"], "real_time_min": a["t_real_mean_s"] / 60,
                             "wall_process_s": a["wall_process_mean_s"], "samples_per_s_M": a["samples_per_s_mean_M"],
                             "bases_per_s_k": a["bases_per_s_mean_k"], "E_gross_kJ": a["E_gross_mean_J"] / 1000,
                             "E_net_kJ": a["E_net_mean_J"] / 1000, "P_mean_W": a["P_mean_W"], "J_per_1k_reads": a["J_per_1k_reads"],
                             "median_identity": ac.get("median_identity"), "n_alignments": ac.get("n_alignments"),
                             "time_change_vs_ov_off_patched_pct": pct(a["t_real_mean_s"], base["t_real_mean_s"]),
                             "speedup_vs_ov_off_patched_x": ratio(base["t_real_mean_s"], a["t_real_mean_s"]),
                             "time_change_vs_upstream_pct": pct(a["t_real_mean_s"], up["t_real_mean_s"]),
                             "speedup_vs_upstream_x": ratio(up["t_real_mean_s"], a["t_real_mean_s"]),
                             "flags": flags, "note": "single run, FASTQ written (mode B)"}))
    rows.append(rounded({"stage": "preprint_xavier", "description": "preprint's published result", "commit": "406ab8c",
                         "device": "Jetson AGX Xavier (power mode not stated)", "n": 1,
                         "real_time_s": PREPRINT["real_s"], "real_time_min": PREPRINT["real_s"] / 60,
                         "samples_per_s_M": PREPRINT["samples"] / PREPRINT["real_s"] / 1e6,
                         "median_identity": PREPRINT["identity"],
                         "time_change_vs_upstream_pct": pct(PREPRINT["real_s"], up["t_real_mean_s"]),
                         "flags": "-t 8 -B 500M -K 2000 -c 10000 -C 200",
                         "note": "published value, different device; not a controlled comparison; no energy reported"}))
    write(OUT / "500k-reads" / "500k.csv", rows)

    # ---- upstream-dev-branch
    print("upstream-dev-branch")
    dev = tidy_jsonl(load_jsonl("variants-dev.jsonl"), "variants-dev")
    dagg = aggregate(dev)
    lab = {"ref_upstream": "upstream release (754a74d)", "bdev": "upstream dev branch (c2ca899)",
           "bdev_async": "upstream dev branch, --async=yes", "spec_on": "author's spec (49ac641)"}
    rows = []
    for c in ("dna_fast_1k", "dna_hac_1k", "dna_fast_20k"):
        b = dagg[("ref_upstream", c, "A")]
        for s_ in lab:
            a = dagg[(s_, c, "A")]
            ac = acc.get((s_, c), {})
            rows.append(rounded({"cell": c, "stage": s_, "description": lab[s_], "n": a["n"], "t_real_mean_s": a["t_real_mean_s"],
                                 "t_real_sd_s": a["t_real_sd_s"], "time_change_vs_upstream_pct": pct(a["t_real_mean_s"], b["t_real_mean_s"]),
                                 "speedup_vs_upstream_x": ratio(b["t_real_mean_s"], a["t_real_mean_s"]),
                                 "median_identity": ac.get("median_identity"),
                                 "note": "two interleaved blocks pooled"}))
    write(OUT / "upstream-dev-branch" / "upstream-dev.csv", rows)

    # ---- power-mode
    print("power-mode")
    rows = []
    for f, lab_ in (("clocks-off-20261031T125204.jsonl", "1: jetson_clocks off"), ("clocks-on-20261031T131306.jsonl", "2: jetson_clocks on"),
                    ("clocks-off2-20261031T132545.jsonl", "3: jetson_clocks off again")):
        runs_ = tidy_jsonl(load_jsonl(f), f)
        for (s_, c, m), a in sorted(aggregate(runs_).items()):
            rows.append(rounded({"block": lab_, "cell": c, "stage": "spec", "n": a["n"], "t_real_mean_s": a["t_real_mean_s"],
                                 "t_real_sd_s": a["t_real_sd_s"], "E_gross_mean_J": a["E_gross_mean_J"], "P_mean_W": a["P_mean_W"],
                                 "P_idle_W": a["P_idle_W"], "gpu_mhz_mean": a["gpu_mhz_mean"],
                                 "note": "25 W mode; outside the frozen harness's pre-flight checks"}))
    write(OUT / "power-mode" / "clock-pinning.csv", rows)
    mx = aggregate(tidy_jsonl(load_jsonl("maxn-maxn-20261031T190909.jsonl"), "maxn"))
    rows = []
    for c in ("dna_fast_1k", "dna_hac_1k", "dna_fast_20k"):
        u = mx[("upstream", c, "A")]
        for s_ in ("upstream", "ov_off", "spec"):
            a = mx[(s_, c, "A")]
            camp_ = S(s_, c)
            rows.append(rounded({"cell": c, "stage": s_, "n": a["n"], "t_real_mean_s": a["t_real_mean_s"], "t_real_sd_s": a["t_real_sd_s"],
                                 "time_change_vs_upstream_pct": pct(a["t_real_mean_s"], u["t_real_mean_s"]),
                                 "campaign_25W_time_change_vs_upstream_pct": camp_["time_change_vs_upstream_pct"] if camp_ else None,
                                 "E_gross_mean_J": a["E_gross_mean_J"], "gpu_mhz_mean": a["gpu_mhz_mean"],
                                 "note": "MAXN_SUPER + jetson_clocks on; outside the frozen harness's pre-flight checks"}))
    write(OUT / "power-mode" / "maxn.csv", rows)

    # ---- tuning-sweeps
    print("tuning-sweeps")
    rows = []
    for f in ("csweep-20261102T153435.jsonl", "csweep-20261104T165506.jsonl", "csweep-20261104T170716.jsonl"):
        recs = load_jsonl(f)
        for (s_, c, C_), v in sorted(_group_by_C(tidy_jsonl(recs, f)).items()):
            rows.append(rounded({"stage": s_, "cell": c, "C": C_, "status": "ok", "n": len(v), "t_real_mean_s": mean([x["t_real_s"] for x in v]),
                                 "t_real_sd_s": sd([x["t_real_s"] for x in v]), "peak_ram_mean_gb": mean([x["peak_ram_gb"] for x in v])}))
        for x in recs:
            if x.get("kind") in ("timed", "warmup") and x.get("status") == "failed" and x.get("returncode") == -6:
                rows.append({"stage": x["stage"], "cell": x["cell"], "C": last_flag(x["cmd"], "-C"), "status": "out of memory",
                             "n": 0, "t_real_mean_s": None, "t_real_sd_s": None, "peak_ram_mean_gb": None})
    rows.sort(key=lambda x: (x["cell"], STAGE_ORDER.index(x["stage"]), x["C"]))
    best = defaultdict(lambda: math.inf)
    for x in rows:
        if x["t_real_mean_s"]:
            best[(x["stage"], x["cell"])] = min(best[(x["stage"], x["cell"])], x["t_real_mean_s"])
    for x in rows:
        x["change_vs_C128_pct"] = None
        c128 = next((y["t_real_mean_s"] for y in rows if y["stage"] == x["stage"] and y["cell"] == x["cell"] and y["C"] == 128), None)
        if x["t_real_mean_s"] and c128:
            x["change_vs_C128_pct"] = r(pct(x["t_real_mean_s"], c128), 2)
        x["note"] = "DNA 1k, mode A, desktop session running; other flags as in the campaign"
    write(OUT / "tuning-sweeps" / "batch-width.csv", rows,
          ["stage", "cell", "C", "status", "n", "t_real_mean_s", "t_real_sd_s", "change_vs_C128_pct", "peak_ram_mean_gb", "note"])
    rows = []
    cs = tidy_jsonl(load_jsonl("csweep-20261102T142917.jsonl"), "csweep") + tidy_jsonl(load_jsonl("csweep-20261102T150956.jsonl"), "csweep")
    g = defaultdict(list)
    for x in cs:
        g[(x["cell"], x["mode"], x["c_eff"])].append(x)
    for (c, m, cc), v in sorted(g.items()):
        if c.endswith("1k") and m == "B":
            continue
        ref = mean([x["t_real_s"] for x in g[(c, m, 12288)]])
        ac = acc.get((f"upstream_c{cc}", c), {})
        rows.append(rounded({"cell": c, "mode": m, "c_requested": cc, "c_effective": cc - cc % 6 if cc != 12288 else cc,
                             "n": len(v), "t_real_mean_s": mean([x["t_real_s"] for x in v]), "t_real_sd_s": sd([x["t_real_s"] for x in v]),
                             "change_vs_c12288_pct": pct(mean([x["t_real_s"] for x in v]), ref),
                             "peak_ram_mean_gb": mean([x["peak_ram_gb"] for x in v]), "median_identity": ac.get("median_identity"),
                             "note": "upstream only; 20k is one run with FASTQ written (mode B)" if c.endswith("20k") else "upstream only"}))
    write(OUT / "tuning-sweeps" / "chunk-length.csv", rows)
    probes = [x for x in load_jsonl("climits-20261104T155822.jsonl") if x.get("kind") == "limit_probe"]
    g = defaultdict(list)
    for x in probes:
        g[(x["family"], x["model"])].append(x)
    rows = []
    for (fam, mod), v in g.items():
        fits = [x["C"] for x in v if x["outcome"] == "fits"]
        fails = [x["C"] for x in v if x["outcome"] != "fits" and x["C"] > max(fits or [0])]
        rows.append({"stage": fam, "model": mod, "largest_C_that_fits": max(fits) if fits else None,
                     "smallest_C_that_failed": min(fails) if fails else None,
                     "C_values_probed": " ".join(str(x["C"]) for x in sorted(v, key=lambda y: y["C"])),
                     "note": "DNA 20k reads; 'fits' = still running after 100 s; SUP = HAC build with the SUP model" if mod == "sup"
                     else "DNA 20k reads; 'fits' = still running after 100 s"})
    write(OUT / "tuning-sweeps" / "batch-width-memory-limits.csv", rows)

    # ---- accuracy
    print("accuracy")
    rows = []
    for (s_, c), ac in sorted(acc.items(), key=lambda kv: sort_key({"stage": kv[0][0], "cell": kv[0][1]})):
        u = acc.get(("upstream", c))
        if not u:
            continue
        err_u, err = (1 - u["median_identity"]) * 100, (1 - ac["median_identity"]) * 100
        rows.append(rounded({"stage": s_, "cell": c, "median_identity": ac["median_identity"],
                             "identity_change_vs_upstream_pp": (ac["median_identity"] - u["median_identity"]) * 100,
                             "error_rate_pct": err, "error_rate_relative_change_pct": pct(err, err_u),
                             "n_reads": ac["n_reads"], "n_alignments": ac["n_alignments"], "map_rate": ac["map_rate"],
                             "reference": ac["reference"], "minimap2": "2.24, --secondary=no", "source_file": ac["source_file"],
                             "note": ac["note"]}))
    write(OUT / "accuracy" / "accuracy.csv", rows)
    shutil.copy(RAW / "accuracy" / "minimap2-2.26-recheck.csv", OUT / "accuracy" / "minimap2-2.26-recheck.csv")
    print("  accuracy/minimap2-2.26-recheck.csv  (copied)")

    # ---- energy
    print("energy")
    rows = []
    for c in dna4 + rna4:
        for s_ in ("upstream", "ov_off", "ov_on", "lb_baseline", "lb_best", "spec"):
            a = S(s_, c)
            if not a:
                continue
            rows.append(rounded({k: a.get(k) for k in ("cell", "stage", "n", "t_real_mean_s", "P_mean_W", "P_idle_W", "E_gross_mean_J",
                                                       "E_gross_sd_J", "E_net_mean_J", "E_cpu_gpu_cv_mean_J", "E_soc_mean_J",
                                                       "E_residual_mean_J", "J_per_1k_reads", "J_per_Mbase",
                                                       "energy_change_vs_ov_off_pct", "net_energy_change_vs_ov_off_pct",
                                                       "energy_change_vs_upstream_pct", "net_energy_change_vs_upstream_pct", "note")}))
    write(OUT / "energy" / "energy.csv", rows)

    # ---- cpu-beam-search
    print("cpu-beam-search")
    rows = pair(["dna_fast_1k", "dna_fast_20k", "dna_hac_1k", "dna_hac_20k"], "cb_off", "cb_on",
                extra=lambda b, n: {"cb_off_gpu_load_pct": b["gpu_load_mean_pct"], "cb_on_gpu_load_pct": n["gpu_load_mean_pct"],
                                    "cb_off_cpu_util_pct": b["cpu_util_mean_pct"], "cb_on_cpu_util_pct": n["cpu_util_mean_pct"],
                                    "cb_off_P_mean_W": b["P_mean_W"], "cb_on_P_mean_W": n["P_mean_W"]})
    rows.append({"cell": "dna_hac_20k", "note": "cb_on not measured: the harness stall detector killed every attempt (no progress output)"})
    write(OUT / "cpu-beam-search" / "cpu-beam.csv", rows, list(rows[0].keys()))

    # ---- rna-speculative-decoding
    print("rna-speculative-decoding")
    rows = []
    for f in sorted((RAW / "older-sweeps").glob("explore-rna*.json")):
        d = json.loads(f.read_text())
        ref = d["ref"]
        for x in d["results"]:
            q = re.search(r"repair-threshold ([\d.]+)", x["extra"] or "")
            m = re.search(r"margin-threshold ([\d.]+)", x["extra"] or "")
            rows.append(rounded({"cell": d["cell"], "setting": x["label"], "stage": x["stage"],
                                 "quality_threshold": float(q.group(1)) if q else None, "margin_threshold": float(m.group(1)) if m else None,
                                 "status": x["status"], "real_s": x["real_s"], "accept_rate": x["alpha"], "median_identity": x["identity"],
                                 "time_change_vs_lb_best_pct": pct(x["real_s"], ref["real_s"]) if x["real_s"] else None,
                                 "identity_change_vs_lb_best_pp": (x["identity"] - ref["identity"]) * 100 if x["identity"] else None,
                                 "bases": x["bases"], "note": "1k reads, single runs, FASTQ written; reference = lb_best"}))
    write(OUT / "rna-speculative-decoding" / "rna-threshold-grid.csv", rows)

    # ---- gpu-hangs
    print("gpu-hangs")
    (OUT / "gpu-hangs").mkdir(exist_ok=True)
    for p in sorted((RAW / "traces").iterdir()):
        shutil.copy(p, OUT / "gpu-hangs" / p.name)
        print(f"  gpu-hangs/{p.name}  (copied)")

    # ---- facts for the README
    facts = {"mode_B_vs_A_min_pct": min(mode_cost), "mode_B_vs_A_max_pct": max(mode_cost)}
    print("mode B vs A range: %.2f %% to %.2f %%" % (facts["mode_B_vs_A_min_pct"], facts["mode_B_vs_A_max_pct"]))


def _group_by_C(runs):
    g = defaultdict(list)
    for x in runs:
        g[(x["stage"], x["cell"], x["C_eff"])].append(x)
    return g


if __name__ == "__main__":
    main()
