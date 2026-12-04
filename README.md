# Thesis Basecalling Raw Results

Raw measurements and chart-ready results for the UNSW thesis "Optimising Lightweight Nanopore Basecalling Models for Edge Computing Devices" (slorado on a Jetson Orin Nano). Formerly `thesisB-data-and-diagrams`.

| folder | what |
|---|---|
| [`results/`](results/) | Chart-ready CSVs, one folder per topic: overlap decode, load balancing, speculative decoding, combined effect, 500k reads, accuracy, energy and so on. Start with [`results/README.md`](results/README.md) for the conventions (baseline, modes, units) and a file-by-file map. |
| [`raw/`](raw/) | The source data `results/` is built from: the test harness's run records, accuracy CSVs, the runs done after the campaign, and the power trace and console log of every run. See [`raw/README.md`](raw/README.md). |
| [`build/`](build/) | `build_results.py` rebuilds `results/` from `raw/` (Python standard library only). |

## How the numbers were measured

Measurements come from the frozen test harness (stamp `d5704e0ec3e6`) on a Jetson Orin Nano at 25 W, campaign 23 Oct - 4 Nov 2026. The harness, code and design notes live in the `slorado-riley-v2` repository (`docs-riley/`), not here.

## Rebuild the results

```
python3 build/build_results.py
```

This rewrites the built CSVs in `results/` from `raw/`. Re-running leaves them unchanged.

## Not in this repo

- The basecalled FASTQs (about 12 GB) and the minimap2 genome index.
- The test harness itself.
- Earlier material from before this layout: the Thesis B experiments, the full campaign working folder, handoff notes and helper scripts. They are in git history; the tag `pre-restructure` marks the last commit that still has them.
