# raw

The source data `results/` is built from (`build/build_results.py` reads only this folder), plus the power trace and console log of every run.

| folder | what |
|---|---|
| `campaign/` | The harness's output for the final campaign: `runs.csv` (outliers already removed), `runs.jsonl` (all records), `summary-by-cell.csv`, `excluded-runs.json` (runs removed by the 3 % outlier rule, with the reason), `tables-with-accuracy.md`, `validation-rerun.jsonl` |
| `accuracy/` | minimap2 accuracy CSVs, one per stage: `dna/` (run on the PC), `rna/` (run on the Jetson), `minimap2-2.26-recheck.csv`, and `dorado/` (Dorado's DNA output; not used by the build script) |
| `variants/` | The blocks run after the campaign, one JSONL per block: RNA `ov_off`, patched 500k builds (`variants-fix500k*`), commit split and same-binary pairing, upstream dev, clocks (`clocks-*`), MAXN, batch-width and chunk-length sweeps (`csweep-*`, `climits-*`), the `ov_on` DNA FAST 20k replicate, Dorado (`variants-dorado`), and `variants-traces`: `ov_off`, `ov_on`, `lb_best` and `spec` re-run on DNA FAST 20k and DNA HAC 1k on 4 Dec 2026 |
| `older-sweeps/` | The streaming flush sweep (`flush-sweep-timings-with-output.csv`) and the RNA speculative-decoding threshold grid (`explore-rna*.json`) |
| `spec-logs/` | Per-chunk speculative-decoding logs for the eight 1k and 20k cells (one `.tsv` and one `.log` per cell), plus `summary.txt` and `walltimes.tsv`. Not read by the build script |
| `traces/` | The eight power traces behind `results/gpu-hangs/`, and `traces_metadata.json` |
| `power/` | The power trace of every run, including the idle and canary records, as `.csv.gz` |
| `console/` | The console log of every run (includes the two 500k speculative-decoding logs the build script reads) |

## Tracing a run

Each run in `campaign/runs.jsonl` and `variants/*.jsonl` has a `run_id`. Its power trace is `power/<run_id>.csv.gz` and its console log is `console/<run_id>.log`. The `power_trace` and `console` fields inside the records still hold the Jetson path (`docs-riley/bench-runs/...`); only the folder differs. The one change to file names: `:` is replaced by `_`, because Windows cannot check out file names with a colon. For example `canary__bundle:after__1793070264591.csv.gz` is here `canary__bundle_after__1793070264591.csv.gz`.
