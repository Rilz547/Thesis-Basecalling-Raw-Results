# final-results-for-report

Every number and chart in the thesis results chapter comes from this folder. One folder per report section (letters follow the results outline), each holding small, chart-ready CSVs. Built from `raw/` by `_build/build_final_results.py`; checked against the results draft's tables and the chart handoff's cross-check list (all match).

## Conventions (apply to every file)

- **Mode A only.** All section files use H1 raw speed (`-o /dev/null`). Exception: `D4c-500k` is mode B (FASTQ written), because the 500k runs were only done that way. Mode B differed from mode A by **-0.36 % to +0.83 %** across every stage and test (`D4-combined/output-mode-cost.csv`), so the report states that charts show mode A and that writing the FASTQ changed times by less than 1 %.
- **Headline baseline is `ov_off`** (the author's fork with overlap switched off). `upstream` (the unmodified release, `754a74d`) is end-to-end context only. The `upstream -> ov_off` step (about -17 to -20 % on FAST) is the maintainers' openfish update together with the stream-aware decode restructuring; it is **not credited to the author** (`D1-overlap/upstream-to-ovoff-by-commit.csv`).
- **Time change** `= (new - base) / base x 100`: negative = faster. **Speed-up** `= base / new` (x). Quote both. Changes multiply along a chain; they do not add.
- **Accuracy** is median identity; changes are absolute percentage points (pp) against `upstream`.
- **Energy** is integrated over slorado's timed window. Gross = everything the module drew; net = gross minus idle power x time. CPU and GPU share one rail and cannot be split; the residual (board, DRAM, regulators, storage) is about a third of total.
- Column names carry units: `_s` seconds, `_J` joules, `_kJ` kilojoules, `_W` watts, `_pct` percent, `_pp` percentage points, `_x` ratio, `_M` millions per second, `_k` thousands per second, `_gb` gigabytes.
- `n` is the number of timed runs averaged. 1k tests have n = 5, 20k n = 3, 500k n = 1 (no error bars). Error bars = 1 sd.

## Tests ("cells") and stages

Cells: `dna_fast_1k`, `dna_fast_20k`, `dna_hac_1k`, `dna_hac_20k`, `dna_fast_500k`, `rna_fast_1k`, `rna_fast_20k`, `rna_hac_1k`, `rna_hac_20k`.

| stage | what it is |
|---|---|
| `upstream` | unmodified release `754a74d` (context, not credited) |
| `ov_off` | headline baseline: `7cec6c5`, overlap off |
| `ov_on` | overlap decode on |
| `lb_baseline` | overlap on, padded fixed-width batches |
| `lb_best` | narrow batches + flush threshold (no accuracy cost) |
| `spec` | speculative (draft-and-repair) decoding |
| `cb_off` / `cb_on` | CPU beam search hybrid (dead end) |
| `paper_xavier` | the preprint's commit `406ab8c` and flags (500k only) |
| `ov_off_patched`, `spec_patched`, `spec_patched_paperflags` | 500k builds with the one-line beam-search barrier fix |
| `ov_on_sameblock` | RNA `ov_on` measured beside RNA `ov_off` (used for the RNA overlap step) |

## Section -> files

| section | file | what to chart / use it for |
|---|---|---|
| **all** | `00-all-results/summary.csv` | one row per stage x test x mode: time, throughput, energy, accuracy, change vs `ov_off` and vs `upstream`. Holds both modes; filter `mode = A` |
| | `00-all-results/runs.csv` | every timed run (campaign + RNA `ov_off` block + patched 500k), same columns as the harness's `runs.csv` |
| **D.1 Overlap decode** | `D1-overlap/overlap.csv` | `ov_off` vs `ov_on` per test (DNA + RNA) |
| | `D1-overlap/upstream-to-ovoff-by-commit.csv` | the not-credited `upstream -> ov_off` step split by commit |
| **D.2 Load imbalance** | `D2-load-imbalance/load-imbalance.csv` | `lb_baseline` vs `lb_best` (DNA) |
| | `D2-load-imbalance/streaming-flush-sweep.csv` | streaming case: narrow vs padded batches by flush threshold (-45.5 % at 64, -77.3 % at 4). Older runner, single runs |
| **D.3 Speculative decoding** | `D3-speculative-decode/speculative-decode.csv` | `lb_best` vs `spec`: time, accept rate, draft/repair time, accuracy |
| | `D3-speculative-decode/same-binary-check.csv` | same binary with speculative decode off vs on |
| **D.4 Combined effect** | `D4-combined/stage-chain.csv` | **headline chart**: `upstream` (greyed) -> `ov_off` -> `ov_on` -> `lb_baseline` -> `lb_best` -> `spec`, change vs `ov_off` and `upstream` |
| | `D4-combined/throughput.csv` | samples/s and bases/s per stage |
| | `D4-combined/output-mode-cost.csv` | mode B vs mode A, for the report note |
| **D.4c 500k reads** | `D4c-500k/500k.csv` | time, throughput, energy, accuracy; includes the preprint's Xavier figure (not a controlled comparison; Xavier power mode still to confirm) |
| **D.4d Upstream's dev branch** | `D4d-upstream-dev/upstream-dev.csv` | upstream vs its own `dev` branch vs `spec` |
| **D.4e Power mode** | `D4e-power-mode/clock-pinning.csv`, `maxn.csv` | `jetson_clocks` on/off and MAXN_SUPER sensitivity (outside the frozen harness's pre-flight) |
| **D.4f Tuning sweeps** | `D4f-tuning-sweeps/batch-width.csv` | `-C` sweep incl. out-of-memory points |
| | `D4f-tuning-sweeps/chunk-length.csv` | `-c` sweep with accuracy (upstream only) |
| | `D4f-tuning-sweeps/batch-width-memory-limits.csv` | largest `-C` that fits per stage and model |
| **D.5 Accuracy** | `D5-accuracy/accuracy.csv` | median identity for every stage and test, incl. variants; error rate and relative change |
| | `D5-accuracy/minimap2-2.26-recheck.csv` | recheck with a newer minimap2 (no change that matters) |
| **D.6 Power and energy** | `D6-energy/energy.csv` | gross, net, mean power, per rail, J per 1k reads, J per Mbase; change vs `ov_off` and `upstream` |
| **E.1 CPU beam (dead end)** | `E1-cpu-beam/cpu-beam.csv` | time, energy, GPU load, CPU use; HAC 20k not measured |
| **E.4 RNA speculative decoding** | `E4-rna-speculative/rna-threshold-grid.csv` | threshold settings tried on RNA 1k (none both faster and accurate) |
| **E.5 GPU hangs** | `E5-gpu-hangs/trace_*.csv` | power traces: normal run, hung run, 500k hangs vs patched (`traces_metadata.json` describes each) |

## Things to state in captions

- RNA `ov_off` was measured after the campaign in its own block; RNA `lb_best` and `spec` are campaign values, so RNA changes against `ov_off` cross two blocks.
- `ov_on` DNA FAST 20k has n = 2 after the pre-set 3 % outlier rule; a replicate block gave 176.5 s (n = 3).
- RNA FAST `spec` loses about 4.2 pp of accuracy, so the RNA energy figures using `spec` need that note (the RNA headline may move to `lb_best`).
- The campaign's own `spec` binary hung at 500k; the 500k `spec` rows are the patched build.

## raw/

The source files everything above is built from (about 4 MB), so every number can be traced and rebuilt:

- `raw/campaign/`: the harness's `runs.csv` (outliers already removed), `runs.jsonl` (all records), `summary-by-cell.csv`, `excluded-runs.json`, `tables-with-accuracy.md`, `validation-rerun.jsonl`
- `raw/accuracy/`: per-stage accuracy CSVs (DNA from the PC, RNA from the Jetson) and the minimap2 2.26 recheck
- `raw/variants/`: the post-campaign blocks (RNA `ov_off`, patched 500k, commit split, same-binary pairing, upstream `dev`, clocks, MAXN, sweeps, memory limits, replicate)
- `raw/older-sweeps/`: the streaming flush sweep and the RNA threshold grid
- `raw/traces/`, `raw/console/`: extracted power traces; the two 500k speculative console logs

To rebuild: `python3 final-results-for-report/_build/build_final_results.py`
