# Results

Chart-ready CSVs for my results chapter, one folder per topic. Built from `../raw/` by `../build/build_results.py`. Source data and how to trace a number back to a run are in `../raw/README.md`.

## Conventions (apply to every file)

- **Mode A only.** All section files use H1 raw speed (`-o /dev/null`). Exception: `500k-reads` is mode B (FASTQ written), because the 500k runs were only done that way. Mode B differed from mode A by **-0.36 % to +0.83 %** across every stage and test (`combined-effect/output-mode-cost.csv`), so the report states that charts show mode A and that writing the FASTQ changed times by less than 1 %.
- **Headline baseline is `ov_off`** (Slorados fork with overlap switched off). `upstream` (the unmodified release, `754a74d`) is end-to-end context only. The `upstream -> ov_off` step (about -17 to -20 % on FAST) is the maintainers' openfish update together with the stream-aware decode restructuring; it is **not credited to the author** (`overlap-decode/upstream-to-ovoff-by-commit.csv`).
- **Time change** `= (new - base) / base x 100`: negative = faster. **Speed-up** `= base / new` (x). Quote both. Changes multiply along a chain; they do not add.
- **Accuracy** is median identity; changes are absolute percentage points (pp) against `upstream`.
- **Energy** is integrated over slorado's timed window. Gross = everything the module drew; net = gross minus idle power x time. CPU and GPU share one rail and cannot be split; the residual (board, DRAM, regulators, storage) is about a third of total.
- Column names carry units: `_s` seconds, `_J` joules, `_kJ` kilojoules, `_W` watts, `_pct` percent, `_pp` percentage points, `_x` ratio, `_M` millions per second, `_k` thousands per second, `_gb` gigabytes.
- `n` is the number of timed runs averaged. 1k tests have n = 5, 20k n = 3, 500k n = 1 (no error bars). Error bars = 1 sd.

## Tests ("cells") and stages

Cells: `dna_fast_1k`, `dna_fast_20k`, `dna_hac_1k`, `dna_hac_20k`, `dna_fast_500k`, `rna_fast_1k`, `rna_fast_20k`, `rna_hac_1k`, `rna_hac_20k`.

| stage                                                       | what it is                                                               |
| ----------------------------------------------------------- | ------------------------------------------------------------------------ |
| `upstream`                                                  | unmodified release `754a74d` (context, not credited)                     |
| `ov_off`                                                    | headline baseline: `7cec6c5`, overlap off                                |
| `ov_on`                                                     | overlap decode on                                                        |
| `lb_baseline`                                               | overlap on, padded fixed-width batches                                   |
| `lb_best`                                                   | narrow batches + flush threshold (no accuracy cost)                      |
| `spec`                                                      | speculative (draft-and-repair) decoding                                  |
| `cb_off` / `cb_on`                                          | CPU beam search hybrid (dead end)                                        |
| `paper_xavier`                                              | the preprint's commit `406ab8c` and flags (500k only)                    |
| `ov_off_patched`, `spec_patched`, `spec_patched_paperflags` | 500k builds with the one-line beam-search barrier fix                    |
| `ov_on_sameblock`                                           | RNA `ov_on` measured beside RNA `ov_off` (used for the RNA overlap step) |

## Folders and files

| topic                          | file                                                  | what to chart / use it for                                                                                                                                                    |
| ------------------------------ | ----------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **All results**                | `all-results/summary.csv`                             | one row per stage x test x mode: time, throughput, energy, accuracy, change vs `ov_off` and vs `upstream`. Holds both modes; filter `mode = A`                                |
|                                | `all-results/runs.csv`                                | every timed run (campaign + RNA `ov_off` block + patched 500k), same columns as the harness's `runs.csv`                                                                      |
| **Overlap decode**             | `overlap-decode/overlap.csv`                          | `ov_off` vs `ov_on` per test (DNA + RNA)                                                                                                                                      |
|                                | `overlap-decode/upstream-to-ovoff-by-commit.csv`      | the not-credited `upstream -> ov_off` step split by commit                                                                                                                    |
|                                | `overlap-decode/plot_overlap.py`                      | matplotlib script for the overlap charts; reads the two CSVs next to it and writes PNG and SVG into a `charts/` folder                                                        |
| **Load balancing**             | `load-balancing/load-imbalance.csv`                   | `lb_baseline` vs `lb_best` (DNA)                                                                                                                                              |
|                                | `load-balancing/streaming-flush-sweep.csv`            | streaming case: narrow vs padded batches by flush threshold (-45.5 % at 64, -77.3 % at 4). Older runner, single runs                                                          |
| **Speculative decoding**       | `speculative-decoding/speculative-decode.csv`         | `lb_best` vs `spec`: time, accept rate, draft/repair time, accuracy                                                                                                           |
|                                | `speculative-decoding/same-binary-check.csv`          | same binary with speculative decode off vs on                                                                                                                                 |
| **Combined effect**            | `combined-effect/stage-chain.csv`                     | **headline chart**: `upstream` (greyed) -> `ov_off` -> `ov_on` -> `lb_baseline` -> `lb_best` -> `spec`, change vs `ov_off` and `upstream`                                     |
|                                | `combined-effect/throughput.csv`                      | samples/s and bases/s per stage                                                                                                                                               |
|                                | `combined-effect/output-mode-cost.csv`                | mode B vs mode A, for the report note                                                                                                                                         |
| **500k reads**                 | `500k-reads/500k.csv`                                 | time, throughput, energy, accuracy; includes the preprint's Xavier figure (not a controlled comparison; the Xavier's power mode is not confirmed and the thesis assumes MAXN) |
| **Upstream's dev branch**      | `upstream-dev-branch/upstream-dev.csv`                | upstream vs its own `dev` branch vs `spec`                                                                                                                                    |
| **Power mode**                 | `power-mode/clock-pinning.csv`, `power-mode/maxn.csv` | `jetson_clocks` on/off and MAXN_SUPER sensitivity (outside the frozen harness's pre-flight)                                                                                   |
| **Tuning sweeps**              | `tuning-sweeps/batch-width.csv`                       | `-C` sweep incl. out-of-memory points                                                                                                                                         |
|                                | `tuning-sweeps/chunk-length.csv`                      | `-c` sweep with accuracy (upstream only)                                                                                                                                      |
|                                | `tuning-sweeps/batch-width-memory-limits.csv`         | largest `-C` that fits per stage and model                                                                                                                                    |
| **Accuracy**                   | `accuracy/accuracy.csv`                               | median identity for every stage and test, incl. variants; error rate and relative change                                                                                      |
|                                | `accuracy/exactness.csv`                              | read-by-read comparison of each stage's FASTQ with `upstream`'s (mode B output): reads with identical sequence, and with identical sequence and quality                       |
|                                | `accuracy/minimap2-2.26-recheck.csv`                  | recheck with a newer minimap2 (no change that matters)                                                                                                                        |
| **Power and energy**           | `energy/energy.csv`                                   | gross, net, mean power, per rail, J per 1k reads, J per Mbase; change vs `ov_off` and `upstream`                                                                              |
| **CPU beam search (dead end)** | `cpu-beam-search/cpu-beam.csv`                        | time, energy, GPU load, CPU use; HAC 20k not measured                                                                                                                         |
| **RNA speculative decoding**   | `rna-speculative-decoding/rna-threshold-grid.csv`     | threshold settings tried on RNA 1k (none both faster and accurate)                                                                                                            |
| **GPU hangs**                  | `gpu-hangs/trace_*.csv`                               | power traces: normal run, hung run, 500k hangs vs patched (`traces_metadata.json` describes each)                                                                             |
| **Discussion figures**         | `discussion-figures/discussion_figure_data.csv`       | the numbers behind the Discussion's two charts: decode share vs time saved, and idle vs above-idle energy                                                                     |

### What `build_results.py` writes

Everything above except `accuracy/exactness.csv`, `discussion-figures/discussion_figure_data.csv` and `overlap-decode/plot_overlap.py`, which are kept as they are. `exactness.csv` comes from `compare_reads.py` run on the mode B FASTQs, which are not in this repo.

Rebuild: `python3 build/build_results.py` from the repo root. Re-running should leave every built CSV unchanged.

## Things to state in captions

- RNA `ov_off` was measured after the campaign in its own block. RNA `lb_best` and `spec` are campaign values, so RNA changes against `ov_off` cross two blocks.
- `ov_on` DNA FAST 20k has n = 2 after the pre-set 3 % outlier rule. a replicate block gave 176.5 s (n = 3).
- RNA FAST `spec` loses about 4.2 pp of accuracy, so the RNA energy figures using `spec` need that note (the RNA headline may move to `lb_best`).
- The campaign's own `spec` binary hung at 500k, the 500k `spec` rows are the patched build.
