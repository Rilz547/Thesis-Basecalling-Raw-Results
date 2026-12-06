# Basecalling Raw Results

Raw measurements and chart-ready results for my thesis "Optimising Lightweight Nanopore Basecalling Models for Edge Computing Devices" (slorado on a Jetson Orin Nano).

| folder                 | what                                                                                                                                                                                                                                                                  |
| ---------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| [`results/`](results/) | CSVs w. one folder per topic: overlap decode, load balancing, speculative decoding, combined effect, 500k reads, accuracy, energy and so on. Start with [`results/README.md`](results/README.md) for the conventions (baseline, modes, units) and a file-by-file map. |
| [`raw/`](raw/)         | The source data `results/` is built from: the test harness's run records, accuracy CSVs, the runs done after the campaign, and the power trace and console log of every run. See [`raw/README.md`](raw/README.md).                                                    |
| [`build/`](build/)     | `build_results.py` rebuilds `results/` from `raw/` (Python standard library only).                                                                                                                                                                                    |

## Rebuild the results if you loose them

```
python3 build/build_results.py
```

This rewrites the built CSVs in `results/` from `raw/`. Re-running leaves them unchanged.
