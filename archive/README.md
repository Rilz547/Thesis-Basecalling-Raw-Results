# archive

Older material, kept for reference only. Nothing in the thesis results chapter should be taken from here: use `../final-results-for-report/`.

| folder | what | status |
|---|---|---|
| `thesisB/` | Thesis B experiments (June - August 2026): `baseline-results`, `baseline_results_v2`, `overlapping`, `load-imbalance`, `cpu-beam-search`, `spec-decode`, `cascade`, `power-runs`, plus the accuracy diagram | Superseded by the final campaign. Older harnesses, mostly single runs. The `pre_overlap` baseline in `power-runs` is invalid. The cascade was dropped |
| `final-campaign/` | The full working folder from the final campaign: Jetson run data, accuracy CSVs (incl. backups and the pre-freeze runs) | The parts the report needs are copied into `../final-results-for-report/raw/` |
| `handoff-notes/` | Agent handoff notes and campaign planning docs from Thesis B and C | Historical |
| `scripts/` | PC helper scripts (accuracy mapping with minimap2, power plotting, Nsight) | Written to run from the repo root; paths may need adjusting from here |

Large files are kept on disk but not in git (power-console archives, power traces, console logs, FASTQs).
