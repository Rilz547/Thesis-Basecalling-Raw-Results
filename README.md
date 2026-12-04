# thesisB-data-and-diagrams

Data for the UNSW thesis "Optimising Lightweight Nanopore Basecalling Models for Edge Computing Devices" (slorado on a Jetson Orin Nano).

| folder | what |
|---|---|
| `final-results-for-report/` | **Everything the thesis results chapter uses**: one folder per report section with chart-ready CSVs, plus `raw/` (the source data) and a script that rebuilds it. Start with its `README.md`. |
| `archive/` | Older material kept for reference: Thesis B experiments, the full final-campaign working folder, handoff notes and helper scripts. Superseded by `final-results-for-report/`. |

Measurements come from the frozen test harness (stamp `d5704e0ec3e6`) on a Jetson Orin Nano at 25 W, campaign 23 Oct - 4 Nov 2026. The harness, code and design notes live in the `slorado-riley-v2` repository (`docs-riley/`).
