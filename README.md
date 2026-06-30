# Fragmentation_paper_acp

Code repository for the publication:

**"Investigating ice microphysical processes in the dendritic growth zone by combining Monte-Carlo Lagrangian particle modelling with multi-frequency polarimetric radar observations"**

This repository contains the code used to process the observational data, run the McSnow/McRadar simulations, and generate all figures for the publication.

## Contents

- **`observations_processing/`** — Processing of the observational data, including Ze validation against Parsivel measurements and calculation of 5-minute averages used for the statistical analysis.
- **`run_McSnow/`** — Scripts to run the McSnow Lagrangian particle model. See [run_McSnow/README.md](run_McSnow/README.md) for usage.
- **`run_McRadar/`** — Scripts to run McRadar on the McSnow output.
- **`Figure1/` – `Figure7/`, `FigureB1/`, `FigureC1/`** — Scripts and outputs used to generate the figures of the paper (including supplementary figures B1 and C1).
- **`plotRoutines.py`** — Shared plotting utilities used across the figure scripts.
