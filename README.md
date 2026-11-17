# Replication and extension of Feigenbaum and Gross (2024), Table 4(A)

Paper: `final-paper/zhang_ps530_replication_paper.pdf`

## Reproduce Sections 6–10

1. Install R with `data.table`, `fixest` (0.11.2) and `ggplot2`.
2. From the project root run:

   ```
   Rscript zhang_ps530_analysis.R
   ```

   Outputs go to `extension-output/`. With the saved `.csv` files in
   `extension-output/`, the script takes a few minutes; delete them to
   rerun all 1,000-draw reassignments (about 45 minutes on two cores).

## Data

`replication-run/Data/Linked Data/Linked Women.csv` comes from the authors'
public replication package: https://doi.org/10.7910/DVN/SM89VW (CC0 1.0).
