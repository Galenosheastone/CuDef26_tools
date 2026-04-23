# Figure Code Guide For This Project

This is the quick map for the figure-making code in this folder.

## Main figure script

The figure code lives in:

- `make_pi_pca_figures.R`

This script reads the merged metabolomics + metadata table, runs the PCA without glucose and mannose, and writes the main PNG figures back into this folder.

## Run it

From this project folder:

```bash
Rscript make_pi_pca_figures.R
```

That default run excludes `Glucose` and `Mannose` from the PCA.

If you want to keep them in:

```bash
Rscript make_pi_pca_figures.R --include-glucose-mannose
```

You can also make the exclusion explicit:

```bash
Rscript make_pi_pca_figures.R --exclude-glucose-mannose
```

Optional: give it a different input file or output folder.

```bash
Rscript make_pi_pca_figures.R path/to/input.csv path/to/output_folder
```

You can combine that with the flag:

```bash
Rscript make_pi_pca_figures.R path/to/input.csv path/to/output_folder --include-glucose-mannose
```

## Input file used by the script

Default input:

- `CuDef2026_analysis_gos_4_16_26_merged_metadata.csv`

## Figure map

The script is already split into numbered sections, so you can jump straight to the part you want.

### Section 1

Chooses the metabolite columns for the PCA.

- default behavior: remove `Glucose` and `Mannose`
- optional behavior: keep them if the script is run with `--include-glucose-mannose`

### Section 2

Contains the helper plotting functions:

- `make_boxplot_panel()`
- `make_scatter_panel()`
- `make_continuous_pca_plot()`
- `annotation_bar()`
- `draw_heatmap_legend()`
- `draw_annotation_legend()`

### Section 3

Builds the PCA object and creates the metadata labels used later in the figures:

- `PC1`
- `PC2`
- `ctpclass_label`
- `inpt_label`
- `cudef_label`
- `pc1_mode`

### Section 4

Writes:

- `PI_Figure1_PCA_by_ctpclass.png`

This is the PCA plot colored by CTP class and shaped by inpatient status.

If you run with `--include-glucose-mannose`, the output becomes:

- `PI_Figure1_PCA_all_metabolites_by_ctpclass.png`

### Section 5

Writes the continuous-color PCA overlays:

- `PCA_no_glucose_mannose_by_Cp_activity.png`
- `PCA_no_glucose_mannose_by_zn.png`
- `PCA_no_glucose_mannose_by_Fe.png`

These all use the same helper function: `make_continuous_pca_plot()`.

If you run with `--include-glucose-mannose`, those become:

- `PCA_all_metabolites_by_Cp_activity.png`
- `PCA_all_metabolites_by_zn.png`
- `PCA_all_metabolites_by_Fe.png`

### Section 6

Writes:

- `PI_Figure2_PC1_by_metadata_groups.png`

This is the 3-panel boxplot figure for:

- CTP class
- inpatient status
- CuDef status

If you run with `--include-glucose-mannose`, the output becomes:

- `PI_Figure2_PC1_by_metadata_groups_all_metabolites.png`

### Section 7

Writes:

- `PI_Figure3_PC1_vs_continuous_metadata.png`

This is the 3-panel scatterplot figure for:

- Cp activity
- Zn
- Fe

If you run with `--include-glucose-mannose`, the output becomes:

- `PI_Figure3_PC1_vs_continuous_metadata_all_metabolites.png`

### Section 8

Writes:

- `PI_Figure4_top_PC1_metabolite_heatmap.png`

This section ranks metabolites by absolute PC1 loading, keeps the top 15, z-scores them row-wise, and draws the heatmap plus the annotation bars.

If you run with `--include-glucose-mannose`, the output becomes:

- `PI_Figure4_top_PC1_metabolite_heatmap_all_metabolites.png`

### Section 9

Prints the output file paths after the script finishes.

## What is not a figure script

- `insert_slide_index.py` edits the PowerPoint deck structure. It does not generate the PNG figures.

## Important note about older PNGs already in this folder

These files exist in the folder, but I did not find a matching source script for them in this repo:

- `PCA_all_metabs.png`
- `PCA_no_glucose_mannose.png`
- `PCA_no_glucose_mannose_by_ctpclass.png`
- `PCA_no_glucose_mannose_by_inpt.png`

So for a clean handoff:

- the reproducible figure script in this repo is `make_pi_pca_figures.R`
- the four PNG files above look like older exploratory exports
- if you need those recreated exactly, you would need the original script or notebook that produced them

## Easiest way to edit a figure later

1. Open `make_pi_pca_figures.R`.
2. Go to the section that writes the figure you care about.
3. Change the title, colors, point style, or output filename.
4. Re-run `Rscript make_pi_pca_figures.R`, optionally adding `--include-glucose-mannose`.

That is the whole figure pipeline stored in this project folder.
