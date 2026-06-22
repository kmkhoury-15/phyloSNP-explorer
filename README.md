[README.md](https://github.com/user-attachments/files/29192347/README.md)
# Phylogenetic Tree Dashboard

A production-ready **R Shiny dashboard** for exploring pathogen phylogenetic trees, sample metadata, and pairwise SNP distance matrices. The app supports both raw Newick trees and TreeTime/Auspice JSON trees, allowing users to filter samples by county and collection date, inspect metadata, and interactively select SNP-distance matrix cells to highlight related samples on the tree.

> **Note:** This dashboard is designed for local or controlled-environment genomic surveillance workflows. If your data contain protected health information, sensitive facility information, or non-public surveillance records, do not deploy this application publicly without proper access controls and data de-identification.

## Screenshot

The preview below is a representative visual mockup based on the current app layout. The exact tree, heatmap, and values will depend on your local input files.

![Dashboard preview](assets/dashboard_preview.png)

## Features

- Toggle between:
  - **Newick tree** (`.nwk` / `.newick`) using substitution branch lengths
  - **TreeTime / Auspice JSON tree** using a calendar-date x-axis
- Filter visible samples by:
  - County
  - Collection date range
- Customize tree display:
  - Tip color grouping
  - Optional metadata appended to tip labels
  - Tip label size
  - Axis text size
  - Legend size
  - Base font size
  - Plain, bold, italic, or bold-italic tip labels
- Explore a pairwise SNP distance matrix:
  - Supports CSV, TSV, or TXT matrix files
  - Uses sample IDs as row names and column names
  - Interactive Plotly heatmap
  - Click cells to select samples
  - Highlight selected samples on the tree
  - Display pairwise SNP distances and relatedness categories
- View a searchable/filterable sample metadata table using `DT`
- Includes an ADHS-style dashboard layout with custom theming

## Dashboard Tabs

### Tree View
Displays the selected phylogenetic tree after applying county, date, and optional SNP-selection filters. Summary value boxes show:

- Visible tree tips
- Filtered metadata sample count
- Number of counties represented
- Date span of filtered samples

### SNP Matrix
Displays a pairwise SNP distance heatmap. Clicking a matrix cell selects the two corresponding sample IDs and filters/highlights them in the tree view.

### Sample Table
Displays the filtered metadata table with sortable, searchable columns.

### About
Provides an in-app description of the dashboard, supported tree types, SNP matrix behavior, and configured input files.

## Input Files

The app expects the following files to be available in the same working directory as the Shiny app unless you change the paths in the configuration block.

| File type | Default file name | Purpose |
|---|---:|---|
| Newick tree | `pruned_asphl_az.nwk` | Raw phylogenetic tree; tip labels should match sample IDs |
| TreeTime/Auspice JSON | `auspice_tree.json` | Time-scaled tree with numeric dates |
| Metadata CSV | `merged_matching_submitter_ids_19MAY2026.csv` | Sample-level metadata used for filtering and tree annotation |
| SNP matrix | `snp_dist_matrix.tsv` | Square pairwise SNP distance matrix |

## Metadata Requirements

The current app configuration maps these metadata columns:

| App field | Config variable | Current expected column |
|---|---|---|
| Sample ID | `COL_SAMPLE_ID` | `SUBMITTER_ID` |
| Collection/event date | `COL_DATE` | `DATE_EVENT` |
| County | `COL_COUNTY` | `COUNTING_COUNTY` |

If your metadata file uses different column names, update the configuration block near the top of `app.R`:

```r
COL_SAMPLE_ID <- "SUBMITTER_ID"
COL_DATE      <- "DATE_EVENT"
COL_COUNTY    <- "COUNTING_COUNTY"
```

You can also set these values to `NULL` and allow the app to attempt automatic column detection:

```r
COL_SAMPLE_ID <- NULL
COL_DATE      <- NULL
COL_COUNTY    <- NULL
```

## SNP Matrix Format

The SNP matrix should be a square CSV or TSV file where:

- The first column contains row sample IDs
- The column headers contain matching sample IDs
- Matrix values are numeric pairwise SNP distances
- Row and column sample IDs should match tree tip labels and metadata sample IDs as closely as possible

Example TSV format:

```text
sample_id	SAMPLE_001	SAMPLE_002	SAMPLE_003
SAMPLE_001	0	3	42
SAMPLE_002	3	0	39
SAMPLE_003	42	39	0
```

## Installation

Install R, then install the required packages:

```r
install.packages(c(
  "shiny",
  "shinydashboard",
  "shinyWidgets",
  "ape",
  "ggplot2",
  "dplyr",
  "jsonlite",
  "lubridate",
  "DT",
  "viridis",
  "scales",
  "tidyr",
  "plotly"
))
```

## Run Locally

Clone the repository or download the app files, then place the required data files in the project directory.

Recommended project structure:

```text
phylogenetic-tree-dashboard/
├── app.R
├── README.md
├── assets/
│   └── dashboard_preview.png
├── pruned_asphl_az.nwk
├── auspice_tree.json
├── merged_matching_submitter_ids_19MAY2026.csv
└── snp_dist_matrix.tsv
```

Run the app from R:

```r
shiny::runApp(".")
```

Or from the terminal:

```bash
Rscript -e "shiny::runApp('.', host = '127.0.0.1', port = 3838)"
```

Then open the local Shiny URL printed in the console.

## Configuration

Update the file paths in the configuration block if your files have different names or locations:

```r
NWK_FILE  <- "pruned_asphl_az.nwk"
JSON_FILE <- "auspice_tree.json"
META_FILE <- "merged_matching_submitter_ids_19MAY2026.csv"
SNP_FILE  <- "snp_dist_matrix.tsv"
```

If you prefer to upload the SNP matrix through the sidebar instead of preloading one, set:

```r
SNP_FILE <- NULL
```

## How SNP Selection Works

1. Open the **SNP Matrix** tab.
2. Click a heatmap cell.
3. The row and column sample IDs from that cell are selected.
4. Selected samples are highlighted in the SNP matrix and tree.
5. The tree is pruned to selected samples when SNP selection is active.
6. Use **Clear SNP Selection** or double-click the heatmap to reset the selection.

The app also displays pairwise SNP distances for selected samples and assigns a simple relatedness label:

| SNP distance | Label |
|---:|---|
| `0` | Identical |
| `1–3` | Highly related |
| `4–10` | Moderately related |
| `>10` | Distant |

These labels are intended as convenient visual cues. Adjust interpretation based on the organism, outbreak context, reference selection, recombination masking, and your public health genomic surveillance thresholds.

## Troubleshooting

### Tree file could not be loaded
Check that `NWK_FILE` and `JSON_FILE` point to existing files. The app expects a readable Newick file and/or Auspice v2-style JSON file.

### No samples match the current filters
This usually means one of the following:

- County or date filters are too restrictive
- Metadata sample IDs do not match tree tip labels
- SNP-selected samples do not overlap with the filtered tree tips

### Metadata column detection failed
Update the `COL_SAMPLE_ID`, `COL_DATE`, and `COL_COUNTY` values in the configuration block.

### SNP matrix loaded, but samples do not highlight on the tree
Confirm that SNP matrix row/column IDs match the metadata sample IDs and tree tip labels exactly. Watch for hidden spaces, suffixes, alternate submitter IDs, or inconsistent capitalization.

### Dates are missing or not filtering correctly
Confirm that the metadata date column can be parsed by `lubridate::as_date()`. ISO format (`YYYY-MM-DD`) is recommended.

## Deployment Notes

This app can be deployed to a Shiny Server, Posit Connect, or shinyapps.io if data privacy rules allow it. For public health surveillance workflows, a private/internal deployment is strongly recommended.

Optional shinyapps.io deployment package:

```r
install.packages("rsconnect")
rsconnect::deployApp()
```

## Recommended Repository Description

**Interactive R Shiny dashboard for visualizing phylogenetic trees, sample metadata, and pairwise SNP distance matrices for genomic surveillance workflows.**

## License

Add a license that matches your intended use. For public repositories, common options include MIT, Apache 2.0, or GPL-3.0. For internal public health workflows, confirm agency or organizational requirements before publishing.
