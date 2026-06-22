# ============================================================
#  Phylogenetic Tree Dashboard — Shiny App
#  Toggles between .nwk (raw) and .json (TreeTime-scaled) trees
#  Filters by county (dropdown) and collection date (range)
#  SNP Matrix: pairwise distance heatmap with click-to-filter
#  Plotting: ape + ggplot2 + plotly
# ============================================================
#
#  REQUIRED PACKAGES — install once if needed:
#    install.packages(c("shiny","shinydashboard","shinyWidgets",
#                       "ape","ggplot2","dplyr","jsonlite",
#                       "lubridate","DT","viridis","scales","tidyr","plotly"))
#
#  FILE ASSUMPTIONS:
#    Newick file  : any .nwk / .newick  (tip labels == sample IDs)
#    TreeTime JSON: Auspice v2 output from neher/treetime
#    Metadata CSV : columns -> sample_id | date | county
#    SNP Matrix   : square CSV/TSV with sample IDs as row names AND col names
#                   (first column = row ID, remaining cols = pairwise distances)
#
#  USAGE:
#    1. Set the three file paths in the CONFIG block below.
#    2. Run:  shiny::runApp("app.R")
# ============================================================

# ── 0. Libraries ─────────────────────────────────────────────
suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(shinyWidgets)
  library(ape)
  library(ggplot2)
  library(dplyr)
  library(jsonlite)
  library(lubridate)
  library(DT)
  library(viridis)
  library(scales)
  library(tidyr)
  library(plotly)
})

# ── 1. CONFIG ─────────────────────────────────────────────────
NWK_FILE      <- "pruned_asphl_az.nwk"
JSON_FILE     <- "auspice_tree.json"
META_FILE     <- "merged_matching_submitter_ids_19MAY2026.csv"
SNP_FILE      <- "snp_dist_matrix.tsv"   # e.g. "pairwise_snp_matrix.csv" — set to NULL to use sidebar upload only

# Flexible column-name mapping (lowercase, trimmed headers are matched)
# Set to NULL to attempt auto-detection
COL_SAMPLE_ID <- "SUBMITTER_ID"
COL_DATE      <- "DATE_EVENT"
COL_COUNTY    <- "COUNTING_COUNTY"

# ── 2. Helpers ────────────────────────────────────────────────

`%||%` <- function(a, b) if (!is.null(a)) a else b

detect_col <- function(df, candidates) {
  hits <- candidates[tolower(candidates) %in% tolower(names(df))]
  if (length(hits) == 0) return(NULL)
  names(df)[tolower(names(df)) == tolower(hits[1])]
}

load_metadata <- function(path) {
  meta <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  names(meta) <- trimws(names(meta))
  id_col  <- COL_SAMPLE_ID %||% detect_col(meta, c("sample_id","sampleid","strain",
                                                     "accession","name","taxon","id",
                                                     "sequence_name","seqname"))
  dt_col  <- COL_DATE      %||% detect_col(meta, c("date","collection_date","sample_date",
                                                     "collection","date_collected"))
  cnt_col <- COL_COUNTY    %||% detect_col(meta, c("county","location","admin2","region",
                                                     "state","jurisdiction","geo_loc"))
  if (is.null(id_col))  stop("Cannot detect sample-ID column in metadata CSV.")
  if (is.null(dt_col))  stop("Cannot detect date column in metadata CSV.")
  if (is.null(cnt_col)) stop("Cannot detect county column in metadata CSV.")
  meta |>
    rename(sample_id = all_of(id_col),
           date      = all_of(dt_col),
           county    = all_of(cnt_col)) |>
    mutate(date      = suppressWarnings(as_date(date)),
           county    = trimws(county),
           sample_id = trimws(sample_id)) |>
    filter(!is.na(sample_id), sample_id != "")
}

load_snp_matrix <- function(path, sep = NULL) {
  # Auto-detect delimiter
  if (is.null(sep)) {
    first_line <- readLines(path, n = 1)
    sep <- if (grepl("\t", first_line)) "\t" else ","
  }
  mat <- read.table(path, header = TRUE, sep = sep,
                    row.names = 1, check.names = FALSE,
                    stringsAsFactors = FALSE)
  # Coerce to numeric matrix
  mat_num <- data.matrix(mat)
  # Ensure symmetry (in case only upper or lower triangle provided)
  if (!all(rownames(mat_num) == colnames(mat_num))) {
    warning("SNP matrix row and column names do not match exactly; using as-is.")
  }
  mat_num
}

decimal_year_to_date <- function(x) {
  yr   <- floor(x)
  frac <- x - yr
  days_in_yr <- as.numeric(as.Date(paste0(yr + 1, "-01-01")) -
                            as.Date(paste0(yr,     "-01-01")))
  as.Date(paste0(yr, "-01-01")) + round(frac * days_in_yr)
}

treetime_json_to_phylo <- function(path) {
  raw <- fromJSON(path, simplifyVector = FALSE)
  if (!is.null(raw$newick) && is.null(raw$tree)) return(read.tree(text = raw$newick))
  if (!is.null(raw$tree)) {
    nd_map <- list()
    collect_nd <- function(node) {
      nd_map[[node$name]] <<- as.numeric(
        node$node_attrs$num_date$value %||%
        node$node_attrs$num_date       %||% NA_real_)
      if (!is.null(node$children)) invisible(lapply(node$children, collect_nd))
    }
    collect_nd(raw$tree)
    nd_vec <- unlist(nd_map)
    assign("json_num_date", nd_vec, envir = .GlobalEnv)
    nd_to_nwk <- function(node, parent_nd = NULL) {
      this_nd <- nd_vec[node$name]
      bl_str  <- if (!is.null(parent_nd) && !is.na(parent_nd) && !is.na(this_nd))
                   paste0(":", round(max(this_nd - parent_nd, 0), 8)) else ""
      if (!is.null(node$children) && length(node$children) > 0) {
        kids <- sapply(node$children, nd_to_nwk, parent_nd = this_nd)
        paste0("(", paste(kids, collapse = ","), ")", node$name, bl_str)
      } else {
        paste0(node$name, bl_str)
      }
    }
    phy <- read.tree(text = paste0(nd_to_nwk(raw$tree), ";"))
    message(sprintf("JSON tree: %d tips | root num_date = %.4f", Ntip(phy), nd_vec[raw$tree$name]))
    return(phy)
  }
  if (!is.null(raw$nodes)) { message("Falling back to NWK."); return(NULL) }
  stop("Unrecognised JSON structure.")
}

prune_to_tips <- function(phy, keep_tips) {
  if (is.null(keep_tips) || length(keep_tips) == 0) return(phy)
  available <- intersect(keep_tips, phy$tip.label)
  if (length(available) == 0) return(NULL)
  if (length(available) == Ntip(phy)) return(phy)
  keep.tip(phy, available)
}

# ── 3. Tree layout (ape + ggplot2, no ggtree) ─────────────────

get_all_descendants <- function(phy, node) {
  n_tips <- Ntip(phy)
  desc   <- node
  queue  <- node
  while (length(queue) > 0) {
    cur   <- queue[1]; queue <- queue[-1]
    kids  <- phy$edge[phy$edge[, 1] == cur, 2]
    desc  <- c(desc, kids)
    queue <- c(queue, kids[kids > n_tips])
  }
  desc
}

compute_layout <- function(phy) {
  phy     <- ladderize(phy)
  n_tips  <- Ntip(phy)
  n_nodes <- Nnode(phy)
  n_total <- n_tips + n_nodes
  root    <- n_tips + 1

  x <- numeric(n_total)
  for (i in seq_len(nrow(phy$edge))) {
    x[phy$edge[i, 2]] <- x[phy$edge[i, 1]] + phy$edge.length[i]
  }

  plot_order <- phy$tip.label
  y <- numeric(n_total)
  for (i in seq_along(plot_order)) {
    y[which(phy$tip.label == plot_order[i])] <- i
  }
  for (nd in (n_tips + 1):n_total) {
    desc_tips <- get_all_descendants(phy, nd)
    desc_tips <- desc_tips[desc_tips <= n_tips]
    if (length(desc_tips) > 0) y[nd] <- mean(y[desc_tips])
  }

  data.frame(
    node   = seq_len(n_total),
    x      = x,
    y      = y,
    label  = c(phy$tip.label, phy$node.label %||% rep("", n_nodes)),
    is_tip = c(rep(TRUE, n_tips), rep(FALSE, n_nodes)),
    stringsAsFactors = FALSE
  )
}

compute_edges <- function(phy, layout) {
  edges        <- as.data.frame(phy$edge)
  colnames(edges) <- c("parent", "child")
  edges$x      <- layout$x[edges$parent]
  edges$xend   <- layout$x[edges$child]
  edges$y      <- layout$y[edges$parent]
  edges$yend   <- layout$y[edges$child]
  edges
}

build_tree_plot <- function(phy, meta_sub, tree_type,
                            highlight_county = NULL,
                            highlight_tips   = NULL,
                            color_col        = "county",
                            label_col        = NULL,
                            tip_size         = 2.7,
                            tip_face         = "plain",
                            axis_size        = 8,
                            legend_size      = 9,
                            base_font_size   = 11) {
  if (is.null(phy) || Ntip(phy) == 0) return(NULL)

  bg_page    <- "#F7FAFC"
  bg_panel   <- "#FFFFFF"
  primary    <- "#2A6F97"
  accent_t   <- "#2A9D8F"
  accent_org <- "#E9A23B"
  branch_col <- "#5B677A"
  text_main  <- "#263238"
  text_dim   <- "#607D8B"
  axis_col   <- "#90A4AE"
  grid_col   <- "#E6EEF3"
  snp_hi_col <- "#FF6B35"   # vivid orange for SNP-selected tips

  layout <- tryCatch(compute_layout(phy), error = function(e) { message(e$message); NULL })
  if (is.null(layout)) return(NULL)
  edges <- compute_edges(phy, layout)

  # Join all metadata columns so color_col / label_col are available
  tips <- layout |>
    filter(is_tip) |>
    left_join(meta_sub, by = c("label" = "sample_id"))

  # Resolve color column — fall back to county if not present
  use_color_col <- if (!is.null(color_col) && color_col %in% names(tips)) color_col else "county"
  tips$color_var <- as.character(tips[[use_color_col]])

  # Resolve tip label: sample_id optionally appended with a metadata value
  if (!is.null(label_col) && label_col != "sample_id" && label_col %in% names(tips)) {
    tips$tip_label <- paste0(tips$label, "  [", tips[[label_col]], "]")
  } else {
    tips$tip_label <- tips$label
  }

  # Mark SNP-highlighted tips
  tips$snp_selected <- if (!is.null(highlight_tips) && length(highlight_tips) > 0)
    tips$label %in% highlight_tips else FALSE

  color_vals <- sort(unique(na.omit(tips$color_var)))
  base_county_pal <- c(
    "#0072B2", "#E69F00", "#009E73", "#CC79A7",
    "#56B4E9", "#D55E00", "#F0E442", "#999999",
    "#8E6C8A", "#4E79A7", "#59A14F", "#B07AA1"
  )
  county_pal <- rep(base_county_pal, length.out = max(length(color_vals), 1))
  pal        <- setNames(county_pal, color_vals)

  if (tree_type == "json" && exists("json_num_date", envir = .GlobalEnv)) {
    nd          <- get("json_num_date", envir = .GlobalEnv)
    root_offset <- min(nd, na.rm = TRUE)
    x_labels    <- function(x) format(decimal_year_to_date(x + root_offset), "%d %b %Y")
    x_title     <- "Date"
    x_angle     <- 35
  } else {
    x_labels <- waiver()
    x_title  <- "Branch Length (substitutions/site)"
    x_angle  <- 0
  }

  x_expand_r <- max(layout$x) * 0.35

  highlight_df <- NULL
  if (!is.null(highlight_county) && highlight_county != "All") {
    hi <- tips |> filter(!is.na(county), county == highlight_county)
    if (nrow(hi) > 0)
      highlight_df <- data.frame(ymin = min(hi$y) - 0.5, ymax = max(hi$y) + 0.5)
  }
  # Also highlight if color_col filter active and it matches a value
  if (!is.null(highlight_county) && highlight_county != "All" && use_color_col != "county") {
    hi2 <- tips |> filter(!is.na(color_var), color_var == highlight_county)
    if (nrow(hi2) > 0)
      highlight_df <- data.frame(ymin = min(hi2$y) - 0.5, ymax = max(hi2$y) + 0.5)
  }

  # SNP-selected tips: draw halos behind them
  snp_tips_df <- tips |> filter(snp_selected)

  p <- ggplot() +
    { if (!is.null(highlight_df))
        annotate("rect", xmin = -Inf, xmax = Inf,
                 ymin = highlight_df$ymin, ymax = highlight_df$ymax,
                 fill = accent_t, alpha = 0.15)
      else list() } +
    geom_segment(data = edges,
                 aes(x = x, xend = xend, y = yend, yend = yend),
                 color = branch_col, linewidth = 0.45) +
    geom_segment(data = edges,
                 aes(x = x, xend = x, y = y, yend = yend),
                 color = branch_col, linewidth = 0.45) +
    # SNP-selection halos
    { if (nrow(snp_tips_df) > 0)
        geom_point(data = snp_tips_df,
                   aes(x = x, y = y), color = snp_hi_col,
                   size = 6.5, alpha = 0.35, show.legend = FALSE)
      else list() } +
    geom_point(data = tips,
               aes(x = x, y = y, color = color_var),
               size = if (any(tips$snp_selected)) 2.8 else 2.5,
               alpha = 0.9) +
    # Larger solid dot for SNP-selected tips
    { if (nrow(snp_tips_df) > 0)
        geom_point(data = snp_tips_df,
                   aes(x = x, y = y), color = snp_hi_col,
                   size = 3.8, alpha = 1, show.legend = FALSE)
      else list() } +
    geom_text(data = tips,
              aes(x = x, y = y, label = tip_label, color = color_var),
              hjust = -0.12, size = tip_size, fontface = tip_face,
              show.legend = FALSE) +
    # Bold label for SNP-selected tips (always bold regardless of tip_face)
    { if (nrow(snp_tips_df) > 0)
        geom_text(data = snp_tips_df,
                  aes(x = x, y = y, label = tip_label),
                  color = snp_hi_col, hjust = -0.12, size = tip_size + 0.2,
                  fontface = "bold", show.legend = FALSE)
      else list() } +
    scale_color_manual(values = pal, name = use_color_col, na.value = text_dim) +
    scale_x_continuous(labels = x_labels,
                       expand = expansion(mult = c(0.01, 0)),
                       limits = c(min(layout$x), max(layout$x) + x_expand_r)) +
    scale_y_continuous(expand = expansion(add = 1)) +
    labs(x = x_title, y = NULL) +
    theme_minimal(base_size = base_font_size) +
    theme(
      plot.background    = element_rect(fill = bg_page,  color = NA),
      panel.background   = element_rect(fill = bg_panel, color = NA),
      panel.grid.major   = element_line(color = grid_col, linewidth = 0.3),
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_blank(),
      legend.background  = element_rect(fill = bg_panel,  color = NA),
      legend.key         = element_rect(fill = bg_panel,  color = NA),
      legend.text        = element_text(color = text_main, size = legend_size),
      legend.title       = element_text(color = primary,   size = legend_size + 1, face = "bold"),
      legend.position    = "right",
      axis.text.x        = element_text(color = text_main, size = axis_size,
                                        angle = x_angle, hjust = if (x_angle > 0) 1 else 0.5),
      axis.text.y        = element_blank(),
      axis.ticks.y       = element_blank(),
      axis.line.x        = element_line(color = axis_col),
      axis.title.x       = element_text(color = text_dim, size = axis_size),
      plot.margin        = margin(10, 10, 15, 10)
    )
  p
}

# ── 4. SNP Matrix helpers ──────────────────────────────────────

build_snp_heatmap <- function(snp_mat, selected_ids = NULL, show_ids = NULL) {
  # Subset to IDs present in the tree/metadata if provided
  ids <- rownames(snp_mat)
  if (!is.null(show_ids) && length(show_ids) > 0) {
    ids <- intersect(ids, show_ids)
    if (length(ids) < 2) ids <- rownames(snp_mat)  # fall back to all if too few
  }

  mat_sub <- snp_mat[ids, ids, drop = FALSE]
  n       <- length(ids)

  # Build long-form for plotly
  mat_df  <- as.data.frame(mat_sub)
  mat_df$row_id <- rownames(mat_df)
  long <- mat_df |>
    pivot_longer(-row_id, names_to = "col_id", values_to = "snp_dist")

  # Highlight selected cells
  long$selected <- FALSE
  if (!is.null(selected_ids) && length(selected_ids) >= 2) {
    long$selected <- long$row_id %in% selected_ids & long$col_id %in% selected_ids
  }

  # Order axis labels to match matrix order
  long$row_id <- factor(long$row_id, levels = rev(ids))
  long$col_id <- factor(long$col_id, levels = ids)

  max_snp <- max(long$snp_dist, na.rm = TRUE)

  p <- plot_ly(
    data   = long,
    x      = ~col_id,
    y      = ~row_id,
    z      = ~snp_dist,
    type   = "heatmap",
    colorscale = list(
      c(0,   "#2A9D8F"),   # teal (0 SNPs = identical)
      c(0.25, "#88C0D0"),
      c(0.5,  "#ECEFF4"),
      c(0.75, "#E69F00"),
      c(1,    "#D55E00")   # orange-red (most distant)
    ),
    zmin        = 0,
    zmax        = max_snp,
    hovertemplate = paste0(
      "<b>Row:</b> %{y}<br>",
      "<b>Col:</b> %{x}<br>",
      "<b>SNP distance:</b> %{z}<extra></extra>"
    ),
    showscale   = TRUE,
    colorbar    = list(
      title      = list(text = "SNP Distance", font = list(size = 12, color = "#263238")),
      tickfont   = list(size = 10, color = "#263238"),
      outlinecolor = "#D9E6EC"
    ),
    source = "snp_heatmap"
  ) |>
    layout(
      xaxis = list(
        title       = "",
        tickfont    = list(size = max(6, min(11, 180 / n)), color = "#263238"),
        tickangle   = -45,
        showgrid    = FALSE,
        zeroline    = FALSE
      ),
      yaxis = list(
        title       = "",
        tickfont    = list(size = max(6, min(11, 180 / n)), color = "#263238"),
        showgrid    = FALSE,
        zeroline    = FALSE
      ),
      paper_bgcolor = "#F7FAFC",
      plot_bgcolor  = "#FFFFFF",
      margin        = list(l = 120, r = 40, t = 40, b = 120),
      dragmode      = "select"
    ) |>
    event_register("plotly_click")

  # Overlay selection box if IDs selected
  if (!is.null(selected_ids) && length(selected_ids) >= 2) {
    sel_x <- which(ids %in% selected_ids)
    sel_y <- which(ids %in% selected_ids)
    x_min <- min(sel_x) - 1.5
    x_max <- max(sel_x) - 0.5
    y_min_r <- n - max(which(rev(ids) %in% selected_ids)) + 0.5
    y_max_r <- n - min(which(rev(ids) %in% selected_ids)) + 1.5

    p <- p |> layout(
      shapes = list(list(
        type    = "rect",
        x0      = x_min, x1 = x_max,
        y0      = y_min_r, y1 = y_max_r,
        xref    = "x", yref    = "y",
        line    = list(color = "#FF6B35", width = 2.5),
        fillcolor = "rgba(255,107,53,0.08)"
      ))
    )
  }

  p
}

# ── 5. Load data ──────────────────────────────────────────────
message("Loading data...")

meta_raw <- tryCatch(load_metadata(META_FILE),
  error = function(e) {
    message("Metadata error: ", e$message)
    data.frame(sample_id = character(), date = as.Date(character()), county = character())
  })

nwk_tree  <- tryCatch(read.tree(NWK_FILE),
               error = function(e) { message("NWK error: ", e$message); NULL })

json_tree <- tryCatch(treetime_json_to_phylo(JSON_FILE),
               error = function(e) { message("JSON error: ", e$message); NULL })

if (is.null(json_tree)) json_tree <- nwk_tree

snp_matrix_preload <- if (!is.null(SNP_FILE) && nzchar(SNP_FILE)) {
  tryCatch(load_snp_matrix(SNP_FILE),
           error = function(e) { message("SNP matrix error: ", e$message); NULL })
} else NULL

# All metadata columns beyond the three core ones — available for overlay
extra_meta_cols <- setdiff(names(meta_raw), c("sample_id", "date", "county"))
all_meta_cols_for_color <- c("county", extra_meta_cols)
all_meta_cols_for_label <- c("sample_id", extra_meta_cols)

all_counties <- c("All", sort(unique(na.omit(meta_raw$county))))
date_range   <- range(meta_raw$date, na.rm = TRUE)
if (any(is.na(date_range))) date_range <- c(Sys.Date() - 365, Sys.Date())

message(sprintf("Ready: %d NWK tips | %d JSON tips | %d metadata rows | SNP matrix: %s",
                if (!is.null(nwk_tree))  Ntip(nwk_tree)  else 0,
                if (!is.null(json_tree)) Ntip(json_tree) else 0,
                nrow(meta_raw),
                if (!is.null(snp_matrix_preload))
                  paste0(nrow(snp_matrix_preload), "x", ncol(snp_matrix_preload))
                else "none"))

# ── 6. UI ─────────────────────────────────────────────────────
ui <- dashboardPage(
  skin = "black",
  dashboardHeader(
    title = tags$span(
      style = "font-family:'Open Sans',sans-serif; letter-spacing:1.5px;
               color:#FFFFFF; font-size:14px; font-weight:600;",
      tags$span(style = "color:#BEE3DB; font-weight:700;", "ADHS"),
      "\u00a0|\u00a0Phylogenetic Dashboard"
    )
  ),
  dashboardSidebar(
    tags$head(
      tags$link(rel = "stylesheet",
        href = "https://fonts.googleapis.com/css2?family=Fira+Sans:wght@300;400;600;700&display=swap"),
      tags$style(HTML("
        * { font-family:'Fira Sans','Open Sans',sans-serif !important; }
        body, .content-wrapper { background:#F7FAFC !important; }
        .main-sidebar           { background:#24495E !important; }

        .skin-black .main-header .logo,
        .skin-black .main-header .navbar {
          background:#24495E !important;
          border-bottom:3px solid #2A9D8F !important;
        }
        .skin-black .main-header .logo:hover,
        .skin-black .main-header .navbar .sidebar-toggle:hover {
          background:#1D3B4D !important;
        }

        .skin-black .sidebar-menu > li > a {
          color:#D8E7EE !important; font-size:13px;
        }
        .skin-black .sidebar-menu > li.active > a,
        .skin-black .sidebar-menu > li > a:hover {
          color:#FFFFFF !important;
          background:#1D3B4D !important;
          border-left:4px solid #2A9D8F !important;
        }
        .skin-black .sidebar-menu > li > a .fa      { color:#BEE3DB !important; }
        .skin-black .sidebar-menu > li.active > a .fa,
        .skin-black .sidebar-menu > li > a:hover .fa { color:#FFFFFF !important; }

        .box {
          background:#FFFFFF !important;
          border:1px solid #D9E6EC !important;
          border-top:4px solid #2A6F97 !important;
          border-radius:10px !important;
          box-shadow:0 2px 10px rgba(36,73,94,0.08) !important;
        }
        .box-header .box-title {
          color:#263238 !important; font-size:13px; font-weight:700;
          letter-spacing:0.2px;
        }

        .selectize-control .selectize-input {
          background:#FFFFFF !important; color:#263238 !important;
          border:1px solid #C9DAE2 !important;
          border-radius:7px !important;
          box-shadow:none !important;
        }
        .selectize-dropdown {
          background:#FFFFFF !important; border:1px solid #C9DAE2 !important;
        }
        .selectize-dropdown-content .option { color:#263238 !important; }
        .selectize-dropdown-content .option.active,
        .selectize-dropdown-content .option:hover {
          background:#E7F4F1 !important; color:#174C43 !important;
        }
        .form-control {
          background:#FFFFFF !important; color:#263238 !important;
          border:1px solid #C9DAE2 !important;
          border-radius:7px !important;
          box-shadow:none !important;
        }
        .input-group-addon {
          background:#EEF5F8 !important; border-color:#C9DAE2 !important;
          color:#607D8B !important;
        }
        .datepicker        { background:#FFFFFF !important; color:#263238 !important; }
        .datepicker td,
        .datepicker th     { color:#263238 !important; }
        .datepicker td.active { background:#2A6F97 !important; color:#FFFFFF !important; }
        .datepicker td:hover  { background:#E7F4F1 !important; }

        .btn-primary {
          background:#2A6F97 !important; border-color:#2A6F97 !important;
          color:#FFFFFF !important; font-weight:700; border-radius:7px !important;
        }
        .btn-primary:hover { background:#235D80 !important; border-color:#235D80 !important; }
        .btn-default {
          background:#FFFFFF !important; color:#455A64 !important;
          border-color:#C9DAE2 !important; box-shadow:none !important;
          border-radius:7px !important;
        }
        .btn-default:hover {
          background:#EEF5F8 !important; border-color:#2A6F97 !important;
          color:#2A6F97 !important;
        }
        .btn-group .btn {
          background:#FFFFFF !important; color:#455A64 !important;
          border-color:#C9DAE2 !important; box-shadow:none !important;
        }
        .btn-group .btn.active,
        .btn-group .btn:active {
          background:#2A6F97 !important; color:#FFFFFF !important;
          border-color:#2A6F97 !important;
        }

        /* SNP warning/info banner */
        .snp-info-box {
          background:#E7F4F1; border:1px solid #2A9D8F;
          border-radius:7px; padding:8px 12px;
          color:#174C43; font-size:11px; margin-bottom:8px;
        }
        .snp-warn-box {
          background:#FFF3E0; border:1px solid #E69F00;
          border-radius:7px; padding:8px 12px;
          color:#6D4C00; font-size:11px; margin-bottom:8px;
        }
        .snp-selected-banner {
          background:#FFF0EB; border:1px solid #FF6B35;
          border-radius:7px; padding:8px 14px;
          color:#7A2A0A; font-size:12px; font-weight:600;
          margin-bottom:10px;
        }

        label { color:#455A64 !important; font-size:12px; font-weight:600; }
        h4 {
          color:#2A6F97 !important; font-size:12px; font-weight:800;
          text-transform:uppercase; letter-spacing:1px; margin-bottom:6px;
        }

        .small-box {
          background:#FFFFFF !important;
          border:1px solid #D9E6EC !important;
          border-left:5px solid #2A9D8F !important;
          border-radius:10px !important;
          box-shadow:0 2px 10px rgba(36,73,94,0.08) !important;
        }
        .small-box .icon { color:rgba(42,111,151,0.16) !important; }
        .small-box h3 { color:#263238 !important; font-weight:800 !important; }
        .small-box p  { color:#607D8B !important; font-weight:600 !important; }
        .small-box:hover { background:#F4FAFC !important; }

        hr { border-color:#D9E6EC !important; }

        .shiny-notification {
          background:#FFFFFF; color:#263238;
          border-left:4px solid #2A9D8F;
          box-shadow:0 2px 10px rgba(36,73,94,0.15);
        }

        .nav-tabs-custom {
          background:#FFFFFF !important;
          box-shadow:none !important;
        }
        .nav-tabs-custom > .nav-tabs {
          border-bottom:1px solid #D9E6EC !important;
        }
        .nav-tabs-custom > .nav-tabs > li.active > a,
        .nav-tabs-custom > .nav-tabs > li.active > a:hover {
          border-top-color:#2A9D8F !important;
          background:#FFFFFF !important; color:#263238 !important;
          font-weight:700 !important;
        }
        .nav-tabs-custom > .nav-tabs > li > a {
          color:#607D8B !important; background:#F7FAFC !important;
        }
        .nav-tabs-custom > .tab-content { background:#FFFFFF !important; }

        .dataTables_wrapper { color:#455A64 !important; }
        .dataTables_filter input,
        .dataTables_length select {
          background:#FFFFFF !important; color:#263238 !important;
          border:1px solid #C9DAE2 !important;
          border-radius:6px !important;
        }
        table.dataTable { border-collapse:collapse !important; }
        table.dataTable thead th {
          border-bottom:1px solid #D9E6EC !important;
          color:#263238 !important; background:#EEF5F8 !important;
          font-weight:700 !important;
        }
        table.dataTable tbody tr     { background:#FFFFFF !important; color:#263238 !important; }
        table.dataTable tbody tr.odd { background:#F7FAFC !important; }
        table.dataTable tbody tr:hover { background:#E7F4F1 !important; color:#174C43 !important; }
        .dataTables_paginate .paginate_button { color:#607D8B !important; }
        .dataTables_paginate .paginate_button.current {
          background:#2A6F97 !important; color:#FFFFFF !important;
          border-color:#2A6F97 !important;
        }

        /* File input styling */
        .shiny-input-container .btn { font-size:11px !important; }
        input[type=file] { font-size:11px !important; color:#607D8B !important; }
      "))
    ),
    sidebarMenu(id = "sidebar_menu",
      menuItem("Tree View",    tabName = "tab_tree",  icon = icon("sitemap")),
      menuItem("SNP Matrix",   tabName = "tab_snp",   icon = icon("th")),
      menuItem("Sample Table", tabName = "tab_table", icon = icon("table")),
      menuItem("About",        tabName = "tab_about", icon = icon("info-circle"))
    ),
    hr(),
    tags$div(style = "padding:0 15px;",
      h4("Tree Type"),
      radioGroupButtons("tree_type", NULL,
        choices = c("Newick (.nwk)" = "nwk", "Time-scaled (.json)" = "json"),
        selected = "nwk", direction = "vertical", justified = TRUE, status = "primary", size = "sm"),
      br(),
      h4("Filter by County"),
      pickerInput("county_filter", NULL, choices = all_counties, selected = "All",
        options = pickerOptions(liveSearch = TRUE, style = "btn-default btn-sm",
                                noneSelectedText = "Select county...")),
      br(),
      h4("Date Range"),
      dateRangeInput("date_filter", NULL,
        start = date_range[1], end = date_range[2],
        min   = date_range[1], max = date_range[2],
        format = "yyyy-mm-dd", separator = " to "),
      br(),
      h4("Tip Color By"),
      pickerInput("color_col", NULL,
        choices  = all_meta_cols_for_color,
        selected = "county",
        options  = pickerOptions(liveSearch = TRUE, style = "btn-default btn-sm")),
      br(),
      h4("Tip Label Append"),
      pickerInput("label_col", NULL,
        choices  = c("None" = "sample_id", all_meta_cols_for_label),
        selected = "sample_id",
        options  = pickerOptions(liveSearch = TRUE, style = "btn-default btn-sm")),
      br(),
      h4("Font Settings"),
      tags$div(style = "display:flex; gap:8px; align-items:flex-end;",
        tags$div(style = "flex:1;",
          tags$label(style = "font-size:11px; color:#455A64; font-weight:600;
                               display:block; margin-bottom:3px;", "Tip labels"),
          numericInput("tip_size", NULL, value = 2.7, min = 0.5, max = 8, step = 0.2,
                       width = "100%")
        ),
        tags$div(style = "flex:1;",
          tags$label(style = "font-size:11px; color:#455A64; font-weight:600;
                               display:block; margin-bottom:3px;", "Axis text"),
          numericInput("axis_size", NULL, value = 8, min = 4, max = 20, step = 1,
                       width = "100%")
        ),
        tags$div(style = "flex:1;",
          tags$label(style = "font-size:11px; color:#455A64; font-weight:600;
                               display:block; margin-bottom:3px;", "Legend"),
          numericInput("legend_size", NULL, value = 9, min = 4, max = 20, step = 1,
                       width = "100%")
        ),
        tags$div(style = "flex:1;",
          tags$label(style = "font-size:11px; color:#455A64; font-weight:600;
                               display:block; margin-bottom:3px;", "Base"),
          numericInput("base_font_size", NULL, value = 11, min = 6, max = 24, step = 1,
                       width = "100%")
        )
      ),
      tags$div(style = "margin-top:6px;",
        tags$label(style = "font-size:11px; color:#455A64; font-weight:600;
                             display:block; margin-bottom:3px;", "Tip label style"),
        radioGroupButtons("tip_face", NULL,
          choices  = c("Plain" = "plain", "Bold" = "bold",
                       "Italic" = "italic", "Bold-Italic" = "bold.italic"),
          selected = "plain", justified = TRUE, status = "default", size = "xs")
      ),
      br(),
      h4("SNP Matrix File"),
      tags$div(style = "font-size:11px; color:#607D8B; margin-bottom:6px;",
        if (!is.null(SNP_FILE) && nzchar(SNP_FILE))
          tags$span(icon("check-circle", style="color:#2A9D8F;"), " Loaded from: ",
                    tags$code(style="color:#2A6F97; font-size:10px;", SNP_FILE))
        else
          "Upload a square CSV/TSV with sample IDs as row & column names."
      ),
      fileInput("snp_file", NULL,
                accept = c(".csv", ".tsv", ".txt"),
                buttonLabel = "Browse…",
                placeholder = if (!is.null(SNP_FILE) && nzchar(SNP_FILE))
                                "Override CONFIG file…" else "No file selected"),
      # SNP selection status shown in sidebar
      uiOutput("snp_sidebar_status"),
      br(),
      actionButton("btn_reset", "Reset Filters", icon = icon("undo"),
                   class = "btn-primary btn-block", style = "font-size:12px;"),
      actionButton("btn_clear_snp", "Clear SNP Selection", icon = icon("times-circle"),
                   class = "btn-default btn-block", style = "font-size:12px; margin-top:6px;"),
      br()
    )
  ),
  dashboardBody(
    tabItems(
      # ── Tree tab ────────────────────────────────────────────
      tabItem(tabName = "tab_tree",
        fluidRow(
          valueBoxOutput("vbox_tips",     width = 3),
          valueBoxOutput("vbox_samples",  width = 3),
          valueBoxOutput("vbox_counties", width = 3),
          valueBoxOutput("vbox_datespan", width = 3)
        ),
        # SNP selection banner shown above tree when active
        fluidRow(
          column(12, uiOutput("snp_tree_banner"))
        ),
        fluidRow(
          box(width = 12, title = uiOutput("tree_title"),
              status = "primary", solidHeader = FALSE, collapsible = FALSE,
              conditionalPanel("output.tree_available == 'yes'",
                div(style = "overflow-x:auto; overflow-y:auto;",
                    plotOutput("tree_plot", height = "auto", width = "100%"))),
              conditionalPanel("output.tree_available != 'yes'",
                div(style = "color:#D55E00; text-align:center; padding:40px;",
                    icon("exclamation-triangle"), " ",
                    textOutput("tree_error_msg", inline = TRUE)))
          )
        )
      ),

      # ── SNP Matrix tab ──────────────────────────────────────
      tabItem(tabName = "tab_snp",
        fluidRow(
          valueBoxOutput("vbox_snp_size",    width = 3),
          valueBoxOutput("vbox_snp_overlap", width = 3),
          valueBoxOutput("vbox_snp_min",     width = 3),
          valueBoxOutput("vbox_snp_max",     width = 3)
        ),
        fluidRow(
          box(width = 12,
              title = tags$span(
                style = "color:#263238; font-size:13px; font-weight:700;",
                icon("th"), " PAIRWISE SNP DISTANCE MATRIX",
                tags$span(style = "color:#607D8B; font-size:11px; font-weight:400;
                                   margin-left:12px;",
                  "Click cells to toggle samples into selection — double-click to clear — tree filters to all selected")
              ),
              status = "primary", solidHeader = FALSE,
              # Instructions / status
              uiOutput("snp_heatmap_info"),
              # Heatmap
              conditionalPanel("output.snp_loaded == 'yes'",
                div(style = "width:100%; overflow:hidden;",
                    plotlyOutput("snp_heatmap", height = "700px"))
              ),
              conditionalPanel("output.snp_loaded != 'yes'",
                div(style = "color:#607D8B; text-align:center; padding:60px;",
                    icon("upload", style = "font-size:36px; color:#C9DAE2; display:block;
                                            margin:0 auto 16px;"),
                    tags$p(style = "font-size:14px; font-weight:600;",
                           "No SNP matrix loaded"),
                    tags$p(style = "font-size:12px;",
                           "Use the sidebar to upload a square CSV or TSV file.",
                           tags$br(),
                           "First column = row sample IDs, column headers = sample IDs."))
              )
          )
        ),
        # Selected pair detail
        conditionalPanel("output.snp_loaded == 'yes'",
          fluidRow(
            box(width = 12, title = "SELECTED SAMPLES",
                status = "primary", solidHeader = FALSE,
                uiOutput("snp_selection_detail"))
          )
        )
      ),

      # ── Sample Table tab ────────────────────────────────────
      tabItem(tabName = "tab_table",
        fluidRow(box(width = 12, title = "FILTERED SAMPLES", status = "primary",
                     DTOutput("sample_table")))
      ),

      # ── About tab ───────────────────────────────────────────
      tabItem(tabName = "tab_about",
        fluidRow(
          box(width = 8, title = "ABOUT THIS DASHBOARD", status = "primary",
              tags$div(style = "color:#263238; font-size:13px; line-height:1.8;",
                tags$p("Phylogenetic tree dashboard for ADHS genomic surveillance."),
                tags$ul(
                  tags$li(tags$b("Newick (.nwk)"), " — raw tree, x-axis = substitutions/site."),
                  tags$li(tags$b("Time-scaled (.json)"), " — TreeTime Auspice v2 output, x-axis = calendar dates."),
                  tags$li(tags$b("SNP Matrix"), " — square pairwise SNP distance matrix (CSV/TSV). ",
                          "Clicking a cell selects those two samples and highlights them on the tree.")
                ),
                tags$p("Use sidebar to toggle tree type, filter by county, filter by date range, and upload a SNP matrix."),
                tags$hr(style = "border-color:#D9E6EC;"),
                tags$p(style = "color:#607D8B; font-size:11px;",
                  "Files: ",
                  tags$code(style = "color:#2A6F97;", NWK_FILE), " | ",
                  tags$code(style = "color:#2A6F97;", JSON_FILE), " | ",
                  tags$code(style = "color:#2A6F97;", META_FILE))
              )
          )
        )
      )
    )
  )
)

# ── 7. Server ─────────────────────────────────────────────────
server <- function(input, output, session) {

  # ── Reactive: loaded SNP matrix ─────────────────────────────
  # Prefers SNP_FILE defined in CONFIG; falls back to sidebar upload
  snp_matrix <- reactive({
    if (!is.null(snp_matrix_preload)) return(snp_matrix_preload)
    req(input$snp_file)
    tryCatch(
      load_snp_matrix(input$snp_file$datapath),
      error = function(e) {
        showNotification(paste("SNP matrix error:", e$message), type = "error", duration = 8)
        NULL
      }
    )
  })

  # ── Reactive: SNP-selected sample IDs (from heatmap click) ──
  snp_selected <- reactiveVal(character(0))

  observeEvent(event_data("plotly_click", source = "snp_heatmap"), {
    click <- event_data("plotly_click", source = "snp_heatmap")
    if (is.null(click)) return()
    # x = col ID, y = row ID in plotly heatmap — toggle each into/out of selection
    row_id  <- as.character(click$y)
    col_id  <- as.character(click$x)
    clicked <- unique(c(row_id, col_id))
    current <- snp_selected()
    # If all clicked IDs are already selected, deselect them; otherwise add them
    if (all(clicked %in% current)) {
      snp_selected(setdiff(current, clicked))
    } else {
      snp_selected(unique(c(current, clicked)))
    }
  })

  # Double-click clears selection and switches to tree view
  observeEvent(event_data("plotly_doubleclick", source = "snp_heatmap"), {
    snp_selected(character(0))
    updateTabItems(session, "sidebar_menu", selected = "tab_tree")
  })

  observeEvent(input$btn_clear_snp, {
    snp_selected(character(0))
  })

  # ── Tree reactives ───────────────────────────────────────────
  active_tree <- reactive({ if (input$tree_type == "nwk") nwk_tree else json_tree })

  meta_filtered <- reactive({
    d <- meta_raw
    if (!is.null(input$county_filter) && input$county_filter != "All")
      d <- d |> filter(county == input$county_filter)
    if (!is.null(input$date_filter) && all(!is.na(input$date_filter)))
      d <- d |> filter(date >= input$date_filter[1], date <= input$date_filter[2])
    d
  })

  # When SNP selection is active, further restrict to selected IDs
  effective_sample_ids <- reactive({
    sel <- snp_selected()
    base <- meta_filtered()$sample_id
    if (length(sel) > 0) intersect(base, sel) else base
  })

  pruned_tree <- reactive({
    phy <- active_tree()
    if (is.null(phy)) return(NULL)
    prune_to_tips(phy, effective_sample_ids())
  })

  plot_height <- reactive({
    phy <- pruned_tree()
    if (is.null(phy)) return(600)
    pmax(500, Ntip(phy) * 18)
  })

  observeEvent(input$btn_reset, {
    updatePickerInput(session, "county_filter", selected = "All")
    updateDateRangeInput(session, "date_filter", start = date_range[1], end = date_range[2])
    updateRadioGroupButtons(session, "tree_type", selected = "nwk")
    updatePickerInput(session, "color_col", selected = "county")
    updatePickerInput(session, "label_col", selected = "sample_id")
    updateNumericInput(session, "tip_size",       value = 2.7)
    updateNumericInput(session, "axis_size",      value = 8)
    updateNumericInput(session, "legend_size",    value = 9)
    updateNumericInput(session, "base_font_size", value = 11)
    updateRadioGroupButtons(session, "tip_face",  selected = "plain")
    snp_selected(character(0))
  })

  # ── Value boxes: Tree tab ────────────────────────────────────
  output$vbox_tips <- renderValueBox({
    n <- if (!is.null(pruned_tree())) Ntip(pruned_tree()) else 0
    valueBox(n, "Visible Tips", icon = icon("leaf"), color = "teal")
  })
  output$vbox_samples <- renderValueBox({
    valueBox(nrow(meta_filtered()), "Metadata Samples", icon = icon("vial"), color = "teal")
  })
  output$vbox_counties <- renderValueBox({
    valueBox(length(unique(na.omit(meta_filtered()$county))), "Counties",
             icon = icon("map-marker-alt"), color = "teal")
  })
  output$vbox_datespan <- renderValueBox({
    dr  <- range(meta_filtered()$date, na.rm = TRUE)
    lbl <- if (all(!is.na(dr))) paste(format(dr, "%b %Y"), collapse = " - ") else "N/A"
    valueBox(lbl, "Date Span", icon = icon("calendar-alt"), color = "teal")
  })

  # ── Value boxes: SNP tab ─────────────────────────────────────
  output$vbox_snp_size <- renderValueBox({
    mat <- snp_matrix()
    n   <- if (!is.null(mat)) nrow(mat) else 0
    valueBox(paste0(n, " \u00d7 ", n), "Matrix Dimensions", icon = icon("th"), color = "blue")
  })
  output$vbox_snp_overlap <- renderValueBox({
    mat <- snp_matrix()
    if (is.null(mat)) return(valueBox("—", "In Tree/Metadata", icon = icon("link"), color = "blue"))
    overlap <- length(intersect(rownames(mat), meta_raw$sample_id))
    valueBox(overlap, "IDs in Metadata", icon = icon("link"), color = "blue")
  })
  output$vbox_snp_min <- renderValueBox({
    mat <- snp_matrix()
    if (is.null(mat)) return(valueBox("—", "Min SNP Distance", icon = icon("compress-alt"), color = "blue"))
    # Exclude diagonal (self-comparisons = 0)
    diag(mat) <- NA
    valueBox(min(mat, na.rm = TRUE), "Min SNP Distance", icon = icon("compress-alt"), color = "blue")
  })
  output$vbox_snp_max <- renderValueBox({
    mat <- snp_matrix()
    if (is.null(mat)) return(valueBox("—", "Max SNP Distance", icon = icon("expand-alt"), color = "blue"))
    valueBox(max(mat, na.rm = TRUE), "Max SNP Distance", icon = icon("expand-alt"), color = "blue")
  })

  # ── SNP loaded flag ──────────────────────────────────────────
  output$snp_loaded <- reactive({ if (!is.null(snp_matrix())) "yes" else "no" })
  outputOptions(output, "snp_loaded", suspendWhenHidden = FALSE)

  # ── SNP heatmap info ─────────────────────────────────────────
  output$snp_heatmap_info <- renderUI({
    mat <- snp_matrix()
    if (is.null(mat)) return(NULL)
    overlap_ids <- intersect(rownames(mat), meta_raw$sample_id)
    n_total     <- nrow(mat)
    n_overlap   <- length(overlap_ids)
    sel         <- snp_selected()

    info_box <- if (n_overlap < n_total) {
      tags$div(class = "snp-warn-box",
        icon("exclamation-triangle"), " ",
        sprintf("%d of %d matrix IDs match the metadata. Unmatched IDs are shown in the heatmap but won't highlight on the tree.",
                n_overlap, n_total))
    } else {
      tags$div(class = "snp-info-box",
        icon("check-circle"), " ",
        sprintf("All %d matrix IDs match the metadata.", n_total))
    }

    sel_box <- if (length(sel) >= 1) {
      tags$div(class = "snp-selected-banner",
        icon("crosshairs"), " ",
        sprintf("Active selection: %d sample(s) selected — tree is filtered to these samples.", length(sel)),
        tags$br(),
        tags$span(style = "font-size:10px; font-weight:400; word-break:break-all;",
                  paste(sel, collapse = ", "))
      )
    } else NULL

    tagList(info_box, sel_box)
  })

  # ── SNP heatmap ──────────────────────────────────────────────
  output$snp_heatmap <- renderPlotly({
    mat <- snp_matrix()
    req(!is.null(mat))
    sel     <- snp_selected()
    show_in <- meta_filtered()$sample_id   # show only filtered samples
    build_snp_heatmap(mat,
                      selected_ids = if (length(sel) >= 2) sel else NULL,
                      show_ids     = show_in)
  })

  # ── SNP selection detail panel ───────────────────────────────
  output$snp_selection_detail <- renderUI({
    mat <- snp_matrix()
    sel <- snp_selected()

    if (is.null(mat) || length(sel) == 0) {
      return(tags$p(style = "color:#90A4AE; font-size:12px; padding:8px 0;",
                    icon("mouse-pointer"),
                    " Click cells in the heatmap to select samples (click again to deselect). Double-click to clear all."))
    }

    fmt_meta <- function(sid) {
      m <- meta_raw |> filter(sample_id == sid) |> head(1)
      if (nrow(m) == 0) return("(not in metadata)")
      parts <- c()
      if (!is.na(m$county)) parts <- c(parts, paste0("County: ", m$county))
      if (!is.na(m$date))   parts <- c(parts, paste0("Date: ", format(m$date, "%Y-%m-%d")))
      paste(parts, collapse = " | ")
    }

    # Per-sample cards
    cards <- lapply(sel, function(sid) {
      column(3,
        tags$div(style = "background:#EEF5F8; border-radius:8px; padding:10px 14px;
                          margin-bottom:8px;",
          tags$p(style = "font-size:10px; color:#607D8B; margin:0 0 3px;", "SAMPLE"),
          tags$p(style = "font-size:12px; font-weight:700; color:#2A6F97; margin:0 0 3px;
                          word-break:break-all;", sid),
          tags$p(style = "font-size:10px; color:#455A64; margin:0;", fmt_meta(sid))
        )
      )
    })

    # Pairwise distance table if 2+ samples
    dist_tbl <- if (length(sel) >= 2 && !is.null(mat)) {
      pairs <- combn(sel, 2, simplify = FALSE)
      rows  <- lapply(pairs, function(p) {
        d <- tryCatch(mat[p[1], p[2]], error = function(e) NA)
        relatedness <- if (is.na(d)) "N/A"
                       else if (d == 0) "★ Identical"
                       else if (d <= 3) "● Highly related"
                       else if (d <= 10) "○ Moderately related"
                       else "□ Distant"
        tags$tr(
          tags$td(style = "padding:4px 8px; font-size:11px; word-break:break-all;", p[1]),
          tags$td(style = "padding:4px 8px; font-size:11px; word-break:break-all;", p[2]),
          tags$td(style = paste0("padding:4px 8px; font-size:13px; font-weight:700; color:",
                                  if (!is.na(d) && d == 0) "#2A9D8F"
                                  else if (!is.na(d) && d <= 3) "#2A6F97"
                                  else if (!is.na(d) && d <= 10) "#E69F00"
                                  else "#D55E00", ";"), if (is.na(d)) "N/A" else d),
          tags$td(style = "padding:4px 8px; font-size:11px; color:#607D8B;", relatedness)
        )
      })
      tags$div(
        style = "margin-top:12px;",
        tags$p(style = "font-size:11px; font-weight:700; color:#2A6F97; margin-bottom:6px;",
               "PAIRWISE SNP DISTANCES"),
        tags$div(style = "overflow-x:auto;",
          tags$table(style = "border-collapse:collapse; width:100%;",
            tags$thead(
              tags$tr(
                tags$th(style = "padding:4px 8px; background:#EEF5F8; font-size:11px;
                                  text-align:left; border-bottom:1px solid #D9E6EC;", "Sample A"),
                tags$th(style = "padding:4px 8px; background:#EEF5F8; font-size:11px;
                                  text-align:left; border-bottom:1px solid #D9E6EC;", "Sample B"),
                tags$th(style = "padding:4px 8px; background:#EEF5F8; font-size:11px;
                                  text-align:left; border-bottom:1px solid #D9E6EC;", "SNPs"),
                tags$th(style = "padding:4px 8px; background:#EEF5F8; font-size:11px;
                                  text-align:left; border-bottom:1px solid #D9E6EC;", "Relatedness")
              )
            ),
            tags$tbody(rows)
          )
        )
      )
    } else NULL

    tags$div(
      style = "padding:8px 0;",
      tags$p(style = "font-size:11px; font-weight:700; color:#2A6F97; margin-bottom:8px;",
             sprintf("%d SAMPLE(S) SELECTED", length(sel))),
      fluidRow(cards),
      dist_tbl
    )
  })

  # ── Sidebar SNP status ───────────────────────────────────────
  output$snp_sidebar_status <- renderUI({
    mat <- snp_matrix()
    sel <- snp_selected()
    if (is.null(mat)) return(NULL)
    if (length(sel) >= 1) {
      tags$div(class = "snp-selected-banner",
               style = "font-size:10px; padding:6px 10px; margin-top:4px;",
        icon("crosshairs"), " ",
        sprintf("%d sample(s) selected:", length(sel)), tags$br(),
        tags$span(style = "font-size:9px; word-break:break-all;",
                  paste(sel, collapse = ", "))
      )
    } else {
      tags$div(class = "snp-info-box",
               style = "font-size:10px; padding:5px 10px; margin-top:4px;",
        icon("th"), " SNP matrix loaded (", nrow(mat), "\u00d7", nrow(mat), ")")
    }
  })

  # ── SNP banner above tree ────────────────────────────────────
  output$snp_tree_banner <- renderUI({
    sel <- snp_selected()
    if (length(sel) < 1) return(NULL)
    tags$div(
      style = "margin:0 15px 10px 15px;",
      tags$div(class = "snp-selected-banner",
        icon("crosshairs"), " ",
        tags$b("SNP filter active:"),
        sprintf(" Tree is pruned to %d sample(s):", length(sel)),
        tags$span(style = "font-size:10px; font-weight:400; word-break:break-all;",
                  paste(sel, collapse = ", ")),
        " | ",
        tags$a(href = "#", onclick = "Shiny.setInputValue('btn_clear_snp', Math.random());",
               style = "color:#FF6B35; text-decoration:underline;", "Clear selection")
      )
    )
  })

  # ── Tree outputs ─────────────────────────────────────────────
  output$tree_available <- reactive({
    phy <- pruned_tree()
    if (!is.null(phy) && Ntip(phy) >= 2) "yes" else "no"
  })
  outputOptions(output, "tree_available", suspendWhenHidden = FALSE)

  output$tree_error_msg <- renderText({
    phy <- pruned_tree()
    if (is.null(active_tree())) {
      paste("Tree file could not be loaded. Check",
            if (input$tree_type == "nwk") NWK_FILE else JSON_FILE)
    } else if (is.null(phy) || Ntip(phy) < 2) {
      sel <- snp_selected()
      if (length(sel) >= 1)
        paste("The SNP-selected samples (", paste(sel, collapse = ", "),
              ") have no overlap with the current tree/metadata filters.")
      else
        "No samples match the current filters. Adjust county or date range."
    } else { "" }
  })

  output$tree_title <- renderUI({
    lbl <- if (input$tree_type == "nwk") "NEWICK TREE - substitution branch lengths"
           else "TIME-SCALED TREE - calendar date x-axis"
    cnt <- if (input$county_filter != "All") input$county_filter else "All Counties"
    sel <- snp_selected()
    snp_tag <- if (length(sel) >= 1)
      tags$span(style = "color:#FF6B35; margin-left:12px; font-size:11px;",
                icon("crosshairs"), sprintf("SNP filter: %d sample(s)", length(sel)))
    else NULL
    tagList(
      tags$span(style = "color:#263238; font-size:13px; font-weight:700;",
        lbl,
        tags$span(style = "color:#607D8B; margin-left:12px;", paste0("[ ", cnt, " ]"))
      ),
      snp_tag
    )
  })

  output$tree_plot <- renderPlot({
    phy <- pruned_tree()
    req(!is.null(phy), Ntip(phy) >= 2)
    sel <- snp_selected()
    print(build_tree_plot(
      phy              = phy,
      meta_sub         = meta_filtered(),
      tree_type        = input$tree_type,
      highlight_county = if (input$county_filter != "All") input$county_filter else NULL,
      highlight_tips   = if (length(sel) > 0) sel else NULL,
      color_col        = input$color_col,
      label_col        = if (!is.null(input$label_col) && input$label_col != "sample_id")
                           input$label_col else NULL,
      tip_size         = input$tip_size       %||% 2.7,
      tip_face         = input$tip_face       %||% "plain",
      axis_size        = input$axis_size      %||% 8,
      legend_size      = input$legend_size    %||% 9,
      base_font_size   = input$base_font_size %||% 11
    ))
  }, height = function() plot_height(), bg = "#F7FAFC")

  output$sample_table <- renderDT({
    d <- meta_filtered() |> mutate(date = format(date, "%Y-%m-%d")) |> arrange(county, date)
    datatable(d, rownames = FALSE,
              options = list(pageLength = 20, scrollX = TRUE, dom = "lfrtip",
                             columnDefs = list(list(className = "dt-left", targets = "_all"))),
              style = "bootstrap", class = "table-condensed table-hover")
  })
}

# ── 8. Launch ─────────────────────────────────────────────────
shinyApp(ui = ui, server = server)
