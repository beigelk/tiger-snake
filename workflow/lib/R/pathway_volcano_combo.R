###############################################################################
# File:     pathway_volcano_combo.R
# Purpose:  Volcano plot of the leading-edge genes of the top pathways
#
# Description:
#   From utils/de_and_fgsea.R (the live PlotPathwayVolcanoCombo(); the older
#   commented-out copy was dropped). Reads the DE and fgsea tables written by
#   de.R/fgsea.R.
#
#   Every argument that used to default to a CFG list field is now an
#   explicit argument (required where it was a path or column, the old CFG
#   value otherwise). log_message(), write_table() and plot_pdf_and_png()
#   come from snake-core (core/R), loaded by snake_init().
#
# Usage (after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "pathway_volcano_combo.R"))
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(ggtext)
  library(patchwork)
})

#' Lollipop of the top pathways beside a volcano of their leading-edge genes
#'
#' Reads one comparison x cell type DE table (`de_output_prefix`) and its
#' fgsea table (`fgsea_output_prefix`, `pathway_name`), takes the top
#' `top_n_pathways` by padj, and draws a lollipop of their NES next to a
#' volcano plot whose genes are coloured by the pathway they lead.
#'
#' @param comparison,cell_type Folder names written by the DE functions.
#' @param de_output_prefix,fgsea_output_prefix Result folders (required).
#' @param pathway_name Short gene-set label used in the fgsea file names.
#' @param pathways Gene sets used for the fgsea run; NULL fetches them with
#'   get_msigdb_pathways(species, pathway_category, pathway_subcategory).
#' @param save,filename,height,width,res Write PDF + PNG (default name next to
#'   the fgsea table).
#'
#' @return The combined ggplot (patchwork), invisibly saved when `save`.
#' @export
PlotPathwayVolcanoCombo <- function(
    comparison,
    cell_type,
    de_output_prefix,
    fgsea_output_prefix,
    pathway_name,
    log2fc_col           = "avg_log2FC",
    padj_col             = "p_val_adj",
    label_col            = "gene",
    fc_thresh            = 0.25,
    padj_thresh          = NULL,
    top_n_pathways       = 10,

    # ------------------------------------------------------------------------
    # Pathway definitions
    #
    # If pathways = NULL, get_msigdb_pathways() is called.
    # Prefer passing the exact pathway object used for the original fgsea run.
    # ------------------------------------------------------------------------
    pathways             = NULL,
    species              = "Homo sapiens",
    pathway_category     = "H",
    pathway_subcategory  = NULL,

    top_n_gene_labels    = 30,
    gene_label_padj_thresh   = 0.05,
    gene_label_log2fc_thresh = NULL,
    gene_label_size      = 3,
    text_size            = 12,
    pathway_label_wrap   = 18,
    lollipop_width_ratio = 1,
    volcano_width_ratio  = 5,
    save                 = TRUE,
    filename             = NULL,
    height               = NULL,
    width                = NULL,
    res                  = 600
) {

  stopifnot(is.character(comparison), length(comparison) == 1)
  stopifnot(is.character(cell_type),  length(cell_type)  == 1)

  # ==========================================================================
  # LOCATE + READ INPUT FILES
  # ==========================================================================

  de_file <- file.path(
    de_output_prefix, comparison, cell_type,
    sprintf(
      "%s__%s__results_raw.tsv",
      comparison,
      cell_type
    )
  )

  fgsea_file <- file.path(
    fgsea_output_prefix, comparison, cell_type,
    sprintf(
      "%s__%s__%s__fgsea_results.tsv",
      comparison,
      cell_type,
      pathway_name
    )
  )

  if (!file.exists(de_file)) {
    stop("DE results file not found: ", de_file)
  }

  if (!file.exists(fgsea_file)) {
    stop("fgsea results file not found: ", fgsea_file)
  }

  de_res <- readr::read_tsv(
    de_file,
    show_col_types = FALSE
  )

  fgsea_res <- readr::read_tsv(
    fgsea_file,
    show_col_types = FALSE
  )

  for (col in c(log2fc_col, padj_col, label_col)) {

    if (!col %in% colnames(de_res)) {

      stop(
        sprintf(
          "Column '%s' not found in DE results file: %s",
          col,
          de_file
        )
      )
    }
  }

  required_fgsea_cols <- c(
    "pathway",
    "NES",
    "padj",
    "size",
    "leadingEdge"
  )

  missing_fg <- setdiff(
    required_fgsea_cols,
    colnames(fgsea_res)
  )

  if (length(missing_fg) > 0) {

    stop(
      sprintf(
        "fgsea results file is missing column(s): %s",
        paste(missing_fg, collapse = ", ")
      )
    )
  }

  if (nrow(fgsea_res) == 0) {
    stop(
      "fgsea results file has no rows: ",
      fgsea_file
    )
  }

  # ==========================================================================
  # GET PATHWAY DEFINITIONS
  #
  # Prefer pathways supplied directly by the user because those can be the
  # exact gene sets used for the original fgsea analysis.
  #
  # Otherwise retrieve them using get_msigdb_pathways().
  # ==========================================================================

  if (is.null(pathways)) {

    if (!exists(
      "get_msigdb_pathways",
      mode = "function"
    )) {

      stop(
        paste0(
          "No 'pathways' object was supplied and ",
          "'get_msigdb_pathways()' is not available."
        )
      )
    }

    pathways <- get_msigdb_pathways(
      species = species,
      category = pathway_category,
      subcategory = pathway_subcategory
    )
  }

  if (!is.list(pathways) || is.null(names(pathways))) {

    stop(
      "'pathways' must be a named list of gene sets, ",
      "such as the object returned by get_msigdb_pathways()."
    )
  }

  # Check that all selected fgsea pathways are present in the pathway object.
  missing_pathways <- setdiff(
    as.character(fgsea_res$pathway),
    names(pathways)
  )

  if (length(missing_pathways) > 0) {

    stop(
      paste0(
        "The following fgsea pathways were not found in the supplied ",
        "pathway gene sets:\n",
        paste(missing_pathways, collapse = "\n"),
        "\n\n",
        "If these are MSigDB pathways, make sure the same species, ",
        "category/subcategory, MSigDB version, and gene identifiers were ",
        "used for the original fgsea analysis."
      )
    )
  }

  # ==========================================================================
  # PRETTY PATHWAY NAMES
  # ==========================================================================

  if (!"prettyname" %in% colnames(fgsea_res)) {

    if ("shortname" %in% colnames(fgsea_res)) {

      fgsea_res$prettyname <-
        gsub(
          "_",
          " ",
          fgsea_res$shortname
        )

    } else {

      fgsea_res$prettyname <-
        gsub(
          "_",
          " ",
          fgsea_res$pathway
        )
    }
  }

  # ==========================================================================
  # GROUP1 / GROUP2
  # ==========================================================================

  if (all(c("group1", "group2") %in% colnames(fgsea_res))) {

    group1 <- unique(fgsea_res$group1)[1]
    group2 <- unique(fgsea_res$group2)[1]

  } else if (all(c("group1", "group2") %in% colnames(de_res))) {

    group1 <- unique(de_res$group1)[1]
    group2 <- unique(de_res$group2)[1]

  } else {

    parts <- strsplit(
      comparison,
      "_vs_"
    )[[1]]

    group1 <- parts[1]
    group2 <- parts[2]
  }

  # ==========================================================================
  # PARSE LEADING EDGE
  # ==========================================================================

  fgsea_res$leadingEdge <- lapply(
    fgsea_res$leadingEdge,
    function(x) {

      x <- unlist(
        x,
        use.names = FALSE
      )

      x <- as.character(x)

      x <- x[
        !is.na(x) &
          nzchar(trimws(x))
      ]

      if (length(x) == 0) {
        return(character(0))
      }

      unlist(
        strsplit(
          trimws(x),
          "\\s+"
        ),
        use.names = FALSE
      )
    }
  )

  # ==========================================================================
  # FILTER / SELECT PATHWAYS
  # ==========================================================================

  if (!is.null(padj_thresh)) {

    fgsea_res <- fgsea_res %>%
      dplyr::filter(
        padj < padj_thresh
      )

    if (nrow(fgsea_res) == 0) {

      stop(
        sprintf(
          "No pathways remain after padj < %.3g.",
          padj_thresh
        )
      )
    }
  }

  if (!is.null(top_n_pathways)) {

    fgsea_res <- dplyr::bind_rows(

      fgsea_res %>%
        dplyr::filter(
          NES > 0
        ) %>%
        dplyr::slice_max(
          order_by = NES,
          n = top_n_pathways
        ),

      fgsea_res %>%
        dplyr::filter(
          NES < 0
        ) %>%
        dplyr::slice_min(
          order_by = NES,
          n = top_n_pathways
        )
    )
  }

  if (nrow(fgsea_res) == 0) {
    stop(
      "No pathways available to plot after filtering."
    )
  }

  # Order facets by NES, highest at top.
  fgsea_res <- fgsea_res %>%
    dplyr::arrange(
      dplyr::desc(NES)
    )

  pathway_levels <- fgsea_res$prettyname

  fgsea_res <- fgsea_res %>%
    dplyr::mutate(
      prettyname = factor(
        prettyname,
        levels = pathway_levels
      )
    )

  n_path <- nrow(fgsea_res)

  padj_cap <- max(
    0.05,
    max(
      fgsea_res$padj,
      na.rm = TRUE
    )
  )

  # ==========================================================================
  # LEFT PANEL: LOLLIPOP
  # ==========================================================================

  lolli_title <- paste0(
    "Signficant (padj<0.05) pathways",
    "  \n",
    "Gene set collection: ",
    pathway_name
  )

  lolli_caption <- paste0(
    "Top ",
    top_n_pathways,
    " pathways up and down by NES are shown."
  )

  size_breaks <- scales::breaks_pretty(
    n = 3
  )(
    fgsea_res$size
  )

  size_breaks <- unique(
    round(size_breaks)
  )

  size_breaks <- size_breaks[
    size_breaks > 0
  ]

  p_lolli <- ggplot(
    fgsea_res,
    aes(
      x = 0,
      y = NES
    )
  ) +

    geom_segment(
      aes(
        x = 0,
        xend = 0,
        y = 0,
        yend = NES,
        color = padj
      ),
      linewidth = 1
    ) +

    geom_point(
      aes(
        color = padj,
        size = size
      )
    ) +

    geom_hline(
      yintercept = 0,
      color = "black"
    ) +

    coord_flip() +

    facet_grid(
      prettyname ~ .,
      switch = "y",
      labeller = labeller(
        prettyname = label_wrap_gen(
          width = pathway_label_wrap
        )
      )
    ) +

    scale_color_viridis_c(
      limits = c(
        0,
        padj_cap
      ),
      direction = -1,
      option = "viridis",
      end = 0.9,
      begin = 0.25
    ) +

    scale_x_continuous(
      breaks = NULL,
      expand = expansion(
        mult = 0.6
      )
    ) +

    scale_size_continuous(
      range = c(2, 6),
      breaks = size_breaks
    ) +

    theme_light(
      base_size = text_size
    ) +

    theme(

      plot.title = element_text(
        hjust = 0.7,
        face = "bold",
        size = text_size + 1
      ),

      plot.title.position = "plot",

      plot.caption = element_text(
        hjust = 0.5
      ),

      plot.caption.position = "plot",

      panel.border = element_rect(
        colour = "black"
      ),

      axis.ticks.x = element_line(
        color = "black"
      ),

      axis.ticks.y = element_blank(),

      axis.title.y = element_blank(),

      axis.text.y = element_blank(),

      strip.background = element_rect(
        fill = "grey90",
        color = "black"
      ),

      strip.text.y.left = element_text(
        colour = "black",
        face = "bold",
        size = text_size + 1,
        angle = 0,
        hjust = 1
      ),

      strip.placement = "outside",

      legend.key.height = unit(
        0.5,
        "cm"
      ),

      legend.location = "plot",

      legend.position = "left",

      legend.justification = "left",

      legend.box.just = "left",

      legend.box = "vertical",

      legend.title = element_text(
        size = text_size - 1
      ),

      legend.text = element_text(
        size = text_size - 1
      ),

      plot.margin = margin(
        0.5,
        0.2,
        0.5,
        1,
        "cm"
      )
    ) +

    labs(
      title = lolli_title,
      caption = lolli_caption,
      y = "Normalized enrichment score\n(NES)",
      color = "Adjusted\np-value",
      size = "Genes in\npathway"
    ) +

    guides(
      color = guide_colorbar(
        order = 1,
        direction = "vertical"
      ),

      size = guide_legend(
        order = 2,
        direction = "vertical"
      )
    )

  # ==========================================================================
  # RIGHT PANEL: VOLCANO
  # ==========================================================================

  volcano_df <- purrr::map_dfr(
    seq_len(n_path),
    function(i) {

      de_res %>%
        dplyr::mutate(
          prettyname = fgsea_res$prettyname[i],

          is_leading =
            .data[[label_col]] %in%
            unlist(
              fgsea_res$leadingEdge[[i]],
              use.names = FALSE
            )
        )
    }
  )

  volcano_df <- volcano_df %>%
    dplyr::mutate(
      direction = dplyr::case_when(

        !!sym(log2fc_col) > fc_thresh &
          !!sym(padj_col) < 0.05 ~ group1,

        !!sym(log2fc_col) < -fc_thresh &
          !!sym(padj_col) < 0.05 ~ group2,

        TRUE ~ "n.s."
      )
    )

  max_fc <- max(
    abs(
      volcano_df[[log2fc_col]]
    ),
    na.rm = TRUE
  )

  max_fc <- ceiling(
    max_fc
  )

  if (max_fc %% 2 != 0) {
    max_fc <- max_fc + 1
  }

  if (max_fc == 0) {
    max_fc <- 2
  }

  xlims <- c(
    -max_fc,
    max_fc
  )

  color_map <- setNames(
    c(
      "#FC8D62",
      "#56B4E9",
      "gray80"
    ),
    c(
      group1,
      group2,
      "n.s."
    )
  )

  bg <- volcano_df %>%
    dplyr::filter(
      !is_leading
    )

  le <- volcano_df %>%
    dplyr::filter(
      is_leading
    )

  volc_title <- paste0(
    "Differential gene expression",
    "  \n",
    "<span style='color:#308fc6;'>Enriched in ",
    group2,
    "</span>",
    "<span style='color:#ffffff;'>-------------------------------</span>",
    "<span style='color:#e16a3b;'>Enriched in ",
    group1,
    "</span>"
  )

  volc_caption <- paste0(
    "Leading edge genes from pathway are outlined with black circle."
  )

  p_volc <- ggplot(
    volcano_df,
    aes(
      x = !!sym(log2fc_col),
      y = -log10(!!sym(padj_col))
    )
  ) +

    geom_point(
      data = bg,
      aes(
        color = direction
      ),
      size = 0.8,
      alpha = 0.5
    ) +

    geom_point(
      data = le,
      aes(
        fill = direction
      ),
      shape = 21,
      color = "black",
      size = 2,
      stroke = 0.4
    ) +

    geom_hline(
      yintercept = -log10(0.05),
      lty = 2,
      color = "gray50"
    ) +

    geom_vline(
      xintercept = c(
        -fc_thresh,
        fc_thresh
      ),
      lty = 2,
      color = "gray50"
    ) +

    facet_grid(
      prettyname ~ .
    ) +

    scale_color_manual(
      values = color_map,
      guide = "none"
    ) +

    scale_fill_manual(
      values = color_map,
      guide = "none"
    ) +

    coord_cartesian(
      xlim = xlims,
      clip = "on"
    ) +

    theme_minimal(
      base_size = text_size
    ) +

    theme(

      plot.title = ggtext::element_markdown(
        hjust = 0.5,
        face = "bold",
        size = text_size + 1
      ),

      plot.caption = element_text(
        hjust = 0.5
      ),

      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.4
      ),

      strip.text.y = element_blank(),

      strip.background = element_blank(),

      axis.ticks.length.x = unit(
        0.15,
        "cm"
      ),

      axis.text.x = element_text(
        vjust = 2
      ),

      axis.title.x = element_text(
        margin = margin(
          t = -24
        )
      ),

      plot.margin = margin(
        0.5,
        1,
        0.1,
        0.2,
        "cm"
      )
    ) +

    labs(
      title = volc_title,
      caption = volc_caption,
      x = bquote(
        ~log[2] ~ "Fold Change"
      ),
      y = bquote(
        ~-log[10] ~ "(adjusted p-value)"
      )
    )

  # ==========================================================================
  # VOLCANO GENE LABELS
  # ==========================================================================

  gene_label_log2fc_thresh <-
    if (is.null(gene_label_log2fc_thresh)) {
      fc_thresh
    } else {
      gene_label_log2fc_thresh
    }

  if (
    nrow(le) > 0 &&
    !identical(
      top_n_gene_labels,
      0
    )
  ) {

    label_df <- le %>%
      dplyr::filter(
        !!sym(padj_col) < gene_label_padj_thresh,
        abs(
          !!sym(log2fc_col)
        ) > gene_label_log2fc_thresh
      )

    if (
      !is.null(top_n_gene_labels) &&
      nrow(label_df) > 0
    ) {

      label_df <- label_df %>%
        dplyr::group_by(
          prettyname
        ) %>%
        dplyr::slice_max(
          order_by = abs(
            !!sym(log2fc_col)
          ),
          n = top_n_gene_labels
        ) %>%
        dplyr::ungroup()
    }

    if (nrow(label_df) == 0) {

      message(
        sprintf(
          paste0(
            "No leading-edge genes pass padj < %.3g & ",
            "|log2FC| > %.3g -- no gene labels drawn."
          ),
          gene_label_padj_thresh,
          gene_label_log2fc_thresh
        )
      )

    } else {

      max_per_panel <-
        label_df %>%
        dplyr::count(
          prettyname
        ) %>%
        dplyr::pull(n) %>%
        max()

      if (max_per_panel > 40) {

        message(
          sprintf(
            paste0(
              "Note: up to %d significant leading-edge genes are being ",
              "labeled in a single facet. Consider setting ",
              "top_n_gene_labels to a smaller number if labels overlap too much."
            ),
            max_per_panel
          )
        )
      }

      p_volc <- p_volc +
        ggrepel::geom_text_repel(
          data = label_df,
          aes(
            label = !!sym(label_col)
          ),
          size = gene_label_size + 1.5,
          max.overlaps = Inf,
          min.segment.length = 0.1,
          segment.size = 0.25,
          segment.alpha = 0.6,
          box.padding = 0.25,
          point.padding = 0.1,
          force = 1,
          seed = 42
        )
    }
  }

  # ==========================================================================
  # RANKED GENE LIST FOR ENRICHMENT PLOT
  #
  # This uses log2FC as the ranking statistic, consistent with your fgsea
  # analysis.
  # ==========================================================================

  stats <- de_res[[log2fc_col]]

  names(stats) <- de_res[[label_col]]

  keep_stats <-
    !is.na(stats) &
    !is.na(names(stats)) &
    nzchar(names(stats))

  stats <- stats[
    keep_stats
  ]

  # Handle duplicate gene names.
  #
  # Keep the occurrence with the largest absolute log2FC.
  stats_df <- tibble::tibble(
    gene = names(stats),
    stat = as.numeric(stats)
  ) %>%
    dplyr::group_by(
      gene
    ) %>%
    dplyr::slice_max(
      order_by = abs(stat),
      n = 1,
      with_ties = FALSE
    ) %>%
    dplyr::ungroup()

  stats <- stats_df$stat

  names(stats) <- stats_df$gene

  # fgsea ranking: highest statistic first.
  stats <- sort(
    stats,
    decreasing = TRUE
  )

  # ==========================================================================
  # FGSEA-STYLE RUNNING ENRICHMENT
  #
  # IMPORTANT:
  # pathway_genes comes from the FULL pathway in `pathways`, NOT from
  # fgsea_res$leadingEdge.
  #
  # fgsea_res$leadingEdge is only used later to identify the leading-edge
  # genes that should receive colored ticks.
  # ==========================================================================

  gseaParam <- 1

  enrichment_df <- purrr::map_dfr(
    seq_len(n_path),
    function(i) {

      pathway_id <- as.character(
        fgsea_res$pathway[i]
      )

      # FULL pathway from MSigDB / supplied pathway object.
      pathway_genes <- unique(
        pathways[[pathway_id]]
      )

      pathway_genes <- as.character(
        pathway_genes
      )

      # Restrict pathway genes to genes actually present in ranked DE list.
      pathway_genes <- pathway_genes[
        pathway_genes %in% names(stats)
      ]

      N <- length(stats)

      hit <- names(stats) %in% pathway_genes

      Nh <- sum(hit)

      if (
        Nh == 0 ||
        Nh == N
      ) {
        return(NULL)
      }

      weights <- abs(
        stats[hit]
      )^gseaParam

      weights[
        !is.finite(weights)
      ] <- 0

      if (
        sum(weights) == 0
      ) {

        weights <- rep(
          1,
          Nh
        )
      }

      hit_increment <-
        weights / sum(weights)

      miss_increment <-
        1 / (N - Nh)

      running_es <- numeric(N)

      hit_counter <- 0

      for (j in seq_len(N)) {

        if (hit[j]) {

          hit_counter <- hit_counter + 1

          running_es[j] <-
            if (j == 1) {
              0
            } else {
              running_es[j - 1]
            }

          running_es[j] <-
            running_es[j] +
            hit_increment[hit_counter]

        } else {

          running_es[j] <-
            if (j == 1) {
              0
            } else {
              running_es[j - 1]
            }

          running_es[j] <-
            running_es[j] -
            miss_increment
        }
      }

      tibble::tibble(
        prettyname = fgsea_res$prettyname[i],
        pathway = pathway_id,
        rank = seq_len(N),
        gene = names(stats),
        stat = as.numeric(stats),
        is_pathway_gene = hit,
        running_es = running_es
      )
    }
  )

  # ==========================================================================
  # IDENTIFY LEADING-EDGE GENES
  #
  # These are the genes fgsea actually reported as belonging to the leading
  # edge. They are NOT used to calculate the running enrichment curve.
  # ==========================================================================

  if (nrow(enrichment_df) > 0) {

    leading_edge_lookup <- purrr::map_dfr(
      seq_len(n_path),
      function(i) {

        le_genes <- unique(
          unlist(
            fgsea_res$leadingEdge[[i]],
            use.names = FALSE
          )
        )

        if (length(le_genes) == 0) {

          return(
            tibble::tibble(
              prettyname = character(0),
              gene = character(0),
              is_leading_edge = logical(0)
            )
          )
        }

        tibble::tibble(
          prettyname = fgsea_res$prettyname[i],
          gene = le_genes,
          is_leading_edge = TRUE
        )
      }
    )

    enrichment_df <- enrichment_df %>%
      dplyr::left_join(
        leading_edge_lookup,
        by = c(
          "prettyname",
          "gene"
        )
      ) %>%
      dplyr::mutate(
        is_leading_edge =
          dplyr::coalesce(
            is_leading_edge,
            FALSE
          )
      )

    # ------------------------------------------------------------------------
    # DE direction/significance for coloring leading-edge genes.
    # ------------------------------------------------------------------------

    de_direction <- de_res %>%
      dplyr::transmute(
        gene = .data[[label_col]],
        de_log2fc = .data[[log2fc_col]],
        de_padj = .data[[padj_col]]
      ) %>%
      dplyr::group_by(
        gene
      ) %>%
      dplyr::slice_max(
        order_by = abs(de_log2fc),
        n = 1,
        with_ties = FALSE
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        direction = dplyr::case_when(

          de_log2fc > fc_thresh &
            de_padj < 0.05 ~ group1,

          de_log2fc < -fc_thresh &
            de_padj < 0.05 ~ group2,

          TRUE ~ "n.s."
        )
      ) %>%
      dplyr::select(
        gene,
        direction
      )

    enrichment_df <- enrichment_df %>%
      dplyr::left_join(
        de_direction,
        by = "gene"
      ) %>%
      dplyr::mutate(
        direction = dplyr::coalesce(
          direction,
          "n.s."
        )
      )
  }

  # ==========================================================================
  # THIRD PANEL: LEADING-EDGE / RUNNING ENRICHMENT PLOT
  # ==========================================================================

  if (
    nrow(enrichment_df) > 0
  ) {

    # All genes belonging to the complete pathway.
    pathway_hits <- enrichment_df %>%
      dplyr::filter(
        is_pathway_gene
      )

    # Only fgsea leading-edge genes.
    leading_hits <- enrichment_df %>%
      dplyr::filter(
        is_leading_edge
      )

    p_leading <- ggplot(
      enrichment_df,
      aes(
        x = rank,
        y = running_es
      )
    ) +

      # Zero line.
      geom_hline(
        yintercept = 0,
        color = "gray50",
        linewidth = 0.4
      ) +

      # Running enrichment curve.
      geom_line(
        color = "black",
        linewidth = 0.65
      ) +

      # All genes in the COMPLETE pathway.
      geom_rug(
        data = pathway_hits,
        sides = "b",
        color = "gray75",
        linewidth = 0.35,
        length = grid::unit(
          0.035,
          "npc"
        )
      ) +

      # Leading-edge genes highlighted according to their DE direction.
      geom_rug(
        data = leading_hits,
        aes(
          color = direction
        ),
        sides = "b",
        linewidth = 1.1,
        length = grid::unit(
          0.075,
          "npc"
        )
      ) +

      facet_grid(
        prettyname ~ .,
        scales = "free_y"
      ) +

      scale_color_manual(
        values = color_map,
        breaks = c(
          group1,
          group2,
          "n.s."
        ),
        drop = FALSE,
        name = NULL
      ) +

      theme_minimal(
        base_size = text_size
      ) +

      theme(

        panel.border = element_rect(
          colour = "black",
          fill = NA,
          linewidth = 0.4
        ),

        panel.grid.major.x = element_blank(),

        panel.grid.minor = element_blank(),

        panel.grid.major.y = element_line(
          color = "gray92",
          linewidth = 0.3
        ),

        strip.text.y = element_blank(),

        strip.background = element_blank(),

        axis.title.y = element_blank(),

        axis.text.y = element_blank(),

        axis.ticks.y = element_blank(),

        axis.ticks.length.x = unit(
          0.15,
          "cm"
        ),

        # Move the x-axis labels UP without changing the panel geometry.
        axis.text.x = element_text(
          vjust = 2
        ),

        axis.title.x = element_text(
          margin = margin(
            t = -24
          )
        ),

        legend.position = "right",

        legend.box = "vertical",

        legend.justification = "left",

        legend.text = element_text(
          size = text_size - 1
        ),

        legend.title = element_text(
          size = text_size - 1
        ),

        plot.title = element_text(
          hjust = 0.5,
          face = "bold",
          size = text_size + 1
        ),

        plot.caption = element_text(
          hjust = 0.5
        ),

        plot.margin = margin(
          0.5,
          0.5,
          0.1,
          0.2,
          "cm"
        )
      ) +

      labs(
        title = "Leading edge enrichment",
        caption = "Gray ticks = pathway genes; colored ticks = fgsea leading-edge genes.",
        x = "Rank in log2FC-sorted gene list",
        y = "Running enrichment score",
        color = "DE direction"
      )

  } else {

    p_leading <- ggplot() +

      annotate(
        "text",
        x = 0,
        y = 0,
        label = "No pathway genes found in ranked DE list",
        size = text_size / 3
      ) +

      theme_void(
        base_size = text_size
      ) +

      theme(

        plot.title = element_text(
          hjust = 0.5,
          face = "bold",
          size = text_size + 1
        ),

        plot.margin = margin(
          0.5,
          0.5,
          0.1,
          0.2,
          "cm"
        )
      ) +

      labs(
        title = "Leading edge enrichment"
      )
  }

  # ==========================================================================
  # COMBINE
  # ==========================================================================

  combo_title <- paste0(
    cell_type,
    ": ",
    gsub(
      "_",
      " ",
      comparison
    ),
    "\n"
  )

  combo <- p_lolli +
    patchwork::plot_spacer() +
    p_volc +
    p_leading +

    patchwork::plot_layout(
      widths = c(
        lollipop_width_ratio,
        0.1,
        volcano_width_ratio,
        3
      ),
      guides = "keep"
    ) +

    patchwork::plot_annotation(
      title = combo_title,
      theme = theme(
        plot.title = ggtext::element_markdown(
          hjust = 0.5,
          face = "bold",
          size = text_size + 4
        )
      )
    )

  # ==========================================================================
  # SAVE
  # ==========================================================================

  if (save) {

    if (
      identical(
        top_n_gene_labels,
        0
      ) ||
      nrow(le) == 0
    ) {

      max_genes_labeled <- 0

    } else {

      sig_le <- le %>%
        dplyr::filter(
          !!sym(padj_col) < gene_label_padj_thresh,
          abs(
            !!sym(log2fc_col)
          ) > gene_label_log2fc_thresh
        )

      genes_per_pathway <- if (
        nrow(sig_le) == 0
      ) {

        0

      } else {

        sig_le %>%
          dplyr::count(
            prettyname
          ) %>%
          dplyr::pull(n)
      }

      max_genes_labeled <- if (
        !is.null(top_n_gene_labels)
      ) {

        min(
          max(
            genes_per_pathway,
            0
          ),
          top_n_gene_labels
        )

      } else {

        max(
          genes_per_pathway,
          0
        )
      }
    }

    per_row_height <-
      0.55 +
      0.035 * max_genes_labeled

    if (is.null(height)) {

      height <- max(
        8,
        n_path *
          per_row_height +
          3
      )
    }

    if (is.null(width)) {

      width <- max(
        15,
        4.5 *
          (
            lollipop_width_ratio +
              volcano_width_ratio
          ) / 2 +
          4
      )
    }

    if (is.null(filename)) {

      out_dir <- gsub(" ", "_", file.path(
        fgsea_output_prefix,
        comparison,
        cell_type
      ))

      dir.create(
        out_dir,
        recursive = TRUE,
        showWarnings = FALSE
      )

      filename <- file.path(
        out_dir,
        sprintf(
          "%s__%s__%s__lollipop_volcano_combo",
          comparison,
          cell_type,
          pathway_name
        )
      )
    }

    if (
      exists(
        "plot_pdf_and_png",
        mode = "function"
      )
    ) {

      plot_pdf_and_png(
        plot = combo,
        filename = filename,
        caption = paste0("Pathway volcano combination plot (", basename(filename), "): differential expression volcano with genes of the selected pathways highlighted, next to the pathway enrichment results."),
        h = height,
        w = width,
        res = res
      )

    } else {

      grDevices::pdf(
        paste0(
          filename,
          ".pdf"
        ),
        height = height,
        width = width
      )

      print(combo)

      grDevices::dev.off()

      grDevices::png(
        paste0(
          filename,
          ".png"
        ),
        height = height,
        width = width,
        res = res,
        units = "in"
      )

      print(combo)

      grDevices::dev.off()
    }

    message(
      sprintf(
        "Saved combo plot to %s.pdf and %s.png",
        filename,
        filename
      )
    )
  }

  combo
}
