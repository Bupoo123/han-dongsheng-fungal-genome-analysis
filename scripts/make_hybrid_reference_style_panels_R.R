#!/opt/homebrew/bin/Rscript

suppressPackageStartupMessages({
  library(ape)
  library(circlize)
  library(dplyr)
  library(ggplot2)
  library(ggtree)
  library(jsonlite)
  library(patchwork)
  library(readr)
  library(stringr)
  library(tibble)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: make_hybrid_reference_style_panels_R.R <analysis_dir> <outdir>", call. = FALSE)
}

analysis_dir <- normalizePath(args[[1]], mustWork = TRUE)
outdir <- normalizePath(args[[2]], mustWork = FALSE)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

colors <- c(
  c43 = "#c43d4b",
  c48 = "#2f6db3",
  alatus = "#6b8e23",
  spin = "#2c9f90",
  quad = "#c9831f",
  nid = "#2f8f4f",
  branch = "#9a9a9a",
  support = "#56667a"
)

save_multi <- function(plot_obj, outbase, width, height) {
  ggsave(paste0(outbase, ".png"), plot_obj, width = width, height = height, dpi = 300, bg = "white")
  ggsave(paste0(outbase, ".pdf"), plot_obj, width = width, height = height, bg = "white")
  ggsave(paste0(outbase, ".svg"), plot_obj, width = width, height = height, bg = "white")
}

read_busco_summary <- function(path) {
  payload <- fromJSON(path)
  one_line <- payload$results$one_line_summary
  dup_pct <- as.numeric(str_match(one_line, "D:([0-9.]+)%")[, 2])
  n_busco <- as.numeric(str_match(one_line, "n:([0-9]+)")[, 2])
  tibble(duplicated_pct = dup_pct, n_busco = n_busco)
}

fasta_size_mb <- function(path) {
  lines <- readLines(path, warn = FALSE)
  seq_lines <- lines[!startsWith(lines, ">")]
  sum(nchar(seq_lines)) / 1e6
}

build_panel_a <- function() {
  refset <- read_tsv(file.path(analysis_dir, "05_tables", "busco_parental_reference_set.tsv"), show_col_types = FALSE)
  targets <- tribble(
    ~assembly_accession, ~species_group, ~display_label,
    "C43", "A. latus hybrids", "C43",
    "C48", "A. latus hybrids", "C48",
    "GCA_013305935.1", "A. latus hybrids", "MO46149",
    "GCA_003574815.1", "A. spinulosporus", "Spi2395",
    "GCA_013305525.1", "A. quadrilineatus", "Qua201",
    "GCA_000011425.1", "A. nidulans", "A4"
  )
  palette <- c(
    "A. latus hybrids" = "#8f2d6b",
    "A. spinulosporus" = colors[["spin"]],
    "A. quadrilineatus" = colors[["quad"]],
    "A. nidulans" = "#7a7a7a"
  )

  df <- targets %>%
    left_join(refset, by = "assembly_accession") %>%
    rowwise() %>%
    mutate(
      fasta_abs = ifelse(startsWith(fasta_path, "/"), fasta_path, file.path(getwd(), fasta_path)),
      summary_path = case_when(
        assembly_accession %in% c("C43", "C48", "GCA_013305935.1", "GCA_000011425.1") ~
          file.path(analysis_dir, "01_busco", "raw", assembly_accession, "run_eurotiomycetes_odb10", "short_summary.json"),
        TRUE ~
          file.path(analysis_dir, "01_busco", "parental_panelA_raw", assembly_accession, "run_eurotiomycetes_odb10", "short_summary.json")
      ),
      assembly_mb = fasta_size_mb(fasta_abs)
    ) %>%
    ungroup()

  busco_stats <- bind_rows(lapply(df$summary_path, read_busco_summary))
  df <- bind_cols(df, busco_stats) %>%
    mutate(duplicated_count_k = duplicated_pct * n_busco / 100 / 1000)
  label_df <- df %>% filter(assembly_accession %in% c("C43", "C48", "GCA_013305935.1"))

  if (!requireNamespace("scatterplot3d", quietly = TRUE)) {
    stop("Package 'scatterplot3d' is required for panel A")
  }

  png(file.path(outdir, "panel_A_hybrid_overview.png"), width = 2400, height = 1800, res = 300, bg = "white")
  par(mar = c(4, 4, 3.5, 1), family = "Helvetica")
  s3d <- scatterplot3d::scatterplot3d(
    x = df$assembly_mb,
    y = df$duplicated_count_k,
    z = df$duplicated_pct,
    pch = 16,
    color = unname(palette[df$species_group]),
    angle = 52,
    grid = TRUE,
    box = TRUE,
    xlab = "Assembly size (Mb)",
    ylab = "Duplicated BUSCO count (x10^3)",
    zlab = "Duplicated BUSCOs (%)",
    main = "A  Hybrid Genome Overview",
    cex.lab = 0.9,
    cex.axis = 0.8
  )
  coords <- s3d$xyz.convert(label_df$assembly_mb, label_df$duplicated_count_k, label_df$duplicated_pct)
  text(coords$x, coords$y, labels = label_df$display_label, pos = 4, cex = 0.72, col = unname(palette[label_df$species_group]), xpd = TRUE)
  legend("topleft", legend = names(palette), col = unname(palette), pch = 16, bty = "n", cex = 0.8)
  mtext("Assembly size, duplicated BUSCO count, and duplicated BUSCO percentage", side = 3, line = 0.2, cex = 0.75, col = "#555555")
  text(x = 30.5, y = 1.2, labels = "haploid references", cex = 0.65, col = "#666666", pos = 4)
  dev.off()

  pdf(file.path(outdir, "panel_A_hybrid_overview.pdf"), width = 8.5, height = 6.2, family = "Helvetica", bg = "white")
  par(mar = c(4, 4, 3.5, 1), family = "Helvetica")
  s3d <- scatterplot3d::scatterplot3d(
    x = df$assembly_mb,
    y = df$duplicated_count_k,
    z = df$duplicated_pct,
    pch = 16,
    color = unname(palette[df$species_group]),
    angle = 52,
    grid = TRUE,
    box = TRUE,
    xlab = "Assembly size (Mb)",
    ylab = "Duplicated BUSCO count (x10^3)",
    zlab = "Duplicated BUSCOs (%)",
    main = "A  Hybrid Genome Overview",
    cex.lab = 0.9,
    cex.axis = 0.8
  )
  coords <- s3d$xyz.convert(label_df$assembly_mb, label_df$duplicated_count_k, label_df$duplicated_pct)
  text(coords$x, coords$y, labels = label_df$display_label, pos = 4, cex = 0.72, col = unname(palette[label_df$species_group]), xpd = TRUE)
  legend("topleft", legend = names(palette), col = unname(palette), pch = 16, bty = "n", cex = 0.8)
  mtext("Assembly size, duplicated BUSCO count, and duplicated BUSCO percentage", side = 3, line = 0.2, cex = 0.75, col = "#555555")
  text(x = 30.5, y = 1.2, labels = "haploid references", cex = 0.65, col = "#666666", pos = 4)
  dev.off()
}

build_panel_b <- function() {
  assign <- read_tsv(file.path(analysis_dir, "05_tables", "busco_parental_assignment.tsv"), show_col_types = FALSE)
  sample_defs <- list(
    list(id = "C43", title = "B1  C43 Count-Weighted Parental Chord", col1 = "C43_copy1_parent", col2 = "C43_copy2_parent", out = "panel_B_C43_parental_chord"),
    list(id = "C48", title = "B2  C48 Count-Weighted Parental Chord", col1 = "C48_copy1_parent", col2 = "C48_copy2_parent", out = "panel_B_C48_parental_chord")
  )

  for (cfg in sample_defs) {
    links <- bind_rows(
      assign %>% transmute(locus, sample_copy = paste0(locus, " c1"), parent = .data[[cfg$col1]], copy_order = 1L),
      assign %>% transmute(locus, sample_copy = paste0(locus, " c2"), parent = .data[[cfg$col2]], copy_order = 2L)
    ) %>%
      mutate(
        parent = recode(parent, "spinulosporus-like" = "spin-like", "quadrilineatus-like" = "quad-like")
      ) %>%
      arrange(copy_order, parent, locus)

    from_df <- links %>% transmute(from = sample_copy, to = parent, value = 1)
    parent_counts <- links %>% count(parent, name = "n")
    grid_col <- c(
      setNames(ifelse(links$parent == "spin-like", "#86c2e5", "#efb19f"), links$sample_copy),
      "spin-like" = "#1496d4",
      "quad-like" = "#f24c15"
    )
    sector_order <- c("spin-like", "quad-like", links$sample_copy)
    gap_after <- c(12, 20, rep(1.6, nrow(links) - 1), 8)
    names(gap_after) <- sector_order

    draw_chord <- function(device_fun, file_path, width, height, res = NULL) {
      if (is.null(res)) {
        device_fun(file_path, width = width, height = height, family = "Helvetica", bg = "white")
      } else {
        device_fun(file_path, width = width, height = height, res = res, bg = "white")
      }
      circos.clear()
      circos.par(gap.after = gap_after, start.degree = 96)
      par(mar = c(1.2, 1.2, 2.4, 1.2), family = "Helvetica")
      chordDiagram(
        x = from_df,
        order = sector_order,
        directional = 0,
        annotationTrack = "grid",
        transparency = 0.18,
        grid.col = grid_col,
        col = ifelse(from_df$to == "spin-like", "#7fb8de", "#efb19f"),
        preAllocateTracks = list(track.height = 0.12)
      )
      circos.trackPlotRegion(
        track.index = 1,
        panel.fun = function(x, y) {
          sector_name <- get.cell.meta.data("sector.index")
          xcenter <- get.cell.meta.data("xcenter")
          ylim <- get.cell.meta.data("ylim")
          if (sector_name %in% c("spin-like", "quad-like")) {
            total_count <- parent_counts$n[parent_counts$parent == sector_name][[1]]
            label_col <- ifelse(sector_name == "spin-like", "#1496d4", "#f24c15")
            circos.text(
              x = xcenter,
              y = ylim[2] + 0.28,
              labels = paste0(sector_name, "\n(n=", total_count, ")"),
              facing = "clockwise",
              niceFacing = TRUE,
              adj = c(0, 0.5),
              cex = 0.82,
              col = label_col,
              font = 2
            )
          }
        },
        bg.border = NA
      )
      title(main = cfg$title, cex.main = 1.32, font.main = 2, line = 0.4)
      mtext(paste0("All BUSCO loci for ", cfg$id, "; each ribbon represents one locus-copy assignment"), side = 3, line = -0.4, cex = 0.9, col = "#666666")
      legend(
        "bottomleft",
        legend = c("spin-like locus copy", "quad-like locus copy"),
        fill = c("#86c2e5", "#efb19f"),
        border = NA,
        bty = "n",
        cex = 0.8,
        inset = c(0.02, 0.04)
      )
      mtext(cfg$id, side = 1, line = -1.1, at = 0.81, cex = 0.82, col = "#666666")
      circos.clear()
      dev.off()
    }

    draw_chord(pdf, file.path(outdir, paste0(cfg$out, ".pdf")), width = 7.8, height = 6.6)
    draw_chord(svg, file.path(outdir, paste0(cfg$out, ".svg")), width = 7.8, height = 6.6)
    draw_chord(png, file.path(outdir, paste0(cfg$out, ".png")), width = 2340, height = 1980, res = 300)
  }
}

short_tip_label <- function(label) {
  case_when(
    label == "C43_copy1" ~ "C43 c1",
    label == "C43_copy2" ~ "C43 c2",
    label == "C48_copy1" ~ "C48 c1",
    label == "C48_copy2" ~ "C48 c2",
    label == "GCA_013305935.1_copy1" ~ "MO46149 c1",
    label == "GCA_013305935.1_copy2" ~ "MO46149 c2",
    label == "GCA_003574815.1_copy1" ~ "Spi2395 c1",
    label == "GCA_013305485.1_copy1" ~ "Spi4060 c1",
    label == "GCA_041684855.1_copy1" ~ "Spi4855 c1",
    label == "GCA_013305525.1_copy1" ~ "Qua201 c1",
    label == "GCA_041684375.1_copy1" ~ "Qua4375 c1",
    label == "GCA_041684395.1_copy1" ~ "Qua4395 c1",
    label == "GCA_000011425.1_copy1" ~ "A4 c1",
    label == "GCA_000149205.2_copy1" ~ "A4b c1",
    TRUE ~ label
  )
}

tip_group <- function(label) {
  case_when(
    str_detect(label, "^C43") ~ "C43",
    str_detect(label, "^C48") ~ "C48",
    str_detect(label, "^GCA_013305935.1") ~ "A. latus control",
    str_detect(label, "003574815|013305485|041684855") ~ "A. spinulosporus",
    str_detect(label, "013305525|041684375|041684395") ~ "A. quadrilineatus",
    str_detect(label, "000011425|000149205") ~ "A. nidulans background",
    TRUE ~ "Other"
  )
}

tip_color <- function(group) {
  case_when(
    group == "C43" ~ colors[["c43"]],
    group == "C48" ~ colors[["c48"]],
    group == "A. latus control" ~ colors[["alatus"]],
    group == "A. spinulosporus" ~ colors[["spin"]],
    group == "A. quadrilineatus" ~ colors[["quad"]],
    group == "A. nidulans background" ~ colors[["nid"]],
    TRUE ~ "#555555"
  )
}

build_single_tree <- function(locus, panel_index) {
  tree_path <- file.path(analysis_dir, "01_busco", "parental_hybrid", "main_build", "loci", locus, paste0(locus, ".treefile"))
  tree <- read.tree(tree_path)
  outgroup <- c("GCA_000011425.1_copy1", "GCA_000149205.2_copy1")
  keep_outgroup <- intersect(outgroup, tree$tip.label)
  if (length(keep_outgroup) > 0) {
    tree <- root(tree, outgroup = keep_outgroup, resolve.root = TRUE)
  }
  tree <- ladderize(tree, right = FALSE)
  label_df <- tibble(label = tree$tip.label) %>%
    mutate(group = tip_group(label), col = tip_color(group), short_label = short_tip_label(label))

  p <- ggtree(tree, size = 0.35, color = colors[["branch"]]) %<+% label_df +
    geom_tippoint(aes(color = group), size = 2.1) +
    geom_tiplab(aes(label = short_label, color = group), size = 2.9, align = TRUE, linetype = NA, offset = max(tree$edge.length, na.rm = TRUE) * 0.22) +
    scale_color_manual(values = c(
      "C43" = colors[["c43"]],
      "C48" = colors[["c48"]],
      "A. latus control" = colors[["alatus"]],
      "A. spinulosporus" = colors[["spin"]],
      "A. quadrilineatus" = colors[["quad"]],
      "A. nidulans background" = colors[["nid"]],
      "Other" = "#555555"
    )) +
    ggtitle(paste0(panel_index, "  ", locus)) +
    xlim(0, max(tree$edge.length, na.rm = TRUE) * 3.8) +
    theme_tree2() +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 10, face = "bold"),
      plot.margin = margin(4, 8, 4, 4)
    )
  p
}

build_panel_c <- function() {
  loci <- c("100165at147545", "10018at147545", "100292at147545")
  plots <- Map(build_single_tree, loci, c("1", "2", "3"))
  combined <- wrap_plots(plots, ncol = 1) +
    plot_annotation(
      title = "C  Representative BUSCO Parental Trees",
      subtitle = "Three loci showing C43/C48 copies clustering with different parental branches",
      theme = theme(
        plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 10, colour = "#666666")
      )
    )
  save_multi(combined, file.path(outdir, "panel_C_busco_parental_trees"), width = 8.6, height = 10.2)
}

build_panel_a()
build_panel_b()
build_panel_c()
