#!/opt/homebrew/bin/Rscript

suppressPackageStartupMessages({
  library(circlize)
  library(readr)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6) {
  stop("Usage: render_parental_synteny_panel_B.R <sample> <blocks.tsv> <sample_scaffolds.tsv> <parent_meta.tsv> <assignment.tsv> <outbase>", call. = FALSE)
}

sample_id <- args[[1]]
blocks_path <- args[[2]]
sample_scaf_path <- args[[3]]
parent_meta_path <- args[[4]]
assignment_path <- args[[5]]
outbase <- args[[6]]

spin_col <- "#1496d4"
quad_col <- "#e24a1c"
hybrid_col <- "#8f2d6b"
light_spin <- "#b6dff3"
light_quad <- "#f6c2b2"
light_hybrid <- "#d4a8c6"

blocks <- read_tsv(blocks_path, show_col_types = FALSE)
sample_scaf <- read_tsv(sample_scaf_path, show_col_types = FALSE)
parent_meta <- read_tsv(parent_meta_path, show_col_types = FALSE)
assignments <- read_tsv(assignment_path, show_col_types = FALSE) %>%
  filter(rbh_pass == 1, assigned_parent != "unassigned")

if (nrow(blocks) == 0) {
  stop("No syntenic blocks to render")
}

active_parent <- assignments %>%
  count(best_parent_contig, assigned_parent, sort = TRUE) %>%
  filter(n >= 5 | best_parent_contig %in% unique(blocks$parent_scaffold))

parent_scaf <- parent_meta %>%
  filter(seqid %in% unique(active_parent$best_parent_contig)) %>%
  group_by(seqid) %>%
  summarise(scaffold_length = max(end), parent_group = ifelse(startsWith(first(protein_id), "SPI__"), "spin-like", "quad-like"), .groups = "drop") %>%
  rename(scaffold = seqid)

parent_scaf <- parent_scaf %>%
  arrange(parent_group, desc(scaffold_length), scaffold) %>%
  mutate(short_id = sub("^.*?(\\d{2,3})\\.1$", "\\1", scaffold),
         label = case_when(
           parent_group == "spin-like" ~ paste0("S", short_id),
           TRUE ~ paste0("Q", short_id)
         ))

hybrid_blocks <- blocks %>%
  arrange(sample_scaffold, start_pos, end_pos) %>%
  mutate(
    sector = block_id,
    segment_length = pmax(end_pos - start_pos + 1, n_genes * 1800),
    start = 0,
    end = segment_length,
    group = "hybrid",
    label = ""
  )

all_sectors <- bind_rows(
  parent_scaf %>% transmute(sector = scaffold, start = 0, end = scaffold_length, group = parent_group, label = label),
  hybrid_blocks %>% transmute(sector = sector, start = start, end = end, group = group, label = label)
)

parent_order <- c(parent_scaf %>% filter(parent_group == "quad-like") %>% pull(scaffold),
                  parent_scaf %>% filter(parent_group == "spin-like") %>% pull(scaffold))
sector_order <- c(parent_order, hybrid_blocks$sector)
gap_after <- c(
  rep(1.1, max(sum(parent_scaf$parent_group == "quad-like") - 1, 0)),
  5,
  rep(1.1, max(sum(parent_scaf$parent_group == "spin-like") - 1, 0)),
  9,
  rep(0.45, max(nrow(hybrid_blocks) - 1, 0)),
  12
)
if (length(gap_after) != length(sector_order)) {
  gap_after <- rep(1.2, length(sector_order))
}

grid_col <- c(
  setNames(ifelse(all_sectors$group == "quad-like", quad_col, ifelse(all_sectors$group == "spin-like", spin_col, hybrid_col)), all_sectors$sector)
)

tile_df <- bind_rows(
  assignments %>%
    filter(best_parent_contig %in% parent_scaf$scaffold) %>%
    transmute(sector = best_parent_contig, x1 = best_parent_start, x2 = best_parent_end, group = assigned_parent)
)

plot_one <- function(device_fun, file_path, width, height, res = NULL) {
  if (is.null(res)) {
    device_fun(file_path, width = width, height = height, family = "Helvetica", bg = "white")
  } else {
    device_fun(file_path, width = width, height = height, res = res, bg = "white")
  }
  circos.clear()
  circos.par(start.degree = 110, gap.after = gap_after, track.margin = c(0.002, 0.002), cell.padding = c(0, 0, 0, 0))
  circos.initialize(factors = all_sectors$sector, xlim = as.matrix(all_sectors[, c("start", "end")]))

  circos.trackPlotRegion(
    ylim = c(0, 1),
    track.height = 0.062,
    bg.border = NA,
    panel.fun = function(x, y) {
      sector <- get.cell.meta.data("sector.index")
      xlim <- get.cell.meta.data("xlim")
      circos.rect(xlim[1], 0, xlim[2], 1, col = grid_col[[sector]], border = "white", lwd = 1.2)
      lab <- all_sectors$label[match(sector, all_sectors$sector)]
      is_parent <- sector %in% parent_scaf$scaffold
      if (is_parent) {
        circos.text(mean(xlim), 1.12, labels = lab, facing = "clockwise", niceFacing = TRUE, cex = 0.36, col = grid_col[[sector]], font = 2)
      }
    }
  )

  circos.trackPlotRegion(
    ylim = c(0, 1),
    track.height = 0.018,
    bg.border = NA,
    panel.fun = function(x, y) {
      sector <- get.cell.meta.data("sector.index")
      xlim <- get.cell.meta.data("xlim")
      n_ticks <- 10
      ticks <- seq(xlim[1], xlim[2], length.out = n_ticks)
      for (tx in ticks) {
        circos.segments(tx, 0, tx, 0.18, col = "#bbbbbb", lwd = 0.3)
      }
    }
  )

  circos.trackPlotRegion(
    ylim = c(0, 1),
    track.height = 0.028,
    bg.border = NA,
    panel.fun = function(x, y) {
      sector <- get.cell.meta.data("sector.index")
      xlim <- get.cell.meta.data("xlim")
      base_fill <- if (sector %in% parent_scaf$scaffold) {
        if (grid_col[[sector]] == quad_col) light_quad else light_spin
      } else {
        light_hybrid
      }
      circos.rect(xlim[1], 0, xlim[2], 1, col = base_fill, border = NA)
      td <- tile_df %>% filter(sector == !!sector)
      if (nrow(td) > 0) {
        for (i in seq_len(nrow(td))) {
          col <- ifelse(td$group[i] == "spin-like", adjustcolor(spin_col, alpha.f = 0.30), adjustcolor(quad_col, alpha.f = 0.30))
          circos.rect(td$x1[i], 0.05, td$x2[i], 0.95, col = col, border = NA)
        }
      }
    }
  )

  for (i in seq_len(nrow(blocks))) {
    b <- blocks[i, ]
    hybrid_len <- hybrid_blocks$end[match(b$block_id, hybrid_blocks$sector)]
    col <- ifelse(b$assigned_parent == "spin-like", adjustcolor(spin_col, alpha.f = 0.80), adjustcolor(quad_col, alpha.f = 0.80))
    circos.link(b$block_id, c(0, hybrid_len), b$parent_scaffold, c(b$parent_start, b$parent_end), col = col, border = NA, rou1 = 0.77, rou2 = 0.77)
  }

  title(main = paste0("B  ", sample_id, " parental syntenic blocks"), cex.main = 1.16, line = 0.1, font.main = 2)
  mtext(paste0("Blocks: >=", min(blocks$n_genes), " genes; parental sides show scaffold segments; hybrid side shows syntenic blocks"), side = 3, line = -0.8, cex = 0.74, col = "#666666")
  mtext("A. quadrilineatus-like", side = 3, at = 0.19, line = -1.9, cex = 0.84, col = quad_col, font = 2)
  mtext("A. spinulosporus-like", side = 3, at = 0.80, line = -1.9, cex = 0.84, col = spin_col, font = 2)
  mtext(sample_id, side = 1, at = 0.5, line = -1.2, cex = 0.86, col = hybrid_col, font = 2)
  legend("bottomleft", legend = c("A. quadrilineatus-like block", "A. spinulosporus-like block", "assigned-gene density track", sample_id), fill = c(quad_col, spin_col, "#d8d8d8", hybrid_col), border = NA, bty = "n", cex = 0.74)
  circos.clear()
  dev.off()
}

plot_one(pdf, paste0(outbase, ".pdf"), 8.5, 8.5)
plot_one(svg, paste0(outbase, ".svg"), 8.5, 8.5)
plot_one(png, paste0(outbase, ".png"), 2550, 2550, 300)
