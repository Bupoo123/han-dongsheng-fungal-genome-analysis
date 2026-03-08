#!/opt/homebrew/bin/Rscript

suppressPackageStartupMessages({
  library(circlize)
  library(readr)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: render_heavy_macrosynteny_panel_B.R <sample>", call. = FALSE)
}

sample_id <- args[[1]]
root <- "/Users/bupoo/Github/知识库/韩东升项目"
blocks_path <- file.path(root, "output/analysis/c43_c48/09_heavy_macrosynteny/blocks", paste0(sample_id, ".display_blocks.tsv"))
strict_blocks_path <- file.path(root, "output/analysis/c43_c48/09_heavy_macrosynteny/blocks", paste0(sample_id, ".strict_blocks.tsv"))
assign_path <- file.path(root, "output/analysis/c43_c48/09_heavy_macrosynteny/orthology", paste0(sample_id, ".parent_assignment_heavy.tsv"))
parent_meta_path <- file.path(root, "output/analysis/c43_c48/09_heavy_macrosynteny/annotations", "annotation_manifest.tsv")
outbase <- file.path(root, "output/analysis/c43_c48/09_heavy_macrosynteny/figures", paste0("panel_B_", sample_id, "_heavy"))

spin_col <- "#1c91d0"
quad_col <- "#e24b1b"
hybrid_col <- "#8f2d6b"
light_spin <- "#d7edf8"
light_quad <- "#f7d5ca"
light_hybrid <- "#dfc0d3"

blocks <- read_tsv(blocks_path, show_col_types = FALSE)
assignments <- read_tsv(assign_path, show_col_types = FALSE)
parent_meta <- read_tsv(parent_meta_path, show_col_types = FALSE)

assignments <- assignments %>%
  filter(display_parent != "unassigned")

if (nrow(blocks) == 0) {
  stop("No display blocks to render")
}

blocks <- blocks %>%
  mutate(
    render_class = ifelse(as.numeric(n_genes) >= 8 & as.numeric(support_score) >= 0.8, "strict_like", "display_like")
  )

parent_scaf <- assignments %>%
  count(best_parent_contig, display_parent, sort = TRUE) %>%
  filter(n >= 8 | best_parent_contig %in% unique(blocks$parent_scaffold)) %>%
  rename(scaffold = best_parent_contig, parent_group = display_parent) %>%
  left_join(parent_meta %>% group_by(seqid) %>% summarise(scaffold_length = max(end), .groups = "drop"), by = c("scaffold" = "seqid")) %>%
  distinct(scaffold, .keep_all = TRUE) %>%
  arrange(parent_group, desc(scaffold_length), scaffold) %>%
  mutate(short_id = sub("^.*?(\\d{2,3})\\.1$", "\\1", scaffold),
         label = ifelse(parent_group == "spin-like", paste0("S", short_id), paste0("Q", short_id)),
         show_label = n >= 15)

hybrid_blocks <- blocks %>%
  arrange(sample_scaffold, sample_start, sample_end) %>%
  mutate(
    sector = block_id,
    raw_span = pmax(sample_end - sample_start + 1, n_genes * 1800),
    group = "hybrid",
    label = ""
  )

min_sqrt <- min(sqrt(hybrid_blocks$raw_span))
max_sqrt <- max(sqrt(hybrid_blocks$raw_span))
hybrid_blocks <- hybrid_blocks %>%
  mutate(
    scaled_len = ifelse(
      max_sqrt > min_sqrt,
      2800 + 7200 * ((sqrt(raw_span) - min_sqrt) / (max_sqrt - min_sqrt)),
      6000
    ),
    start = 0,
    end = round(scaled_len)
  )

all_sectors <- bind_rows(
  parent_scaf %>% transmute(sector = scaffold, start = 0, end = scaffold_length, group = parent_group, label = label),
  hybrid_blocks %>% transmute(sector = sector, start = start, end = end, group = group, label = label)
)

quad_order <- parent_scaf %>% filter(parent_group == "quad-like") %>% pull(scaffold)
spin_order <- parent_scaf %>% filter(parent_group == "spin-like") %>% pull(scaffold)
sector_order <- c(quad_order, hybrid_blocks$sector, spin_order)
gap_after <- c(
  rep(1.0, max(length(quad_order) - 1, 0)),
  8,
  rep(0.35, max(nrow(hybrid_blocks) - 1, 0)),
  8,
  rep(1.0, max(length(spin_order) - 1, 0)),
  12
)
if (length(gap_after) != length(sector_order)) {
  gap_after <- rep(0.8, length(sector_order))
}

grid_col <- c(setNames(ifelse(all_sectors$group == "quad-like", quad_col, ifelse(all_sectors$group == "spin-like", spin_col, hybrid_col)), all_sectors$sector))

tile_df <- bind_rows(
  assignments %>%
    filter(best_parent_contig %in% parent_scaf$scaffold) %>%
    transmute(sector = best_parent_contig, x1 = best_parent_start, x2 = best_parent_end, group = display_parent)
)

hybrid_tile_df <- hybrid_blocks %>%
  transmute(sector = sector, x1 = 0, x2 = end, group = parent_group)

plot_one <- function(device_fun, file_path, width, height, res = NULL) {
  if (is.null(res)) {
    device_fun(file_path, width = width, height = height, family = "Helvetica", bg = "white")
  } else {
    device_fun(file_path, width = width, height = height, res = res, bg = "white")
  }

  circos.clear()
  circos.par(start.degree = 40, gap.after = gap_after, track.margin = c(0.002, 0.002), cell.padding = c(0, 0, 0, 0))
  circos.initialize(factors = all_sectors$sector, xlim = as.matrix(all_sectors[, c("start", "end")]))

  circos.trackPlotRegion(
    ylim = c(0, 1), track.height = 0.06, bg.border = NA,
    panel.fun = function(x, y) {
      sector <- get.cell.meta.data("sector.index")
      xlim <- get.cell.meta.data("xlim")
      circos.rect(xlim[1], 0, xlim[2], 1, col = grid_col[[sector]], border = "white", lwd = 1.0)
      if (sector %in% parent_scaf$scaffold) {
        row <- parent_scaf[parent_scaf$scaffold == sector, , drop = FALSE]
        if (nrow(row) > 0 && isTRUE(row$show_label[[1]])) {
          lab <- row$label[[1]]
          circos.text(mean(xlim), 1.08, labels = lab, facing = "clockwise", niceFacing = TRUE, cex = 0.32, col = grid_col[[sector]], font = 2)
        }
      }
    }
  )

  circos.trackPlotRegion(
    ylim = c(0, 1), track.height = 0.024, bg.border = NA,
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
      if (!(sector %in% parent_scaf$scaffold)) {
        hd <- hybrid_tile_df %>% filter(sector == !!sector)
        if (nrow(hd) > 0) {
          col <- ifelse(hd$group[1] == "spin-like", adjustcolor(spin_col, alpha.f = 0.42), adjustcolor(quad_col, alpha.f = 0.42))
          circos.rect(hd$x1[1], 0.05, hd$x2[1], 0.95, col = col, border = NA)
        }
      }
      if (nrow(td) > 0) {
        for (i in seq_len(nrow(td))) {
          col <- ifelse(td$group[i] == "spin-like", adjustcolor(spin_col, alpha.f = 0.24), adjustcolor(quad_col, alpha.f = 0.24))
          circos.rect(td$x1[i], 0.05, td$x2[i], 0.95, col = col, border = NA)
        }
      }
    }
  )

  for (i in seq_len(nrow(blocks))) {
    b <- blocks[i, ]
    hybrid_len <- hybrid_blocks$end[match(b$block_id, hybrid_blocks$sector)]
    if (b$render_class == "strict_like") {
      col <- ifelse(b$parent_group == "spin-like", adjustcolor(spin_col, alpha.f = 0.76), adjustcolor(quad_col, alpha.f = 0.76))
      circos.link(b$block_id, c(0, hybrid_len), b$parent_scaffold, c(b$parent_start, b$parent_end), col = col, border = NA, rou1 = 0.77, rou2 = 0.77)
    } else {
      center <- hybrid_len / 2
      pcenter <- (b$parent_start + b$parent_end) / 2
      col <- ifelse(b$parent_group == "spin-like", adjustcolor(spin_col, alpha.f = 0.18), adjustcolor(quad_col, alpha.f = 0.18))
      circos.link(b$block_id, c(center, center + 1), b$parent_scaffold, c(pcenter, pcenter + 1), col = col, border = NA, rou1 = 0.765, rou2 = 0.765)
    }
  }

  title(main = paste0("B  ", sample_id, " high-coverage parental macrosynteny"), cex.main = 1.12, line = 0.2, font.main = 2)
  mtext("Display blocks from heavy parent assignment", side = 3, line = -0.8, cex = 0.68, col = "#666666")
  mtext("A. quadrilineatus-like", side = 3, at = 0.22, line = -1.9, cex = 0.84, col = quad_col, font = 2)
  mtext("A. spinulosporus-like", side = 3, at = 0.78, line = -1.9, cex = 0.84, col = spin_col, font = 2)
  mtext(sample_id, side = 1, at = 0.5, line = -1.0, cex = 0.86, col = hybrid_col, font = 2)
  legend("bottomleft", legend = c("A. quadrilineatus-like block", "A. spinulosporus-like block", "assignment density track", sample_id), fill = c(quad_col, spin_col, "#d8d8d8", hybrid_col), border = NA, bty = "n", cex = 0.72)
  circos.clear()
  dev.off()
}

plot_one(pdf, paste0(outbase, ".pdf"), 8.5, 8.5)
plot_one(svg, paste0(outbase, ".svg"), 8.5, 8.5)
plot_one(png, paste0(outbase, ".png"), 2550, 2550, 300)
