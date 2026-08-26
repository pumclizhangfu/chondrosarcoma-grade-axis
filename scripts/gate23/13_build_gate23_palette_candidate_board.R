#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(png)
  library(grid)
})

root <- normalizePath(".", mustWork = TRUE)
fig_dir <- file.path(root, "figures/gate23/publication_v7_candidates")
files <- file.path(
  fig_dir,
  paste0(
    "G23_F05_perturbation_activity_heatmap_editorial_",
    c("brbg", "puor", "prgn"), "_candidate.png"
  )
)
stopifnot(all(file.exists(files)))
imgs <- lapply(files, png::readPNG)
labels <- c(
  "A  BrBG  |  teal - white - brown",
  "B  PuOr  |  purple - white - orange",
  "C  PRGn  |  green - white - plum"
)

out <- file.path(fig_dir, "G23_F05_palette_candidates_comparison_board.png")
grDevices::png(out, width = 5100, height = 2300, res = 300, bg = "white")
grid.newpage()
pushViewport(viewport(layout = grid.layout(
  nrow = 2, ncol = 3,
  heights = unit.c(unit(8, "mm"), unit(1, "null")),
  widths = unit(rep(1, 3), "null")
)))
for (i in seq_along(imgs)) {
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = i))
  grid.text(
    labels[i], x = unit(0.5, "npc"), y = unit(0.46, "npc"),
    gp = gpar(fontfamily = "Helvetica", fontsize = 10, fontface = "bold")
  )
  popViewport()
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = i))
  grid.raster(imgs[[i]], width = unit(1, "npc"), height = unit(1, "npc"),
              interpolate = TRUE)
  popViewport()
}
popViewport()
grDevices::dev.off()
message(out)
