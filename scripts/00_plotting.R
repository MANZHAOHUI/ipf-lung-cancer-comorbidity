# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Shared plotting component
#
# Usage:
#   source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
#   p <- ggplot(...) + theme_paper()
#   save_fig(p, "fig01_cohort_overview", width = 7, height = 4.5)
#
# Every call produces two files:
#   <name>.png  -- 600 dpi, rendered with ragg (text and lines clearly better than the default device)
#   <name>.pdf  -- vector, via cairo_pdf, lossless for submission and zooming
# and appends file name, size, generating script and time to figures/figure_manifest.csv,
# so that it can be checked later that every figure cited exists and is the latest version.
#
# All text in figures is English. The manuscript is for an English-language journal and the figures go directly into it;
# mixed-language labels are unusable, and embedding CJK fonts in PDF often causes problems.
# ==============================================================

.PLOTENV <- new.env(parent = emptyenv())

# Colour-blind-friendly palette (Okabe-Ito)
PAL <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7",
         "#E69F00", "#56B4E9", "#F0E442", "#999999")

.need <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, function(p) requireNamespace(p, quietly = TRUE),
                       logical(1))]
  if (length(miss)) {
    message("Installing plotting dependencies: ", paste(miss, collapse = ", "))
    install.packages(miss)
  }
  still <- pkgs[!vapply(pkgs, function(p) requireNamespace(p, quietly = TRUE),
                        logical(1))]
  if (length(still)) stop("The following plotting dependencies cannot be installed, no figures can be made: ",
                          paste(still, collapse = ", "))
}
.need(c("ggplot2", "ragg", "scales", "patchwork"))

suppressPackageStartupMessages({
  library(ggplot2)
})

theme_paper <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey88"),
      panel.border = element_rect(linewidth = 0.4, colour = "grey40"),
      axis.text = element_text(colour = "grey20"),
      axis.title = element_text(face = "plain"),
      strip.background = element_rect(fill = "grey94", colour = "grey40",
                                      linewidth = 0.4),
      strip.text = element_text(face = "bold", size = base_size - 0.5),
      legend.key = element_blank(),
      legend.background = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 1.5),
      plot.subtitle = element_text(colour = "grey30", size = base_size - 0.5),
      plot.caption = element_text(colour = "grey45", size = base_size - 2,
                                  hjust = 0)
    )
}

fig_dir <- function(proj_root = get0("PROJ_ROOT", ifnotfound = getwd())) {
  d <- file.path(proj_root, "output", "figures")
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  if (!dir.exists(d)) stop("Failed to create figure directory: ", d)
  d
}

# p can be a ggplot object or a function without arguments (for base R graphics)
save_fig <- function(p, name, width = 7, height = 5, dpi = 600,
                     proj_root = get0("PROJ_ROOT", ifnotfound = getwd()),
                     script = get0("SCRIPT_NAME", ifnotfound = NA_character_)) {
  d <- fig_dir(proj_root)
  png_path <- file.path(d, paste0(name, ".png"))
  pdf_path <- file.path(d, paste0(name, ".pdf"))

  draw <- function() if (is.function(p)) p() else print(p)

  ragg::agg_png(png_path, width = width, height = height, units = "in",
                res = dpi, background = "white")
  draw(); grDevices::dev.off()

  grDevices::cairo_pdf(pdf_path, width = width, height = height,
                       onefile = FALSE)
  draw(); grDevices::dev.off()

  row <- data.frame(
    figure = name,
    png_kb = round(file.size(png_path) / 1024, 1),
    pdf_kb = round(file.size(pdf_path) / 1024, 1),
    width_in = width, height_in = height, dpi = dpi,
    script = script,
    time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    stringsAsFactors = FALSE)
  man <- file.path(d, "figure_manifest.csv")
  if (file.exists(man)) {
    old <- read.csv(man, stringsAsFactors = FALSE)
    old <- old[old$figure != name, , drop = FALSE]   # for figures with the same name, the latest one counts
    row <- rbind(old, row)
  }
  write.csv(row, man, row.names = FALSE)

  cat("  [fig] ", name, "  ", width, "x", height, " in @", dpi, " dpi",
      "  png ", row$png_kb[nrow(row)], " KB\n", sep = "")
  invisible(c(png = png_path, pdf = pdf_path))
}

# Large scatter plots are rasterised and overlaid with vector axes, so the PDF does not contain hundreds of thousands of points
# (falls back to an ordinary point layer, without error, if ggrastr is not installed)
geom_point_big <- function(...) {
  if (requireNamespace("ggrastr", quietly = TRUE)) {
    ggrastr::rasterise(ggplot2::geom_point(...), dpi = 600)
  } else {
    ggplot2::geom_point(...)
  }
}

# ==============================================================
# Main figures for submission (general requirements of SCI journals)
#   Type area: double column 183 mm, single column 89 mm, height at most 247 mm; figures are made at final print size, not scaled.
#   Font: Arial; text 7 pt, axis ticks 6 pt, never below 5 pt; panel labels 8 pt bold lower-case letters.
#   Line width at least 0.25 pt; Okabe-Ito palette (colour-blind friendly), no red-green contrast.
#   Files: PDF (vector, fonts embedded), TIFF (600 dpi, LZW compression, RGB), PNG (600 dpi, preview).
#   No titles inside figures; titles and legends are in the Figure legends of the manuscript.
# ==============================================================
SCI <- list(full_mm = 183, half_mm = 89, max_h_mm = 247, base_pt = 7, axis_pt = 6, min_pt = 5, tag_pt = 8)
PT <- 1 / ggplot2::.pt                      # size of geom_text (mm) = font size (pt) x PT

sci_family <- function() {
  if (!is.null(.PLOTENV$family)) return(.PLOTENV$family)
  fams <- unique(systemfonts::system_fonts()$family)
  fam <- if ("Arial" %in% fams) "Arial" else if ("Liberation Sans" %in% fams) "Liberation Sans" else NA_character_
  if (is.na(fam)) stop("Arial (or the metrically identical Liberation Sans) is not installed; main figures cannot be made to journal requirements")
  if (fam != "Arial") cat("  [font] Arial is not installed; using the metrically identical ", fam, "; files for submission must be made on a machine with Arial\n", sep = "")
  .PLOTENV$family <- fam
  fam
}

theme_sci <- function() {
  b <- SCI$base_pt; fam <- sci_family()
  theme_bw(base_size = b, base_family = fam) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
      panel.border = element_rect(linewidth = 0.35, colour = "grey30"),
      axis.ticks = element_line(linewidth = 0.25, colour = "grey30"),
      axis.text = element_text(size = SCI$axis_pt, colour = "black"),
      axis.title = element_text(size = b, colour = "black"),
      strip.background = element_rect(fill = "grey94", colour = "grey30", linewidth = 0.35),
      strip.text = element_text(size = SCI$axis_pt + 0.5, face = "bold", margin = margin(1.5, 1.5, 1.5, 1.5)),
      legend.title = element_text(size = SCI$axis_pt), legend.text = element_text(size = SCI$axis_pt),
      legend.key = element_blank(), legend.background = element_blank(),
      legend.key.size = grid::unit(3, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(1, "mm"),
      plot.title = element_text(size = b, face = "bold", margin = margin(0, 0, 2, 0)),
      plot.tag = element_text(size = SCI$tag_pt, face = "bold"), plot.tag.position = c(0, 1),
      plot.margin = margin(4, 4, 2, 4)
    )
}

# p: ggplot or patchwork object. Width and height in mm; exceeding the type area is an error.
save_fig_sci <- function(p, name, width_mm = SCI$full_mm, height_mm, dpi = 600,
                         proj_root = get0("PROJ_ROOT", ifnotfound = getwd()),
                         script = get0("SCRIPT_NAME", ifnotfound = NA_character_)) {
  if (width_mm > SCI$full_mm + 1e-6) stop(name, ": width ", width_mm, " mm exceeds the double-column type area of ", SCI$full_mm, " mm")
  if (height_mm > SCI$max_h_mm + 1e-6) stop(name, ": height ", height_mm, " mm exceeds the type area height of ", SCI$max_h_mm, " mm")
  d <- file.path(fig_dir(proj_root), "main")
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  if (!dir.exists(d)) stop("Failed to create figure directory: ", d)
  w <- width_mm / 25.4; h <- height_mm / 25.4; fam <- sci_family()
  f <- file.path(d, paste0(name, c(".pdf", ".tiff", ".png")))
  grDevices::cairo_pdf(f[1], width = w, height = h, family = fam, onefile = FALSE); print(p); grDevices::dev.off()
  ragg::agg_tiff(f[2], width = w, height = h, units = "in", res = dpi, compression = "lzw", background = "white"); print(p); grDevices::dev.off()
  ragg::agg_png(f[3], width = w, height = h, units = "in", res = dpi, background = "white"); print(p); grDevices::dev.off()
  if (any(!file.exists(f)) || any(file.size(f) == 0)) stop(name, ": some files were not written")
  row <- data.frame(figure = name, png_kb = round(file.size(f[3]) / 1024, 1), pdf_kb = round(file.size(f[1]) / 1024, 1),
                    width_in = round(w, 3), height_in = round(h, 3), dpi = dpi, script = script,
                    time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stringsAsFactors = FALSE)
  man <- file.path(fig_dir(proj_root), "figure_manifest.csv")
  if (file.exists(man)) { old <- read.csv(man, stringsAsFactors = FALSE); row <- rbind(old[old$figure != name, , drop = FALSE], row) }
  write.csv(row, man, row.names = FALSE)
  cat(sprintf("  [main figure] %s  %g x %g mm @%d dpi; font %s; pdf %.0f KB, tiff %.1f MB\n", name, width_mm, height_mm, dpi, fam,
              file.size(f[1]) / 1024, file.size(f[2]) / 1024^2))
  invisible(f)
}
