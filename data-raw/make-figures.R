# Figures the Overview article cannot compute from the bundled data, written
# from full-resolution originals instead.
#
# The example data in data/ is downsampled and re-encoded to keep the package
# installable, which is fine for showing what a function returns and not fine
# for comparing two skeletons pixel by pixel. Point the three paths below at
# one scan's originals and run this from the package root; the article picks the
# output up automatically and falls back to the bundled data when it is absent.
#
# The panel figure at the end of Part I comes from overview_figure.R, not here.

seg_path <- "C:/Users/jocu0013/Desktop/Oulanka/Scans_Blended_Segmented/Oulanka2023_03/Split_top_Oulanka2023_Session03_T067.tiff/Split_top_Oulanka2023_Session03_T067.tiff.segmentation.png"
skl_path <- "C:/Users/jocu0013/Desktop/Oulanka/Scans_Blended_Segmented/Oulanka2023_03/Split_top_Oulanka2023_Session03_T067.tiff/Split_top_Oulanka2023_Session03_T067.tiff.skeleton.png"
                 # the segmenter's own skeleton. Left empty, the script looks
                 # for one beside the segmentation, which is where RootDetector
                 # puts it.
dpi      <- 300  # the resolution these scans were taken at

library(Rootopia)
library(terra)

# A device left open by a failed run swallows every later plot in the session,
# including a vignette's, so start clean and close on the way out whatever
# happens.
grDevices::graphics.off()

# res sets the text size: a png of width w pixels is w / res inches wide, and
# the vignettes scale it to the text width (about 5 in in the PDF).
to_png <- function(file, width, height, expr, res = 150) {
  grDevices::png(file, width = width, height = height, res = res)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
  invisible(file)
}

out <- "vignettes/figures"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# The skeleton comparison needs real scans; the synthetics below do not, so an
# empty path skips that one figure rather than stopping the script.
if (nzchar(seg_path) && !nzchar(skl_path)) {
  near <- list.files(dirname(seg_path), pattern = "skel", ignore.case = TRUE,
                     full.names = TRUE)
  if (length(near) == 1L) {
    skl_path <- near
    message("using the skeleton found beside the segmentation: ",
            basename(skl_path))
  } else if (length(near) > 1L) {
    stop("Several skeleton-looking files beside the segmentation; set ",
         "skl_path explicitly:\n  ", paste(near, collapse = "\n  "),
         call. = FALSE)
  }
}

have_scans <- nzchar(seg_path) && nzchar(skl_path)
if (have_scans)
  for (f in c(seg_path, skl_path))
    if (!file.exists(f)) stop("Not found: ", f, call. = FALSE)

if (have_scans) {
  seg      <- load_flexible_image(seg_path, output_format = "spatrast",
                                  scale = "binary", select_layer = 2)
  supplied <- load_flexible_image(skl_path, output_format = "spatrast",
                                  scale = "binary", select_layer = 2)
  thinned  <- skeletonize_image(seg, verbose = FALSE)
  terra::ext(supplied) <- terra::ext(seg)
  terra::ext(thinned)  <- terra::ext(seg)

  # The segmented root image as a faint background, the two skeletons over it.
  cmp <- terra::ifel(seg == 1, 1, 0)
  cmp <- terra::ifel(supplied == 1 & thinned == 1, 4,
         terra::ifel(thinned == 1, 3,
         terra::ifel(supplied == 1, 2, cmp)))

  # Category and color tables travel with the raster, so the legend names each
  # class and the colors survive the crop to the magnified window.
  levels(cmp) <- data.frame(id = 0:4,
                            class = c("background", "segmented root",
                                      "only in RootDetector's skeleton",
                                      "only in Rootopia's skeleton",
                                      "in both skeletons"))
  terra::coltab(cmp) <- data.frame(value = 0:4,
                            col = c("white", "grey85", "#E69F00",
                                    "#0072B2", "black"))

  # The magnified window covers 10% of each axis around (0.35, 0.5) of the
  # image, minus its left quarter, which holds few roots. The canvas matches
  # the window's width-to-height ratio, so no empty bands frame the map, and
  # the legend sits under the map instead of on top of roots.
  ev  <- as.vector(terra::ext(cmp))
  w   <- ev[2] - ev[1]; h <- ev[4] - ev[3]
  cx  <- ev[1] + 0.35 * w; cy <- ev[3] + 0.5 * h
  hw  <- 0.05 * w;         hh <- 0.05 * h
  win <- terra::ext(cx - 0.5 * hw, cx + hw, cy - hh, cy + hh)
  cmp_win <- terra::crop(cmp, win)

  asp    <- (terra::xmax(win) - terra::xmin(win)) / (terra::ymax(win) - terra::ymin(win))
  height <- 1350
  width  <- min(3000, round(height * asp * 0.85))
  to_png(file.path(out, "skeleton_compare.png"), width, height, {
    terra::plot(cmp_win, maxcell = Inf, legend = FALSE, axes = FALSE,
         mar = c(7.5, 4, 3, 1),
         main = "Skeleton comparison: RootDetector and Rootopia", cex.main = 1.9)
    # The raster keeps its aspect ratio inside the plot region, so the axes are
    # pinned to the raster's own edges rather than to the region's.
    graphics::axis(1, pos = terra::ymin(cmp_win), cex.axis = 1.5)
    graphics::axis(2, pos = terra::xmin(cmp_win), cex.axis = 1.5)
    ct <- terra::coltab(cmp)[[1]]
    graphics::legend("bottom", inset = c(0, -0.17), xpd = NA, horiz = FALSE, ncol = 3,
           legend = levels(cmp)[[1]]$class[-1],
           fill = grDevices::rgb(ct$red, ct$green, ct$blue, maxColorValue = 255)[-1],
           cex = 1.6, bty = "n")
  })

  cat(sprintf("length (cm)  RootDetector %.1f  Rootopia %.1f\n",
              root_length(supplied, unit = "cm", dpi = dpi, show_messages = FALSE),
              root_length(thinned,  unit = "cm", dpi = dpi, show_messages = FALSE)))
  message("wrote ", file.path(out, "skeleton_compare.png"))
} else {
  message("seg_path / skl_path are empty: skipping skeleton_compare.png.")
}

# ---------------------------------------------------------------------------
# Synthetic examples. These need no scans, so they run whatever the paths
# above are set to.
# ---------------------------------------------------------------------------

bres <- function(r0, c0, r1, c1) {
  dr <- abs(r1 - r0); dc <- abs(c1 - c0)
  sr <- sign(r1 - r0); sc <- sign(c1 - c0)
  err <- dr - dc; out <- matrix(NA_integer_, dr + dc + 2L, 2L); k <- 0L
  repeat {
    k <- k + 1L; out[k, ] <- c(r0, c0)
    if (r0 == r1 && c0 == c1) break
    e2 <- 2L * err
    if (e2 > -dc) { err <- err - dc; r0 <- r0 + sr }
    if (e2 <  dr) { err <- err + dr; c0 <- c0 + sc }
  }
  out[seq_len(k), , drop = FALSE]
}

paint <- function(size, strokes) {
  m <- matrix(0L, size, size)
  for (st in strokes) m[bres(st[1], st[2], st[3], st[4])] <- 1L
  m
}

# Colour each traced segment separately, so what the tracer calls one root is
# visible. Segments are rasterised through the package's own overlay writer.
seg_raster <- function(et, mask) {
  f <- tempfile(fileext = ".png")
  render_order_overlay(attr(et, "segments"), seq_len(nrow(et)),
                       attr(et, "dims"), f, mask = mask,
                       value_label = "segment")
  a <- png::readPNG(f)
  if (length(dim(a)) == 2L) a <- array(a, c(dim(a), 3L))
  r <- terra::rast(a[, , 1:3, drop = FALSE] * 255)
  terra::RGB(r) <- 1:3
  r
}

# --- 1. what the crossing rule does, case by case -------------------------
# Two rules act at a node, and they are different rules. A node with exactly
# four arms goes to resolve_crossings(), which joins arms whose directions are
# nearly opposite and, between about equally straight pairings, arms of similar
# width (diam_weight). A node with three arms is a junction, and there
# assign_root_order() picks which child continues the parent by straightness
# AND similar diameter together -- diam_weight sets the balance. So the strokes
# below have width: on one-pixel lines the diameter half of that rule has
# nothing to work with.

stamp <- function(m, px, radius) {
  rr <- seq(-radius, radius)
  off <- as.matrix(expand.grid(dr = rr, dc = rr))
  off <- off[rowSums(off^2) <= radius^2, , drop = FALSE]
  for (k in seq_len(nrow(px))) {
    p <- cbind(px[k, 1] + off[, 1], px[k, 2] + off[, 2])
    p <- p[p[, 1] >= 1 & p[, 1] <= nrow(m) & p[, 2] >= 1 & p[, 2] <= ncol(m), ,
           drop = FALSE]
    m[p] <- 1L
  }
  m
}

# Each case is a pair: the one-pixel centre lines the tracer follows, and the
# filled roots it reads diameters from. Passing the filled image as `skel`
# traces almost nothing, which is what the pipeline warns about.
paint <- function(size, strokes) {
  thin <- matrix(0L, size, size)
  thick <- matrix(0L, size, size)
  for (st in strokes) {
    px <- bres(st[1], st[2], st[3], st[4])
    thin[px] <- 1L
    thick <- stamp(thick, px, st[5])
  }
  list(skel = thin, mask = thick)
}

# One colour per traced segment, read straight off the segment list: no PNG
# round-trip, so no duplicated labels and no mismatch between the drawn frame
# and the frame the tracer cropped to.
seg_map <- function(et) {
  d <- attr(et, "dims")
  m <- matrix(NA_integer_, d[1], d[2])
  sg <- attr(et, "segments")
  for (i in seq_along(sg)) m[sg[[i]]$coords] <- i
  r <- terra::rast(m); terra::ext(r) <- c(0, d[2], 0, d[1])
  r
}

# The crossing and junction rules have their own script now,
# data-raw/node-gallery.R, which covers three to six arms and prints the
# scores each decision turns on. What stays here is the order-scheme figure.

# --- 2. one fanning tree under all five order schemes ---------------------
# A trunk with laterals leaving at six heights, two of them carrying their own
# pair of children, and four stubs. Nine branch points, eleven tips, three
# levels deep: enough that the schemes cannot agree by accident.
br <- paint(161, list(
  c(150, 81,  40,  81, 4),   # trunk, thickest
  c(136, 81, 110,  55, 3),   # first order
  c(128, 81, 102, 107, 3),
  c(110, 55,  92,  37, 2),   # second order, off a 3-way junction
  c(110, 55,  98,  67, 2),
  c(102,107,  84, 125, 2),
  c(102,107,  90,  95, 2),
  c(120, 81, 114,  87, 1),   # stubs, at four heights
  c( 96, 81,  90,  75, 1),
  c( 70, 81,  66,  85, 1),
  c( 84, 81,  62,  59, 3),
  c( 58, 81,  40,  99, 3)))

# Drawn trunk-down; turn it the other way up.
br$skel <- br$skel[nrow(br$skel):1, ncol(br$skel):1]
br$mask <- br$mask[nrow(br$mask):1, ncol(br$mask):1]

br_r <- terra::rast(br$mask); terra::ext(br_r) <- c(0, 161, 0, 161)
# The trunk has one width over its whole length, so thickness cannot tell its
# upper end from its lower one. A crown at the upper end (drawn at row 150,
# row 12 after the turn) sets the base there, as for a root system hanging
# from the plant.
br_crown <- c(12, 81)
schemes <- c("order_from_tip", "strahler_order", "topological_order",
             "order_from_base", "root_max_order_from_tip")

br_max <- vapply(schemes, function(sc)
  max(branch_order_map(br$skel, br$mask, order = sc, unit = "px",
                       template = br_r, crowns = br_crown,
                       verbose = FALSE)$edges[[sc]],
      na.rm = TRUE), numeric(1))
# topological_order runs up to the number of tips, far above the other
# schemes, so it gets a palette of its own. The other four share one, so
# order 2 is the same color whichever of them produced it. The brightest
# Plasma color is dropped: it does not show on white.
max_ord   <- max(br_max[names(br_max) != "topological_order"])
max_topo  <- br_max[["topological_order"]]
ord_cols  <- hcl.colors(max_ord, "Zissou1")
topo_cols <- hcl.colors(max_topo + 1, "Plasma")[seq_len(max_topo)]

# Five panels in a 3 x 2 grid; the sixth cell holds the two legends.
to_png(file.path(out, "synthetic_orders.png"), 1500, 2500, res = 300, expr = {
op <- par(mfrow = c(3, 2), mar = c(1.6, 0, 2.2, 0))
for (sc in schemes) {
  res <- branch_order_map(br$skel, br$mask, order = sc, unit = "px",
                          template = br_r, crowns = br_crown, verbose = FALSE)
  ord <- sort(unique(res$edges[[sc]]))
  # Each panel is cropped to the tree plus a 4 pixel border, so the tree
  # fills it.
  n_col <- if (sc == "topological_order") max_topo else max_ord
  win <- terra::extend(terra::ext(terra::trim(res$class_map)), 4)
  terra::plot(terra::crop(res$class_map, win),
              breaks = c(0.5, seq_len(n_col) + 0.5),
              col = if (sc == "topological_order") topo_cols else ord_cols,
              legend = FALSE, axes = FALSE, maxcell = Inf, main = sc)
  mtext(paste("orders present:", paste(ord, collapse = "  ")),
        side = 1, line = 0.4, cex = 0.75)
  cat(sprintf("%-24s %s\n", sc, paste(ord, collapse = " ")))
}
# Both legends in the sixth cell: the shared orders on the left, the
# topological orders on the right. par(mfrow) shrinks text to 0.66; cex = 1
# undoes that for the legends.
par(cex = 1)
plot.new()
legend(0, 0.5, yjust = 0.5, bty = "n", fill = ord_cols, border = NA, cex = 0.8,
       legend = paste("order", seq_len(max_ord)),
       title = "other panels", title.font = 2)
legend(0.45, 0.5, yjust = 0.5, bty = "n", fill = topo_cols, border = NA,
       cex = 0.8,
       ncol = 2, legend = seq_len(max_topo),
       title = "topological_order", title.font = 2)
par(op)
})

# --- 3. setting the base: from thickness, or from a crown -----------------
# order_from_base, strahler_order and topological_order depend on the base.
# Without crowns, the base of each root system is its thickest root, by length-weighted mean
# diameter. The figure has one row per scheme and three columns:
#   left: a tree that tapers like a real one: the trunk is thickest at the crown
#      and thins downward, each lateral starts thinner than the trunk where it
#      leaves it and thins outward. Thickness finds the trunk.
#   middle, right: a fragment as it comes out of a soil core: two roots of equal width,
#      A and B, joined where B branches off A, all ends cut. Thickness cannot
#      tell which is the axis; a crown on A or on B sets the base, and the
#      same segments get different orders.

# Like paint(), but each stroke tapers from radius rad0 at its start to rad1
# at its end. Strokes are c(row0, col0, row1, col1, rad0, rad1).
paint_taper <- function(size, strokes) {
  thin  <- matrix(0L, size, size)
  thick <- matrix(0L, size, size)
  for (st in strokes) {
    px <- bres(st[1], st[2], st[3], st[4])
    thin[px] <- 1L
    rad <- round(seq(st[5], st[6], length.out = nrow(px)))
    for (k in seq_len(nrow(px)))
      thick <- stamp(thick, px[k, , drop = FALSE], rad[k])
  }
  list(skel = thin, mask = thick)
}

as_rast <- function(m) {
  r <- terra::rast(m); terra::ext(r) <- c(0, ncol(m), 0, nrow(m)); r
}

# Left column: the tree of section 2 above, with tapering widths. Drawn trunk-down and
# then turned the other way up, so the crown is at the top.
tree <- paint_taper(161, list(
  c(150, 81,  40,  81, 6, 2),   # trunk, thickest at the crown
  c(136, 81, 110,  55, 4, 2),
  c(128, 81, 102, 107, 4, 2),
  c(110, 55,  92,  37, 2, 1),
  c(110, 55,  98,  67, 2, 1),
  c(102,107,  84, 125, 2, 1),
  c(102,107,  90,  95, 2, 1),
  c(120, 81, 114,  87, 2, 1),
  c( 96, 81,  90,  75, 2, 1),
  c( 70, 81,  66,  85, 1, 1),
  c( 84, 81,  62,  59, 3, 1),
  c( 58, 81,  40,  99, 2, 1)))
tree$skel <- tree$skel[nrow(tree$skel):1, ncol(tree$skel):1]
tree$mask <- tree$mask[nrow(tree$mask):1, ncol(tree$mask):1]
tree_r <- as_rast(tree$mask)

# Middle and right columns: root A runs corner to corner, root B leaves A at its middle (row 80,
# column 80); both are 3 px in radius over their whole length, with a few
# thin laterals.
frag <- paint_taper(161, list(
  c( 20, 40, 140, 120, 3, 3),   # root A
  c( 80, 80,  20, 130, 3, 3),   # root B
  c( 50, 60,  80,  25, 2, 2),   # laterals of A
  c(110,100, 135,  78, 2, 2),
  c( 50,105,  75, 135, 2, 2),   # lateral of B
  c( 66, 42,  78,  52, 1, 1),   # branches of the laterals
  c( 74, 32,  68,  18, 1, 1),
  c(123, 89, 114,  76, 1, 1),
  c(130, 84, 141,  92, 1, 1),
  c( 62,119,  54, 132, 1, 1),
  c( 70,129,  82, 124, 1, 1)))
frag_r <- as_rast(frag$mask)
crown_A <- c(20, 40)    # cut end of A, as row and column
crown_B <- c(20, 130)   # cut end of B

res_a <- branch_order_map(tree$skel, tree$mask, order = "order_from_base",
                          unit = "px", template = tree_r, verbose = FALSE)
res_b <- branch_order_map(frag$skel, frag$mask, order = "order_from_base",
                          unit = "px", template = frag_r, verbose = FALSE,
                          crowns = crown_A)
res_c <- branch_order_map(frag$skel, frag$mask, order = "order_from_base",
                          unit = "px", template = frag_r, verbose = FALSE,
                          crowns = crown_B)
stopifnot(nrow(res_b$edges) == nrow(res_c$edges))
cat(sprintf("fragment: %d of %d segments differ between crown A and crown B\n",
            sum(res_b$edges$order_from_base != res_c$edges$order_from_base),
            nrow(res_b$edges)))
cat(sprintf("fragment: %d of %d segments differ in strahler_order\n",
            sum(res_b$edges$strahler_order != res_c$edges$strahler_order),
            nrow(res_b$edges)))
cat(sprintf("fragment: %d of %d segments differ in topological_order\n",
            sum(res_b$edges$topological_order != res_c$edges$topological_order),
            nrow(res_b$edges)))

cr_vals <- c("order_from_base", "strahler_order", "topological_order")
col_max <- function(v) max(unlist(lapply(list(res_a, res_b, res_c),
                                         function(r) r$edges[v])), na.rm = TRUE)
# As in section 2: topological_order has a palette of its own.
cr_max    <- col_max(c("order_from_base", "strahler_order"))
cr_topo   <- col_max("topological_order")
cr_cols   <- hcl.colors(cr_max, "Zissou1")
cr_tcols  <- hcl.colors(cr_topo + 1, "Plasma")[seq_len(cr_topo)]

# Each panel is cropped to its root system plus a 6 pixel border.
draw_orders <- function(res, mask_r, value, title = "", crown = NULL) {
  win <- terra::extend(terra::ext(terra::trim(terra::classify(mask_r, cbind(0, NA)))), 6)
  terra::plot(terra::crop(mask_r, win), col = c("white", "grey88"),
              legend = FALSE, axes = FALSE, maxcell = Inf,
              mar = c(0.5, 0.5, 2.6, 0.5), main = title, cex.main = 1.15)
  topo <- value == "topological_order"
  n_col <- if (topo) cr_topo else cr_max
  terra::plot(terra::crop(order_classification_map(res$edges, mask_r,
                                                   value = value),
                          win),
              breaks = seq(0.5, n_col + 0.5),
              col = if (topo) cr_tcols else cr_cols,
              legend = FALSE, axes = FALSE, maxcell = Inf, add = TRUE)
  nr <- terra::nrow(mask_r)
  if (!is.null(crown))
    points(crown[2] - 0.5, nr - crown[1] + 0.5, pch = 4, cex = 2.5, lwd = 3)
}

# Rows: order_from_base (top), strahler_order (middle) and topological_order
# (bottom). Column titles sit on the top row only; the row names go in the
# left outer margin.
to_png(file.path(out, "crown_orders.png"), 1800, 2000, res = 300, expr = {
op <- par(mfrow = c(3, 3), oma = c(4, 3, 0, 0))
for (v in cr_vals) {
  top <- v == cr_vals[1]
  draw_orders(res_a, tree_r, v,
              if (top) "tapering root system\nbase from thickness" else "")
  draw_orders(res_b, frag_r, v,
              if (top) "fragment, equal widths\ncrown on one root (x)" else "",
              crown = crown_A)
  draw_orders(res_c, frag_r, v,
              if (top) "the same fragment\ncrown on the other (x)" else "",
              crown = crown_B)
}
# Row names at the middle of each row; the outer bottom margin is 4 lines
# of the 2000 px height, so the rows span the rest evenly.
row_h <- (1 - 4 * par("csi") / par("din")[2]) / 3
mtext(cr_vals, side = 2, outer = TRUE, line = 1, font = 2, cex = 0.85,
      at = 1 - row_h * c(0.5, 1.5, 2.5))
# Two legends in the outer bottom margin: the outline and the orders of the
# upper two rows, then the topological orders of the bottom row.
# par(mfrow) shrinks text to 0.66; cex = 1 undoes that for the legends.
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE,
    cex = 1)
plot.new()
# In a horizontal legend every entry is as wide as the widest label unless
# text.width gives each its own width.
leg1 <- c("root outline", paste("order", seq_len(cr_max)))
leg2 <- c("topological_order 1", seq_len(cr_topo)[-1])
legend("bottom", inset = c(0, 0.035), horiz = TRUE, bty = "n",
       fill = c("grey88", cr_cols), border = NA, cex = 0.85, legend = leg1,
       text.width = strwidth(leg1, cex = 0.85))
legend("bottom", horiz = TRUE, bty = "n", fill = cr_tcols, border = NA,
       cex = 0.85, x.intersp = 0.5, legend = leg2,
       text.width = strwidth(leg2, cex = 0.85))
par(op)
})

message("wrote ", file.path(out, "synthetic_crossings.png"), ", ",
        file.path(out, "synthetic_orders.png"), " and ",
        file.path(out, "crown_orders.png"))
