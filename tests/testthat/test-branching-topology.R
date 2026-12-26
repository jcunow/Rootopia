# Topology cases the phantom designs do not reach.
#
# The phantoms in test-branching-validation.R are all single, connected,
# acyclic root systems scored against known geometry. The cases here are the
# awkward ones: pruning, two systems in one image, a skeleton with no tips at
# all, and where the classification raster actually puts its values.

# A straight axis with one long lateral and one short spur, plus the filled
# mask that gives both a real thickness.
spur_image <- function() {
  skel <- matrix(0, 61, 61)
  skel[5:55, 31] <- 1                      # main axis
  skel[20, 32:50] <- 1                     # lateral, ~19 px
  skel[40, 32:36] <- 1                     # spur, ~5 px
  mask <- skel
  for (i in 5:55) mask[i, 29:33] <- 1
  for (j in 32:50) mask[19:21, j] <- 1
  for (j in 32:36) mask[39:41, j] <- 1
  list(skel = skel, mask = mask)
}


test_that("strahler_order rises only where two equal orders meet", {
  # The axis carries one lateral and one spur, so under Strahler it stays
  # order 2 above the junction while every tip -- and the basal piece below the
  # last junction -- is 1. tip_order peels from every free end instead, so it
  # scores the same skeleton differently.
  im <- spur_image()
  et <- root_graph_pipeline(im$skel, im$mask, verbose = FALSE)

  expect_true(all(c("strahler_order", "tip_order") %in% names(et)))
  expect_setequal(unique(et$strahler_order), c(1L, 2L))
  expect_equal(sum(et$strahler_order == 1L), 3L)
  expect_equal(sum(et$strahler_order == 2L), 2L)
  expect_equal(sum(et$tip_order == 1L), 4L)
})



test_that("topological_order sums the children, so the base holds the tip count", {
  # A hand-built tree rooted at "base" (its segment is the thickest):
  #   base -- n1 -- t1
  #           n1 -- n2 -- t2
  #                 n2 -- t3
  # Three tips, so the basal segment is 3; n1-n2 carries two tips. Strahler on
  # the same tree is 2 for both, because n1 joins a 2 and a 1.
  et <- data.frame(edge_id = 1:5,
                   from = c("base", "n1", "n1", "n2", "n2"),
                   to   = c("n1",   "t1", "n2", "t2", "t3"),
                   mean_diameter = c(10, 2, 5, 1, 1))
  out <- compute_strahler_order(et)
  expect_equal(out$topological_order, c(3L, 1L, 2L, 1L, 1L))
  expect_equal(out$strahler_order,    c(2L, 1L, 2L, 1L, 1L))

  # In a traced image the basal segment holds the number of the other free
  # ends, which are the tips.
  im <- spur_image()
  et <- root_graph_pipeline(im$skel, im$mask, verbose = FALSE)
  expect_equal(max(et$topological_order), sum(et$topological_order == 1L))
})


test_that("pruning removes short terminal segments and leaves the rest intact", {
  im <- spur_image()
  keep <- root_graph_pipeline(im$skel, im$mask, verbose = FALSE)
  cut  <- root_graph_pipeline(im$skel, im$mask, verbose = FALSE,
                              prune_min_length = 10, prune_iter = 1)

  expect_equal(nrow(cut), nrow(keep) - 1L)             # exactly the spur went
  expect_true(min(keep$length) < 10)
  expect_gte(min(cut$length), 10)
  expect_equal(sum(cut$length), sum(keep$length) - min(keep$length), tolerance = 1e-8)
})


test_that("pruning thresholds the same length the edge table reports", {
  # Pruning and the edge table must measure the same thing: the raw pixel chain
  # plus the rim-to-centroid junction stub (~1 px per junction end). If pruning
  # used the bare chain, a segment could be dropped at a min_length it visibly
  # clears in the reported output.
  skel <- matrix(0, 61, 61); skel[5:55, 31] <- 1; skel[40, 32:44] <- 1
  mask <- skel
  for (i in 5:55) mask[i, 27:35] <- 1
  for (j in 32:44) mask[38:42, j] <- 1

  full <- root_graph_pipeline(skel, mask, verbose = FALSE)
  lat  <- min(full$length)                             # the lateral, stub included
  expect_gt(lat, 12); expect_lt(lat, 13)               # raw chain is 12 px

  # A threshold between the raw length and the reported length must keep it.
  thr <- (12 + lat) / 2
  cut <- root_graph_pipeline(skel, mask, verbose = FALSE,
                             prune_min_length = thr, prune_iter = 1)
  expect_equal(nrow(cut), nrow(full))
  expect_gte(min(cut$length), thr)
})


test_that("prune_skeleton returns the class it was given, in both output modes", {
  im <- spur_image()
  skip_if_not_installed("terra")

  m <- prune_skeleton(im$skel, im$mask, min_length = 10, iter = 1)
  expect_true(is.matrix(m))
  expect_lt(sum(m), sum(im$skel))                      # the spur is gone
  expect_equal(dim(m), dim(im$skel))

  r <- prune_skeleton(terra::rast(im$skel), terra::rast(im$mask),
                      min_length = 10, iter = 1)
  expect_s4_class(r, "SpatRaster")

  # "mask" mode regrows the survivors to their own thickness and clips to the
  # input mask, so it must shrink the mask without ever exceeding it.
  mk <- prune_skeleton(im$skel, im$mask, min_length = 10, iter = 1, output = "mask")
  expect_lt(sum(mk), sum(im$mask))
  expect_true(all(mk[im$mask == 0] == 0))
})


test_that("two disconnected root systems are ordered independently", {
  # branch_order seeds the thickest root of each connected component at 1, so
  # neither system may inherit the other's numbering.
  skel <- matrix(0, 61, 61)
  skel[5:30, 10] <- 1
  for (k in seq(9, 27, by = 6)) skel[k, 10:18] <- 1
  skel[35:58, 40] <- 1
  for (k in seq(39, 55, by = 6)) skel[k, 40:50] <- 1
  mask <- skel
  for (i in 5:30)  mask[i,  9:11] <- 1
  for (i in 35:58) mask[i, 38:42] <- 1                 # second axis deliberately thicker

  et <- root_graph_pipeline(skel, mask, verbose = FALSE, keep_segments = TRUE)
  expect_false(any(is.na(et$branch_order)))

  # Each component must contain a root of order 1: split the segments by which
  # half of the image they sit in and check both halves start at 1.
  segs <- attr(et, "segments")
  half <- vapply(segs, function(s) mean(s$coords[, 1]) < 32, logical(1))
  expect_equal(min(et$branch_order[half]),  1L)
  expect_equal(min(et$branch_order[!half]), 1L)
})


test_that("a skeleton with no tips is reported as unordered, not silently wrong", {
  ring <- matrix(0, 41, 41)
  ring[11:31, 11] <- 1; ring[11:31, 31] <- 1
  ring[11, 11:31] <- 1; ring[31, 11:31] <- 1

  ws <- character()
  et <- withCallingHandlers(
    root_graph_pipeline(ring, ring, verbose = FALSE, open_cycles = FALSE),
    warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })

  expect_true(any(grepl("cycle", ws)))
  expect_true(all(is.na(et$tip_order)))
  expect_true(all(is.na(et$root_order)))

  # With the default open_cycles = TRUE the ring is cut once and fully ordered.
  opened <- suppressWarnings(root_graph_pipeline(ring, ring, verbose = FALSE))
  expect_false(anyNA(opened$tip_order))
  expect_equal(sum(opened$cycle_cut), 1L)
})


test_that("order_classification_map writes each order at its own pixels", {
  skip_if_not_installed("terra")
  skel <- matrix(0, 41, 41); skel[21, 5:21] <- 1; skel[21:37, 21] <- 1
  res <- branch_order_map(terra::rast(skel), terra::rast(skel),
                          order = "branch_order", unit = "px", verbose = FALSE)
  cm <- terra::as.matrix(res$class_map, wide = TRUE)

  expect_equal(dim(cm), dim(skel))
  expect_true(all(is.na(cm[skel == 0])))               # nothing painted off-root
  expect_true(all(cm[skel == 1] %in% c(1L, NA_integer_)))
  # A row/col transpose would land the values on the mirrored arm, so check a
  # pixel that is on the skeleton but not on its mirror image.
  expect_false(is.na(cm[21, 8]))
  expect_true(is.na(cm[8, 21]))
})


test_that("the classification map skips exactly one pixel per contracted junction", {
  # Junction contraction dissolves the cluster interior, so those pixels belong
  # to no segment and stay NA. This is worth pinning: it is why the map has a
  # pinhole at every branch point, and why pixel counts off the map run slightly
  # below the skeleton.
  skip_if_not_installed("terra")
  ph <- root_phantom("comb", size = 200)
  res <- branch_order_map(terra::rast(ph$skeleton), terra::rast(ph$mask),
                          order = "branch_order", unit = "px", verbose = FALSE)
  cm <- terra::as.matrix(res$class_map, wide = TRUE)

  missing <- sum(ph$skeleton == 1 & is.na(cm))
  expect_equal(missing, sum(res$edges$n_branch_points))
})


# ---- Scenes drawn from line segments of known radius ---------------------------

# 0/1 mask of the union of capsules (r0, c0) -> (r1, c1) with radius `rad`.
capsules <- function(nr, nc, ...) {
  yy <- row(matrix(0, nr, nc)); xx <- col(matrix(0, nr, nc))
  m <- matrix(FALSE, nr, nc)
  for (s in list(...)) {
    vx <- s[4] - s[2]; vy <- s[3] - s[1]
    t <- pmin(1, pmax(0, ((xx - s[2]) * vx + (yy - s[1]) * vy) / (vx^2 + vy^2)))
    m <- m | sqrt((xx - s[2] - t * vx)^2 + (yy - s[1] - t * vy)^2) <= s[5]
  }
  m * 1
}
graph_of <- function(m, ...) {
  sk <- skeletonize_image(terra::rast(m), verbose = FALSE)
  suppressWarnings(root_graph_pipeline(sk, m, verbose = FALSE, ...))
}


test_that("the protrusion ratio removes a bump on a thick root, not a lateral on a thin one", {
  # A side branch reaching 16 px from the axis center: on a thick axis
  # (radius 10) it sticks out about 6 px, less than half the axis radius; on
  # a thin axis (radius 2) a 12-px branch sticks out several axis radii.
  thick <- capsules(200, 120, c(10, 40, 190, 40, 10), c(100, 40, 100, 54, 2))
  thin  <- capsules(200, 120, c(10, 40, 190, 40, 2),  c(100, 40, 100, 52, 2))
  s_thick <- skeletonize_image(terra::rast(thick), verbose = FALSE)
  s_thin  <- skeletonize_image(terra::rast(thin),  verbose = FALSE)
  n_seg <- function(sk, m, ratio)
    nrow(root_graph_pipeline(sk, m, verbose = FALSE, prune_iter = 1,
                             prune_min_protrusion_ratio = ratio))
  expect_lt(n_seg(s_thick, thick, 0.5), n_seg(s_thick, thick, 0))
  expect_equal(n_seg(s_thin, thin, 0.5), n_seg(s_thin, thin, 0))
})

test_that("a crossing that thinning splits into two junctions reads as two roots", {
  for (ang in c(60, 45, 30)) {
    a <- ang * pi / 180
    m <- capsules(300, 300, c(150, 20, 150, 280, 4),
                  c(150 - 130 * sin(a), 150 - 130 * cos(a),
                    150 + 130 * sin(a), 150 + 130 * cos(a), 4))
    expect_equal(length(unique(graph_of(m)$root_id)), 2L, label = paste(ang, "deg"))
  }
  # two thin laterals leaving a thick axis on opposite sides stay three roots
  m <- capsules(300, 200, c(10, 100, 290, 100, 6),
                c(150, 100, 100, 190, 2), c(156, 100, 206, 10, 2))
  expect_equal(length(unique(graph_of(m)$root_id)), 3L)
})

test_that("open_cycles orders every segment of a loop and changes no length", {
  m <- capsules(300, 200, c(10, 60, 290, 60, 5), c(80, 60, 150, 140, 2.5),
                c(150, 140, 220, 62, 2), c(150, 140, 200, 180, 2))
  plain  <- graph_of(m, open_cycles = FALSE)
  opened <- graph_of(m)
  expect_true(anyNA(plain$strahler_order))
  expect_false(anyNA(opened$strahler_order))
  expect_false(anyNA(opened$order_from_tip))
  expect_equal(sum(opened$cycle_cut), 1L)
  expect_equal(opened$length, plain$length)
  expect_null(plain$cycle_cut)
})

test_that("rgb adds the mean color of each segment's skeleton", {
  ax <- capsules(300, 200, c(10, 60, 290, 60, 5)) > 0
  la <- capsules(300, 200, c(150, 60, 150, 180, 3)) > 0
  rgb <- array(30, c(300, 200, 3))
  for (k in 1:3) {
    ch <- rgb[, , k]; ch[ax] <- c(230, 159, 0)[k]; ch[la & !ax] <- c(0, 114, 178)[k]
    rgb[, , k] <- ch
  }
  et <- graph_of((ax | la) * 1, rgb = rgb)
  lat <- which.min(et$mean_diameter)
  expect_equal(unname(unlist(et[lat, c("mean_R", "mean_G", "mean_B")])), c(0, 114, 178))
  expect_equal(unname(unlist(et[-lat, "mean_R"])), c(230, 230))
})

test_that("a crown seeds order_from_base and Strahler at the clicked root", {
  skip_if_not_installed("imager")
  # A thin main axis carries a lateral thicker than itself; without a crown
  # the thick lateral is taken as the base.
  m <- capsules(300, 200, c(10, 60, 290, 60, 3), c(100, 60, 120, 180, 6),
                c(200, 60, 230, 150, 2))
  plain  <- graph_of(m)
  seeded <- graph_of(m, crowns = c(12, 60))
  axis   <- which(seeded$root_id == attr(seeded, "crowns")$root_id)
  thick  <- which.max(seeded$mean_diameter)
  expect_equal(plain$order_from_base[thick], 1L)
  expect_true(all(seeded$order_from_base[axis] == 1L))
  expect_equal(seeded$order_from_base[thick], 2L)
  expect_equal(nrow(attr(seeded, "crowns")), 1L)
  expect_equal(.order_from_base_seeded(plain), as.integer(plain$order_from_base))
})

test_that("a crown on a root with no free end seeds order_from_base only", {
  skip_if_not_installed("imager")
  # An H: the crossbar meets an upright at each end, so it has no free end.
  skel <- matrix(0, 81, 81)
  skel[10:70, 20] <- 1; skel[10:70, 60] <- 1; skel[40, 21:59] <- 1
  mask <- skel
  for (i in 10:70) { mask[i, 17:23] <- 1; mask[i, 57:63] <- 1 }
  for (j in 21:59) mask[39:41, j] <- 1
  plain <- root_graph_pipeline(skel, mask, verbose = FALSE)
  expect_message(
    et <- root_graph_pipeline(skel, mask, verbose = FALSE, crowns = c(40, 40)),
    "no free end")
  bar <- which(et$root_id == attr(et, "crowns")$root_id)
  expect_true(is.na(attr(et, "crowns")$node))
  expect_true(all(et$order_from_base[bar] == 1L))
  expect_equal(et$strahler_order, plain$strahler_order)
  expect_equal(et$topological_order, plain$topological_order)
})

test_that("width keeps a root whole where it bends slightly at a crossing", {
  # Two roots cross at one pixel at 20 degrees. The thick one (radius 10) runs
  # in at 200 degrees and out at 0, the thin one (radius 4) in at 180 and out
  # at 20, so each bends by 20 degrees at the crossing. By direction alone the
  # straight pairing wins and joins thick to thin across the node; with width
  # counted, each root keeps its width.
  c0 <- 131; L <- 108
  arms <- list(c(0, 10), c(200, 10), c(180, 4), c(20, 4))   # angle, radius
  skel <- matrix(0, 261, 261)
  strokes <- list()
  for (a in arms) {
    e  <- c(c0 - L * sin(a[1] * pi / 180), c0 + L * cos(a[1] * pi / 180))
    n  <- max(abs(e - c0)) + 1
    skel[cbind(round(seq(c0, e[1], length.out = n)),
               round(seq(c0, e[2], length.out = n)))] <- 1
    strokes <- c(strokes, list(c(c0, c0, e, a[2])))
  }
  mask <- do.call(capsules, c(list(261, 261), strokes))

  # Each reading splices the four arms into two through-roots; the ratio of
  # their mean diameters tells which arms were joined.
  dia_ratio <- function(w) {
    et <- root_graph_pipeline(skel, mask, verbose = FALSE, diam_weight = w)
    expect_equal(nrow(et), 2L)
    max(et$mean_diameter) / min(et$mean_diameter)
  }
  expect_gt(dia_ratio(0.5), 1.8)    # thick with thick, thin with thin
  expect_lt(dia_ratio(0),   1.3)    # each root half thick, half thin
})
