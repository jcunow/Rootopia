# ============================================================
# ROOT GRAPH PIPELINE  (SKELETON -> SEGMENT GRAPH -> TIP-ORDER METRICS)
# + junction-cluster contraction + order-colored validation PNG
# ------------------------------------------------------------
# For FRAGMENTED ("broken") roots: no base/origin assumed; each
# component handled independently; order_from_tip via leaf-peeling.
#
# Contraction: connected clumps of junction pixels (degree >= 3)
# are merged into a single graph node BEFORE tracing. This
# dissolves the 2-px "ladder" segments and spurious micro-cycles
# that an imperfectly-thinned skeleton produces (which otherwise
# leave order_from_tip = NA).
#
# Deps: base R + grDevices/graphics. terra only for SpatRaster
#       input. imager used for the DT if installed (else pure-R fallback).
# ============================================================


#' Coerce an image to a 0/1 integer matrix
#'
#' @param x A single-layer \code{SpatRaster}, matrix, or data.frame.
#' @return A 0/1 integer matrix (NA treated as 0).
#' @keywords internal
#' @noRd
.to_binary_matrix <- function(x) {
  if (inherits(x, "SpatRaster")) {
    if (terra::nlyr(x) > 1L) x <- x[[1L]]
    m <- terra::as.matrix(x, wide = TRUE)
  } else if (is.matrix(x)) {
    m <- x
  } else if (is.data.frame(x)) {
    m <- as.matrix(x)
  } else stop("Provide a matrix or single-layer SpatRaster.")
  m[is.na(m)] <- 0
  (m > 0) * 1L
}


#' Flip a matrix for image-style (x right, y up) plotting with graphics::image
#'
#' @param m A matrix.
#' @return \code{m} transposed and with rows reversed.
#' @keywords internal
#' @noRd
.flip_matrix <- function(m) t(apply(m, 2L, rev))


#' Euclidean distance transform (distance to nearest background)
#'
#' Dispatches to \pkg{imager} when available, falling back to an exact pure-R
#' separable transform.
#'
#' @param mask 0/1 matrix; distance is measured from each pixel to the nearest 0.
#' @param backend One of \code{"auto"}, \code{"imager"}, \code{"baseR"}.
#' @return Numeric matrix of Euclidean distances (inscribed radius at root pixels).
#' @keywords internal
#' @noRd
.distance_transform_edt <- function(mask, backend = "auto") {
  nr <- nrow(mask); nc <- ncol(mask)
  if (all(mask > 0)) warning("DT: no background pixels; radii unbounded.")
  res <- NULL
  if (backend %in% c("auto", "imager") && requireNamespace("imager", quietly = TRUE)) {
    res <- tryCatch({
      d <- imager::distance_transform(imager::as.cimg(mask * 1.0), value = 0, metric = 2L)
      matrix(as.numeric(d), nr, nc)
    }, error = function(e) NULL)
  }
  if (is.null(res)) res <- .distance_transform_edt_baseR(mask)
  res
}

#' One-dimensional squared Euclidean distance transform
#'
#' Felzenszwalb & Huttenlocher lower-envelope, O(n); used by the base-R EDT.
#' @keywords internal
#' @noRd
.edt_sq_1d <- function(f) {
  n <- length(f); if (n <= 1L) return(f)
  d <- numeric(n); v <- integer(n); v[1L] <- 1L
  z <- numeric(n + 1L); z[1L] <- -Inf; z[2L] <- Inf; k <- 1L
  for (q in 2:n) {
    repeat { s <- ((f[q] + q*q) - (f[v[k]] + v[k]*v[k])) / (2*q - 2*v[k]); if (s > z[k]) break; k <- k - 1L }
    k <- k + 1L; v[k] <- q; z[k] <- s; z[k + 1L] <- Inf
  }
  k <- 1L
  for (q in 1:n) { while (z[k + 1L] < q) k <- k + 1L; dq <- q - v[k]; d[q] <- dq*dq + f[v[k]] }
  d
}

#' Exact pure-R Euclidean distance transform (separable, O(N))
#'
#' Fallback used when no compiled backend is installed.
#' @keywords internal
#' @noRd
.distance_transform_edt_baseR <- function(mask) {
  nr <- nrow(mask); nc <- ncol(mask); BIG <- (nr + nc)^2 + 1
  f <- matrix(ifelse(mask > 0, BIG, 0), nr, nc)
  for (cc in seq_len(nc)) f[, cc] <- .edt_sq_1d(f[, cc])
  for (rr in seq_len(nr)) f[rr, ] <- .edt_sq_1d(f[rr, ])
  sqrt(f)
}


#' Warn when the traced graph covers little of the skeleton
#'
#' Junction contraction only dissolves a handful of pixels per branch point, so
#' a real 1-px skeleton traces to >95% coverage. A low value almost always means
#' the "skeleton" is actually a filled mask (or a badly thinned one): nearly
#' every pixel then has degree >= 3, is contracted away, and the pipeline
#' silently returns a near-empty graph.
#'
#' @param segs Traced segment list.
#' @param skel The 0/1 skeleton matrix the segments were traced from.
#' @param min_frac Coverage below which to warn.
#' @return Invisibly, the covered fraction.
#' @keywords internal
#' @noRd
.check_skeleton_coverage <- function(segs, skel, min_frac = 0.75) {
  npx <- sum(skel > 0)
  if (npx == 0L) return(invisible(NA_real_))
  hit <- matrix(FALSE, nrow(skel), ncol(skel))
  for (s in segs) hit[s$coords] <- TRUE
  frac <- sum(hit) / npx
  if (frac < min_frac)
    warning(sprintf(paste0("Only %.1f%% of skeleton pixels were traced into segments. ",
                           "Is 'skel' a 1-pixel-wide skeleton? Passing a filled mask ",
                           "as 'skel' yields a near-empty graph."), 100 * frac),
            call. = FALSE)
  invisible(frac)
}


#' Trace skeleton segments with junction-cluster contraction
#'
#' Walks degree-2 pixel chains between nodes (tips and junctions). Connected
#' clumps of junction pixels (degree >= 3) are contracted to a single graph node
#' so that imperfect 1-px thinning does not fragment the graph.
#'
#' @param skel Binary skeleton (matrix or single-layer \code{SpatRaster}).
#' @return A list of segments; each is \code{list(coords, from, to)} where
#'   \code{coords} is an Nx2 (row, col) matrix and \code{from}/\code{to} are node
#'   labels (\code{"J<id>"} for junction clusters, \code{"<row>_<col>"} for tips).
#'   \code{attr(., "dims")} holds the skeleton dimensions and
#'   \code{attr(., "node_xy")} the (row, col) centroid of each junction cluster.
#' @keywords internal
#' @noRd
trace_segments <- function(skel) {
  skel <- (.to_binary_matrix(skel) > 0) * 1L
  nr <- nrow(skel); nc <- ncol(skel)
  lin <- which(skel > 0); np <- length(lin)
  if (np == 0L) {
    out <- list(); attr(out, "dims") <- c(nr, nc)
    attr(out, "node_xy") <- matrix(numeric(0), 0L, 2L,
                                   dimnames = list(NULL, c("row", "col")))
    return(out)
  }
  
  id_mat <- integer(nr * nc); id_mat[lin] <- seq_len(np); dim(id_mat) <- c(nr, nc)
  rr0 <- ((lin - 1L) %% nr) + 1L
  cc0 <- ((lin - 1L) %/% nr) + 1L
  
  doff  <- c(-1L,-1L, 0L, 1L, 1L, 1L, 0L,-1L)
  coff  <- c( 0L, 1L, 1L, 1L, 0L,-1L,-1L,-1L)
  rev_d <- c(  5L, 6L, 7L, 8L, 1L, 2L, 3L, 4L)
  
  NB <- matrix(0L, np, 8L)
  for (d in 1:8) {
    r2 <- rr0 + doff[d]; c2 <- cc0 + coff[d]
    ok <- r2 >= 1L & r2 <= nr & c2 >= 1L & c2 <= nc
    nb <- integer(np); nb[ok] <- id_mat[(c2[ok] - 1L) * nr + r2[ok]]
    NB[, d] <- nb
  }
  deg <- rowSums(NB > 0L)
  
  # union-find over adjacent junction (deg>=3) pixels.
  # NOTE: 'uf' (not 'parent') to avoid clashing with any package's parent().
  # Inside find(), <<- reaches this frame's 'uf'; at body level we use plain <-.
  uf <- seq_len(np)
  find <- function(x) {
    r <- x; while (uf[r] != r) r <- uf[r]
    while (uf[x] != r) { nx <- uf[x]; uf[x] <<- r; x <- nx }; r
  }
  is_j <- deg >= 3L
  for (p in which(is_j)) for (d in 1:8) {
    q <- NB[p, d]
    if (q > 0L && is_j[q]) { a <- find(p); b <- find(q); if (a != b) uf[a] <- b }
  }
  
  # Absorb degree-2 pixels that bridge two pixels of the SAME junction cluster.
  # A 90-degree bend in an 8-connected skeleton leaves such a pixel wedged
  # between two contracted junction pixels; traced on its own it would form a
  # 3-px J->J self-loop (a spurious micro-cycle: NA order_from_tip and a
  # phantom branch point). Folding it into the cluster avoids that.
  d2 <- which(deg == 2L)
  if (length(d2)) {
    pos <- NB[d2, , drop = FALSE] > 0L
    i1  <- max.col(pos, ties.method = "first")
    pos[cbind(seq_along(d2), i1)] <- FALSE
    i2  <- max.col(pos, ties.method = "first")
    n1  <- NB[d2, , drop = FALSE][cbind(seq_along(d2), i1)]
    n2  <- NB[d2, , drop = FALSE][cbind(seq_along(d2), i2)]
    repeat {
      cand <- which(!is_j[d2] & is_j[n1] & is_j[n2])
      if (!length(cand)) break
      r1 <- vapply(n1[cand], find, integer(1L))
      r2 <- vapply(n2[cand], find, integer(1L))
      take <- cand[r1 == r2]
      if (!length(take)) break
      for (i in take) { p <- d2[i]; is_j[p] <- TRUE; uf[p] <- find(n1[i]) }
    }
  }
  
  node_label <- function(p) if (is_j[p]) paste0("J", find(p)) else paste0(rr0[p], "_", cc0[p])
  
  consumed <- matrix(FALSE, np, 8L)
  segs <- list()
  # start at every node pixel: tips/isolated (deg != 2) and every junction pixel
  # (which after absorption may itself have degree 2).
  for (p in which(deg != 2L | is_j)) {
    for (d in 1:8) {
      q <- NB[p, d]
      if (q == 0L || consumed[p, d]) next
      if (is_j[q]) { consumed[p, d] <- TRUE; next }   # junction<->junction: contracted away
      consumed[p, d] <- TRUE
      
      buf <- integer(64L); buf[1L] <- p; buf[2L] <- q; len <- 2L
      prev <- p; cur <- q; din <- rev_d[d]
      while (!is_j[cur] && deg[cur] == 2L) {
        dirs <- which(NB[cur, ] > 0L)
        out_dir <- dirs[dirs != din][1L]
        nxt <- NB[cur, out_dir]
        if (len == length(buf)) buf <- c(buf, integer(len))
        len <- len + 1L; buf[len] <- nxt
        prev <- cur; cur <- nxt; din <- rev_d[out_dir]
      }
      consumed[cur, din] <- TRUE
      ids <- buf[seq_len(len)]
      segs[[length(segs) + 1L]] <- list(
        coords = cbind(rr0[ids], cc0[ids]),
        from = node_label(p), to = node_label(cur)
      )
    }
  }
  
  # Junction-cluster centroids. Contraction dissolves the cluster interior, so
  # the traced arms stop on the cluster rim; build_edge_table() re-attaches the
  # rim-to-centroid stub, which is otherwise lost from every root length.
  node_xy <- matrix(numeric(0), 0L, 2L, dimnames = list(NULL, c("row", "col")))
  jp <- which(is_j)
  if (length(jp)) {
    jr  <- vapply(jp, find, integer(1L))
    cr  <- tapply(rr0[jp], jr, mean)
    cc_ <- tapply(cc0[jp], jr, mean)
    node_xy <- cbind(row = as.numeric(cr), col = as.numeric(cc_))
    rownames(node_xy) <- paste0("J", names(cr))
  }
  
  attr(segs, "dims")    <- c(nr, nc)
  attr(segs, "node_xy") <- node_xy
  segs
}


#' Distance from a segment's terminal pixel to its junction-cluster center
#'
#' Junction contraction stops the traced arms on the cluster rim, so this stub is
#' the piece of root length the contraction removed. Tip nodes are not in
#' \code{node_xy} (the pixel already is the node) and contribute nothing.
#'
#' @param lab Node label of that segment end.
#' @param px Length-2 (row, col) of the segment's terminal pixel.
#' @param node_xy Junction-cluster centroids, as attached by \code{trace_segments}.
#' @return A single non-negative length in pixels.
#' @keywords internal
#' @noRd
.stub_length <- function(lab, px, node_xy) {
  if (is.null(node_xy) || nrow(node_xy) == 0L) return(0)
  k <- match(lab, rownames(node_xy))
  if (is.na(k)) return(0)                         # tip node: the pixel is the node
  sqrt((node_xy[k, 1L] - px[1L])^2 + (node_xy[k, 2L] - px[2L])^2)
}


#' Polyline length of one segment, junction stubs included
#'
#' The same definition \code{build_edge_table()} reports as \code{length}, so
#' anything that thresholds on length (pruning) and the table the user reads
#' cannot drift apart.
#'
#' @param s One segment, \code{list(coords, from, to)}.
#' @param node_xy Junction-cluster centroids.
#' @return Length in pixels.
#' @keywords internal
#' @noRd
.segment_length <- function(s, node_xy) {
  p <- s$coords
  sum(sqrt(rowSums(diff(p)^2))) +
    .stub_length(s$from, p[1L, ], node_xy) +
    .stub_length(s$to,   p[nrow(p), ], node_xy)
}


#' Map each node label to the (segment, side) pairs incident on it
#'
#' Three passes of the pipeline need this table. Building it by \code{rbind()}
#' into a growing list slot re-allocated on every segment end; \code{split()}
#' builds it in one pass.
#'
#' Label order is the order of first occurrence, not sorted: the union-find in
#' \code{assign_root_order()} merges roots in the order it walks the nodes, so a
#' different order would renumber \code{root_id}.
#'
#' @param segs Segment list.
#' @return Named list; each element an Nx2 matrix of \code{(segment, side)} rows,
#'   side 1 = \code{from}, side 2 = \code{to}.
#' @keywords internal
#' @noRd
.node_incidence <- function(segs) {
  ns <- length(segs)
  if (ns == 0L) return(list())
  ends <- character(2L * ns)
  ends[seq(1L, 2L * ns, by = 2L)] <- vapply(segs, function(s) s$from, character(1))
  ends[seq(2L, 2L * ns, by = 2L)] <- vapply(segs, function(s) s$to,   character(1))
  seg  <- rep(seq_len(ns), each = 2L)
  side <- rep(c(1L, 2L), times = ns)
  idx  <- split(seq_len(2L * ns), factor(ends, levels = unique(ends)))
  lapply(idx, function(k) cbind(seg[k], side[k]))
}


#' Per-segment measurements from traced segments
#'
#' @param segs Output of \code{trace_segments} / \code{\link{resolve_crossings}}.
#' @param DT Distance-transform matrix on the (cropped) mask.
#' @param node_xy Junction-cluster centroids, as attached by
#'   \code{trace_segments()}. Each segment end that lands on a contracted
#'   junction is extended to its cluster centroid, which restores the
#'   cluster-interior length that contraction removes. Defaults to the
#'   \code{"node_xy"} attribute of \code{segs}; pass \code{NULL} for the raw
#'   rim-to-rim length.
#' @return A data.frame with \code{edge_id}, \code{from}, \code{to}, \code{n_px},
#'   \code{n_orth}, \code{n_diag}, \code{length} (sqrt(2) polyline, px),
#'   \code{length_kimura} (px), and \code{mean}/\code{median}/\code{min_diameter} (px).
#' @keywords internal
#' @noRd
build_edge_table <- function(segs, DT, node_xy = attr(segs, "node_xy")) {
  n <- length(segs)
  if (n == 0L) return(NULL)

  # Filling plain vectors and calling data.frame() once at the end, rather than
  # building one data.frame per segment and rbind()-ing them, is what keeps this
  # from dominating the pipeline: on a root system of a few thousand segments the
  # per-segment version cost more than the tracing it summarizes.
  from <- character(n); to <- character(n)
  n_px <- integer(n); n_orth <- integer(n); n_diag <- integer(n)
  len_poly <- numeric(n); len_kimura <- numeric(n)
  d_mean <- numeric(n); d_median <- numeric(n); d_min <- numeric(n)

  for (i in seq_len(n)) {
    s <- segs[[i]]; p <- s$coords
    dr <- diff(p[, 1]); dc <- diff(p[, 2]); seglen <- sqrt(dr*dr + dc*dc)
    adr <- abs(dr); adc <- abs(dc)
    orth <- (adr + adc) == 1L            # horizontal/vertical unit step
    diag <- (adr == 1L & adc == 1L)      # diagonal unit step
    no <- sum(orth); nd <- sum(diag)
    gap <- sum(seglen[!(orth | diag)])   # jumps across contracted-junction gaps
    ends <- .stub_length(s$from, p[1L, ], node_xy) +
            .stub_length(s$to,   p[nrow(p), ], node_xy)
    rad <- DT[p]

    from[i] <- s$from; to[i] <- s$to
    n_px[i] <- nrow(p); n_orth[i] <- no; n_diag[i] <- nd
    len_poly[i]   <- sum(seglen) + ends                              # sqrt(2) chain code
    len_kimura[i] <- sqrt(nd^2 + (nd + no/2)^2) + no/2 + gap + ends  # Kimura per segment
    d_mean[i]   <- mean(2*rad)
    d_median[i] <- stats::median(2*rad)
    d_min[i]    <- min(2*rad)
  }

  data.frame(edge_id = seq_len(n), from = from, to = to, n_px = n_px,
             n_orth = n_orth, n_diag = n_diag,
             length = len_poly, length_kimura = len_kimura,
             mean_diameter = d_mean, median_diameter = d_median,
             min_diameter = d_min, stringsAsFactors = FALSE)
}


# Each order column has a current name and a deprecated alias. The current
# name says what the number counts over: `order_from_tip`, `strahler_order`
# and `topological_order` label a single segment, `order_from_base` and `root_max_order_from_tip` label
# a whole continuous root. The edge table carries both -- the current name
# computed, the alias copied from it -- and every argument that names an order
# column accepts either.
.ORDER_DEPRECATED <- c(tip_order    = "order_from_tip",
                       root_order   = "root_max_order_from_tip",
                       branch_order = "order_from_base")

.ORDER_COLS <- c("strahler_order", "order_from_tip", "topological_order",
                 "root_max_order_from_tip", "order_from_base")

# Resolves one column name, so a deprecated alias reaching any argument lands
# on the column that is actually computed. A name that is not an order column
# is passed through: `order_col` and `value` accept any column of the table.
.order_col <- function(x) {
  x <- as.character(x)[1L]
  if (x %in% names(.ORDER_DEPRECATED)) unname(.ORDER_DEPRECATED[x]) else x
}

# For the arguments that must name one of the five schemes.
.order_scheme <- function(x) {
  x <- .order_col(x)
  if (!x %in% .ORDER_COLS)
    stop(sprintf("Order scheme must be one of %s.",
                 paste(.ORDER_COLS, collapse = ", ")), call. = FALSE)
  x
}

.add_legacy_order_cols <- function(et) {
  for (old in names(.ORDER_DEPRECATED)) {
    cur <- .ORDER_DEPRECATED[[old]]
    if (!is.null(et[[cur]])) et[[old]] <- et[[cur]]
  }
  et
}


#' Topological order counted from the tips, by leaf-peeling
#'
#' Assigns \code{order_from_tip} per segment: terminal segments are 1; peeling
#' terminals away round by round gives \code{1 + max(child orders)} inward, so
#' the count rises at every junction. Cyclic components without endpoints
#' receive \code{NA}.
#'
#' @param edge_tbl Edge table from \code{\link{build_edge_table}}.
#' @return \code{edge_tbl} with an added integer \code{order_from_tip} column.
#' @keywords internal
#' @noRd
#' @name compute_tip_order
compute_tip_order <- function(edge_tbl) {
  if (is.null(edge_tbl) || nrow(edge_tbl) == 0L) return(edge_tbl)
  nodes <- unique(c(edge_tbl$from, edge_tbl$to))
  ni <- stats::setNames(seq_along(nodes), nodes)
  fi <- as.integer(ni[edge_tbl$from]); ti <- as.integer(ni[edge_tbl$to])
  M <- length(nodes); E <- nrow(edge_tbl)
  active <- rep(TRUE, E); ord <- rep(NA_integer_, E); peel <- 0L
  repeat {
    inc  <- tabulate(c(fi[active], ti[active]), nbins = M)
    leaf <- active & (inc[fi] == 1L | inc[ti] == 1L)
    if (!any(leaf)) break
    peel <- peel + 1L; ord[leaf] <- peel; active[leaf] <- FALSE
  }
  edge_tbl$order_from_tip <- ord
  if (any(is.na(ord)))
    warning(sprintf("%d segment(s) NA order_from_tip (genuine cycle, no endpoints).",
                    sum(is.na(ord))))
  edge_tbl
}


# ---- Opening loops for ordering ----------------------------------------------
#
# Touching roots close loops in the skeleton graph. Peeling from the tips
# (order_from_tip, strahler_order, topological_order) cannot reach a segment on
# a loop, and Strahler and topological order hold the base back, so the path
# from the base to the loop stays unscored too. .open_cycles() scores these
# columns on a copy of the graph in
# which every loop is open:
#   which segment  a spanning forest is grown thickest segment first
#                  (Kruskal); a segment whose two ends are already connected
#                  closes a loop, so the thinnest link of each loop is opened;
#   which end      the end where the segment itself is thinner, since a root
#                  tapers toward its tip and the tip is the end that touches.
#                  The radius is the mean distance transform over 15-35 % and
#                  65-85 % of the segment, clear of the junction blobs at both
#                  ends. Where the two differ by less than 0.25 px the taper is
#                  below what the pixels resolve, and the end whose other
#                  segments are thicker is opened instead.
# The opened segment is unhooked at that end, which makes the end a tip, and
# then ordered like any other segment. Rows, lengths and diameters are left as
# they are; `cycle_cut` marks the opened segments.
.open_cycles <- function(et, segs, DT, root_nodes = NULL) {
  nodes <- unique(c(et$from, et$to))
  fi <- match(et$from, nodes); ti <- match(et$to, nodes)
  uf <- seq_along(nodes)
  find <- function(x) { while (uf[x] != x) { uf[x] <<- uf[uf[x]]; x <- uf[x] }; x }
  cut <- logical(nrow(et))
  for (e in order(et$mean_diameter, et$length, decreasing = TRUE)) {
    a <- find(fi[e]); b <- find(ti[e])
    if (a == b) cut[e] <- TRUE else uf[a] <- b
  }

  thick_at <- function(node, e) {
    nb <- setdiff(which(et$from == node | et$to == node), e)
    if (length(nb)) max(et$mean_diameter[nb]) else 0
  }
  tmp <- et
  for (e in which(cut)) {
    p <- segs[[e]]$coords; n <- nrow(p)
    a <- max(1, round(0.15 * n)):max(1, round(0.35 * n))
    b <- min(n, round(0.65 * n)):min(n, round(0.85 * n))
    # mean, not median: on a thin root the distance values are a few steps of
    # 1 and sqrt(2), and the medians of the two stretches tie
    ra <- mean(DT[p[a, , drop = FALSE]]); rb <- mean(DT[p[b, , drop = FALSE]])
    open_from <- if (abs(ra - rb) >= 0.25) ra < rb else
      thick_at(et$from[e], e) >= thick_at(et$to[e], e)
    if (open_from) tmp$from[e] <- paste0("open", e) else tmp$to[e] <- paste0("open", e)
  }
  tmp <- compute_strahler_order(compute_tip_order(tmp), root_nodes)
  et$order_from_tip <- tmp$order_from_tip
  et$strahler_order <- tmp$strahler_order
  et$topological_order <- tmp$topological_order
  et$cycle_cut <- cut
  et
}


#' Strahler and topological order, rooted at the base of each root system
#'
#' Assigns \code{strahler_order} per segment: every terminal segment is 1, and a
#' segment's order rises only where two of its children share the highest order
#' -- otherwise it inherits that highest order unchanged. This is the
#' morphometric, or stream-order, classification of the fine-root literature
#' (Pregitzer et al. 2002), where first-order roots are the distal, unbranched
#' absorptive roots.
#'
#' The same peeling also assigns \code{topological_order}, the link magnitude
#' of the topological classification (Freschet et al. 2021, Fig. 4c): every
#' terminal segment is 1 and every other segment is the sum of its children,
#' so a segment holds the number of tips beyond it and the basal segment holds
#' the number of tips of its root system.
#'
#' It shares the peeling loop with \code{compute_tip_order()} but not its rule:
#' there, order climbs at every junction, so an axis carrying ten laterals
#' reaches order 11; here it stays 1 until two equal-order roots actually meet.
#'
#' \strong{Rooting.} Strahler ordering is defined on a \emph{rooted} tree, and a
#' skeleton is not rooted: the base of a root system is a free end like any tip,
#' so peeling from every free end at once scores the basal axis 1, alongside the
#' finest laterals. Each connected component is therefore rooted at its thickest
#' free end -- the degree-1 node whose segment has the largest mean diameter,
#' which on a root scan is the proximal end of the main axis. That node is held
#' back from the peeling, so its segment is scored last, from its children, as a
#' rooted traversal would. Components with no free end at all (a pure cycle)
#' receive \code{NA}, as for \code{order_from_tip}. Both columns share the
#' rooting.
#'
#' @param edge_tbl Edge table from \code{\link{build_edge_table}}. Uses
#'   \code{mean_diameter} to root each component, falling back to \code{length}
#'   and then to the first free end found.
#' @param root_nodes Optional free-end node labels; a component holding one is
#'   rooted there instead of at its thickest free end (the first listed wins).
#' @return \code{edge_tbl} with added integer \code{strahler_order} and
#'   \code{topological_order} columns.
#' @keywords internal
#' @noRd
compute_strahler_order <- function(edge_tbl, root_nodes = NULL) {
  if (is.null(edge_tbl) || nrow(edge_tbl) == 0L) return(edge_tbl)
  nodes <- unique(c(edge_tbl$from, edge_tbl$to))
  ni <- stats::setNames(seq_along(nodes), nodes)
  fi <- as.integer(ni[edge_tbl$from]); ti <- as.integer(ni[edge_tbl$to])
  M <- length(nodes); E <- nrow(edge_tbl)

  # ---- one root node per connected component --------------------------------
  ufr  <- seq_len(M)
  find <- function(x) { r <- x; while (ufr[r] != r) r <- ufr[r]
    while (ufr[x] != r) { nx <- ufr[x]; ufr[x] <<- r; x <- nx }; r }
  for (e in seq_len(E)) {
    a <- find(fi[e]); b <- find(ti[e])
    if (a != b) ufr[a] <- b
  }
  comp <- vapply(seq_len(M), find, integer(1))

  deg0 <- tabulate(c(fi, ti), nbins = M)
  w <- if (!is.null(edge_tbl$mean_diameter)) edge_tbl$mean_diameter
       else if (!is.null(edge_tbl$length))   edge_tbl$length
       else rep(1, E)
  w[!is.finite(w)] <- 0

  is_root  <- rep(FALSE, M)
  end_node <- c(fi, ti)                       # every segment end, both columns
  end_w    <- c(w,  w)
  free     <- deg0[end_node] == 1L
  if (any(free)) {
    en <- end_node[free]; o <- order(end_w[free], decreasing = TRUE)
    en <- en[o]
    is_root[en[!duplicated(comp[en])]] <- TRUE   # thickest free end per component
  }
  rn <- match(root_nodes, nodes)
  rn <- rn[!is.na(rn) & deg0[rn] == 1L]
  if (length(rn) > 0L) {
    rn <- rn[!duplicated(comp[rn])]
    is_root[comp %in% comp[rn]] <- FALSE
    is_root[rn] <- TRUE
  }

  # ---- peel toward the root -------------------------------------------------
  active <- rep(TRUE, E)
  ord    <- rep(NA_integer_, E)
  mag    <- rep(NA_integer_, E)
  # Orders of the segments already peeled away at each node. A segment's
  # children are whatever was removed at the end it became a leaf on; a genuine
  # tip has none, which is what makes it order 1. `kids_mag` holds the same
  # children's topological orders.
  kids     <- vector("list", M)
  kids_mag <- vector("list", M)

  strahler <- function(k) {
    if (length(k) == 0L) return(1L)
    m <- max(k)
    if (sum(k == m) >= 2L) m + 1L else m
  }

  repeat {
    inc <- tabulate(c(fi[active], ti[active]), nbins = M)
    # A root node is never a leaf, so its segment waits until everything above
    # it has been scored.
    leaf_at_f <- inc[fi] == 1L & !is_root[fi]
    leaf_at_t <- inc[ti] == 1L & !is_root[ti]
    leaf <- which(active & (leaf_at_f | leaf_at_t))
    if (length(leaf) == 0L) break

    # Score first, then remove and push upward, so segments peeled in the same
    # round cannot see each other's orders.
    leaf_end <- ifelse(leaf_at_f[leaf], fi[leaf], ti[leaf])
    far_end  <- ifelse(leaf_end == fi[leaf], ti[leaf], fi[leaf])
    new_ord  <- vapply(leaf_end, function(u) strahler(kids[[u]]), integer(1))
    # Topological order: a tip is 1, any other segment the sum of its children.
    new_mag  <- vapply(leaf_end, function(u)
      if (length(kids_mag[[u]])) as.integer(sum(kids_mag[[u]])) else 1L, integer(1))

    ord[leaf]    <- new_ord
    mag[leaf]    <- new_mag
    active[leaf] <- FALSE
    for (k in seq_along(leaf)) {
      kids[[far_end[k]]]     <- c(kids[[far_end[k]]], new_ord[k])
      kids_mag[[far_end[k]]] <- c(kids_mag[[far_end[k]]], new_mag[k])
    }
  }

  edge_tbl$strahler_order    <- ord
  edge_tbl$topological_order <- mag
  edge_tbl
}


#' Paint a per-segment value onto the root system (PNG)
#'
#' Colors each segment by any value you supply, over the mask. Segments with
#' \code{NA} are drawn in red so failures stay visible.
#'
#' Two legends are available and the right one is chosen from the data. A
#' branch order is a handful of small integers and reads as named classes, so
#' it gets one labeled swatch per order. A transport quantity -- path
#' resistance, path length from the base, the root length a segment serves --
#' is continuous and gets a color ramp with a scale bar instead. Pass
#' \code{continuous} to override the choice.
#'
#' @param segs Segment list (kept via \code{keep_segments = TRUE}).
#' @param values Numeric vector, one value per segment: an order column, or any
#'   per-segment quantity such as those added by \code{\link{root_transport}}.
#' @param dims Integer length-2 vector, the (cropped) raster dimensions.
#' @param file Output PNG path.
#' @param mask Optional 0/1 mask drawn as a gray background. The pipeline
#'   traces in a frame cropped to the foreground, so a full-size mask is
#'   usually larger than \code{dims}; pass \code{crop_offset} as well and it
#'   is cut to match. Without one, a mismatched mask is dropped with a warning
#'   rather than drawn out of register.
#' @param crop_offset Optional length-2 (row, column) offset of the traced
#'   frame within \code{mask}, as carried by
#'   \code{attr(et, "crop_offset")}.
#' @param max_side Long-side cap (px) for the output image.
#' @param shrink How the layers are reduced when the traced frame is larger
#'   than \code{max_side}. \code{"max"} (default) aggregates blocks of
#'   \code{ceiling(long side / max_side)} pixels by their maximum before
#'   drawing, so a display pixel shows a root, or a segment value, whenever any
#'   of its source pixels does; 1-px skeleton lines and thin roots stay
#'   visible, and where two values share a block the higher one is shown.
#'   \code{"sample"} leaves the reduction to \code{graphics::image()} and the
#'   graphics device, so whether 1-px lines survive depends on the device.
#' @param continuous \code{NA} (default) picks the legend from the data:
#'   continuous when any value has a fractional part or there are more than 24
#'   distinct values, discrete otherwise. \code{TRUE} or \code{FALSE} forces it.
#' @param value_label Optional title drawn above the color bar, e.g.
#'   \code{"path resistance"}. Continuous legend only.
#' @param n_bins Number of color steps in the continuous ramp.
#' @param tip_order Deprecated name for \code{values}.
#' @return Invisibly, \code{file}.
#' @seealso \code{\link{root_transport}} for quantities worth painting.
#' @export
render_order_overlay <- function(segs, values, dims, file,
                                 mask = NULL, crop_offset = NULL,
                                 max_side = 2000,
                                 continuous = NA, value_label = NULL,
                                 n_bins = 64L, tip_order = NULL,
                                 shrink = c("max", "sample")) {
  shrink <- match.arg(shrink)
  if (!is.null(tip_order)) {
    warning("`tip_order` is deprecated; use `values`.", call. = FALSE)
    if (missing(values)) values <- tip_order
  }
  nr <- dims[1]; nc <- dims[2]
  # Without segments there is nothing to paint, and the result would be a
  # picture of the mask with no overlay on it -- a silent blank rather than a
  # failure. Say which argument is missing and where it comes from.
  if (is.null(segs) || length(segs) == 0L)
    stop("`segs` is empty, so there is nothing to paint. Pass ",
         "attr(et, \"segments\"), which root_graph_pipeline() attaches only ",
         "when called with keep_segments = TRUE; branch_order_map() sets that ",
         "for you.", call. = FALSE)
  if (length(values) < length(segs))
    stop("`values` is shorter than `segs`: one value per segment is needed.",
         call. = FALSE)

  # Order labels are a handful of small integers and read best as named
  # classes; a transport quantity is continuous and needs a ramp and a scale
  # bar instead. Anything with a fractional part, or with more distinct levels
  # than a legend can carry, is treated as continuous.
  if (is.na(continuous)) {
    fin <- values[is.finite(values)]
    continuous <- length(fin) > 0L &&
      (any(abs(fin - round(fin)) > 1e-9) || length(unique(fin)) > 24L)
  }

  val_img <- matrix(NA_real_, nr, nc); na_img <- matrix(NA_real_, nr, nc)
  for (i in seq_along(segs)) {
    o <- values[i]; p <- segs[[i]]$coords
    if (is.na(o)) na_img[p] <- 1 else val_img[p] <- o
  }
  rng  <- suppressWarnings(range(values[is.finite(values)]))
  maxo <- suppressWarnings(max(values, na.rm = TRUE)); if (!is.finite(maxo)) maxo <- 1L
  val_f <- .flip_matrix(val_img); na_f <- .flip_matrix(na_img)
  # Segment coordinates are in the cropped frame the pipeline traced in, so a
  # mask straight from the user is usually larger. Cut it down with the offset
  # the edge table carries; without one there is no way to line the two up, so
  # the background is dropped rather than drawn in the wrong place.
  if (!is.null(mask)) {
    mk <- (.to_binary_matrix(mask) > 0) * 1
    if (!identical(dim(mk), c(as.integer(nr), as.integer(nc)))) {
      if (!is.null(crop_offset) && length(crop_offset) == 2L) {
        r0 <- as.integer(crop_offset[1]); c0 <- as.integer(crop_offset[2])
        if (r0 + nr <= nrow(mk) && c0 + nc <= ncol(mk))
          mk <- mk[r0 + seq_len(nr), c0 + seq_len(nc), drop = FALSE]
      }
      if (!identical(dim(mk), c(as.integer(nr), as.integer(nc)))) {
        warning(sprintf(paste("`mask` is %dx%d but the segments span %dx%d;",
                              "drawing without the background. Pass",
                              "crop_offset = attr(et, \"crop_offset\") to align them."),
                        nrow(mk), ncol(mk), nr, nc), call. = FALSE)
        mk <- matrix(0, nr, nc)
      }
    }
  } else mk <- matrix(0, nr, nc)
  scale <- min(1, max_side / max(nr, nc))
  # Shrinking by block maximum keeps every 1-px line: a display pixel carries
  # a value whenever any pixel of its block does. Blocks are taken in the
  # traced frame, before the flip that orients the layers for image().
  fact <- ceiling(1 / scale)
  if (shrink == "max" && fact > 1L) {
    agg <- function(m) terra::as.matrix(terra::aggregate(terra::rast(m), fact = fact,
                                                         fun = "max", na.rm = TRUE),
                                        wide = TRUE)
    val_f <- .flip_matrix(agg(val_img)); na_f <- .flip_matrix(agg(na_img)); mk <- agg(mk)
  }
  mk_f <- .flip_matrix(mk)
  xs <- seq(0, 1, length.out = nrow(val_f)); ys <- seq(0, 1, length.out = ncol(val_f))

  W <- max(1L, round(nc * scale)); H <- max(1L, round(nr * scale))
  grDevices::png(file, width = W, height = H, units = "px", res = 96)
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(0, 0, 0, 0))

  graphics::image(xs, ys, mk_f, col = c("white", "gray88"), zlim = c(0, 1),
                  axes = FALSE, useRaster = TRUE)

  if (continuous) {
    nb  <- max(2L, as.integer(n_bins))
    pal <- grDevices::hcl.colors(nb, "viridis")
    # A constant-valued map has a zero-width range, which gives breaks that are
    # not strictly increasing; widen it so image() still has something to bin.
    # With no finite value at all there is nothing to scale to, so the bar is
    # labeled 0-1 and nothing is painted.
    if (!all(is.finite(rng))) rng <- c(0, 1)
    else if (diff(rng) <= 0)  rng <- c(rng[1] - 0.5, rng[1] + 0.5)
    brk <- seq(rng[1], rng[2], length.out = nb + 1L)
    if (any(!is.na(val_f)))
      graphics::image(xs, ys, val_f, col = pal, breaks = brk,
                      add = TRUE, useRaster = TRUE)
  } else {
    pal <- grDevices::hcl.colors(max(maxo, 1L), "viridis")
    # image() derives breaks from the data, so an all-NA layer must be skipped
    if (any(!is.na(val_f)))
      graphics::image(xs, ys, val_f, col = pal, breaks = seq(0.5, maxo + 0.5, by = 1),
                      add = TRUE, useRaster = TRUE)
  }
  if (any(!is.na(na_f)))
    graphics::image(xs, ys, na_f, col = "red", zlim = c(0, 1),
                    add = TRUE, useRaster = TRUE)

  if (continuous) {
    # vertical color bar, labeled at both ends and the middle
    nb <- length(pal); y0 <- 0.55; y1 <- 0.97
    yy <- seq(y0, y1, length.out = nb + 1L)
    for (k in seq_len(nb))
      graphics::rect(0.012, yy[k], 0.032, yy[k + 1L], col = pal[k], border = NA)
    graphics::rect(0.012, y0, 0.032, y1, border = "gray40")
    lab <- function(y, v) graphics::text(0.036, y, format(v, digits = 3),
                                         adj = 0, cex = 0.65)
    lab(y0, rng[1]); lab((y0 + y1) / 2, mean(rng)); lab(y1, rng[2])
    if (!is.null(value_label))
      graphics::text(0.012, y1 + 0.025, value_label, adj = 0, cex = 0.7, font = 2)
    if (any(is.na(values))) {
      graphics::rect(0.012, y0 - 0.05, 0.032, y0 - 0.02, col = "red", border = NA)
      graphics::text(0.036, y0 - 0.035, "no value", adj = 0, cex = 0.65)
    }
  } else {
    for (k in seq_len(maxo)) {
      yt <- 0.99 - (k - 1) * 0.035
      graphics::rect(0.01, yt - 0.03, 0.035, yt, col = pal[k], border = NA)
      graphics::text(0.04, yt - 0.015, sprintf("order %d", k), adj = 0, cex = 0.7)
    }
    if (any(is.na(values))) {
      yt <- 0.99 - maxo * 0.035
      graphics::rect(0.01, yt - 0.03, 0.035, yt, col = "red", border = NA)
      graphics::text(0.04, yt - 0.015, "unordered", adj = 0, cex = 0.7)
    }
  }
  invisible(file)
}


# Mean color of each segment, from its skeleton pixels. Near a junction the
# skeleton of a lateral runs inside its parent and picks up the parent's
# color, so pixels within (distance transform at the junction + 1) px of a
# junction of two or more segment ends are left out; a segment that lies
# entirely within such zones keeps all its pixels. `rgb` is an
# nrow x ncol x 3 array on the segments' grid. Returns an n x 3 matrix.
.segment_rgb <- function(segs, rgb, DT) {
  nr <- dim(rgb)[1]
  node_xy <- attr(segs, "node_xy")
  deg <- table(unlist(lapply(segs, function(s) c(s$from, s$to))))
  out <- matrix(NA_real_, length(segs), 3L, dimnames = list(NULL, c("mean_R", "mean_G", "mean_B")))
  for (i in seq_along(segs)) {
    s <- segs[[i]]
    r <- s$coords[, 1]; c <- s$coords[, 2]
    keep <- rep(TRUE, length(r))
    for (lab in c(s$from, s$to)) {
      if (deg[[lab]] < 2L || is.null(node_xy) || !lab %in% rownames(node_xy)) next
      jc  <- node_xy[lab, ]
      rad <- DT[min(max(1, floor(jc[1] + 0.5)), nrow(DT)),
                min(max(1, floor(jc[2] + 0.5)), ncol(DT))] + 1
      keep <- keep & (r - jc[1])^2 + (c - jc[2])^2 > rad^2
    }
    if (!any(keep)) keep[] <- TRUE
    idx <- r[keep] + (c[keep] - 1) * nr
    for (k in 1:3) out[i, k] <- mean(rgb[, , k][idx])
  }
  out
}


# ---- Crowns ----------------------------------------------------------------------
#
# A crown names the root a fragment grows from. Strahler is rooted at that
# root's free end nearest the click, and order_from_base counts generations
# from that root; a fragment without a crown keeps the thickest-root rule.

# Crowns as an n x 2 matrix (row, col): from c(row, col), a matrix, or a
# data.frame with columns row and col (e.g. one image's rows of the
# pick_crowns() CSV). Rows with NA are dropped; NULL when none remain.
.as_crowns <- function(crowns) {
  if (is.data.frame(crowns)) crowns <- cbind(crowns$row, crowns$col)
  crowns <- matrix(as.numeric(crowns), ncol = 2L)
  crowns <- crowns[stats::complete.cases(crowns), , drop = FALSE]
  if (nrow(crowns) == 0L) NULL else crowns
}

# Each click -> the mask fragment it lands on (nearest root pixel within
# `snap_px`) -> the nearest skeleton pixel of that fragment -> its segment ->
# that segment's root (root_id) -> the root's free end nearest the click. A
# click anywhere along a main axis thus seeds it at the end nearer the click.
# A root with no free end seeds order_from_base only (node NA). One crown per
# fragment; later clicks on the same fragment are ignored with a message.
# `crowns` and the tip labels ("row_col") are in the traced frame.
.snap_crowns <- function(et, crowns, segs, mask, snap_px = 30) {
  deg  <- table(c(et$from, et$to))
  tips <- names(deg)[deg == 1L & !startsWith(names(deg), "J")]
  px     <- do.call(rbind, lapply(segs, `[[`, "coords"))
  px_seg <- rep(seq_along(segs), vapply(segs, function(s) nrow(s$coords), integer(1)))
  lab    <- .label_regions((mask > 0) * 1, directions = 8)
  px_lab <- lab[px]

  out <- NULL
  for (k in seq_len(nrow(crowns))) {
    rc <- round(crowns[k, ])
    fr <- if (all(rc >= 1 & rc <= dim(lab))) .fragment_at(lab, rc, snap_px) else NA
    if (is.na(fr)) {
      message(sprintf("crown %d: no root within %g px -- ignored", k, snap_px)); next
    }
    if (!is.null(out) && fr %in% out$fragment) {
      message(sprintf("crown %d: its fragment already has a crown -- ignored", k)); next
    }
    on <- which(!is.na(px_lab) & px_lab == fr)
    if (length(on) == 0L) {
      message(sprintf("crown %d: the fragment has no skeleton -- ignored", k)); next
    }
    d   <- (px[on, 1] - rc[1])^2 + (px[on, 2] - rc[2])^2
    hit <- px_seg[on[which.min(d)]]
    rs  <- which(et$root_id == et$root_id[hit])
    cand <- intersect(unique(c(et$from[rs], et$to[rs])), tips)
    node <- NA_character_; seg <- hit
    # A root whose ends all meet other roots has no free end to root
    # strahler_order and topological_order at; those two keep the
    # thickest-free-end rule for this fragment.
    if (length(cand) == 0L)
      message(sprintf(paste("crown %d: the root under it has no free end --",
                            "it seeds order_from_base only"), k))
    if (length(cand) > 0L) {
      tr   <- do.call(rbind, lapply(strsplit(cand, "_"), as.numeric))
      node <- cand[which.min((tr[, 1] - rc[1])^2 + (tr[, 2] - rc[2])^2)]
      seg  <- which(et$from == node | et$to == node)[1]
    }
    out <- rbind(out, data.frame(crown = k, row = crowns[k, 1], col = crowns[k, 2],
                                 fragment = fr, seg = seg, node = node,
                                 root_id = et$root_id[seg]))
  }
  out
}

# order_from_base from the edge table, seeded at the given roots (at most one
# per fragment). At each node, the root with two segment ends there passes
# through and is the parent; every root with one end there is its lateral --
# the parent/lateral links assign_root_order() builds. Generations are hops
# from the seed plus one. A fragment without a seed starts at its thickest
# root (length-weighted mean diameter), which reproduces assign_root_order().
.order_from_base_seeded <- function(et, seed_roots = integer(0)) {
  n_roots <- max(et$root_id)
  ends <- data.frame(node = c(et$from, et$to), rid = c(et$root_id, et$root_id))
  adj  <- vector("list", n_roots)
  for (r_at_node in split(ends$rid, ends$node)) {
    tab  <- table(r_at_node)
    cont <- as.integer(names(tab)[tab >= 2L])
    lats <- as.integer(names(tab)[tab == 1L])
    if (length(cont) != 1L || length(lats) == 0L) next
    for (L in lats) {
      adj[[cont]] <- c(adj[[cont]], L)
      adj[[L]]    <- c(adj[[L]], cont)
    }
  }
  root_dia <- vapply(seq_len(n_roots), function(g) {
    ix <- et$root_id == g
    w <- et$length[ix]; d <- et$mean_diameter[ix]
    if (sum(w) > 0) sum(d * w) / sum(w) else mean(d)
  }, numeric(1))

  gen <- rep(NA_integer_, n_roots); seen <- logical(n_roots)
  for (start in seq_len(n_roots)) {
    if (seen[start]) next
    comp <- start; seen[start] <- TRUE; qi <- 1L
    while (qi <= length(comp)) {
      for (w in adj[[comp[qi]]]) if (!seen[w]) { seen[w] <- TRUE; comp <- c(comp, w) }
      qi <- qi + 1L
    }
    own  <- seed_roots[seed_roots %in% comp]
    seed <- if (length(own) > 0L) own[1] else comp[which.max(root_dia[comp])]
    d <- rep(NA_integer_, n_roots); d[seed] <- 0L; q <- seed; qj <- 1L
    while (qj <= length(q)) {
      v <- q[qj]; qj <- qj + 1L
      for (w in adj[[v]]) if (is.na(d[w])) { d[w] <- d[v] + 1L; q <- c(q, w) }
    }
    gen[comp] <- d[comp] + 1L
  }
  as.integer(gen[et$root_id])
}


#' Skeleton-to-graph root ordering pipeline (pixel units)
#'
#' Core engine: crops to the foreground, computes the distance transform, traces
#' segments with junction contraction, merges crossings that thinning split
#' into two junctions, resolves crossings, optionally prunes weak tips, and
#' assigns all five order schemes. Returns a per-segment edge table in
#' \emph{pixels}; use \code{\link{branch_order_map}} for a unit-aware wrapper.
#'
#' @details
#' Five order columns are produced (see \code{\link{branch_order_map}} for the
#' full rules): \code{order_from_tip}, \code{strahler_order} and
#' \code{topological_order} per segment,
#' \code{root_max_order_from_tip} and \code{order_from_base} per continuous root.
#' \code{color_by} selects which one the overlay uses. The deprecated aliases
#' \code{tip_order}, \code{root_order} and \code{branch_order} are copies of
#' those columns and \code{color_by} accepts them too.
#'
#' @param skel Binary skeleton: single-layer \code{SpatRaster} (preferred) or 0/1
#'   matrix. Do not pre-convert a raster with \code{as.matrix()}. If
#'   \code{NULL}, it is computed from \code{mask} via
#'   \code{skeletonize_image()}.
#' @param mask Filled root mask on the same grid for the distance transform.
#'   Required if \code{skel} is \code{NULL}.
#' @param verbose Print progress.
#' @param dt_backend Distance-transform backend: \code{"auto"}, \code{"imager"}, or \code{"baseR"}.
#' @param crop Crop to the foreground bounding box (with a 1-px pad) first.
#' @param overlay_png Optional path for the validation PNG.
#' @param max_side Long-side cap (px) for the overlay.
#' @param keep_segments Attach the traced segments as \code{attr(., "segments")}
#'   (needed for re-plotting and classification maps).
#' @param resolve_overlaps Resolve degree-4 crossings by continuity.
#' @param splice_passthrough Dissolve contracted junctions that carry only two
#'   segment ends (bends and thinning artifacts, not branch points) by splicing
#'   the two arms into one segment. Leave \code{TRUE} unless you specifically
#'   want one edge per traced skeleton chain.
#' @param merge_split_crossings Before crossings are resolved, join two
#'   degree-3 junctions linked by a short bridge into one degree-4 node when
#'   they look like one X crossing that thinning has split. The test needs no
#'   setting: the bridge must be no longer than a crossing of two roots of the
#'   measured widths at the measured angle leaves, the two through-roots must
#'   be straight, cross at 20 degrees or more, and have widths within a ratio of
#'   0.5 of each other, and no arm may be a short spur. Applies only when
#'   \code{resolve_overlaps = TRUE}. Default \code{TRUE}.
#' @param crossing_straight Straightness threshold for crossing resolution.
#' @param crossing_diam_ratio Opt-in thickness test at a degree-4 node, off by
#'   default (\code{0} = resolve on geometry alone).
#'   When set (0.5 is a reasonable value), a node is treated as a crossing only
#'   if the two candidate through-roots are within this thickness ratio of each
#'   other, widths compared as \eqn{(w_1 + 1) / (w_2 + 1)} px; otherwise it is read as a bilateral branch and left intact. This is
#'   a genuine trade-off, not a free win: a thick axis crossed by a thin root and
#'   a thick axis with two thin laterals are the same shape in outline, so
#'   raising the threshold fixes the second case and breaks the first. Set it
#'   only if your material has more bilateral branching than fine-over-coarse
#'   crossing.
#' @param color_by Which order column the overlay colors by.
#' @param diam_weight Diameter-vs-angle weight for which arms continue the same
#'   root, at junctions and at crossings (\code{>= 0}; \code{0} uses angle
#'   only).
#' @param prune_min_length,prune_min_diameter,prune_iter,prune_min_protrusion_ratio
#'   Optional terminal-segment pruning (off when \code{prune_iter = 0}); passed
#'   to \code{\link{prune_terminal_segments}} as \code{min_length},
#'   \code{min_diameter}, \code{iter} and \code{min_protrusion_ratio}.
#' @param open_cycles Score \code{order_from_tip}, \code{strahler_order} and
#'   \code{topological_order} on a copy of the graph in which every loop is
#'   opened. Touching roots close loops, and tip-peeling orders leave every
#'   segment on a loop, and Strahler and topological order also the path from
#'   the base to it, \code{NA}. With \code{TRUE}, the
#'   thinnest segment of each loop is unhooked at its thinner end, where a
#'   tapering root has its tip, and ordered as a lateral; a logical column
#'   \code{cycle_cut} marks those segments. Lengths, diameters and the other
#'   order columns are unchanged. Default \code{TRUE}; \code{FALSE} leaves
#'   loop segments unordered (\code{NA}).
#' @param rgb Optional color image on the same grid as \code{skel}: a
#'   \code{SpatRaster}, array or file path with at least three layers, read as
#'   R, G and B. When given, the edge table gains \code{mean_R}, \code{mean_G}
#'   and \code{mean_B}, the mean of each layer over the segment's skeleton
#'   pixels, in the image's own value range. Pixels within the junction radius
#'   plus 1 px of a junction are left out, because a lateral's skeleton runs
#'   inside its parent there and takes on the parent's color. The mean is only
#'   as good as the root's width in pixels: on synthetic roots of radius 2 px
#'   or more it is within 1-2 units of the drawn 8-bit color, but a root 1 px
#'   in radius, or a blurred scan, mixes in the surrounding soil.
#' @param crowns Optional crown points, one per root fragment, as row and
#'   column of the input image: \code{c(row, col)}, an n x 2 matrix, or a
#'   data.frame with columns \code{row} and \code{col} such as one image's
#'   rows of the \code{\link{pick_crowns}} CSV. A crown seeds the fragment it
#'   lands on: the root under the click becomes the base of
#'   \code{order_from_base}, and \code{strahler_order} and
#'   \code{topological_order} are rooted at that root's free end nearest the
#'   click. If that root has no free end (every end meets another root), the
#'   crown seeds \code{order_from_base} only, the two other columns keep the
#'   thickest free end, and a message says so. Fragments without a crown keep
#'   the thickest-root rule. \code{order_from_tip} and
#'   \code{root_max_order_from_tip} do not depend on a base and are unchanged.
#'   The snapped crowns are attached as \code{attr(., "crowns")}.
#' @param crown_snap_px A crown further than this from any root pixel is
#'   ignored with a message.
#' @return A per-segment edge table (data.frame) with order and diameter columns
#'   in pixels, carrying \code{attr}s \code{crop_offset}, \code{dims}, and
#'   (if requested) \code{segments}.
#' @seealso \code{\link{branch_order_map}}
#' @export
root_graph_pipeline <- function(skel = NULL, mask = NULL, verbose = TRUE,
                                dt_backend = "auto", crop = TRUE,
                                overlay_png = NULL, max_side = 2000,
                                keep_segments = FALSE,
                                resolve_overlaps = TRUE, splice_passthrough = TRUE,
                                crossing_straight = -0.5, crossing_diam_ratio = 0,
                                color_by = c("strahler_order", "order_from_base",
                                             "root_max_order_from_tip", "order_from_tip",
                                             "topological_order"),
                                diam_weight = 0.5,
                                prune_min_length = 0, prune_min_diameter = 0, prune_iter = 0L,
                                prune_min_protrusion_ratio = 0.5,
                                merge_split_crossings = TRUE,
                                open_cycles = TRUE, rgb = NULL, crowns = NULL,
                                crown_snap_px = 30) {
  color_by <- .order_scheme(color_by)
  t0 <- Sys.time()
  if (is.null(skel)) {
    if (is.null(mask)) stop("Either 'skel' or 'mask' must be supplied.")
    if (verbose) cat("No 'skel' supplied; computing skeleton via skeletonize_image()...\n")
    skel <- skeletonize_image(mask, verbose = FALSE)
  }
  skel <- .to_binary_matrix(skel)
  if (is.null(mask)) {
    warning("No 'mask'; using skeleton for the DT (diameters ~1 px).")
    mask <- skel
  } else {
    mask <- .to_binary_matrix(mask)
    if (!all(dim(mask) == dim(skel))) stop("'skel' and 'mask' dims must match.")
  }
  
  if (!is.null(rgb)) {
    rgb <- load_flexible_image(rgb, output_format = "array", scale = "none")
    if (length(dim(rgb)) < 3L || dim(rgb)[3] < 3L)
      stop("'rgb' needs at least three layers (R, G, B).", call. = FALSE)
    if (!all(dim(rgb)[1:2] == dim(skel)))
      stop("'rgb' and 'skel' dims must match.", call. = FALSE)
  }

  ro <- 0L; co <- 0L
  if (crop) {
    fg <- (skel > 0) | (mask > 0)
    if (!any(fg)) { warning("Empty image."); return(NULL) }
    rs <- which(rowSums(fg) > 0); cs <- which(colSums(fg) > 0)
    r1 <- min(rs); r2 <- max(rs); c1 <- min(cs); c2 <- max(cs)
    # 1-px background pad so foreground at the bbox edge keeps a nearby background
    r1 <- max(1L, r1 - 1L); r2 <- min(nrow(skel), r2 + 1L)
    c1 <- max(1L, c1 - 1L); c2 <- min(ncol(skel), c2 + 1L)
    skel <- skel[r1:r2, c1:c2, drop = FALSE]; mask <- mask[r1:r2, c1:c2, drop = FALSE]
    if (!is.null(rgb)) rgb <- rgb[r1:r2, c1:c2, , drop = FALSE]
    ro <- r1 - 1L; co <- c1 - 1L
    if (verbose) cat(sprintf("Cropped to %dx%d (offset %d,%d)\n", nrow(skel), ncol(skel), ro, co))
  }
  dims <- c(nrow(skel), ncol(skel))
  
  if (verbose) cat("Distance transform...\n")
  DT <- .distance_transform_edt(mask, backend = dt_backend)
  if (verbose) cat("Tracing + contracting junctions...\n")
  segs <- trace_segments(skel)
  if (verbose) cat(sprintf("  %d segment(s)\n", length(segs)))
  .check_skeleton_coverage(segs, skel)
  
  if (splice_passthrough) {
    n0 <- length(segs)
    segs <- .splice_passthrough(segs)
    if (verbose) cat(sprintf("  spliced pass-through nodes: %d -> %d segment(s)\n",
                             n0, length(segs)))
  }
  
  if (resolve_overlaps && merge_split_crossings) {
    segs <- .merge_split_crossings(segs, DT, straight_dot = crossing_straight)
    if (verbose) cat(sprintf("  merged split crossings: %d\n",
                             max(0L, attr(segs, "n_merged_crossings"))))
  }

  if (resolve_overlaps) {
    n0 <- length(segs)
    segs <- resolve_crossings(segs, DT = DT, straight_dot = crossing_straight,
                              diam_ratio = crossing_diam_ratio,
                              diam_weight = diam_weight, verbose = verbose)
    if (verbose) cat(sprintf("  resolved crossings: %d -> %d segment(s)\n", n0, length(segs)))
  }
  
  if (prune_iter > 0L &&
      (prune_min_length > 0 || prune_min_diameter > 0 || prune_min_protrusion_ratio > 0)) {
    n0 <- length(segs)
    segs <- prune_terminal_segments(segs, DT, min_length = prune_min_length,
                                    min_diameter = prune_min_diameter, iter = prune_iter,
                                    min_protrusion_ratio = prune_min_protrusion_ratio)
    if (verbose) cat(sprintf("  pruned weak tips: %d -> %d segment(s)\n", n0, length(segs)))
  }
  
  edge_tbl <- build_edge_table(segs, DT)
  if (is.null(edge_tbl)) { warning("No segments."); return(edge_tbl) }
  if (!is.null(rgb)) edge_tbl <- cbind(edge_tbl, .segment_rgb(segs, rgb, DT))
  if (verbose) cat("Tip order...\n")
  if (open_cycles) {
    edge_tbl <- .open_cycles(edge_tbl, segs, DT)
    if (verbose) cat(sprintf("  opened %d loop(s) for ordering\n", sum(edge_tbl$cycle_cut)))
  } else {
    edge_tbl <- compute_tip_order(edge_tbl)
    edge_tbl <- compute_strahler_order(edge_tbl)
  }
  edge_tbl <- assign_root_order(segs, edge_tbl, diam_weight = diam_weight)
  hit <- NULL
  if (!is.null(crowns <- .as_crowns(crowns))) {
    crowns[, 1] <- crowns[, 1] - ro; crowns[, 2] <- crowns[, 2] - co
    hit <- .snap_crowns(edge_tbl, crowns, segs, mask, snap_px = crown_snap_px)
  }
  if (!is.null(hit)) {
    rn <- hit$node[!is.na(hit$node)]
    rooted <- if (open_cycles) .open_cycles(edge_tbl, segs, DT, rn) else
      compute_strahler_order(edge_tbl, rn)
    edge_tbl$strahler_order    <- rooted$strahler_order
    edge_tbl$topological_order <- rooted$topological_order
    edge_tbl$order_from_base <- .order_from_base_seeded(edge_tbl, hit$root_id)
    hit$row <- hit$row + ro; hit$col <- hit$col + co
    if (verbose) cat(sprintf("  seeded %d fragment(s) at a crown\n", nrow(hit)))
  }
  edge_tbl <- .add_legacy_order_cols(edge_tbl)
  
  attr(edge_tbl, "crop_offset") <- c(row = ro, col = co)
  attr(edge_tbl, "dims") <- dims
  if (keep_segments) attr(edge_tbl, "segments") <- segs
  if (!is.null(hit)) attr(edge_tbl, "crowns") <- hit
  
  if (!is.null(overlay_png)) {
    if (verbose) cat(sprintf("Overlay (%s) -> %s\n", color_by, overlay_png))
    render_order_overlay(segs, edge_tbl[[color_by]], dims, overlay_png,
                         mask = mask, max_side = max_side)
  }
  if (verbose) {
    ok <- !is.na(edge_tbl$order_from_tip)
    cat(sprintf("Done in %.2fs. %d segments, max order %d, total length %.1f px\n",
                as.numeric(difftime(Sys.time(), t0, units = "secs")), nrow(edge_tbl),
                if (any(ok)) max(edge_tbl$order_from_tip[ok]) else 0L, sum(edge_tbl$length)))
  }
  edge_tbl
}


# ---- example ---------------------------------------------------------------
# skel_rast <- skeletonize_image(img)
# mask_rast <- load_flexible_image(img, output_format = "spatrast", scale = "binary")
# edge_tbl  <- root_graph_pipeline(skel_rast, mask_rast,
#                                  dt_backend  = "imager",
#                                  overlay_png = "order_validation.png")
# # Re-plot later (needs keep_segments = TRUE on the call above):
# # render_order_overlay(attr(edge_tbl,"segments"), edge_tbl$order_from_tip,
# #                      attr(edge_tbl,"dims"), "order_validation.png", mask = mask_rast)


#' Native-resolution validation of a sub-window
#'
#' Renders a small window at \code{scale}x magnification (no downsampling) so the
#' order-colored graph can be checked against the skeleton. Skeleton pixels are
#' gray; traced/ordered pixels are colored on top, so bare gray reveals skeleton
#' the graph missed. Coordinates are in the original image frame.
#'
#' @param et An \code{edges} table carrying \code{attr(., "segments")} and
#'   \code{attr(., "crop_offset")} (run with \code{keep_segments = TRUE}).
#' @param skel The original skeleton (\code{SpatRaster} or matrix) for the gray background.
#' @param r_range,c_range Integer length-2 row/column ranges (original coordinates).
#' @param scale Magnification factor (device px per image px).
#' @param file Output PNG path.
#' @param order_col Which order column to color by. A deprecated alias
#'   resolves to the column it names.
#' @return Invisibly, \code{file}.
#' @examples
#' \dontrun{
#' res <- branch_order_map(skel, mask, order = "root_max_order_from_tip", unit = "px")
#' plot_order_window(res$edges, skel, r_range = c(1, 500), c_range = c(1, 500),
#'                   file = tempfile(fileext = ".png"))
#' }
#' @export
plot_order_window <- function(et, skel, r_range, c_range, scale = 3, file = "window.png",
                              order_col = "root_max_order_from_tip") {
  segs <- attr(et, "segments")
  if (is.null(segs)) stop("Re-run root_graph_pipeline(..., keep_segments = TRUE).")
  order_col <- .order_col(order_col)
  if (!order_col %in% names(et)) order_col <- "order_from_tip"
  ord_vec <- et[[order_col]]
  off <- attr(et, "crop_offset"); ro <- as.integer(off["row"]); co <- as.integer(off["col"])
  smat <- .to_binary_matrix(skel)
  r0 <- r_range[1]; r1 <- r_range[2]; c0 <- c_range[1]; c1 <- c_range[2]
  hh <- r1 - r0 + 1L; ww <- c1 - c0 + 1L
  skel_w <- smat[r0:r1, c0:c1]
  ord <- matrix(NA_real_, hh, ww)
  for (i in seq_along(segs)) {
    p <- segs[[i]]$coords
    R <- p[, 1] + ro; C <- p[, 2] + co                 # cropped frame -> original frame
    keep <- R >= r0 & R <= r1 & C >= c0 & C <= c1
    if (!any(keep)) next
    ord[cbind(R[keep] - r0 + 1L, C[keep] - c0 + 1L)] <- ord_vec[i]
  }
  maxo <- suppressWarnings(max(ord_vec, na.rm = TRUE)); if (!is.finite(maxo)) maxo <- 1L
  pal <- grDevices::hcl.colors(max(maxo, 1L), "viridis")
  grDevices::png(file, width = ww * scale, height = hh * scale); on.exit(grDevices::dev.off())
  graphics::par(mar = c(0, 0, 0, 0))
  skel_f <- .flip_matrix(skel_w); ord_f <- .flip_matrix(ord)
  xs <- seq(0, 1, length.out = nrow(skel_f)); ys <- seq(0, 1, length.out = ncol(skel_f))
  graphics::image(xs, ys, skel_f, col = c("white", "gray75"), axes = FALSE, useRaster = TRUE)
  graphics::image(xs, ys, ord_f, col = pal, breaks = seq(0.5, maxo + 0.5, by = 1),
                  add = TRUE, useRaster = TRUE)
  invisible(file)
}


#' Unit tangent of a segment at one endpoint
#'
#' Direction pointing away from the node into the segment, averaged over the
#' first/last \code{look} pixels.
#' @keywords internal
#' @noRd
.endpoint_tangent <- function(coords, side, look = 5L) {
  n <- nrow(coords); k <- min(look, n)
  v <- if (side == 1L) coords[k, ] - coords[1, ] else coords[n - k + 1L, ] - coords[n, ]
  nrm <- sqrt(sum(v^2)); if (nrm == 0) return(c(0, 0)); v / nrm
}

#' Pair up the arms of a node, as many as can be paired
#'
#' The arms of a node are paired wherever a pair runs through it. Pairing as
#' many arms as possible is what lets a node with more than four arms be read
#' at all: six arms meeting at one pixel can be three roots crossing. Among the
#' matchings that pair the most arms, the lowest total of \code{cost} wins.
#'
#' Enumeration is exhaustive, which is why \code{resolve_crossings()} declines
#' a node with more than eight arms: the number of matchings grows faster than
#' the information in them does, and a node that wide is a tangle rather than a
#' crossing.
#'
#' @param dmat \code{k x k} matrix of pairing costs; lower is a better pair.
#' @param elig \code{k x k} logical; which pairs are straight enough to join.
#' @return A list of integer pairs, possibly empty.
#' @keywords internal
#' @noRd
.match_arms <- function(dmat, elig) {
  k    <- nrow(dmat)
  best <- list(prs = list(), n = -1L, tot = Inf)
  walk <- function(used, prs, tot) {
    free <- which(!used)
    if (length(free) < 2L) {
      if (length(prs) > best$n || (length(prs) == best$n && tot < best$tot))
        best <<- list(prs = prs, n = length(prs), tot = tot)
      return(invisible(NULL))
    }
    a <- free[1L]
    u <- used; u[a] <- TRUE
    walk(u, prs, tot)                                   # leave this arm over
    for (b in free[-1L]) if (elig[a, b]) {
      u2 <- used; u2[c(a, b)] <- TRUE
      walk(u2, c(prs, list(c(a, b))), tot + dmat[a, b])
    }
  }
  walk(rep(FALSE, k), list(), 0)
  best$prs
}


# ---- Split crossings ---------------------------------------------------------
#
# Thinning often turns an X crossing into two degree-3 junctions joined by a
# short "bridge" segment. resolve_crossings() acts on degree-4 nodes only, so
# such a crossing would read as two branch points and cut both roots in two.
# .merge_split_crossings() joins the two junctions into one degree-4 node
# when the geometry is that of a crossing:
#   1. no arm is a spur: an arm ending in a tip within 1.5 root widths of its
#      junction is outline noise, not a root passing through;
#   2. the four arms form two straight pairs that each run through the bridge
#      (tangent dot product below `straight_dot`);
#   3. the two pairs are of comparable width, (w1 + 1) / (w2 + 1) of at least
#      `diam_ratio`, so two thin laterals leaving a thick axis are not merged;
#   4. the pairs cross at `min_angle` or more; below that two roots run side
#      by side and a crossing gives no bound on the bridge;
#   5. the bridge is no longer than .crossing_bridge() predicts for two roots
#      of these widths crossing at this angle.
# The limits are in root widths, so they carry over between scan resolutions.
# The bridge segment is removed and its two junctions become one node at
# their midpoint; resolve_crossings() then splices the node as any other
# degree-4 crossing. Where two bridges share a junction only the shorter is
# merged, since merging both would make a degree-5 node.

# Unit direction of an arm leaving its node, measured from `skip` to
# `skip + span` pixels along the arm, past the stretch where the skeleton
# bends into the junction. `side` is the arm end that touches the node.
.arm_dir <- function(coords, side, skip, span) {
  if (side == 2L) coords <- coords[nrow(coords):1, , drop = FALSE]
  n  <- nrow(coords)
  i0 <- min(n, 1 + skip); i1 <- min(n, 1 + skip + span)
  if (i1 == i0) { i0 <- 1; i1 <- n }
  v <- coords[i1, ] - coords[i0, ]; nrm <- sqrt(sum(v^2))
  if (nrm == 0) c(0, 0) else v / nrm
}

# Bridge length a true crossing leaves. Two roots of widths w1 and w2 crossing
# at angle theta overlap in a parallelogram; thinning turns its long diagonal
# into the bridge, shortened at both ends by 1.0-1.35 root widths on synthetic
# crossings of radius 2-8 px. `end_trim = 0.75` puts the limit a little above
# every measured crossing.
.crossing_bridge <- function(theta, w1, w2, end_trim = 0.75) {
  a <- w1 / sin(theta); b <- w2 / sin(theta)
  sqrt(a^2 + b^2 + 2 * a * b * cos(theta)) - end_trim * (w1 + w2) / 2
}

.merge_split_crossings <- function(segs, DT, diam_ratio = 0.5, min_angle = 20,
                                   straight_dot = -0.5) {
  if (length(segs) < 5L) return(segs)
  dims <- attr(segs, "dims"); node_xy <- attr(segs, "node_xy")
  from <- vapply(segs, `[[`, "", "from")
  to   <- vapply(segs, `[[`, "", "to")
  deg  <- table(c(from, to))
  cand <- which(startsWith(from, "J") & startsWith(to, "J") & from != to &
                  as.integer(deg[from]) == 3L & as.integer(deg[to]) == 3L)
  if (length(cand) == 0L) return(segs)
  seg_w <- vapply(segs, function(s) 2 * stats::median(DT[s$coords]), numeric(1))
  seg_L <- vapply(segs, .segment_length, numeric(1), node_xy = node_xy)

  ok <- vapply(cand, function(i) {
    a <- from[i]; b <- to[i]
    # the four arms as (segment, side touching the node, node 1 = a / 2 = b)
    ends <- function(ids, side, node)
      if (length(ids)) cbind(ids, side, node) else matrix(0L, 0, 3)
    arms <- rbind(ends(which(from == a), 1L, 1L), ends(which(to == a), 2L, 1L),
                  ends(which(from == b), 1L, 2L), ends(which(to == b), 2L, 2L))
    arms <- arms[arms[, 1] != i, , drop = FALSE]
    # an arm that also runs from a to b closes a small loop: not an X
    if (nrow(arms) != 4L || anyDuplicated(arms[, 1])) return(FALSE)

    w_arm <- seg_w[arms[, 1]]
    far   <- ifelse(arms[, 2] == 1L, to[arms[, 1]], from[arms[, 1]])
    if (any(!startsWith(far, "J") & seg_L[arms[, 1]] < 1.5 * mean(w_arm))) return(FALSE)

    skip <- ceiling(mean(w_arm) / 2); span <- max(5, ceiling(1.5 * mean(w_arm)))
    tg <- t(vapply(seq_len(4), function(m)
      .arm_dir(segs[[arms[m, 1]]]$coords, arms[m, 2], skip, span), numeric(2)))
    dmat <- tg %*% t(tg)
    elig <- dmat < straight_dot & outer(arms[, 3], arms[, 3], "!=")
    prs  <- .match_arms(dmat, elig)
    if (length(prs) < 2L) return(FALSE)

    pw <- vapply(prs, function(q) mean(w_arm[q]), numeric(1))
    if ((min(pw) + 1) / (max(pw) + 1) < diam_ratio) return(FALSE)
    d1 <- tg[prs[[1]][1], ] - tg[prs[[1]][2], ]
    d2 <- tg[prs[[2]][1], ] - tg[prs[[2]][2], ]
    theta <- acos(min(1, abs(sum(d1 * d2)) / sqrt(sum(d1^2) * sum(d2^2))))
    if (theta < min_angle * pi / 180) return(FALSE)
    seg_L[i] <= .crossing_bridge(theta, pw[1], pw[2])
  }, logical(1))

  pick <- integer(0); used <- character(0)
  for (i in cand[ok][order(seg_L[cand[ok]])]) {
    if (from[i] %in% used || to[i] %in% used) next
    pick <- c(pick, i); used <- c(used, from[i], to[i])
  }
  if (length(pick) == 0L) return(segs)

  a <- from[pick]; b <- to[pick]                     # node b is renamed to node a
  node_xy[a, ] <- (node_xy[a, , drop = FALSE] + node_xy[b, , drop = FALSE]) / 2
  node_xy <- node_xy[!rownames(node_xy) %in% b, , drop = FALSE]
  k <- match(from, b); from[!is.na(k)] <- a[k[!is.na(k)]]
  k <- match(to,   b); to[!is.na(k)]   <- a[k[!is.na(k)]]
  keep <- setdiff(seq_along(segs), pick)
  segs <- segs[keep]
  for (j in seq_along(keep)) { segs[[j]]$from <- from[keep[j]]; segs[[j]]$to <- to[keep[j]] }
  attr(segs, "dims") <- dims; attr(segs, "node_xy") <- node_xy
  attr(segs, "n_merged_crossings") <- length(pick)
  segs
}


#' Resolve root crossings by continuity
#'
#' At clean degree-4 nodes (an X overlap of two roots in projection) the arms
#' are spliced pairwise into through-roots, dissolving the crossing-induced
#' cycle. A pair is eligible when its tangents are straight enough
#' (\code{straight_dot}); among eligible pairings the one with the lowest total
#' of \code{dot - diam_weight * width_similarity} wins, so a root that bends a
#' little at the crossing stays one root when it keeps its width. Genuine
#' branches (degree 3) and ambiguous nodes are left untouched.
#'
#' @param segs Segment list from \code{trace_segments}.
#' @param DT Distance-transform matrix. Optional but recommended: it enables the
#'   thickness test that separates a crossing from a bilateral branch (see
#'   \code{diam_ratio}). Without it, geometry alone decides.
#' @param straight_dot A crossing is resolved only if both candidate pairs have
#'   tangent dot product below this (more negative = straighter; -0.5 ~ >120deg).
#' @param look Pixels used to estimate endpoint tangents and local radii.
#' @param diam_ratio Minimum thickness ratio between the two through-roots, or
#'   \code{0} (default) to disable the test. Two thin laterals leaving a thick
#'   axis in opposite directions look exactly like an X in outline, and so does
#'   a thin root crossing a thick one; no threshold gets both right, which is
#'   why this is off unless the caller asks for it.
#' @param diam_weight Weight of width similarity against straightness when
#'   choosing which eligible arms pair up, \code{>= 0}. Width similarity is
#'   \code{min / max} of the two arms' median radius. \code{0} (default) pairs
#'   by direction alone. Needs \code{DT}.
#' @param verbose Report nodes where no pair of arms was straight enough to
#'   join, which \code{assign_root_order()} reads as one continuation plus
#'   laterals.
#' @return A segment list with crossings spliced; \code{attr(., "dims")} preserved.
#' @keywords internal
#' @noRd
resolve_crossings <- function(segs, DT = NULL, straight_dot = -0.5, look = 5L,
                              diam_ratio = 0, diam_weight = 0, verbose = FALSE) {
  ns <- length(segs)
  if (ns < 2L) return(segs)
  
  tang <- lapply(seq_len(ns), function(i) {
    p <- segs[[i]]$coords
    list(.endpoint_tangent(p, 1L, look), .endpoint_tangent(p, 2L, look))
  })
  side_tan <- function(i, s) tang[[i]][[s]]
  # Representative radius per segment, for the crossing-vs-bilateral-branch test
  # and the width term of the pairing. Measured over the whole segment, not at
  # the node: every arm is swollen where it enters a junction, so an end-window
  # makes a thin lateral look thick.
  seg_rad <- if (is.null(DT) || (diam_ratio <= 0 && diam_weight <= 0)) NULL else
    vapply(seq_len(ns), function(i) stats::median(DT[segs[[i]]$coords]), numeric(1))
  
  node_inc <- .node_incidence(segs)

  partner_seg  <- matrix(0L, ns, 2)
  partner_side <- matrix(0L, ns, 2)
  
  n_unpaired <- 0L
  for (lab in names(node_inc)) {
    inc <- node_inc[[lab]]
    k <- nrow(inc)
    if (k < 4L) next                                 # a junction, not a crossing
    if (k > 8L) { n_unpaired <- n_unpaired + 1L; next }   # see .match_arms()

    tg   <- lapply(seq_len(k), function(m) side_tan(inc[m, 1], inc[m, 2]))
    dmat <- matrix(0, k, k)
    for (a in seq_len(k)) for (b in seq_len(k))
      dmat[a, b] <- sum(tg[[a]] * tg[[b]])
    elig <- dmat < straight_dot                      # straight enough to join
    diag(elig) <- FALSE

    # Pairing cost: the dot product (more negative = straighter), lowered by
    # diam_weight times how alike the two arms are in width. Two roots crossing
    # at a shallow angle give two nearly equally straight pairings; the width
    # term then keeps each root whole, where direction alone would join the
    # thick arm on one side to the thin arm on the other.
    cost <- dmat
    if (diam_weight > 0 && !is.null(seg_rad)) {
      r <- seg_rad[inc[, 1]]
      wsim <- outer(r, r, function(x, y)
        ifelse(pmax(x, y) > 0, pmin(x, y) / pmax(x, y), 1))
      cost <- dmat - diam_weight * wsim
    }

    prs <- .match_arms(cost, elig)
    if (length(prs) == 0L) { n_unpaired <- n_unpaired + 1L; next }

    if (!is.null(seg_rad) && diam_ratio > 0) {
      # a crossing joins roots of comparable thickness; a bilateral branch
      # pairs a thick axis against two thin laterals, and must be left alone.
      # Widths are compared as (w1 + 1) / (w2 + 1): a width counts whole
      # pixels, so at 2-5 px a one-pixel difference alone would halve the
      # plain ratio, while the pad barely moves the ratio of wide roots.
      rad <- seg_rad[inc[, 1]]
      pd  <- vapply(prs, function(q) mean(rad[q]), numeric(1))
      if ((min(pd) + 0.5) / (max(pd) + 0.5) < diam_ratio) {
        n_unpaired <- n_unpaired + 1L
        next
      }
    }

    # An arm left unpaired is a lateral, and it has to stay attached to
    # something. The pair it leaves is therefore held back from splicing, so
    # the node keeps two endpoints there and assign_root_order() reads it as an
    # ordinary junction. Splicing every pair would leave the lateral touching
    # the interior of a segment, which a segment list cannot express, and the
    # lateral would come away as a root of its own with a tip that is not
    # there. Its pair is the one holding the arm closest in direction, the
    # thinner pair breaking a tie, since a lateral is likelier to leave a
    # thinner root than the thickest axis at the node.
    over <- setdiff(seq_len(k), unlist(prs))
    hold <- integer(0)
    for (m in over) {
      near <- vapply(prs, function(q) max(dmat[m, q]), numeric(1))
      cand <- which(near >= max(near) - 1e-9)
      if (length(cand) > 1L && !is.null(seg_rad) && diam_ratio > 0) {
        rad  <- seg_rad[inc[, 1]]
        cand <- cand[which.min(vapply(prs[cand], function(q) mean(rad[q]),
                                      numeric(1)))]
      }
      hold <- c(hold, cand[1])
    }

    for (i in seq_along(prs)) {
      if (i %in% hold) next
      a <- inc[prs[[i]][1], ]; b <- inc[prs[[i]][2], ]
      partner_seg[a[1], a[2]]  <- b[1]; partner_side[a[1], a[2]]  <- b[2]
      partner_seg[b[1], b[2]]  <- a[1]; partner_side[b[1], b[2]]  <- a[2]
    }
  }

  if (verbose && n_unpaired > 0L)
    cat(sprintf(paste0("  %d node(s) with no pair straight enough to join; ",
                       "each is read as one continuation plus laterals\n"),
                n_unpaired))

  if (!any(partner_seg > 0L)) return(segs)
  .stitch_chains(segs, partner_seg, partner_side)
}


#' Follow partner links and concatenate segments into single polylines
#'
#' Shared back end for \code{\link{resolve_crossings}} and
#' \code{\link{.splice_passthrough}}. Chains are always entered from a free end
#' (a side with no partner); only after every open chain is consumed are the
#' remaining closed rings walked. Starting mid-chain would emit the two halves
#' as separate segments and leave the node unresolved.
#'
#' @param segs Segment list.
#' @param partner_seg,partner_side \code{length(segs) x 2} integer matrices; the
#'   segment/side that each (segment, side) is spliced to, or 0 for a free end.
#' @return A segment list with chains concatenated; \code{"dims"} and
#'   \code{"node_xy"} attributes are preserved.
#' @keywords internal
#' @noRd
.stitch_chains <- function(segs, partner_seg, partner_side) {
  ns <- length(segs)
  side_lab <- function(i, s) if (s == 1L) segs[[i]]$from else segs[[i]]$to
  # open chains first, closed rings last
  order_starts <- c(which(partner_seg[, 1] == 0L | partner_seg[, 2] == 0L),
                    which(partner_seg[, 1] != 0L & partner_seg[, 2] != 0L))
  visited <- logical(ns); out <- list()
  for (s0 in order_starts) {
    if (visited[s0]) next
    start_side <- if (partner_seg[s0, 1] == 0L) 1L
    else if (partner_seg[s0, 2] == 0L) 2L else 1L     # last case: closed loop fallback
    coords_list <- list()
    cur <- s0; enter_side <- start_side
    start_lab <- side_lab(s0, start_side)
    last_seg <- s0; last_exit <- if (start_side == 1L) 2L else 1L
    guard <- 0L
    repeat {
      visited[cur] <- TRUE
      p <- segs[[cur]]$coords
      if (enter_side == 2L) p <- p[nrow(p):1, , drop = FALSE]
      coords_list[[length(coords_list) + 1L]] <- p
      exit_side <- if (enter_side == 1L) 2L else 1L
      last_seg <- cur; last_exit <- exit_side
      nxt <- partner_seg[cur, exit_side]
      if (nxt == 0L || visited[nxt]) break
      enter_side <- partner_side[cur, exit_side]
      cur <- nxt
      guard <- guard + 1L; if (guard > ns) break
    }
    full <- do.call(rbind, coords_list)
    out[[length(out) + 1L]] <- list(coords = full,
                                    from = start_lab,
                                    to   = side_lab(last_seg, last_exit))
  }
  attr(out, "dims")    <- attr(segs, "dims")
  attr(out, "node_xy") <- attr(segs, "node_xy")
  out
}


#' Splice segments across pass-through nodes
#'
#' A contracted junction cluster carrying only \emph{two} segment ends is not a
#' branch point -- it is a bend or a thinning artifact that fragmented one root
#' into two edges. Splicing the pair back together restores contiguous segments,
#' so \code{n_segments} and \code{mean_segment_length} describe roots rather than
#' skeleton staircases, and the cluster the two arms straddle is re-counted as
#' polyline length instead of being dropped.
#'
#' @param segs Segment list from \code{\link{trace_segments}}.
#' @return A segment list with pass-through nodes dissolved; attributes preserved.
#' @keywords internal
#' @noRd
.splice_passthrough <- function(segs) {
  ns <- length(segs)
  if (ns < 2L) return(segs)
  node_inc <- .node_incidence(segs)
  partner_seg  <- matrix(0L, ns, 2)
  partner_side <- matrix(0L, ns, 2)
  for (lab in names(node_inc)) {
    inc <- node_inc[[lab]]
    if (nrow(inc) != 2L) next
    if (inc[1, 1] == inc[2, 1]) next                  # self-loop: leave it alone
    a <- inc[1, ]; b <- inc[2, ]
    partner_seg[a[1], a[2]] <- b[1]; partner_side[a[1], a[2]] <- b[2]
    partner_seg[b[1], b[2]] <- a[1]; partner_side[b[1], b[2]] <- a[2]
  }
  if (!any(partner_seg > 0L)) return(segs)
  .stitch_chains(segs, partner_seg, partner_side)
}


#' Group segments into roots and assign the two per-root order columns
#'
#' Segments are grouped into continuous roots: at each junction the continuation
#' pair is the two arms maximizing \code{straightness + diam_weight * diameter
#' consistency}, where consistency combines how alike the two arms are with how
#' thick they are relative to the node; the odd arm out is a lateral.
#' \code{root_max_order_from_tip} is the largest \code{order_from_tip} found
#' along a root, stamped on every segment of it. \code{order_from_base} counts
#' generations outward: the thickest root (length-weighted mean diameter) in each
#' connected component is 1, its laterals 2, and so on.
#'
#' @param segs Segment list (post crossing-resolution).
#' @param edge_tbl Edge table with \code{order_from_tip} already assigned.
#' @param diam_weight Diameter-vs-angle weight for the continuation choice (>= 0).
#' @param look Pixels used to estimate endpoint tangents.
#' @return \code{edge_tbl} with added \code{root_max_order_from_tip},
#'   \code{order_from_base} and \code{root_id} columns.
#' @keywords internal
#' @noRd
assign_root_order <- function(segs, edge_tbl, diam_weight = 0.5, look = 5L) {
  ns <- length(segs)
  if (ns == 0L) return(edge_tbl)
  diam <- edge_tbl$mean_diameter
  tang <- lapply(seq_len(ns), function(i) {
    p <- segs[[i]]$coords
    list(.endpoint_tangent(p, 1L, look), .endpoint_tangent(p, 2L, look))
  })
  
  node_inc <- .node_incidence(segs)

  ufr <- seq_len(ns)
  find <- function(x) { r <- x; while (ufr[r] != r) r <- ufr[r]
  while (ufr[x] != r) { nx <- ufr[x]; ufr[x] <<- r; x <- nx }; r }
  unite <- function(i, j) { ri <- find(i); rj <- find(j); if (ri != rj) ufr[ri] <<- rj }
  
  node_cont <- list(); node_lats <- list()
  for (lab in names(node_inc)) {
    inc <- node_inc[[lab]]; k <- nrow(inc)
    if (k < 2L) next
    if (k == 2L) {                                      # pure pass-through, no lateral
      unite(inc[1, 1], inc[2, 1])
      node_cont[[lab]] <- c(inc[1, 1], inc[2, 1]); node_lats[[lab]] <- integer(0)
      next
    }
    # k >= 3: pick the continuation pair (straightest + most similar diameter)
    # Diameter similarity alone would pick the wrong pair: two identical thin
    # laterals score a perfect 1 while two near-identical thick arms score
    # slightly less, so at a 4-way node the laterals outscore the parent axis.
    # The diameter term is therefore scaled by how thick the pair is relative
    # to the node (`dmag`), which breaks that tie in favor of the thick axis
    # among equally straight, equally consistent candidates.
    dmax <- max(diam[inc[, 1]], na.rm = TRUE)
    bi <- NA_integer_; bj <- NA_integer_; best <- -Inf
    for (m in 1:(k - 1L)) for (n in (m + 1L):k) {
      ti <- tang[[inc[m, 1]]][[inc[m, 2]]]; tj <- tang[[inc[n, 1]]][[inc[n, 2]]]
      di <- diam[inc[m, 1]]; dj <- diam[inc[n, 1]]
      straight <- -sum(ti * tj)
      dsim <- if (max(di, dj) > 0) min(di, dj) / max(di, dj) else 1
      dmag <- if (is.finite(dmax) && dmax > 0) min(di, dj) / dmax else 1
      sc <- straight + diam_weight * dsim * dmag
      if (sc > best) { best <- sc; bi <- m; bj <- n }
    }
    unite(inc[bi, 1], inc[bj, 1])
    node_cont[[lab]] <- c(inc[bi, 1], inc[bj, 1])
    node_lats[[lab]] <- inc[-c(bi, bj), 1]              # remaining arms = laterals
  }
  
  root <- vapply(seq_len(ns), find, integer(1))
  roots_u <- sort(unique(root))
  rid <- match(root, roots_u)                          # 1..n_roots per segment
  n_roots <- length(roots_u)
  
  # (2) root_max_order_from_tip: the largest order_from_tip along each root, so
  # a thick main axis keeps its high value out to its tip
  grp_max <- tapply(edge_tbl$order_from_tip, rid,
                    function(v) if (all(is.na(v))) NA_integer_ else max(v, na.rm = TRUE))
  edge_tbl$root_max_order_from_tip <- as.integer(grp_max[as.character(rid)])
  
  # (3) order_from_base: generation, THICKEST root in each connected component = 1,
  # counting up by branching hops outward. parent = continuation root at a
  # junction; child = each lateral root. Component connectivity is undirected.
  ep <- integer(0); ec <- integer(0)
  for (lab in names(node_cont)) {
    cont <- node_cont[[lab]]; lats <- node_lats[[lab]]
    if (length(cont) == 0L || length(lats) == 0L) next
    Rp <- rid[cont[1]]
    for (L in lats) { ep <- c(ep, Rp); ec <- c(ec, rid[L]) }
  }
  
  # per-root diameter (length-weighted) to choose the thickest = seed
  root_dia <- numeric(n_roots)
  for (g in seq_len(n_roots)) {
    ix <- which(rid == g); w <- edge_tbl$length[ix]; d <- edge_tbl$mean_diameter[ix]
    root_dia[g] <- if (sum(w) > 0) sum(d * w) / sum(w) else mean(d)
  }
  
  # undirected root adjacency
  adj <- vector("list", n_roots)
  for (e in seq_along(ep)) {
    adj[[ep[e]]] <- c(adj[[ep[e]]], ec[e]); adj[[ec[e]]] <- c(adj[[ec[e]]], ep[e])
  }
  
  gen <- rep(NA_integer_, n_roots); seen <- logical(n_roots)
  for (start in seq_len(n_roots)) {
    if (seen[start]) next
    comp <- integer(0); q <- start; seen[start] <- TRUE; qi <- 1L   # gather component
    while (qi <= length(q)) {
      v <- q[qi]; qi <- qi + 1L; comp <- c(comp, v)
      for (w in adj[[v]]) if (!seen[w]) { seen[w] <- TRUE; q <- c(q, w) }
    }
    seed <- comp[which.max(root_dia[comp])]                          # thickest root
    d <- rep(NA_integer_, n_roots); d[seed] <- 0L; q2 <- seed; qj <- 1L
    while (qj <= length(q2)) {                                       # hops from seed
      v <- q2[qj]; qj <- qj + 1L
      for (w in adj[[v]]) if (is.na(d[w])) { d[w] <- d[v] + 1L; q2 <- c(q2, w) }
    }
    gen[comp] <- d[comp] + 1L
  }
  edge_tbl$order_from_base <- as.integer(gen[rid])
  
  # (4) architecture counts: tips (degree-1 endpoints) and branch points.
  # A branch point is a branching junction on the parent (continuation) root;
  # it is attributed to the parent segment so summing by order aggregates
  # correctly. For an ordinary 3-way fork this equals the number of laterals.
  node_deg <- vapply(node_inc, nrow, integer(1))            # incidence per node label
  edge_tbl$n_tips <- as.integer((node_deg[edge_tbl$from] == 1L) +
                                  (node_deg[edge_tbl$to]   == 1L))
  n_bp <- integer(ns)
  for (lab in names(node_cont)) {
    lats <- node_lats[[lab]]; cont <- node_cont[[lab]]
    if (length(lats) > 0L && length(cont) > 0L) n_bp[cont[1]] <- n_bp[cont[1]] + 1L
  }
  edge_tbl$n_branch_points <- as.integer(n_bp)
  
  edge_tbl$root_id <- rid
  edge_tbl
}


# ============================================================
# PACKAGE-FACING WRAPPERS
# ============================================================

#' Prune short or thin terminal segments
#'
#' Iteratively removes terminal (degree-1) segments below a length, diameter or
#' protrusion-ratio threshold. Segments are only deleted, never re-routed, so
#' the ordering stays valid. Skeleton-level pruning before the pipeline is an alternative, fully
#' modular approach.
#'
#' @details
#' Between passes the junctions left behind are re-checked: once a lateral is
#' gone its branch point carries only two arms, so the parent's two pieces are
#' spliced back into one segment before the next pass measures them. Without
#' that step a multi-pass prune eats healthy axes, because each parent piece
#' between two former branch points is short enough on its own to look like a
#' spur. Set \code{splice = FALSE} to delete laterals without splicing.
#'
#' @param segs Segment list from \code{trace_segments}.
#' @param DT Distance-transform matrix (for the diameter test).
#' @param min_length Minimum segment length (px) to keep a terminal segment.
#' @param min_diameter Minimum segment diameter (px) to keep a terminal segment.
#' @param iter Number of pruning passes.
#' @param splice Re-join the parent across a junction that a removed lateral has
#'   left with only two arms, before the next pass.
#' @param min_protrusion_ratio Minimum protrusion ratio to keep a terminal
#'   segment attached to another segment; 0 switches the test off. The
#'   protrusion ratio is \eqn{(L - r) / r}, where \eqn{L} is the segment
#'   length and \eqn{r} is the distance transform at its junction, i.e. the
#'   parent's radius there. \eqn{L - r} is the part that sticks out beyond the
#'   parent's surface. A value of 0.5 drops a spur that sticks out by less than
#'   half the parent radius; this removes the spur that an edge bump on a thick
#'   root leaves, which a fixed \code{min_length} keeps on thick roots and cuts
#'   from short laterals on thin ones. Segments with no junction (isolated
#'   pieces) are not tested.
#' @return The pruned segment list.
#' @export
prune_terminal_segments <- function(segs, DT, min_length = 0, min_diameter = 0,
                                    iter = 1L, splice = TRUE,
                                    min_protrusion_ratio = 0.5) {
  for (it in seq_len(iter)) {
    if (length(segs) == 0L) break
    if (splice && it > 1L) segs <- .splice_passthrough(segs)
    labs <- unlist(lapply(segs, function(s) c(s$from, s$to)))
    deg <- table(labs)
    node_xy <- attr(segs, "node_xy")
    drop <- logical(length(segs))
    for (i in seq_along(segs)) {
      s <- segs[[i]]
      if (deg[s$from] != 1L && deg[s$to] != 1L) next        # only terminal segments
      # Measured the same way build_edge_table() reports it, junction stub
      # included -- otherwise a segment can be pruned at a min_length it clears
      # in the table the user reads.
      L  <- .segment_length(s, node_xy)
      dm <- 2 * min(DT[s$coords])
      if (L < min_length || dm < min_diameter) drop[i] <- TRUE
      if (min_protrusion_ratio > 0 && !drop[i] && xor(deg[s$from] == 1L, deg[s$to] == 1L)) {
        r_par <- .junction_radius(s, deg, node_xy, DT)
        if (r_par > 0 && (L - r_par) / r_par < min_protrusion_ratio) drop[i] <- TRUE
      }
    }
    if (!any(drop)) break
    dims <- attr(segs, "dims"); node_xy <- attr(segs, "node_xy")
    segs <- segs[!drop]                                  # `[` drops attributes
    attr(segs, "dims") <- dims; attr(segs, "node_xy") <- node_xy
  }
  segs
}

# Distance transform at the junction end of a terminal segment: the radius of
# the root it sits on. The junction-cluster centroid is used when the junction
# has one; otherwise the segment's own end pixel at that side.
.junction_radius <- function(s, deg, node_xy, DT) {
  at_from <- deg[s$from] != 1L
  lab <- if (at_from) s$from else s$to
  k <- if (is.null(node_xy)) NA_integer_ else match(lab, rownames(node_xy))
  p <- if (!is.na(k)) node_xy[k, ] else s$coords[if (at_from) 1L else nrow(s$coords), ]
  r <- min(max(1L, floor(p[1L] + 0.5)), nrow(DT))
  c <- min(max(1L, floor(p[2L] + 0.5)), ncol(DT))
  DT[r, c]
}

#' Prune short or thin spurs from a skeleton or segmentation image
#'
#' Standalone clean-up step that removes short/thin terminal branches ("spurs")
#' that survive segmentation. Spurs are defined on the skeleton graph (that is
#' where connectivity lives), but the result can be returned either as the
#' cleaned skeleton (\code{output = "skeleton"}) or propagated back into
#' segmentation space (\code{output = "mask"}).
#'
#' @details
#' The skeleton is traced into segments and \code{\link{prune_terminal_segments}}
#' removes terminal segments below \code{min_length} / \code{min_diameter} /
#' \code{min_protrusion_ratio},
#' iterated \code{iter} times. For \code{output = "mask"}, each surviving
#' skeleton pixel is regrown by its local distance-transform radius (the medial
#' axis reconstruction) and intersected with the original \code{mask}, so the
#' spur's body is removed from the segmentation while the real roots are
#' restored to their original thickness. A \code{mask} is therefore strongly
#' recommended (and required for trustworthy \code{output = "mask"} and the
#' \code{min_diameter} test); without it diameters collapse to ~1 px.
#'
#' @param skel Binary skeleton: single-layer \code{SpatRaster} or 0/1 matrix.
#' @param mask Filled root mask on the same grid, for the distance transform and
#'   (when \code{output = "mask"}) reconstruction. Optional but recommended.
#' @param min_length Minimum terminal-segment length (px) to keep.
#' @param min_diameter Minimum terminal-segment diameter (px) to keep.
#' @param iter Number of pruning passes.
#' @param min_protrusion_ratio Minimum protrusion ratio (length beyond the
#'   parent's surface over the parent's radius) to keep a terminal segment; 0
#'   switches the test off. See \code{\link{prune_terminal_segments}}.
#' @param output \code{"skeleton"} (default) returns the pruned skeleton;
#'   \code{"mask"} returns the pruned binary segmentation.
#' @param verbose Print progress.
#' @return A cleaned image matching the class of \code{skel} (\code{SpatRaster}
#'   in, \code{SpatRaster} out; matrix in, matrix out).
#' @seealso \code{\link{prune_terminal_segments}}, \code{\link{clean_image}}
#' @export
#' @examples
#' \dontrun{
#' skl <- skeletonize_image(mask)
#' # remove spurs shorter than 15 px, return a cleaned skeleton
#' skl2 <- prune_skeleton(skl, mask, min_length = 15, iter = 2)
#' # ... or clean the segmentation itself
#' seg2 <- prune_skeleton(skl, mask, min_length = 15, output = "mask")
#' }
prune_skeleton <- function(skel, mask = NULL,
                           min_length = 0, min_diameter = 0, iter = 1L,
                           output = c("skeleton", "mask"), verbose = FALSE,
                           min_protrusion_ratio = 0.5) {
  output <- match.arg(output)
  is_rast  <- inherits(skel, "SpatRaster")
  template <- if (is_rast) skel[[1]] else NULL

  skel_m <- .to_binary_matrix(skel)
  if (is.null(mask)) {
    if (output == "mask")
      warning("No 'mask' supplied; reconstructed mask will be ~1 px wide. Pass 'mask' for seg-space pruning.")
    mask_m <- skel_m
  } else {
    mask_m <- .to_binary_matrix(mask)
    if (!all(dim(mask_m) == dim(skel_m))) stop("'skel' and 'mask' dims must match.")
  }

  DT   <- .distance_transform_edt(mask_m)
  segs <- trace_segments(skel_m)
  n0   <- length(segs)
  segs <- prune_terminal_segments(segs, DT, min_length = min_length,
                                  min_diameter = min_diameter, iter = iter,
                                  min_protrusion_ratio = min_protrusion_ratio)
  if (verbose) cat(sprintf("prune_skeleton: %d -> %d segment(s)\n", n0, length(segs)))

  nr <- nrow(skel_m); nc <- ncol(skel_m)
  kept <- matrix(0L, nr, nc)
  for (s in segs) kept[s$coords] <- 1L          # coords are (row, col)

  if (output == "skeleton") {
    out_m <- kept
  } else {
    # Medial-axis reconstruction: stamp a DT-radius disk at each kept pixel,
    # then clip to the original mask so we never grow beyond the real root.
    out_m <- matrix(0L, nr, nc)
    idx   <- which(kept > 0L, arr.ind = TRUE)
    if (nrow(idx) > 0L) {
      rad <- DT[kept > 0L]
      disk_cache <- list()
      for (k in seq_len(nrow(idx))) {
        rr <- max(0L, as.integer(floor(rad[k])))
        key <- as.character(rr)
        off <- disk_cache[[key]]
        if (is.null(off)) {                      # offsets for a disk of radius rr
          g <- expand.grid(dr = -rr:rr, dc = -rr:rr)
          off <- as.matrix(g[g$dr^2 + g$dc^2 <= rr^2, , drop = FALSE])
          disk_cache[[key]] <- off
        }
        R <- idx[k, 1] + off[, 1]; C <- idx[k, 2] + off[, 2]
        ok <- R >= 1L & R <= nr & C >= 1L & C <= nc
        out_m[cbind(R[ok], C[ok])] <- 1L
      }
    }
    out_m <- out_m * mask_m                      # clip to original segmentation
  }

  if (is_rast) {
    out <- terra::rast(template)
    terra::values(out) <- as.vector(t(out_m))
    names(out) <- if (output == "mask") "pruned_mask" else "pruned_skeleton"
    out
  } else out_m
}

#' Rasterise a per-segment value onto the image grid
#'
#' Writes any per-segment column (default the order class) back onto the full
#' image grid, aligned to \code{template}, for masking and zonal statistics.
#' Background pixels are \code{NA}.
#'
#' @details
#' Only pixels that belong to a segment are painted. Junction contraction
#' dissolves the interior of each branch-point cluster, so the map carries one
#' unpainted pixel per branch point and a pixel count taken off the map runs
#' that much below the skeleton. Read lengths from \code{et$length}, which
#' accounts for the contracted pixels; the map is for masking and zonal
#' statistics, not for measuring.
#'
#' @param et An \code{edges} table carrying \code{attr(., "segments")} and
#'   \code{attr(., "crop_offset")} (run with \code{keep_segments = TRUE}).
#' @param template \code{SpatRaster} (or matrix) defining the output grid/extent.
#' @param value Column of \code{et} to rasterise (e.g. \code{"order_from_base"},
#'   \code{"mean_diameter"}).
#' @return A \code{SpatRaster} (or matrix) of \code{value} per root pixel, \code{NA}
#'   elsewhere, aligned to \code{template}.
#' @examples
#' \dontrun{
#' res <- branch_order_map(skel, mask, order = "order_from_base", unit = "px")
#' cmap <- order_classification_map(res$edges, template = skel,
#'                                  value = "order_from_base")
#' }
#' @export
order_classification_map <- function(et, template, value = "order_from_base") {
  segs <- attr(et, "segments")
  value <- .order_col(value)
  if (is.null(segs)) stop("Run with keep_segments = TRUE (branch_order_map does this).")
  if (!value %in% names(et)) stop(sprintf("'%s' is not a column of et.", value))
  off <- attr(et, "crop_offset"); ro <- as.integer(off["row"]); co <- as.integer(off["col"])
  is_rast <- inherits(template, "SpatRaster")
  nr <- if (is_rast) terra::nrow(template) else nrow(template)
  nc <- if (is_rast) terra::ncol(template) else ncol(template)
  m <- matrix(NA_real_, nr, nc)
  vv <- et[[value]]
  for (i in seq_along(segs)) {
    p <- segs[[i]]$coords
    R <- p[, 1] + ro; C <- p[, 2] + co
    ok <- R >= 1L & R <= nr & C >= 1L & C <= nc
    if (any(ok)) m[cbind(R[ok], C[ok])] <- vv[i]
  }
  if (is_rast) {
    out <- terra::rast(template[[1]])
    terra::values(out) <- as.vector(t(m))               # row-major to match terra
    names(out) <- value
    out
  } else m
}

#' Per-order summary of length and diameter
#'
#' Aggregates the per-segment edge table into one row per order class. All
#' lengths and diameters are in the unit of \code{et} (see
#' \code{\link{convert_root_units}}); counts are integers.
#'
#' @param et An \code{edges} table (ideally already in real units via
#'   \code{\link{convert_root_units}} or \code{\link{branch_order_map}}).
#' @param order_col Which order column to group by.
#' @return A data.frame with one row per order:
#'   \describe{
#'     \item{\code{order}}{The order class value.}
#'     \item{\code{n_segments}}{Number of graph segments (edges between nodes).}
#'     \item{\code{n_tips}}{Number of root tips/apices (degree-1 endpoints).}
#'     \item{\code{n_branch_points}}{Number of branching junctions on roots of this
#'       order (= number of laterals departing, for ordinary 3-way forks).}
#'     \item{\code{total_length}}{Summed root length.}
#'     \item{\code{cumulative_length}}{Running total of \code{total_length} from
#'       the first row down to this one. Rows ascend in \code{order}, and an order
#'       with no segments has no row, so the running total steps from one present
#'       order to the next rather than inserting a zero.}
#'     \item{\code{cumulative_fraction}}{\code{cumulative_length} over the total
#'       ordered length, so the last row is 1.}
#'     \item{\code{mean_segment_length}}{Mean length per segment.}
#'     \item{\code{branching_frequency}}{Branch points per unit length
#'       (\code{n_branch_points / total_length}).}
#'     \item{\code{mean_diameter}}{Length-weighted mean diameter.}
#'     \item{\code{median_diameter}}{Median of segment median diameters.}
#'   }
#'   Unordered (NA) segments are excluded and counted in \code{attr(., "n_unordered")}.
#' @export
summarize_orders <- function(et, order_col = "order_from_base") {
  # Thin wrapper over order_metrics() with no grouping, so the per-order
  # aggregation lives in one place. The columns are reshaped to this
  # function's output format: a leading integer `order` column and no
  # `length_fraction` (which order_metrics adds).
  if (is.null(et)) return(data.frame())
  # Resolved here as well as inside order_metrics(), because the attribute
  # below reports which column was aggregated and must name the real one.
  order_col <- .order_col(order_col)
  out <- order_metrics(et, order_col = order_col)
  if (nrow(out) == 0L) return(out)

  n_unordered <- attr(out, "n_unordered")
  out$length_fraction <- NULL
  names(out)[1] <- "order"
  out$order           <- as.integer(out$order)
  out$n_segments      <- as.integer(out$n_segments)
  out$n_tips          <- as.integer(out$n_tips)
  out$n_branch_points <- as.integer(out$n_branch_points)
  out <- out[, c("order", "n_segments", "n_tips", "n_branch_points",
                 "total_length", "cumulative_length", "cumulative_fraction",
                 "mean_segment_length", "branching_frequency",
                 "mean_diameter", "median_diameter")]
  rownames(out) <- NULL
  attr(out, "order_col")   <- order_col
  attr(out, "n_unordered") <- n_unordered
  out
}

#' Convert edge-table lengths and diameters to real units
#'
#' Pixels convert as \code{inch = px / dpi} and \code{cm = px * 2.54 / dpi}.
#' \code{length} is set to the chosen method; \code{length_poly} and
#' \code{length_kimura} are both retained in the same unit.
#'
#' @param et Edge table in pixels (from \code{\link{root_graph_pipeline}}).
#' @param unit One of \code{"cm"}, \code{"inch"}, \code{"px"}.
#' @param dpi Scan resolution (dots per inch).
#' @param length_method \code{"kimura"} (default) or \code{"polyline"}.
#'   \code{"polyline"} is the sqrt(2) chain code: it walks the skeleton pixel
#'   to pixel, counting 1 for an orthogonal step and sqrt(2) for a diagonal one.
#'   A digital line is a staircase, so that walk is longer than the line it
#'   represents and the chain code reports the staircase. Kimura's estimator,
#'   \eqn{\sqrt{n_d^2 + (n_d + n_o/2)^2} + n_o/2} over the diagonal and
#'   orthogonal step counts, corrects for that and is the better estimate of
#'   root length.
#'
#'   Both reduce to the same value when a chain is all orthogonal or all
#'   diagonal, so a perfectly horizontal, vertical or 45-degree segment reports
#'   the same length either way. They differ only where a chain mixes the two,
#'   which is where the staircase is, and there the chain code reads high.
#'   Kimura's correction is derived for straight digital lines, so it is most
#'   exact on segments that are nearly straight; both measures follow whatever
#'   path the skeleton takes, so neither can recover length the skeleton does
#'   not have.
#'
#'   Use \code{"polyline"} to compare against software that reports the chain
#'   code.
#' @return \code{et} with length/diameter columns in \code{unit}; records
#'   \code{unit}, \code{dpi}, \code{length_method} as attributes.
#' @examples
#' \dontrun{
#' et <- root_graph_pipeline(skel, mask)
#' et_cm <- convert_root_units(et, unit = "cm", dpi = 300)
#' }
#' @export
convert_root_units <- function(et, unit = c("cm", "inch", "px"), dpi = 300,
                               length_method = c("kimura", "polyline")) {
  if (is.null(et) || nrow(et) == 0L) return(et)
  unit <- match.arg(unit); length_method <- match.arg(length_method)
  px_factor <- function(u, d) switch(u, px = 1, inch = 1 / d, cm = 2.54 / d)
  # Convert from whatever unit the table is already in, not blindly from pixels,
  # so that applying this twice is idempotent rather than scaling twice. The
  # source unit is read back from the `unit`/`dpi` attributes the last call set.
  from_unit <- attr(et, "unit"); from_dpi <- attr(et, "dpi")
  if (is.null(from_unit)) { from_unit <- "px"; from_dpi <- dpi }
  if (is.null(from_dpi)) from_dpi <- dpi
  f <- px_factor(unit, dpi) / px_factor(from_unit, from_dpi)
  poly_px <- if (is.null(et$length_poly)) et$length else et$length_poly
  et$length_poly     <- poly_px * f
  et$length_kimura   <- et$length_kimura * f
  et$length          <- if (length_method == "kimura") et$length_kimura else et$length_poly
  et$mean_diameter   <- et$mean_diameter * f
  et$median_diameter <- et$median_diameter * f
  et$min_diameter    <- et$min_diameter * f
  attr(et, "unit") <- unit; attr(et, "dpi") <- dpi
  attr(et, "length_method") <- length_method
  et
}

#' Branch-order classification of a root skeleton
#'
#' Main entry point. Converts a binary root skeleton into a per-segment graph,
#' assigns each segment a branching order, and returns the per-segment table, a
#' per-order summary, and a classification raster aligned to the input. Lengths
#' and diameters are reported in real units.
#'
#' @details
#' All five order schemes are always computed and stored on \code{$edges};
#' \code{order} only selects which labels \code{$class_map} and \code{$summary}.
#' Three label a single graph segment and two label a whole continuous root, which
#' is what the column names say: a per-root column holds the same value on every
#' segment of that root, so averaging it over segments weights long roots more.
#' \describe{
#'   \item{\code{order_from_tip} (per segment)}{Leaf-peeling count. Every terminal
#'     segment is order 1; peeling terminals away round by round, a segment's
#'     order is \code{1 + max(child orders)}. It rises toward the interior, so the
#'     distal end of even a thick root is 1. The count runs from the tips inward
#'     (centripetal), the direction root ecology's morphometric classification
#'     uses, but it is not strict Strahler ordering: it increments at
#'     \emph{every} junction, so an axis carrying ten single laterals reaches 11.}
#'   \item{\code{strahler_order} (per segment)}{The same peeling with the strict
#'     rule: a segment's order rises only where two of its children share the
#'     highest order, otherwise it inherits that order unchanged. A lone thin
#'     lateral joining a thick axis leaves the axis where it was. This is the
#'     morphometric classification of Freschet et al. (2021, Fig. 4b).}
#'   \item{\code{topological_order} (per segment)}{The same peeling, summing
#'     instead of taking the highest: every terminal segment is 1 and every
#'     other segment is the sum of its children, so it holds the number of tips
#'     beyond it. The basal segment holds the number of tips of its root
#'     system. This is the link magnitude of the topological classification of
#'     Freschet et al. (2021, Fig. 4c).}
#'   \item{\code{root_max_order_from_tip} (per root)}{No count of its own. Segments
#'     are grouped into continuous roots (continuation rule below) and every
#'     segment of a root takes the \emph{largest} \code{order_from_tip} found
#'     along it -- which, since that column never falls as you move basally, is
#'     its value at the root's basal end. A thick main axis therefore keeps its
#'     high value out to its tip instead of dropping to 1. Sensitive to how deep
#'     the deepest subtree runs. Because \code{order_from_tip} rises at every
#'     junction, including those along one root, a main axis carrying four
#'     unbranched laterals is 5 while the laterals are 1, so the values present
#'     can skip numbers. It is not the reverse of \code{order_from_base} and
#'     matches none of the classifications in Freschet et al. (2021).}
#'   \item{\code{order_from_base} (per root)}{Generation counting, the direction
#'     the developmental classification uses. The thickest root (length-weighted
#'     mean diameter) in each connected component is order 1; counting branching
#'     hops outward, its laterals are 2, theirs 3, and so on. Independent of
#'     subtree depth, so one heavily branched root does not inflate the rest.
#'     Order 1 is chosen by thickness, not by knowing which root grew first.
#'     Freschet et al. (2021, Fig. 4a) number the main axis 0, so this column
#'     is their developmental order plus 1.}
#' }
#' \code{tip_order}, \code{root_order} and \code{branch_order} are deprecated
#' aliases for \code{order_from_tip}, \code{root_max_order_from_tip} and
#' \code{order_from_base}. \code{$edges} carries them as copies of those
#' columns, and \code{order}, \code{order_col} and \code{value} accept them.
#'
#' \strong{Continuation rule} (groups segments into roots, for the two per-root
#' columns): at each junction the two arms forming the same root are chosen by
#' \code{straightness + diam_weight * diameter_similarity}.
#' \code{diam_weight = 0} uses angle only; larger values let thickness dominate.
#' The odd arm out is a lateral. At a crossing (four or more arms), the same
#' weight decides which straight-enough arms are joined through the crossing,
#' so a root that bends slightly there but keeps its width stays one root.
#' Joining arms at a crossing changes the segments themselves, so there
#' \code{diam_weight} also affects \code{order_from_tip},
#' \code{strahler_order} and \code{topological_order}.
#'
#' @param skel Binary skeleton: single-layer \code{SpatRaster} (preferred) or 0/1
#'   matrix. Pass the raster directly; do not pre-convert with \code{as.matrix()}.
#'   If \code{NULL}, it is computed from \code{mask} via
#'   \code{skeletonize_image()}.
#' @param mask Filled (un-thinned) root mask on the same grid, used for the
#'   distance transform / diameters. If \code{NULL}, the skeleton is used and
#'   diameters collapse to ~1 px. Required if \code{skel} is \code{NULL}.
#' @param order Which scheme labels \code{$class_map}/\code{$summary}:
#'   \code{"strahler_order"}, \code{"order_from_tip"},
#'   \code{"topological_order"}, \code{"root_max_order_from_tip"} or
#'   \code{"order_from_base"}. The
#'   deprecated aliases \code{"tip_order"}, \code{"root_order"} and
#'   \code{"branch_order"} resolve to these.
#' @param unit Reporting unit: \code{"cm"}, \code{"inch"}, or \code{"px"}.
#' @param dpi Scan resolution (dots per inch); required for cm/inch.
#' @param length_method \code{"kimura"} (default) or \code{"polyline"}.
#'   The sqrt(2) chain code walks the skeleton pixel to pixel, so it traces a
#'   staircase and reports more length than the line it represents; Kimura's
#'   estimator corrects for that and is the better estimate. The two agree
#'   exactly on a perfectly horizontal, vertical or 45-degree segment and
#'   differ only where a chain mixes orthogonal and diagonal steps. See
#'   \code{\link{convert_root_units}} for the definition. Use
#'   \code{"polyline"} to match software that reports the chain code.
#'
#' @param template \code{SpatRaster} defining the \code{$class_map} grid; defaults
#'   to \code{skel} when it is a raster.
#' @param overlay_png Optional path; writes the order-colored validation PNG.
#' @param return_map Build \code{$class_map}.
#' @param ... Passed to \code{\link{root_graph_pipeline}} (e.g. \code{dt_backend},
#'   \code{crossing_straight}, \code{prune_iter}, and \code{diam_weight} —
#'   the diameter-vs-angle weight for the continuation rule, >= 0).
#' @return An object of class \code{"branchOrderMap"}: a list with \code{$edges},
#'   \code{$summary}, \code{$class_map} (\code{SpatRaster}; chosen order per pixel,
#'   \code{NA} off-root), and \code{$order}, \code{$unit}, \code{$dpi},
#'   \code{$length_method}.
#' @seealso \code{\link{root_graph_pipeline}}, \code{\link{order_classification_map}},
#'   \code{\link{summarize_orders}}, \code{\link{convert_root_units}},
#'   \code{\link{root_transport}} and \code{\link{network_metrics}}, which both
#'   take the \code{$edges} table returned here.
#' @examples
#' \dontrun{
#' skel <- skeletonize_image(mask)
#' res  <- branch_order_map(skel, mask, order = "order_from_base",
#'                          unit = "cm", dpi = 300, dt_backend = "imager")
#' res$summary
#' terra::plot(res$class_map, maxcell = Inf)
#' }
#' @references Freschet GT, Pagès L, Iversen CM, et al. (2021) A starting guide
#'   to root ecology: strengthening ecological concepts and standardising root
#'   classification, sampling, processing and trait measurements. New
#'   Phytologist 232: 973-1122. \doi{10.1111/nph.17572}
#' @export
branch_order_map <- function(skel = NULL, mask = NULL,
                             order = c("strahler_order", "order_from_base",
                                       "root_max_order_from_tip", "order_from_tip",
                                       "topological_order"),
                             unit = "cm", dpi = 300, length_method = "kimura",
                             template = NULL, overlay_png = NULL, return_map = TRUE, ...) {
  order <- .order_scheme(order)
  et <- root_graph_pipeline(skel, mask, color_by = order, keep_segments = TRUE,
                            overlay_png = overlay_png, ...)
  et <- convert_root_units(et, unit = unit, dpi = dpi, length_method = length_method)
  res <- list(edges = et, summary = summarize_orders(et, order),
              order = order, unit = unit, dpi = dpi, length_method = length_method)
  if (return_map && (is.null(et) || nrow(et) == 0L)) {
    warning("No root segments found; returning an empty result without a class_map.")
    return(structure(res, class = "branchOrderMap"))
  }
  if (return_map) {
    tmpl <- if (!is.null(template)) template
    else if (inherits(skel, "SpatRaster")) skel
    else if (inherits(mask, "SpatRaster")) mask else NULL
    if (is.null(tmpl)) {
      warning("No SpatRaster template available; skipping class_map (pass template=).")
    } else {
      res$class_map <- order_classification_map(et, tmpl, value = order)
    }
  }
  structure(res, class = "branchOrderMap")
}


#' Aggregate root architecture by order, or by groups of orders
#'
#' Flexible query over a \code{branch_order_map} result (or its \code{$edges}
#' table): length, diameter, and branching architecture, either one row per order
#' class or one row per named group of orders. Diameter is length-weighted so it
#' reflects how much root length sits at each width. Lengths/diameters are in the
#' unit of \code{x}; counts are integers; \code{branching_frequency} is per unit
#' length.
#'
#' @param x A \code{"branchOrderMap"} object or an \code{edges} data.frame.
#' @param order_col Order column to aggregate by; defaults to the object's
#'   \code{$order}, else \code{"order_from_base"}. A deprecated alias resolves
#'   to the column it names.
#' @param groups How to pool orders into rows:
#'   \itemize{
#'     \item \code{NULL} (default): one row per order class, ascending.
#'     \item A named list of order sets, e.g. \code{list(fine = 1:2,
#'       coarse = 3:5)}. Each element holds values of \code{order_col} and its
#'       name becomes the \code{group} label. Orders that no element lists are
#'       pooled into one extra row named \code{"rest"}, so every ordered segment
#'       is counted exactly once; when nothing is left over that row is absent,
#'       and a group that catches no segment gets no row. Naming one order in two
#'       groups is an error.
#'     \item \code{"thinnest"} or \code{"thickest"}: the one order class with the
#'       smallest or largest length-weighted diameter, with the others pooled into
#'       \code{"rest"}. The pick is by \emph{diameter}, so it does not depend on
#'       how the orders are numbered; the \code{orders} column reports which order
#'       number(s) landed in each row.
#'   }
#' @param focal Deprecated alias for \code{groups}; it warns. A numeric value
#'   or vector is read as
#'   \code{groups = list(focal = focal)}; \code{"thinnest"}, \code{"thickest"}
#'   and the aliases \code{"finest"} / \code{"coarsest"} are read as the matching
#'   \code{groups} string.
#' @return A data.frame with one row per order class or per group:
#'   \describe{
#'     \item{first column}{Named after \code{order_col} and holding the order
#'       value when \code{groups} is \code{NULL}; named \code{group} and holding
#'       the group label otherwise.}
#'     \item{\code{orders}}{Comma-separated order numbers contained in the group.
#'       Present only when \code{groups} is given.}
#'     \item{\code{n_segments}}{Graph segments in the row.}
#'     \item{\code{n_tips}}{Root tips/apices (degree-1 endpoints).}
#'     \item{\code{n_branch_points}}{Branching junctions on roots of the row.}
#'     \item{\code{total_length}}{Summed root length.}
#'     \item{\code{length_fraction}}{Share of total ordered length.}
#'     \item{\code{cumulative_length}}{Running total of \code{total_length} over
#'       the rows above and including this one. Present only when \code{groups} is
#'       \code{NULL}, where the rows ascend in the order value.}
#'     \item{\code{cumulative_fraction}}{\code{cumulative_length} over the total
#'       ordered length, so the last row is 1. Present under the same condition.}
#'     \item{\code{mean_segment_length}}{Mean length per segment.}
#'     \item{\code{branching_frequency}}{Branch points per unit length.}
#'     \item{\code{mean_diameter}}{Length-weighted mean diameter.}
#'     \item{\code{median_diameter}}{Median of segment median diameters.}
#'   }
#'   An order class with no segments has no row, so the per-order rows can skip
#'   values; the cumulative columns step from one present order to the next rather
#'   than inserting a zero, which would drag down any mean taken over the rows.
#'   \code{attr(., "n_unordered")} counts NA-order segments. When \code{groups} is
#'   given, \code{attr(., "groups")} holds the resolved list of order sets,
#'   \code{"rest"} included.
#' @examples
#' \dontrun{
#' res <- branch_order_map(skel, mask, order = "order_from_base", unit = "cm", dpi = 300)
#' order_metrics(res)                                   # per-order table
#' order_metrics(res, groups = list(fine = 1:2))        # orders 1-2 vs "rest"
#' order_metrics(res, groups = list(fine = 1:2, coarse = 3:4))
#' order_metrics(res, groups = "thinnest")              # thinnest class vs "rest"
#' }
#' @export
order_metrics <- function(x, order_col = NULL, groups = NULL, focal = NULL) {
  et <- if (inherits(x, "branchOrderMap")) x$edges else x
  # An empty pipeline (e.g. an image with no roots) yields NULL / 0-row edges;
  # return an empty summary rather than erroring on the missing order column.
  if (is.null(et) || nrow(et) == 0L) return(data.frame())
  if (is.null(order_col))
    order_col <- if (inherits(x, "branchOrderMap")) x$order else "order_from_base"
  order_col <- .order_col(order_col)
  if (!order_col %in% names(et)) stop(sprintf("'%s' is not a column of the edge table.", order_col))
  
  o <- et[[order_col]]; keep <- !is.na(o)
  n_unordered <- sum(!keep)
  o <- o[keep]; len <- et$length[keep]; dia <- et$mean_diameter[keep]; mdn <- et$median_diameter[keep]
  ntip <- if (!is.null(et$n_tips)) et$n_tips[keep] else rep(NA_integer_, length(o))
  nbp  <- if (!is.null(et$n_branch_points)) et$n_branch_points[keep] else rep(NA_integer_, length(o))
  if (length(o) == 0L) return(data.frame())
  total_len <- sum(len)
  
  agg <- function(g, gl = if (is.numeric(g)) sort(unique(g)) else unique(g)) {
    do.call(rbind, lapply(gl, function(k) {
      ix <- g == k; w <- len[ix]; L <- sum(w)
      data.frame(
        group               = k,
        orders              = paste(sort(unique(o[ix])), collapse = ","),
        n_segments          = sum(ix),
        n_tips              = sum(ntip[ix]),
        n_branch_points     = sum(nbp[ix]),
        total_length        = L,
        length_fraction     = L / total_len,
        mean_segment_length = mean(w),
        branching_frequency = if (L > 0) sum(nbp[ix]) / L else NA_real_,
        mean_diameter       = if (L > 0) sum(dia[ix] * w) / L else mean(dia[ix]),
        median_diameter     = stats::median(mdn[ix]),
        stringsAsFactors = FALSE
      )
    }))
  }
  
  if (!is.null(focal)) {
    warning("`focal` is deprecated; use `groups`.", call. = FALSE)
    if (is.null(groups))
      groups <- if (is.character(focal)) focal[1] else list(focal = focal)
  }

  if (is.null(groups)) {
    res <- agg(o); res$orders <- NULL; names(res)[1] <- order_col   # group == order here
    # Rows ascend in the order value and an absent order stays absent, so the
    # running total steps from one present order to the next.
    res$cumulative_length   <- cumsum(res$total_length)
    res$cumulative_fraction <- res$cumulative_length / total_len
    res <- res[, c(order_col, "n_segments", "n_tips", "n_branch_points",
                   "total_length", "length_fraction", "cumulative_length",
                   "cumulative_fraction", "mean_segment_length",
                   "branching_frequency", "mean_diameter", "median_diameter")]
  } else {
    if (is.character(groups)) {
      pick <- c(thinnest = "thinnest", finest = "thinnest",
                thickest = "thickest", coarsest = "thickest")[tolower(groups[1])]
      if (is.na(pick))
        stop("A character `groups` must be \"thinnest\" or \"thickest\"; ",
             "pass a named list to choose the orders yourself.", call. = FALSE)
      lv <- sort(unique(o))
      wdia <- vapply(lv, function(k) { ix <- o == k; w <- len[ix]
      if (sum(w) > 0) sum(dia[ix] * w) / sum(w) else mean(dia[ix]) }, numeric(1))
      groups <- stats::setNames(
        list(lv[if (pick == "thinnest") which.min(wdia) else which.max(wdia)]),
        unname(pick))
    }
    if (!is.list(groups) || is.null(names(groups)) || !all(nzchar(names(groups))))
      stop("`groups` must be a named list of order values, e.g. ",
           "list(fine = 1:2, coarse = 3:5).", call. = FALSE)
    if ("rest" %in% names(groups))
      stop("\"rest\" is the name given to the orders no group lists; ",
           "pick another name for that group.", call. = FALSE)
    flat <- unlist(groups, use.names = FALSE)
    clash <- unique(flat[duplicated(flat)])
    if (length(clash))
      stop(sprintf("Order value(s) %s appear in more than one group; each order belongs to one group.",
                   paste(clash, collapse = ", ")), call. = FALSE)

    g <- rep(NA_character_, length(o))
    for (nm in names(groups)) g[o %in% groups[[nm]]] <- nm
    # Orders no group lists still carry length, so they get a row of their own
    # instead of dropping out of the totals.
    left <- is.na(g)
    g[left] <- "rest"
    if (any(left)) groups[["rest"]] <- sort(unique(o[left]))
    # Empty groups are dropped rather than written as zero rows, which would
    # dilute any mean taken over the rows.
    res <- agg(g, gl = intersect(names(groups), unique(g)))
    names(res)[1] <- "group"
    attr(res, "groups") <- groups
  }
  rownames(res) <- NULL
  attr(res, "order_col")   <- order_col
  attr(res, "n_unordered") <- n_unordered
  res
}
