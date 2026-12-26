# Interactive pickers: crown points per image (pick_crowns) and class pixels
# for the soil classifier (pick_class_pixels). Both run on the same input
# layer below: one window, one input function that turns a click or key into
# an action, a zoom box and a nearest-point lookup for removing a click.

# ---- Shared input layer --------------------------------------------------------

# A separate window: in RStudio, locator() on the plot pane misreads clicks
# once the pane has been resized.
.picker_window <- function(width = 12, height = 8) {
  grDevices::dev.new(width = width, height = height, noRStudioGD = TRUE)
  grDevices::dev.cur()
}

# TRUE when the current device passes mouse AND keyboard events to
# getGraphicsEvent(): the windows() and x11() devices do; quartz() (macOS) and
# the RStudio plot pane do not, and the pickers then fall back to locator()
# plus a console menu.
.has_events <- function() {
  all(c("MouseDown", "Keybd") %in% grDevices::dev.capabilities()$events)
}

# Keys -> actions. Ctrl+Z arrives as "ctrl-Z" or as the ASCII control
# character, depending on the device; Esc as "\033".
.picker_keys <- c("ctrl-Z" = "undo", "\032" = "undo", u = "undo",
                  z = "zoom", f = "full", n = "next", b = "back",
                  q = "quit", "\033" = "quit")

# Key list for the plot title, matching the input mode of the current device.
.picker_help <- function() {
  if (.has_events())
    "left = add | right = remove nearest | u / Ctrl+Z = undo | z = zoom | f = full | n / b = next / back | q = finish"
  else
    "click = add | right-click / Esc = menu (undo, zoom, full view, next, back, finish)"
}

# One input from the picker window, as a list with `action` plus, for clicks,
# x and y in map coordinates (the coordinates terra plotted in). Actions:
# add, remove, undo, zoom, full, next, back, quit, none.
.picker_input <- function(prompt) {
  if (.has_events()) {
    return(grDevices::getGraphicsEvent(
      prompt,
      onMouseDown = function(buttons, x, y)
        list(action = if (2L %in% buttons) "remove" else "add",
             x = graphics::grconvertX(x, "ndc", "user"),
             y = graphics::grconvertY(y, "ndc", "user")),
      onKeybd = function(key) {
        a <- unname(.picker_keys[key])
        list(action = if (is.na(a)) "none" else a)
      }))
  }
  cat(prompt, "\n"); utils::flush.console()
  p <- graphics::locator(1)
  if (!is.null(p)) return(list(action = "add", x = p$x, y = p$y))
  a <- tolower(trimws(readline(
    "   [u]ndo  [z]oom  [f]ull view  [n]ext  [b]ack  [q]uit   (Enter = keep clicking) > ")))
  a <- unname(.picker_keys[a])
  list(action = if (is.na(a)) "none" else a)
}

# Two clicks -> extent on the raster grid, clipped to the raster. Only the
# view changes: rowFromY()/colFromX() on the full raster give the same row and
# column at any zoom. NULL when fewer than two clicks land.
.zoom_box <- function(r) {
  cat("   zoom: click two opposite corners of the box\n"); utils::flush.console()
  p <- graphics::locator(2, type = "p", pch = 3, col = "yellow")
  if (is.null(p) || length(p$x) < 2L) return(NULL)
  e <- terra::ext(min(p$x), max(p$x), min(p$y), max(p$y))
  terra::intersect(terra::align(e, r, snap = "out"), terra::ext(r))
}

# Index of the point in `xy` (2-column matrix of x, y) nearest to (x, y), or
# NA when none lies within `tol` map units.
.nearest_point <- function(xy, x, y, tol) {
  if (is.null(xy) || nrow(xy) == 0L) return(NA_integer_)
  d <- sqrt((xy[, 1] - x)^2 + (xy[, 2] - y)^2)
  if (min(d) > tol) NA_integer_ else which.min(d)
}

# Label of the region under `rc` (row, col), or of the nearest labeled pixel
# within `snap_px`; NA when none is that close.
.fragment_at <- function(lab, rc, snap_px = 30) {
  r <- max(1, rc[1] - snap_px):min(nrow(lab), rc[1] + snap_px)
  c <- max(1, rc[2] - snap_px):min(ncol(lab), rc[2] + snap_px)
  w <- which(!is.na(lab[r, c, drop = FALSE]), arr.ind = TRUE)
  if (nrow(w) == 0L) return(NA_integer_)
  d <- (r[w[, 1]] - rc[1])^2 + (c[w[, 2]] - rc[2])^2
  if (min(d) > snap_px^2) return(NA_integer_)
  k <- which.min(d)
  lab[r[w[k, 1]], c[w[k, 2]]]
}


# ---- Crown points ----------------------------------------------------------------

#' Pick crown points by clicking, image by image
#'
#' Shows each root mask with its fragments (8-connected components) in
#' separate colors and records one click per fragment: the crown, where the
#' root system attaches to the plant. The clicks are written to a CSV that
#' \code{\link{root_graph_pipeline}} and \code{\link{branch_order_map}} read
#' through their \code{crowns} argument, to seed \code{strahler_order},
#' \code{topological_order} and \code{order_from_base} at the crown instead of
#' at the thickest root.
#'
#' @section Controls:
#' \tabular{ll}{
#'   left click \tab crown on the fragment under, or nearest to, the click \cr
#'   right click \tab remove the crown nearest the click \cr
#'   \code{u} or Ctrl+Z \tab undo the last crown \cr
#'   \code{z}, then two clicks \tab zoom to that box; \code{f} full view \cr
#'   \code{n} \tab save this image and go to the next \cr
#'   \code{q} or Esc \tab save this image and stop
#' }
#' Fragments of at least \code{min_frag_px} pixels are colored and numbered;
#' smaller ones are gray and need no crown. A fragment turns white once it has
#' a crown, and a second click on it is refused. Keys work while clicking on
#' the \code{windows()} and \code{x11()} devices. Where the device passes
#' clicks only (macOS \code{quartz()}, the RStudio plot pane), a right-click
#' or Esc opens the same choices as a console menu.
#'
#' @section Output:
#' Each image is appended to \code{out_csv} when it is finished, with columns
#' \code{file} (base name), \code{crown}, \code{row} and \code{col}; an image
#' left without a crown is stored as one row of \code{NA}. Images already in
#' the file are skipped, so an interrupted session resumes where it stopped.
#' Row and column refer to the full mask, whatever the zoom.
#'
#' @param images Root masks: file paths, or a named list of images in any
#'   format \code{\link{load_flexible_image}} accepts.
#' @param out_csv Path of the CSV the crowns are appended to.
#' @param rgb Optional backgrounds on the same pixel grid, one per image and in
#'   the same order: file paths or a list. The fragments are drawn
#'   semi-transparent on top.
#' @param select_layer Layer of a multi-layer mask to use; \code{NULL} uses
#'   the first.
#' @param min_frag_px Smallest fragment, in pixels, that is colored and
#'   counted as needing a crown.
#' @param snap_px A click further than this from any root pixel is refused.
#' @param maxcell Most cells drawn per view; a zoomed view is drawn at full
#'   detail.
#' @param max_offset Largest difference in rows or columns, in pixels, between
#'   a mask and its \code{rgb} background that is accepted; both are then cut
#'   to their common size from the top-left corner.
#' @param new_device Open a separate window for picking.
#' @return Invisibly, the contents of \code{out_csv} as a data.frame.
#' @seealso \code{\link{root_graph_pipeline}} for how the crowns are used.
#' @export
#' @examples
#' \dontrun{
#' crowns <- pick_crowns(c("scan1_mask.png", "scan2_mask.png"), "crowns.csv")
#' one <- crowns[crowns$file == "scan1_mask.png", c("row", "col")]
#' bo  <- branch_order_map(skel, mask, crowns = one)
#' }
pick_crowns <- function(images, out_csv, rgb = NULL, select_layer = NULL,
                        min_frag_px = 200, snap_px = 30, maxcell = 1e6,
                        max_offset = 2, new_device = TRUE) {
  keys <- if (is.character(images)) basename(images) else names(images)
  if (length(images) > 0L && is.null(keys)) stop("A list of images must be named.")
  if (!is.null(rgb) && length(rgb) != length(images))
    stop("`rgb` needs one background per image, in the same order.")

  done <- if (file.exists(out_csv)) unique(utils::read.csv(out_csv)$file) else character(0)
  todo <- which(!keys %in% done)
  cat(sprintf("%d image(s), %d already picked, %d to go.\n",
              length(keys), length(keys) - length(todo), length(todo)))
  if (new_device && length(todo) > 0L) {
    dev <- .picker_window()
    on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev), add = TRUE)
  }

  read_img <- function(x) load_flexible_image(x, output_format = "spatrast", scale = "none")
  # 12 distinct colors, handed out in steps of 5 so fragments numbered next to
  # each other (often neighbors in the image) get colors far apart
  base12 <- grDevices::hcl.colors(12, "Dark 3")

  for (i in todo) {
    m <- read_img(images[[i]])
    m <- m[[if (is.null(select_layer)) 1L else select_layer]]
    bg <- NULL
    if (!is.null(rgb)) {
      bg <- read_img(rgb[[i]])
      # Segmentation output can differ from its RGB source by a pixel. Up to
      # `max_offset` px, both are cut to the common size anchored at the
      # top-left corner, so row/col indices stay those of the mask.
      dr <- nrow(bg) - nrow(m); dc <- ncol(bg) - ncol(m)
      if (abs(dr) > max_offset || abs(dc) > max_offset)
        stop(sprintf("%s: RGB is %d x %d, mask is %d x %d.", keys[i],
                     nrow(bg), ncol(bg), nrow(m), ncol(m)))
      if (dr != 0 || dc != 0) {
        nr <- min(nrow(bg), nrow(m)); nc <- min(ncol(bg), ncol(m))
        message(sprintf("%s: RGB %d x %d, mask %d x %d -- both shown cut to %d x %d (top-left).",
                        keys[i], nrow(bg), ncol(bg), nrow(m), ncol(m), nr, nc))
        m  <- m[1:nr, 1:nc, drop = FALSE]
        bg <- bg[1:nr, 1:nc, drop = FALSE]
      }
      terra::ext(bg) <- terra::ext(m)
    }

    # ---- fragments: label once, color the ones that need a crown ----
    lab   <- .label_regions(.to_binary_matrix(m), directions = 8)
    sizes <- tabulate(lab[!is.na(lab)])
    big   <- which(sizes >= min_frag_px)
    n_big <- length(big)
    disp  <- matrix(NA_integer_, nrow(lab), ncol(lab))
    disp[!is.na(lab)] <- 0L                                   # 0 = small fragment, gray
    k <- match(lab, big); disp[!is.na(k)] <- k[!is.na(k)]
    disp_r <- terra::rast(disp); terra::ext(disp_r) <- terra::ext(m)
    cols <- c("gray55", base12[((seq_len(n_big) - 1L) * 5L) %% 12L + 1L])
    brk  <- c(-0.5, seq_len(n_big + 1L) - 0.5)
    # The title goes in through terra's own `main` and `mar`: terra sets up
    # its plot region itself, and graphics::title() afterwards lands behind it.
    ttl <- sprintf("%s  (image %d of %d) -- %d fragment(s) need a crown, gray = under %d px\n%s",
                   keys[i], match(i, todo), length(todo), n_big, min_frag_px,
                   sub("n / b = next / back", "n = next image", .picker_help()))
    num <- NULL                                                # number at each fragment's top
    if (n_big > 0L) {
      px <- which(!is.na(k))
      rr <- (px - 1L) %% nrow(lab) + 1L; cc <- (px - 1L) %/% nrow(lab) + 1L
      o  <- order(rr); top <- o[!duplicated(k[px][o])]
      num <- data.frame(x = terra::xFromCol(m, cc[top]), y = terra::yFromRow(m, rr[top]),
                        k = k[px][top])
    }
    got <- NULL; got_xy <- NULL; done_frag <- integer(0)

    white <- function(frags, view) {
      fm <- matrix(NA_real_, nrow(lab), ncol(lab)); fm[which(lab %in% frags)] <- 1
      fr <- terra::rast(fm); terra::ext(fr) <- terra::ext(m)
      terra::plot(terra::crop(fr, view), add = TRUE, legend = FALSE,
                  maxcell = maxcell, col = "white")
    }
    # Every layer is cropped to the view first, so `maxcell` applies to the
    # view and a zoom shows full detail.
    draw_view <- function(view) {
      dv <- terra::crop(disp_r, view)
      if (!is.null(bg)) {
        terra::plotRGB(terra::crop(bg, view), 1, 2, 3, maxcell = maxcell, stretch = "lin",
                       main = ttl, mar = c(0.5, 0.5, 3.5, 0.5), axes = FALSE)
        terra::plot(dv, add = TRUE, legend = FALSE, maxcell = maxcell,
                    breaks = brk, col = grDevices::adjustcolor(cols, 0.55))
      } else {
        terra::plot(dv, legend = FALSE, axes = FALSE, maxcell = maxcell,
                    breaks = brk, col = cols, background = "black",
                    main = ttl, mar = c(0.5, 0.5, 3.5, 0.5), cex.main = 0.9)
      }
      if (length(done_frag) > 0L) white(done_frag, view)
      if (!is.null(num))
        graphics::text(num$x, num$y, num$k, pos = 3, cex = 0.8, font = 2, col = "white")
      if (!is.null(got_xy)) {
        graphics::points(got_xy[, 1], got_xy[, 2], pch = 4, col = "red", cex = 2, lwd = 3)
        graphics::text(got_xy[, 1], got_xy[, 2], seq_len(nrow(got_xy)), pos = 3,
                       col = "red", font = 2)
      }
    }
    view <- terra::ext(m)
    draw_view(view)

    quit_all <- FALSE
    repeat {
      inp <- .picker_input(sprintf("[%s] %d of %d fragment(s) left", keys[i],
                                   sum(!big %in% done_frag), n_big))
      act <- inp$action
      if (act == "next") break
      if (act == "quit") { quit_all <- TRUE; break }
      if (act == "back") { cat("   earlier images are already saved\n"); next }
      if (act == "zoom") { z <- .zoom_box(m); if (!is.null(z)) view <- z; draw_view(view); next }
      if (act == "full") { view <- terra::ext(m); draw_view(view); next }
      if (act %in% c("undo", "remove")) {
        n_got <- NROW(got)
        j <- if (act == "undo") n_got else
          .nearest_point(got_xy, inp$x, inp$y, tol = (terra::xmax(view) - terra::xmin(view)) / 30)
        if (n_got == 0L || is.na(j)) next
        done_frag <- done_frag[-j]
        got <- got[-j, , drop = FALSE]; got_xy <- got_xy[-j, , drop = FALSE]
        if (nrow(got) == 0L) { got <- NULL; got_xy <- NULL }
        draw_view(view)
        next
      }
      if (act != "add") next

      rc <- c(terra::rowFromY(m, inp$y), terra::colFromX(m, inp$x))
      if (anyNA(rc)) next                                      # outside the image
      f <- .fragment_at(lab, rc, snap_px)
      if (is.na(f)) { cat(sprintf("   no root within %d px -- click again\n", snap_px)); next }
      if (f %in% done_frag) { cat("   that fragment already has a crown\n"); next }
      if (!f %in% big) cat(sprintf("   small fragment (< %d px) -- crown stored anyway\n", min_frag_px))

      done_frag <- c(done_frag, f)
      got    <- rbind(got, rc)
      got_xy <- rbind(got_xy, c(inp$x, inp$y))
      white(f, view)
      graphics::points(inp$x, inp$y, pch = 4, col = "red", cex = 2, lwd = 3)
      graphics::text(inp$x, inp$y, nrow(got), pos = 3, col = "red", font = 2)
      if (n_big > 0L && all(big %in% done_frag))
        cat("   every fragment has a crown -- n = next image, q = finish\n")
    }

    rows <- if (is.null(got)) {
      data.frame(file = keys[i], crown = NA_integer_, row = NA_integer_, col = NA_integer_)
    } else {
      data.frame(file = keys[i], crown = seq_len(nrow(got)), row = got[, 1], col = got[, 2])
    }
    utils::write.table(rows, out_csv, sep = ",", row.names = FALSE,
                       col.names = !file.exists(out_csv), append = file.exists(out_csv))
    if (quit_all) break
  }
  invisible(if (file.exists(out_csv)) utils::read.csv(out_csv) else
    data.frame(file = character(0), crown = integer(0), row = integer(0), col = integer(0)))
}


# ---- Class pixels ----------------------------------------------------------------

# RGB of the (2 * radius + 1)^2 block around each (row, col), restricted to a
# scope of the root mask: "all" every pixel, "roots" mask == 1, "soil"
# mask == 0. A click on the wrong side of the mask contributes nothing, so a
# sloppy click next to a root cannot leak soil color into a root class.
.rgb_at <- function(rgb, rows, cols, radius, mask, scope) {
  off <- expand.grid(dr = -radius:radius, dc = -radius:radius)
  r <- as.vector(outer(rows, off$dr, `+`))
  c <- as.vector(outer(cols, off$dc, `+`))
  ok <- r >= 1 & r <= dim(rgb)[1] & c >= 1 & c <= dim(rgb)[2]
  r <- r[ok]; c <- c[ok]
  if (scope != "all") {
    keep <- if (scope == "roots") mask[cbind(r, c)] == 1 else mask[cbind(r, c)] == 0
    r <- r[keep]; c <- c[keep]
  }
  px <- cbind(r, c)
  data.frame(row = r, col = c,
             R = rgb[, , 1][px], G = rgb[, , 2][px], B = rgb[, , 3][px])
}

#' Pick class pixels by clicking
#'
#' Collects training pixels for \code{\link{build_soil_centroids}} by
#' clicking on the image, one class at a time, instead of typing RGB values.
#' Each click takes the \eqn{(2 \cdot radius + 1)^2} block of pixels around
#' it. A \code{scope} restricts the picks to one side of a root mask, so the
#' classes of the soil and the classes inside roots are built separately and a
#' click next to a root cannot pull soil color into a root class.
#'
#' @section Controls:
#' \tabular{ll}{
#'   left click \tab add the pixel block to the current class \cr
#'   right click \tab remove the point of the current class nearest the click \cr
#'   \code{u} or Ctrl+Z \tab undo the last point of the current class \cr
#'   \code{z}, then two clicks \tab zoom to that box; \code{f} full view \cr
#'   \code{n} / \code{b} \tab next class / back to the previous one \cr
#'   \code{q} or Esc \tab finish
#' }
#' \code{n} on the last class finishes too. With \code{classes = NULL} the
#' name of each next class is asked in the console, and an empty name
#' finishes. Clicks outside the scope are refused, and the pixels outside it
#' are grayed out. Keys work while clicking on the \code{windows()} and
#' \code{x11()} devices; where the device passes clicks only, a right-click or
#' Esc opens the same choices as a console menu.
#'
#' @param img RGB image: file path, \code{SpatRaster} or array with at least
#'   three layers, read as R, G and B.
#' @param classes Character vector of class names, picked in this order;
#'   \code{NULL} asks for each name in the console.
#' @param key Label stored in the \code{image} column, e.g. the file name.
#' @param scope \code{"all"} (default), \code{"roots"} or \code{"soil"}.
#'   The last two need \code{mask}.
#' @param mask Root mask as a 0/1 matrix on the same grid as \code{img}, for
#'   \code{scope = "roots"} or \code{"soil"}.
#' @param radius Half-width of the pixel block taken per click; 1 gives
#'   3 x 3 pixels.
#' @param out_csv Optional CSV path the picks are appended to, so classes can
#'   be built over several images and sessions.
#' @param maxcell Most cells drawn per view.
#' @param new_device Open a separate window for picking.
#' @return A data.frame with one row per picked pixel and columns
#'   \code{image}, \code{scope}, \code{class}, \code{row}, \code{col},
#'   \code{R}, \code{G}, \code{B}; \code{NULL} when nothing was picked.
#'   \code{\link{build_soil_centroids}} accepts it as \code{picks}.
#' @export
#' @examples
#' \dontrun{
#' picks <- pick_class_pixels("tube.png", classes = c("organic", "mineral", "stone"),
#'                            scope = "soil", mask = root_mask)
#' cents <- build_soil_centroids(picks)
#' }
pick_class_pixels <- function(img, classes = NULL, key = "image",
                              scope = c("all", "roots", "soil"), mask = NULL,
                              radius = 1, out_csv = NULL, maxcell = 1e6,
                              new_device = TRUE) {
  scope <- match.arg(scope)
  if (scope != "all" && is.null(mask)) stop("scope = '", scope, "' needs a root mask.")
  r   <- load_flexible_image(img, output_format = "spatrast", scale = "none")
  rgb <- terra::as.array(r)
  if (!is.null(mask)) mask <- .to_binary_matrix(mask)
  ask <- is.null(classes)
  classes <- trimws(as.character(classes))
  if (ask) {
    first <- trimws(readline(sprintf("[%s] first class name (empty = cancel): ", scope)))
    if (!nzchar(first)) return(NULL)
    classes <- first
  }
  if (new_device) {
    dev <- .picker_window()
    on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev), add = TRUE)
  }

  # Pixels outside the scope are grayed out by a semi-transparent raster on
  # top, which draws far quicker than outlining the mask with polygons.
  inside <- NULL; outside <- NULL
  if (scope != "all") {
    inside  <- if (scope == "roots") mask == 1 else mask == 0
    outside <- terra::rast(ifelse(inside, NA, 1), extent = terra::ext(r))
  }
  pal <- grDevices::hcl.colors(8, "Dark 3")
  col_of <- function(i) pal[(i - 1) %% 8 + 1]

  draw <- function(i, view, pts) {
    ttl <- sprintf("scope '%s' -- class '%s' (%d of %d)\n%s", scope, classes[i], i,
                   length(classes), .picker_help())
    terra::plotRGB(terra::crop(r, view), 1, 2, 3, maxcell = maxcell, stretch = "lin",
                   main = ttl, mar = c(0.5, 0.5, 3.5, 0.5))
    if (!is.null(outside))
      terra::plot(terra::crop(outside, view), col = grDevices::adjustcolor("gray20", 0.6),
                  add = TRUE, legend = FALSE, maxcell = maxcell)
    xy <- pts[[classes[i]]]
    if (!is.null(xy) && nrow(xy) > 0L)
      graphics::points(xy[, 1], xy[, 2], pch = 3, col = col_of(i), cex = 1.2, lwd = 2)
  }

  pts  <- list()                                     # per class: matrix of x, y
  view <- terra::ext(r); i <- 1L
  draw(i, view, pts)
  repeat {
    cls <- classes[i]; n_pts <- NROW(pts[[cls]])
    inp <- .picker_input(sprintf("[%s] '%s' (%d of %d): %d point(s)", scope, cls, i,
                                 length(classes), n_pts))
    act <- inp$action
    if (act == "add") {
      rc <- c(terra::rowFromY(r, inp$y), terra::colFromX(r, inp$x))
      if (anyNA(rc)) next                                          # outside the image
      if (!is.null(inside) && !inside[rc[1], rc[2]]) {
        cat(sprintf("   outside scope '%s' -- not added\n", scope)); next
      }
      pts[[cls]] <- rbind(pts[[cls]], c(inp$x, inp$y))
      graphics::points(inp$x, inp$y, pch = 3, col = col_of(i), cex = 1.2, lwd = 2)
    } else if (act %in% c("remove", "undo")) {
      k <- if (act == "undo") n_pts else
        .nearest_point(pts[[cls]], inp$x, inp$y, tol = (terra::xmax(view) - terra::xmin(view)) / 30)
      if (n_pts == 0L || is.na(k)) next
      pts[[cls]] <- pts[[cls]][-k, , drop = FALSE]
      draw(i, view, pts)
    } else if (act == "zoom") {
      z <- .zoom_box(r); if (!is.null(z)) view <- z; draw(i, view, pts)
    } else if (act == "full") {
      view <- terra::ext(r); draw(i, view, pts)
    } else if (act == "back") {
      if (i > 1L) { i <- i - 1L; draw(i, view, pts) }
    } else if (act == "next") {
      if (i == length(classes)) {
        if (!ask) break
        nm <- trimws(readline(sprintf("[%s] next class name (empty = finish): ", scope)))
        if (!nzchar(nm)) break
        classes <- c(classes, nm)
      }
      i <- i + 1L; draw(i, view, pts)
    } else if (act == "quit") {
      break
    }
  }

  out <- NULL
  for (cls in names(pts)) {
    xy <- pts[[cls]]
    if (is.null(xy) || nrow(xy) == 0L) next
    px <- .rgb_at(rgb, terra::rowFromY(r, xy[, 2]), terra::colFromX(r, xy[, 1]),
                  radius, mask, scope)
    cat(sprintf("  %s: %d point(s) -> %d pixel(s)\n", cls, nrow(xy), nrow(px)))
    out <- rbind(out, cbind(image = key, scope = scope, class = cls, px))
  }
  if (!is.null(out_csv) && !is.null(out))
    utils::write.table(out, out_csv, sep = ",", row.names = FALSE,
                       col.names = !file.exists(out_csv), append = file.exists(out_csv))
  out
}
