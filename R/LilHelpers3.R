#' Combine multi-dimensional arrays
#'
#' @description
#'Combine multi-dimensional arrays.  This is a
#'generalization of cbind and rbind.  Takes a sequence of
#'vectors, matrices, or arrays and produces a single array of
#'the same or higher dimension.
#'
#' @param ...  Any number of vectors, matrices, arrays, or data frames.
#'The dimensions of all the arrays must match, except on one dimension
#'(specified by \code{along=}).  If these arguments are named, the name
#'will be used for the name of the dimension along which the arrays are
#'joined.  Vectors are treated as having a dim attribute of length one.
#'
#'Alternatively, there can be one (and only one) list argument supplied,
#'whose components are the objects to be bound together.  Names of the
#'list components are treated in the same way as argument names.
#' @param along (optional) The dimension along which to bind the arrays.
#'The default is the last dimension, i.e., the maximum length of the dim
#'attribute of the supplied arrays.  \code{along=} can take any
#'non-negative value up to the minimum length of the dim attribute of
#'supplied arrays plus one.  When \code{along=} has a fractional value, a
#'value less than 1, or a value greater than N (N is the maximum of the
#'lengths of the dim attribute of the objects to be bound together), a new
#'dimension is created in the result.  In these cases, the dimensions of
#'all arguments must be identical.
#' @param rev.along (optional)
#'Alternate way to specify the dimension along which to bind the arrays:
#'  \code{along = N + 1 - rev.along}.  This is provided mainly to allow easy
#'specification of \code{along = N + 1} (by supplying
#'                                       \code{rev.along=0}).  If both \code{along} and \code{rev.along} are
#'supplied, the supplied value of \code{along} is ignored.
#' @param new.names (optional)
#'If new.names is a list, it is the first choice for the
#'dimnames attribute of the result.  It should have the same
#'structure as a dimnames attribute.  If the names for a
#'particular dimension are \code{NULL}, names for this dimension are
#'constructed in other ways.
#'
#'If \code{new.names} is a character vector, it is used for dimension
#'names in the same way as argument names are used.  Zero
#'length ("") names are ignored.
#' @param force.array (optional) If \code{FALSE}, rbind or cbind are
#'called when possible, i.e., when the arguments are all vectors, and
#'along is not 1, or when the arguments are vectors or matrices or data
#'frames and along is 1 or 2.  If rbind or cbind are used, they will
#'preserve the data.frame classes (or any other class that r/cbind
#'preserve).  Otherwise, abind will convert objects to class array.  Thus,
#'to guarantee that an array object is returned, supply the argument
#'\code{force.array=TRUE}.  Note that the use of rbind or cbind introduces
#'some subtle changes in the way default dimension names are constructed:
#'  see the examples below.
#' @param make.names (optional)
#'If \code{TRUE}, the last resort for dimnames for the along
#'dimension will be the deparsed versions of anonymous
#'arguments.  This can result in cumbersome names when
#'arguments are expressions.
#'
#'The default is \code{FALSE}.
#' @param use.anon.names (optional)
#'\code{use.anon.names}
#'is a deprecated synonym for \code{make.names}.
#' @param use.first.dimnames (optional)
#'When dimension names are present on more than one
#'argument, should dimension names for the result be take from
#'the first available (the default is to take them from the
#'                     last available, which is the same behavior as
#'                     \code{rbind} and \code{cbind}.)
#' @param hier.names (optional)
#'If \code{TRUE}, dimension names on the concatenated dimension will be
#'composed of the argument name and the dimension names of the objects
#'being bound.  If a single list argument is supplied, then the names of
#'the components serve as the argument names.  \code{hier.names} can
#'also have values \code{"before"} or \code{"after"}; these determine
#'the order in which the argument name and the dimension name are put
#'together (\code{TRUE} has the same effect as \code{"before"}).
#' @param use.dnns (default \code{FALSE}) Use names on dimensions, e.g.,
#'so that \code{names(dimnames(x))} is non-empty.  When there are
#'multiple possible sources for names of dimnames, the value of
#'\code{use.first.dimnames} determines the result.
#'
#' @details
#' The dimensions of the supplied vectors or arrays do not need
#'to be identical, e.g., arguments can be a mixture of vectors
#'and matrices.  \code{abind} coerces arguments by the addition
#'of one dimension in order to make them consistent with other
#'arguments and \code{along=}.  The extra dimension is
#'added in the place specified by \code{along=}.
#'
#'The default action of abind is to concatenate on the last
#'dimension, rather than increase the number of dimensions.
#'For example, the result of calling abind with vectors is a
#'longer vector (see first example below).  This differs from
#'the action of \code{rbind} and cbind which is to return a matrix when
#'called with vectors.  abind can be made to behave like cbind
#'on vectors by specifying \code{along=2}, and like rbind by
#'specifying \code{along=0}.
#'
#'The dimnames of the returned object are pieced together
#'from the dimnames of the arguments, and the names of the
#'arguments.  Names for each dimension are searched for in the
#'following order: new.names, argument name, dimnames (or
#'names) attribute of last argument, dimnames (or names)
#'attribute of second last argument, etc.  (Supplying the
#'                                          argument \code{use.first.dimnames=TRUE} changes this to
#'                                          cause \code{abind} to use dimnames or names from the
#'                                          first argument first.  The default behavior is the same as
#'                                          for \code{rbind} and \code{cbind}: use dimnames
#'                                          from later arguments.)  If some names are supplied for the
#'along dimension (either as argument names or dimnames in
#'                 arguments), names are constructed for anonymous arguments
#'unless \code{use.anon.names=FALSE}.
#'
#' @author Tony Plate \email{tplate@acm.org} and Richard Heiberger
#' @details
#' sourced from the 'abind' package:  https://doi.org/10.32614/CRAN.package.abind under MIT-license
#'
#'
#' @return merged multidimensional arrays
#' @keywords internal
abind2 = function (..., along = N, rev.along = NULL, new.names = NULL,
                   force.array = TRUE, make.names = use.anon.names, use.anon.names = FALSE,
                   use.first.dimnames = FALSE, hier.names = FALSE, use.dnns = FALSE)
{
  if (is.character(hier.names))
    hier.names <- match.arg(hier.names, c("before", "after",
                                          "none"))
  else hier.names <- if (hier.names)
    "before"
  else "no"
  arg.list <- list(...)
  if (is.list(arg.list[[1]]) && !is.data.frame(arg.list[[1]])) {
    if (length(arg.list) != 1)
      stop("can only supply one list-valued argument for ...")
    if (make.names)
      stop("cannot have make.names=TRUE with a list argument")
    arg.list <- arg.list[[1]]
    have.list.arg <- TRUE
  }
  else {
    N <- max(1, sapply(list(...), function(x) length(dim(x))))
    have.list.arg <- FALSE
  }
  if (any(discard <- sapply(arg.list, is.null)))
    arg.list <- arg.list[!discard]
  if (length(arg.list) == 0)
    return(NULL)
  N <- max(1, sapply(arg.list, function(x) length(dim(x))))
  if (!is.null(rev.along))
    along <- N + 1 - rev.along
  if (along < 1 || along > N || (along > floor(along) && along <
                                 ceiling(along))) {
    N <- N + 1
    along <- max(1, min(N + 1, ceiling(along)))
  }
  if (length(along) > 1 || along < 1 || along > N + 1)
    stop(paste("\"along\" must specify one dimension of the array,",
               "or interpolate between two dimensions of the array",
               sep = "\n"))
  if (!force.array && N == 2) {
    if (!have.list.arg) {
      if (along == 2)
        return(cbind(...))
      if (along == 1)
        return(rbind(...))
    }
    else {
      if (along == 2)
        return(do.call("cbind", arg.list))
      if (along == 1)
        return(do.call("rbind", arg.list))
    }
  }
  if (along > N || along < 0)
    stop("along must be between 0 and ", N)
  pre <- seq(from = 1, len = along - 1)
  post <- seq(to = N - 1, len = N - along)
  perm <- c(seq(len = N)[-along], along)
  arg.names <- names(arg.list)
  if (is.null(arg.names))
    arg.names <- rep("", length(arg.list))
  if (is.character(new.names)) {
    arg.names[seq(along = new.names)[nchar(new.names) > 0]] <- new.names[nchar(new.names) >
                                                                           0]
    new.names <- NULL
  }
  if (any(arg.names == "")) {
    if (make.names) {
      dot.args <- match.call(expand.dots = FALSE)$...
      if (is.call(dot.args) && identical(dot.args[[1]],
                                         as.name("list")))
        dot.args <- dot.args[-1]
      arg.alt.names <- arg.names
      for (i in seq(along = arg.names)) {
        if (arg.alt.names[i] == "") {
          if (utils::object.size(dot.args[[i]]) < 1000) {
            arg.alt.names[i] <- paste(deparse(dot.args[[i]],
                                              40), collapse = ";")
          }
          else {
            arg.alt.names[i] <- paste("X", i, sep = "")
          }
          arg.names[i] <- arg.alt.names[i]
        }
      }
    }
    else {
      arg.alt.names <- arg.names
      arg.alt.names[arg.names == ""] <- paste("X", seq(along = arg.names),
                                              sep = "")[arg.names == ""]
    }
  }
  else {
    arg.alt.names <- arg.names
  }
  use.along.names <- any(arg.names != "")
  names(arg.list) <- arg.names
  arg.dimnames <- matrix(vector("list", N * length(arg.names)),
                         nrow = N, ncol = length(arg.names))
  dimnames(arg.dimnames) <- list(NULL, arg.names)
  arg.dnns <- matrix(vector("list", N * length(arg.names)),
                     nrow = N, ncol = length(arg.names))
  dimnames(arg.dnns) <- list(NULL, arg.names)
  dimnames.new <- vector("list", N)
  arg.dim <- matrix(integer(1), nrow = N, ncol = length(arg.names))
  for (i in seq(len = length(arg.list))) {
    m <- arg.list[[i]]
    m.changed <- FALSE
    if (is.data.frame(m)) {
      m <- as.matrix(m)
      m.changed <- TRUE
    }
    else if (!is.array(m) && !is.null(m)) {
      if (!is.atomic(m))
        stop("arg '", arg.alt.names[i], "' is non-atomic")
      dn <- names(m)
      m <- as.array(m)
      if (length(dim(m)) == 1 && !is.null(dn))
        dimnames(m) <- list(dn)
      m.changed <- TRUE
    }
    new.dim <- dim(m)
    if (length(new.dim) == N) {
      if (!is.null(dimnames(m))) {
        arg.dimnames[, i] <- dimnames(m)
        if (use.dnns && !is.null(names(dimnames(m))))
          arg.dnns[, i] <- as.list(names(dimnames(m)))
      }
      arg.dim[, i] <- new.dim
    }
    else if (length(new.dim) == N - 1) {
      if (!is.null(dimnames(m))) {
        arg.dimnames[-along, i] <- dimnames(m)
        if (use.dnns && !is.null(names(dimnames(m))))
          arg.dnns[-along, i] <- as.list(names(dimnames(m)))
        dimnames(m) <- NULL
      }
      arg.dim[, i] <- c(new.dim[pre], 1, new.dim[post])
      if (any(perm != seq(along = perm))) {
        dim(m) <- c(new.dim[pre], 1, new.dim[post])
        m.changed <- TRUE
      }
    }
    else {
      stop("'", arg.alt.names[i], "' does not fit: should have `length(dim())'=",
           N, " or ", N - 1)
    }
    if (any(perm != seq(along = perm)))
      arg.list[[i]] <- aperm(m, perm)
    else if (m.changed)
      arg.list[[i]] <- m
  }
  conform.dim <- arg.dim[, 1]
  for (i in seq(len = ncol(arg.dim))) {
    if (any((conform.dim != arg.dim[, i])[-along])) {
      stop("arg '", arg.alt.names[i], "' has dims=", paste(arg.dim[,
                                                                   i], collapse = ", "), "; but need dims=", paste(replace(conform.dim,
                                                                                                                           along, "X"), collapse = ", "))
    }
  }
  if (N > 1)
    for (dd in seq(len = N)[-along]) {
      for (i in (if (use.first.dimnames)
        seq(along = arg.names)
        else rev(seq(along = arg.names)))) {
        if (length(arg.dimnames[[dd, i]]) > 0) {
          dimnames.new[[dd]] <- arg.dimnames[[dd, i]]
          if (use.dnns && !is.null(arg.dnns[[dd, i]]))
            names(dimnames.new)[dd] <- arg.dnns[[dd,
                                                 i]]
          break
        }
      }
    }
  for (i in seq(len = length(arg.names))) {
    if (arg.dim[along, i] > 0) {
      dnm.along <- arg.dimnames[[along, i]]
      if (length(dnm.along) == arg.dim[along, i]) {
        use.along.names <- TRUE
        if (hier.names == "before" && arg.names[i] !=
            "")
          dnm.along <- paste(arg.names[i], dnm.along,
                             sep = ".")
        else if (hier.names == "after" && arg.names[i] !=
                 "")
          dnm.along <- paste(dnm.along, arg.names[i],
                             sep = ".")
      }
      else {
        if (arg.dim[along, i] == 1)
          dnm.along <- arg.names[i]
        else if (arg.names[i] == "")
          dnm.along <- rep("", arg.dim[along, i])
        else dnm.along <- paste(arg.names[i], seq(length = arg.dim[along,
                                                                   i]), sep = "")
      }
      dimnames.new[[along]] <- c(dimnames.new[[along]],
                                 dnm.along)
    }
    if (use.dnns) {
      dnn <- unlist(arg.dnns[along, ])
      if (length(dnn)) {
        if (!use.first.dimnames)
          dnn <- rev(dnn)
        names(dimnames.new)[along] <- dnn[1]
      }
    }
  }
  if (!use.along.names)
    dimnames.new[along] <- list(NULL)
  out <- array(unlist(arg.list, use.names = FALSE), dim = c(arg.dim[-along,
                                                                    1], sum(arg.dim[along, ])), dimnames = dimnames.new[perm])
  if (any(order(perm) != seq(along = perm)))
    out <- aperm(out, order(perm))
  if (!is.null(new.names) && is.list(new.names)) {
    for (dd in seq(len = N)) {
      if (!is.null(new.names[[dd]])) {
        if (length(new.names[[dd]]) == dim(out)[dd])
          dimnames(out)[[dd]] <- new.names[[dd]]
        else if (length(new.names[[dd]]))
          warning(paste("Component ", dd, " of new.names ignored: has length ",
                        length(new.names[[dd]]), ", should be ",
                        dim(out)[dd], sep = ""))
      }
      if (use.dnns && !is.null(names(new.names)) && names(new.names)[dd] !=
          "")
        names(dimnames(out))[dd] <- names(new.names)[dd]
    }
  }
  if (use.dnns && !is.null(names(dimnames(out))) && any(i <- is.na(names(dimnames(out)))))
    names(dimnames(out))[i] <- ""
  out
}




#' Calculate a circular mean to determine average Directionality
#'
#' @param angles Numeric vector of input angles
#' @param input_units Character string specifying input units ("radians" or "degrees")
#' @param output_units Character string specifying output units ("radians" or "degrees")
#'
#' @return Numeric value representing the average angle
#' @export
#'
#' @examples circular_mean(angles = c(360,90,0), input_units = "degrees", output_units = "degrees")
circular_mean <- function(angles, input_units = "degrees", output_units = "degrees") {
  tryCatch({
    if (missing(angles)) {
      stop("angles parameter is required")
    }

    if (!is.numeric(angles)) {
      stop("angles must be numeric")
    }

    if (length(angles) == 0) {
      stop("angles vector is empty")
    }

    # Validate units parameters
    valid_units <- c("degrees", "radians")
    if (!input_units %in% valid_units) {
      stop("input_units must be 'degrees' or 'radians'")
    }
    if (!output_units %in% valid_units) {
      stop("output_units must be 'degrees' or 'radians'")
    }

    # Handle NA/Inf values
    if (any(is.na(angles)) || any(is.infinite(angles))) {
      warning("Removing NA and infinite values from angles")
      angles <- angles[!is.na(angles) & !is.infinite(angles)]
      if (length(angles) == 0) {
        stop("No valid angles remain after removing NA/infinite values")
      }
    }

    # Convert angles to radians if they are in degrees
    if (input_units == "degrees") {
      angles <- angles * pi / 180
    }

    # Calculate the sine and cosine of the angles
    sin_sum <- sum(sin(angles))
    cos_sum <- sum(cos(angles))

    # Check for zero denominator
    if (abs(sin_sum) < .Machine$double.eps && abs(cos_sum) < .Machine$double.eps) {
      warning("Near-zero sums detected, result may be unstable")
    }

    # Calculate the circular mean
    mean_angle <- atan2(sin_sum, cos_sum)

    # Ensure the mean angle is in [0, 2*pi). Use modulo rather than a single
    # +2*pi, and collapse the floating-point boundary so an angle landing on
    # 2*pi (e.g. the mean of 350 and 10 degrees) is reported as 0, not ~360.
    mean_angle <- mean_angle %% (2 * pi)
    if (isTRUE(all.equal(mean_angle, 2 * pi))) mean_angle <- 0

    # Convert the mean angle to the desired output unit
    if (output_units == "degrees") {
      mean_angle <- mean_angle * 180 / pi
    }

    return(mean_angle)

  }, error = function(e) {
    stop(sprintf("Error in circular_mean: %s", e$message))
  })
}



#' Mean of a square neighborhood, computed as two 1-D passes
#'
#' A box mean is separable: averaging over \code{w} rows and then over
#' \code{w} columns gives the same value as one \code{w x w} average, at
#' \code{w} kernel weights per pixel instead of \code{w^2}. The cost is
#' therefore linear in the window side rather than quadratic, which is what
#' makes the large windows adaptive thresholding needs affordable.
#'
#' Where the window overhangs the edge, \code{na.rm = TRUE} averages over the
#' cells that exist. Interior NA cells make the two passes a row-weighted mean
#' rather than a plain mean over the non-NA cells: rows contribute equally
#' regardless of how many valid cells each holds. With no NA cells the two
#' agree to floating-point precision; the weighting only matters where NAs are
#' unevenly spread, and it shrinks as the window grows.
#'
#' @param x Single-layer SpatRaster.
#' @param w Odd window side, in cells.
#' @return SpatRaster of local means, same geometry as \code{x}.
#' @keywords internal
#' @noRd
.box_mean <- function(x, w) {
  rows <- terra::focal(x, w = matrix(1, w, 1), fun = "mean", na.rm = TRUE)
  terra::focal(rows, w = matrix(1, 1, w), fun = "mean", na.rm = TRUE)
}


# Otsu's cut on a 256-bin histogram: the upper edge of the bin that maximizes
# the between-class variance w0 * w1 * (m0 - m1)^2. The cut is resolved to
# 1/256 of the value range.
.otsu_cut <- function(x, nbins = 256L) {
  x  <- x[is.finite(x)]
  br <- seq(min(x), max(x), length.out = nbins + 1L)
  # Double, not integer: w0 * w1 passes 2^31 from about 93,000 pixels on.
  h  <- as.numeric(tabulate(findInterval(x, br, rightmost.closed = TRUE), nbins))
  mid <- (br[-1L] + br[-length(br)]) / 2
  w0 <- cumsum(h); w1 <- sum(h) - w0
  m0 <- cumsum(h * mid) / w0
  m1 <- (sum(h * mid) - cumsum(h * mid)) / w1
  br[which.max(w0 * w1 * (m0 - m1)^2) + 1L]
}


#' Threshold or deblur an image to binarize features
#'
#' Turns a grayscale image into a binary one, either against a level read
#' from the image's own histogram (\code{method = "otsu"}, the default),
#' against a single image-wide fraction of the maximum
#' (\code{method = "global"}) or against the local brightness around each
#' pixel (\code{method = "adaptive"}). Giving \code{threshold} without
#' \code{method} selects the global method. A separate
#' \code{deblur = TRUE} mode instead separates two layers of a segmented
#' image.
#'
#' @section Global thresholding:
#' A pixel is foreground when it is at least \code{threshold} times the
#' brightest value in the image. One level for the whole image, so it only
#' works when the illumination is even: a flatbed scan with a bright center
#' and dark corners has no single level that is right everywhere.
#'
#' @section Otsu thresholding:
#' The level is chosen from the image itself: the pixel values are binned into
#' a 256-bin histogram, and the cut is the bin edge that maximizes the
#' between-class variance \eqn{w_0 w_1 (m_0 - m_1)^2}, where \eqn{w} are the
#' pixel counts and \eqn{m} the mean values on either side (Otsu 1979).
#' \code{threshold} is not used. The method assumes two populations of pixel
#' values, root and background, and like the global method it applies one
#' level to the whole image. It suits a flatbed scan, where the tray is one
#' even population, and it follows a scan-to-scan shift in brightness without
#' retuning. On soil images, where the background is itself several
#' populations, the cut falls between soil types as readily as between root
#' and soil.
#'
#' @section Adaptive thresholding:
#' A pixel is foreground when it is at least \code{adaptive_k} times the mean
#' of the \code{window_size} x \code{window_size} box around it. The
#' reference level follows the illumination, so a brightness gradient leaves the
#' decision unchanged.
#'
#' Two constraints decide whether it works, and both are properties of the
#' image rather than preferences:
#'
#' \strong{\code{adaptive_k} must exceed 1.} In a window holding only
#' background the local mean \emph{is} the background level, so about half the
#' background sits above it. At \code{adaptive_k = 1} roughly half of a
#' root-free patch therefore comes out as root, and below 1 nearly all of it
#' does. The method needs a dead band above 1, and the band has to clear the
#' background's own noise: the noisier the background, the larger
#' \code{adaptive_k} has to be. Its upper bound is the root-to-background
#' brightness ratio -- past that the roots fail their own test and nothing is
#' found. The default suits a reasonably clean scan; a noisy one wants more, and
#' a scan with little root-to-background contrast leaves no useful range at all.
#'
#' \strong{\code{window_size} must be large compared with the widest root.}
#' The window average includes the root itself, so a root that fills much of
#' its own window raises its own reference level and is rejected. Recall is what
#' fails first: the roots are suppressed rather than the background. A window
#' several times the widest root is a reasonable starting point; measure the
#' widest root in pixels on one scan and scale from there, since a root's pixel
#' width depends on the scan resolution. A larger window also leaves the full
#' root-to-background contrast available, so it allows a larger
#' \code{adaptive_k}; set the window first, then the multiplier. Going large
#' costs little, because the local mean is computed as two 1-D passes and so
#' scales with the window side rather than its square.
#'
#' @section What no method can do:
#' Every method marks pixels on one side of a reference brightness -- brighter,
#' or darker with \code{invert = TRUE} -- so it separates features that differ
#' in brightness from their background and nothing else. Where root and soil
#' are about equally bright, Otsu's histogram has no second population to find,
#' and the useful range for \code{adaptive_k} closes: the margin the background noise demands is larger than the
#' root-to-background contrast allows, and no setting works. That is a
#' property of the image rather than of the implementation, and tuning does not
#' rescue it. Such scans need a trained segmenter such as RootDetector, whose
#' binary output the rest of Rootopia reads directly.
#'
#' @section Deblurring:
#' \code{deblur = TRUE} ignores \code{method}. It subtracts
#' \code{select_layer} from \code{mask_layer} and thresholds both at
#' \code{threshold} times the maximum of \code{select_layer}, which separates
#' in-focus structure from an out-of-focus halo in a two-layer segmented image.
#'
#' @param img SpatRaster object.
#' @param threshold NULL or a fraction of the global maximum, between 0 and 1,
#'   used by \code{method = "global"} and by \code{deblur = TRUE}; NULL means
#'   0.4 there. Not used by \code{method = "adaptive"}, which takes
#'   \code{adaptive_k} instead, nor by \code{method = "otsu"}. A threshold
#'   given while \code{method} is left out selects \code{method = "global"}.
#' @param method \code{"otsu"} (the default), \code{"global"} or
#'   \code{"adaptive"}. Ignored when \code{deblur = TRUE}.
#' @param adaptive_k Multiple of the local mean a pixel must reach to count as
#'   foreground, for \code{method = "adaptive"} only. Must be above 1 for the
#'   method to separate anything; see the section above.
#' @param window_size Odd integer, the side of the local-mean box in pixels,
#'   for \code{method = "adaptive"} only.
#' @param select_layer Integer or NULL. The layer the threshold is computed on.
#'   The output has as many layers as \code{img}, and every layer except
#'   \code{mask_layer} receives this layer's result. If NULL and the image is
#'   multilayer, the threshold is computed on the mean of all layers and that
#'   one result goes into every layer.
#' @param mask_layer Integer or NULL. A layer that keeps its own result
#'   instead of receiving \code{select_layer}'s: it is thresholded on its own
#'   pixel values and against its own level (its own maximum, its own Otsu cut
#'   for \code{method = "otsu"}, or its own local mean for
#'   \code{method = "adaptive"}). It excludes no pixels. The default
#'   1 suits RootDetector output, where layer 1 marks foreign objects such as
#'   tape and layer 2 the roots, so the tape stays in its own layer after
#'   thresholding. NULL treats every layer alike.
#' @param binary_01 Logical. Coding of the output: TRUE gives 0/1; FALSE gives
#'   0 and the maximum of the thresholded layer, e.g. 0/255 for 8-bit input.
#' @param invert Logical. FALSE, the default, keeps the pixels at or above the
#'   cut, so the brighter side is the foreground: roots on a dark tray. TRUE
#'   keeps the pixels at or below it, for the commoner flatbed case of dark
#'   roots on a bright tray. \code{threshold} remains a fraction of the image
#'   maximum and \code{adaptive_k} a factor on the local mean; with
#'   \code{invert = TRUE} the local cut is the mean divided by
#'   \code{adaptive_k} rather than multiplied by it. Ignored when
#'   \code{deblur = TRUE}.
#' @param deblur Logical. If TRUE, runs the deblurring mode instead of
#'   thresholding.
#'
#' @return SpatRaster object.
#' @references Otsu, N. (1979). A threshold selection method from gray-level
#'   histograms. \emph{IEEE Transactions on Systems, Man, and Cybernetics},
#'   9(1), 62--66. \doi{10.1109/TSMC.1979.4310076}
#' @export
#'
#' @examples
#' img <- terra::rast(seg_Oulanka2024_Session03_T054)
#' image_threshold(img, threshold = 0.3, method = "global")
#' image_threshold(img, threshold = 0.4, select_layer = 2, mask_layer = 1, deblur = TRUE)
#'
#' # Otsu: the cut is read from the histogram, so no threshold is given.
#' # Dark roots on a bright tray need invert = TRUE.
#' tray <- matrix(stats::rnorm(100 * 100, 220, 8), 100, 100)
#' tray[, 48:52] <- stats::rnorm(500, 90, 8)
#' bw <- image_threshold(terra::rast(tray), method = "otsu", invert = TRUE,
#'                       binary_01 = TRUE)
#'
#' # Adaptive thresholding, on a small image that meets both conditions above:
#' # the background falls from 0.40 to 0.11 across the frame, a 3.6-fold range
#' # no single global level can follow, and three 1 px roots sit at twice their
#' # own local background. The window is far wider than the roots, and the
#' # multiplier is above 1.
#' m <- outer(seq(1, 0.4, length.out = 120), seq(1, 0.7, length.out = 120)) * 0.4
#' m[, c(20, 50, 90)] <- m[, c(20, 50, 90)] * 2
#' bw <- image_threshold(terra::rast(m), method = "adaptive",
#'                       adaptive_k = 1.15, window_size = 31, binary_01 = TRUE)
#' terra::plot(bw)
image_threshold <- function(img, threshold = NULL, method = "otsu",
                            adaptive_k = 1.15, window_size = 51,
                            select_layer = 2, mask_layer = 1, binary_01 = FALSE,
                            deblur = FALSE, invert = FALSE) {
  # A threshold given without a method asks for that fixed cut, so
  # image_threshold(img, threshold = 0.3) thresholds globally.
  if (missing(method) && !is.null(threshold)) method <- "global"
  method   <- tolower(as.character(method)[1])
  adaptive <- !isTRUE(deblur) && identical(method, "adaptive")
  # `threshold` is a fraction of the global maximum and `adaptive_k` a multiple
  # of the local mean, so neither stands in for the other; saying so beats
  # ignoring a supplied value in silence.
  if (adaptive && !is.null(threshold))
    warning("`threshold` is not used when method = \"adaptive\"; the local ",
            "multiplier is `adaptive_k`.", call. = FALSE)
  if (!isTRUE(deblur) && identical(method, "otsu") && !is.null(threshold))
    warning("`threshold` is not used when method = \"otsu\"; the cut is read ",
            "from the histogram.", call. = FALSE)
  # The global method and deblurring need a fraction; 0.4 is their default.
  if (is.null(threshold)) threshold <- 0.4
  if (!is.logical(invert) || length(invert) != 1L || is.na(invert))
    stop("`invert` must be TRUE or FALSE.", call. = FALSE)
  if (isTRUE(deblur) && isTRUE(invert))
    warning("`invert` is not used when deblur = TRUE.", call. = FALSE)
  tryCatch({
    if (missing(img)) stop("img parameter is required")
    if (!inherits(img, "SpatRaster")) stop("img must be a SpatRaster object")
    if (!is.numeric(threshold) || length(threshold) != 1L ||
        !is.finite(threshold) || threshold < 0 || threshold > 1) {
      stop("threshold must be a numeric value between 0 and 1")
    }
    if (adaptive) {
      if (!is.numeric(adaptive_k) || length(adaptive_k) != 1L ||
          !is.finite(adaptive_k) || adaptive_k <= 0) {
        stop("adaptive_k must be a single positive number")
      }
      # At or below 1 the local mean sits inside the background's own spread,
      # so a root-free window returns background as foreground.
      if (adaptive_k <= 1) {
        warning(sprintf(paste("adaptive_k = %s is at or below 1, so a root-free",
                              "window reports about half its pixels as",
                              "foreground. Values between 1.1 and 1.2 separate",
                              "typical scans."), format(adaptive_k)),
                call. = FALSE)
      }
    }
    
    nlyr <- terra::nlyr(img)
    if (all(is.na(terra::values(img)))) stop("Input raster contains only NA values")
    
    img2 <- img
    
    # ---- DEBLURRING MODE ----
    if (deblur) {
      if (nlyr < 2) stop("Deblurring requires a multi-layer image")
      if (is.null(select_layer) || is.null(mask_layer))
        stop("Deblurring needs both select_layer and mask_layer")
      if (select_layer == mask_layer) stop("select_layer and mask_layer cannot be the same")
      
      mx <- terra::global(img[[select_layer]], "max", na.rm = TRUE)[[1]]
      if (is.na(mx) || mx == 0) stop("Invalid maximum in select_layer")
      
      # Deblurring: isolate structure from blurry background
      img2[[mask_layer]] <- img[[mask_layer]] - img[[select_layer]]
      img2[[mask_layer]] <- (img2[[mask_layer]] >= (mx * threshold)) * mx
      img2[[select_layer]] <- (img[[select_layer]] >= (mx * threshold)) * mx
      
      other.layer <- setdiff(1:nlyr, c(select_layer, mask_layer))
      if (length(other.layer) > 0) {
        img2[[other.layer]] <- (img[[select_layer]] >= (mx * threshold)) * mx
      }
      
      return(img2)
    }
    
    # ---- THRESHOLDING MODE ----
    # Determine processing layer
    if (is.null(select_layer) && nlyr > 1) {
      layer_to_process <- terra::app(img, fun = mean, na.rm = TRUE)
    } else if (!is.null(select_layer) && select_layer <= nlyr) {
      layer_to_process <- img[[select_layer]]
    } else if (nlyr == 1) {
      layer_to_process <- img
    } else {
      stop("Invalid select_layer for given image")
    }
    
    mx <- terra::global(layer_to_process, "max", na.rm = TRUE)[[1]]
    if (is.na(mx) || mx == 0) stop("Invalid maximum in processing layer")
    output_value <- ifelse(binary_01, 1, mx)

    # `invert` moves the cut to the other side of the pixel value, so the
    # darker side becomes the foreground. The cut itself is also reflected:
    # a global cut stays a fraction of the maximum, and a local cut divides by
    # `adaptive_k` instead of multiplying, so in both directions the factor
    # means "this far from the reference level".
    keep <- function(x, cut) if (invert) x <= cut else x >= cut
    by_k <- function(level) if (invert) level / adaptive_k else level * adaptive_k
    
    if (identical(method, "global")) {
      threshold_mask <- keep(layer_to_process, mx * threshold)
    } else if (identical(method, "otsu")) {
      threshold_mask <- keep(layer_to_process, .otsu_cut(terra::values(layer_to_process)))
    } else if (adaptive) {
      if (!is.numeric(window_size) || length(window_size) != 1L ||
          !is.finite(window_size) || window_size < 3 || window_size %% 2 == 0) {
        stop("window_size must be an odd integer >= 3")
      }
      window_size <- as.integer(window_size)
      # A window wider than the image averages over everything, which is not
      # local in any useful sense, and terra::focal refuses one more than twice
      # the raster side outright. The largest odd window that fits inside the
      # image is the most local averaging the data can still support.
      fits <- min(terra::nrow(layer_to_process), terra::ncol(layer_to_process))
      fits <- max(3L, as.integer(fits) - 1L + as.integer(fits) %% 2L)
      if (window_size > fits) {
        warning(sprintf(paste("window_size = %d exceeds the image (%d x %d);",
                              "using %d."),
                        window_size, terra::nrow(layer_to_process),
                        terra::ncol(layer_to_process), fits), call. = FALSE)
        window_size <- fits
      }
      local_mean <- .box_mean(layer_to_process, window_size)
      threshold_mask <- keep(layer_to_process, by_k(local_mean))
    } else {
      stop("method must be 'global', 'otsu' or 'adaptive'")
    }
    
    # Apply threshold to layers
    if (nlyr > 1) {
      for (i in 1:nlyr) {
        if (!is.null(mask_layer) && i == mask_layer && (!is.null(select_layer) && mask_layer != select_layer)) {
          mask_layer_data <- img[[mask_layer]]
          if (adaptive) {
            mask_mean <- .box_mean(mask_layer_data, window_size)
            img2[[i]] <- keep(mask_layer_data, by_k(mask_mean)) * output_value
          } else if (identical(method, "otsu")) {
            img2[[i]] <- keep(mask_layer_data,
                              .otsu_cut(terra::values(mask_layer_data))) * output_value
          } else {
            mask_mx <- terra::global(mask_layer_data, "max", na.rm = TRUE)[[1]]
            img2[[i]] <- keep(mask_layer_data, mask_mx * threshold) * output_value
          }
        } else {
          img2[[i]] <- threshold_mask * output_value
        }
      }
    } else {
      img2 <- threshold_mask * output_value
    }
    
    return(img2)
  }, error = function(e) {
    stop(sprintf("Error in image_threshold: %s", e$message))
  })
}




#' Calculate root accumulation
#'
#' @param x Data frame containing group, depth, and variable columns
#' @param group Character vector naming one or more grouping columns. With
#'   several, each combination of their values is accumulated separately, e.g.
#'   \code{group = c("Plot", "Site")}.
#' @param depth Character string specifying depth column name
#' @param variable Character string specifying accumulating values column
#' @param stdrz Character string naming the denominator applied to the
#'   cumulative sum: \code{"counts"} (default) returns it raw,
#'   \code{"additive"} divides by its maximum so each group's curve ends at 1,
#'   and \code{"relative"} divides by the sum of the cumulative values. Use
#'   \code{"additive"} to compare the shape of profiles between groups
#' @export
#'
#' @return Numeric vector of accumulated values, one per row of \code{x} and in
#'   the same row order.
#'
#' @examples
#'df = data.frame(depth = c(seq(0,80,20),seq(0,80,20)),
#'                Plot = c(rep("a",5),rep("b",5)), rootpx = c(5,50,20,15,5,10,40,30,10,5) )
#' accum_root = root_accumulation(df,group = "Plot", depth = "depth", variable = "rootpx")
#'
#' # Several grouping columns: one curve per Plot x Session combination
#' df2 <- rbind(transform(df, Session = "June"), transform(df, Session = "Oct"))
#' root_accumulation(df2, group = c("Plot", "Session"), depth = "depth",
#'                   variable = "rootpx")
root_accumulation = function(x, group, depth, variable, stdrz = "counts") {
  tryCatch({
    if (missing(x) || missing(group) || missing(depth) || missing(variable)) {
      stop("All parameters (x, group, depth, variable) are required")
    }

    if (!is.data.frame(x)) {
      stop("x must be a data frame")
    }

    # Validate column names
    if (!is.character(group) || length(group) == 0L) {
      stop("group must name one or more columns")
    }
    missing_group <- setdiff(group, names(x))
    if (length(missing_group) > 0) {
      stop(sprintf("group column(s) not found in data frame: %s",
                   paste(missing_group, collapse = ", ")))
    }
    if (!depth %in% names(x)) {
      stop(sprintf("depth column '%s' not found in data frame", depth))
    }
    if (!variable %in% names(x)) {
      stop(sprintf("variable column '%s' not found in data frame", variable))
    }

    # Validate standardization method
    valid_stdrz <- c("counts", "additive", "relative")
    if (!stdrz %in% valid_stdrz) {
      stop(sprintf("Invalid standardization method. Must be one of: %s",
                   paste(valid_stdrz, collapse = ", ")))
    }

    # Check for empty data frame
    if (nrow(x) == 0) {
      stop("Input data frame is empty")
    }

    # Record original row order so the result can be returned aligned to the
    # input rows (rbind/split rename rows, and sorting row names lexically
    # would scramble the output).
    x$.orig_order <- seq_len(nrow(x))

    # One piece per combination of the grouping columns. drop = TRUE leaves out
    # combinations that do not occur in the data.
    split_df <- split(x, x[, group, drop = FALSE], drop = TRUE)

    # Initialize an empty list to store results
    result_list <- list()

    for (grp in names(split_df)) {
      # Sort the data within the group by depth
      sorted_group <- split_df[[grp]][order(split_df[[grp]][[depth]]), ]

      # Handle NA values in variable column
      if (all(is.na(sorted_group[[variable]]))) {
        warning(sprintf("Group %s contains only NA values", grp))
        cs <- rep(NA, nrow(sorted_group))
      } else {
        # Compute cumulative sum of variable
        cs <- cumsum(dplyr::coalesce(sorted_group[[variable]], 0)) +
          sorted_group[[variable]]*0

        # Standardization
        if (stdrz == "additive") {
          mx.roots <- max(cs, na.rm = TRUE)
          if (mx.roots == 0) {
            warning(sprintf("Zero maximum value in group %s", grp))
          } else {
            cs <- cs / mx.roots
          }
        } else if (stdrz == "relative") {
          sm.roots <- sum(cs, na.rm = TRUE)
          if (sm.roots == 0) {
            warning(sprintf("Zero sum in group %s", grp))
          } else {
            cs <- cs / sm.roots
          }
        }
      }

      sorted_group$cs <- cs
      result_list[[grp]] <- sorted_group
    }

    # Combine the list back into a single data frame
    result_df <- do.call(rbind, result_list)

    # Reorder the result to match the original input row order
    result_df <- result_df[order(result_df$.orig_order), ]

    return(result_df$cs)

  }, error = function(e) {
    stop(sprintf("Error in root_accumulation: %s", e$message))
  })
}

#' Convert an RGB image to grayscale as a weighted sum of its channels
#'
#' @param img SpatRaster RGB image
#' @param r Weight for red channel
#' @param g Weight for green channel
#' @param b Weight for blue channel
#' @export
#'
#' @examples
#' data(seg_Oulanka2023_Session01_T067)
#' img = seg_Oulanka2023_Session01_T067
#' gray.raster = rgb2gray(img)
rgb2gray = function(img, r = 0.21, g = 0.72, b = 0.07) {
  # Checked before the load, not after: load_flexible_image() would otherwise
  # raise R's generic missing-argument error first and this message never showed.
  if (missing(img)) {
    stop("img parameter is required")
  }

  img <- load_flexible_image(img, scale = "none", output_format = "spatrast", select_layer = NULL)
  tryCatch({
    if (!inherits(img, "SpatRaster")) {
      stop("img must be a SpatRaster object")
    }

    # Validate number of layers
    if (terra::nlyr(img) != 3) {
      stop("Input image must have exactly 3 layers (RGB)")
    }

    if (!all(is.numeric(c(r, g, b)))) {
      stop("RGB weights must be numeric")
    }

    if (abs((r + g + b) - 1) > .Machine$double.eps * 100) {
      warning("RGB weights do not sum to 1")
    }

    if (all(is.na(terra::values(img)))) {
      stop("Input image contains only NA values")
    }

    gray.im <- img[[1]] * r + img[[2]] * g + img[[3]] * b

    if (all(is.na(terra::values(gray.im)))) {
      warning("Resulting grayscale image contains only NA values")
    }

    return(gray.im)

  }, error = function(e) {
    stop(sprintf("Error in rgb2gray: %s", e$message))
  })
}





#' Detect and Classify Modes in a Distribution Using Prominence or Mclust
#'
#' This function detects local modes (peaks) in a univariate distribution using kernel density
#' estimation and a prominence threshold. It can optionally apply model-based clustering
#' using `mclust` to estimate the number and characteristics of distributional components.
#'
#' @param x Numeric vector of observations.
#' @param prominence_threshold Minimum prominence (height of the peak above the
#'   higher of its two neighboring valleys) for a peak to be considered
#'   significant, in density units. Defaults to 0.005.
#' @param display_type Type of plot to display: `"density"` (default), `"raw"` for colored points, or `"none"` for no plot.
#' @param mclust Logical. If `TRUE`, performs model-based clustering using `mclust::Mclust`.
#' @param adjust numeric. Adjusts the size of the density kernel. Higher values lead to more smoothing.
#' @param G Number of mixture components (clusters) for `mclust::Mclust`, used only
#'   when \code{mclust = TRUE}. \code{NULL} (default) lets Mclust select the number
#'   of components automatically over \code{G = 1:9} by BIC. Supply an integer to
#'   fix the count (e.g. \code{G = 2} for fine vs coarse roots) or an integer
#'   vector to restrict the BIC search (e.g. \code{G = 1:4}).
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{peak_x}{Vector of x-values (locations) of detected peaks.}
#'   \item{peak_y}{Vector of y-values (heights) of detected peaks in the kernel density.}
#'   \item{valley_x}{Vector of x-values for local minima between peaks (if any).}
#'   \item{valley_y}{Vector of y-values for local minima between peaks (if any).}
#'   \item{prominences}{Vector of prominence values corresponding to each detected peak.}
#'   \item{mclust}{A list of Mclust model results if \code{mclust = TRUE}, including means, SDs, standard errors, cluster sizes, and 95% CI.}
#'   \item{classifications}{A vector assigning each observation in \code{x} to a cluster. Based on Mclust if \code{mclust = TRUE}, otherwise based on closest peak from prominence method.}
#' }
#'
#' @details
#' Prominence is calculated as the height of each local maximum above the higher of the two local minima (valleys) on either side of it, or above the one valley when it has only one.
#' This helps identify meaningful peaks while filtering out spurious noise-driven ones.  
#' When \code{mclust = TRUE}, model-based clustering is performed using Gaussian mixture models (\code{V} variance structure),
#' and the results are returned along with a classification vector. By default the
#' number of components is chosen automatically by BIC (\code{G = NULL}); set
#' \code{G} to constrain or fix it.
#'
#' The classification strategy depends on \code{mclust}:  
#' - If \code{TRUE}, it returns cluster assignments from \code{mclust::Mclust()}.  
#' - If \code{FALSE}, it classifies each observation by its nearest peak in the kernel density estimate.
#'
#' Both plots (density and uncertainty) share the same x-axis to support visual comparison.
#'
#' @importFrom mclust Mclust mclustBIC
#' 
#' @examples
#' set.seed(2)
#' # Example 1: Noisy Unimodal
#' x1 <- rnorm(500, mean = 0, sd = 1) + runif(500, -0.5, 0.5)
#' peaks1_1 = modal_peaks(x1, prominence_threshold = 0.01, mclust = FALSE, display_type = "density")
#' #peaks1_2 = modal_peaks(x1, prominence_threshold = 0.01, mclust = TRUE, display_type = "density")
#'
#' # Example 2: Noisy Bimodal
#' x2 <- c(rnorm(300, -2, 0.9), rnorm(300, 2.5, 2.3)) + runif(600, -0.2, 0.2)
#' peaks2_1 = modal_peaks(x2, prominence_threshold = 0.0001, mclust = FALSE, display_type = "density")
#' peaks2_2 =modal_peaks(x2, prominence_threshold = 0.0001, mclust = FALSE, display_type = "raw")
#' #peaks2_3 =modal_peaks(x2, prominence_threshold = 0.0001, mclust = TRUE, display_type = "raw")
#' @export
modal_peaks <- function(x, prominence_threshold = 0.005, display_type = "density", adjust = 1, mclust = FALSE, G = NULL) {
  if (!display_type %in% c("density", "raw", "none")) {
    stop("Invalid 'display_type'. Choose 'density', 'raw', or 'none'.")
  }
  
  dens <- stats::density(x, bw = "nrd", adjust = adjust)
  peaks <- which(diff(sign(diff(dens$y))) == -2) + 1
  valleys <- which(diff(sign(diff(dens$y))) == 2) + 1
  
  prominences <- numeric(length(peaks))
  for (i in seq_along(peaks)) {
    left_valley <- if (any(valleys < peaks[i])) max(valleys[valleys < peaks[i]]) else NA
    right_valley <- if (any(valleys > peaks[i])) min(valleys[valleys > peaks[i]]) else NA
    peak_height <- dens$y[peaks[i]]
    
    valley_height <- if (!is.na(left_valley) && !is.na(right_valley)) {
      max(dens$y[left_valley], dens$y[right_valley])
    } else if (!is.na(left_valley)) {
      dens$y[left_valley]
    } else if (!is.na(right_valley)) {
      dens$y[right_valley]
    } else {
      0
    }
    
    prominences[i] <- peak_height - valley_height
  }
  
  if (!is.null(prominence_threshold)) {
    valid_peaks <- which(prominences >= prominence_threshold)
    peaks <- peaks[valid_peaks]
    prominences <- prominences[valid_peaks]
  }
  
  if (length(peaks) <= 1) {
    valleys <- NULL
    prominences <- NULL
    message(sprintf("The distribution is unimodal (%d peak detected).", length(peaks)))
  } else if (length(peaks) == 2) {
    message("The distribution is bimodal (2 peaks detected).")
  } else {
    message(sprintf("The distribution is multimodal (%d peaks detected).", length(peaks)))
  }
  
  mclust_results <- NULL
  classifications <- NULL
  xlim_range <- range(x)
  
  if (mclust) {
    model <- mclust::Mclust(x, G = G, modelNames = "V")
    means <- model$parameters$mean
    variances <- model$parameters$variance$sigmasq
    props <- model$parameters$pro
    n <- length(x)
    nk <- props * n
    
    se <- sqrt(variances) / sqrt(nk)
    ci95_lower <- means - 1.96 * se
    ci95_upper <- means + 1.96 * se
    sd <- sqrt(variances)
    
    mclust_results <- list(
      means = means,
      sd = sd,
      se = se,
      n = nk,
      ci95_lower = ci95_lower,
      ci95_upper = ci95_upper
    )
    
    classifications <- model$classification
  } else {
    # Prominence-based classification
    classifications <- sapply(x, function(val) which.min(abs(val - dens$x[peaks])))
  }
  
  # The density panel is identical with and without mclust; only the fitted-mean
  # overlay and the extra legend entry differ, so `mc = NULL` draws the plain one.
  density_panel <- function(mc = NULL) {
    graphics::plot(dens, main = "Density with Peaks", xlim = xlim_range)
    graphics::abline(v = dens$x[peaks], col = "firebrick4", lty = 2)
    if (!is.null(valleys)) {
      graphics::abline(v = dens$x[valleys], col = "blue", lty = 2)
    }
    if (!is.null(mc)) {
      graphics::abline(v = mc$means, col = "coral", lty = 2)
      graphics::arrows(mc$means - mc$sd, 0, mc$means + mc$sd, 0,
                       code = 3, angle = 90, length = 0.05, col = "coral", lwd = 1.5)
    }
    graphics::legend("topright",
           legend = c("Peaks", if (!is.null(valleys)) "Valleys", if (!is.null(mc)) "Mclust & SD"),
           col    = c("firebrick4", if (!is.null(valleys)) "blue", if (!is.null(mc)) "coral"),
           lty = 2, cex = 0.8)
  }

  if (display_type == "density") {
    if (mclust && !is.null(mclust_results)) {
      graphics::par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
      density_panel(mclust_results)

      graphics::plot(x, model$uncertainty, pch = 16, type = "p",
                     col = model$classification,
                     main = "Mclust Classification Uncertainty",
                     xlab = "Observation", ylab = "Uncertainty",
                     xlim = xlim_range)

      graphics::legend("topright",
             legend = paste("Cluster", sort(unique(model$classification))),
             col = sort(unique(model$classification)),
             pch = 16, cex = 0.8)

      graphics::par(mfrow = c(1, 1))
    } else {
      density_panel()
    }
  } else if (display_type == "raw") {
    cluster_ids <- classifications
    peak_colors <- grDevices::rainbow(length(unique(cluster_ids)))
    
    graphics::plot(seq_along(x), x, type = "p",
                   col = peak_colors[cluster_ids], pch = 16,
                   main = "Raw Data Colored by Cluster Membership",
                   xlab = "Index", ylab = "Value")
    
    # Add peak means from KDE
    graphics::abline(h = dens$x[peaks], col = "firebrick4", lty = 2, lwd = 1.5)
    
    # Add mclust means if available
    if (mclust && !is.null(mclust_results)) {
      graphics::abline(h = mclust_results$means, col = "coral", lty = 2, lwd = 1.5)
    }
    
    legend_labels <- paste("Cluster", sort(unique(cluster_ids)))
    legend_colors <- peak_colors[sort(unique(cluster_ids))]
    
    graphics::legend("topright", legend = legend_labels,
                     col = legend_colors, pch = 16, cex = 0.8)
  }
  
  return(list(
    peak_x = dens$x[peaks],
    peak_y = dens$y[peaks],
    valley_x = if (!is.null(valleys)) dens$x[valleys] else NULL,
    valley_y = if (!is.null(valleys)) dens$y[valleys] else NULL,
    prominences = prominences,
    mclust = mclust_results,
    classifications = classifications
  ))
}

