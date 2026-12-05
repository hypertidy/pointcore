#' View the point-cloud form in a browser with myIO
#'
#' `points_view()` hands the returns of a [read_points()] form (and,
#' optionally, a TIN from [points_tin()]) to the WebGL `pointcloud` layer of
#' the myIO package: a 3D orbit view and a 2D plan view on one canvas, with
#' points coloured by their own rgb, their classification, their height or
#' their intensity. The result is an htmlwidget, so it prints in the RStudio
#' viewer, knits into R Markdown and Quarto, and saves as a standalone HTML
#' file with [htmlwidgets::saveWidget()].
#'
#' The points travel inside the HTML, packed by myIO as 16-bit positions
#' scaled to the cloud's extent (6 bytes a point) and one byte per
#' attribute, so a million returns make a page of about 10 MB. Larger
#' clouds are thinned to `max_points` by keeping every k-th return in table
#' order, which keeps the relative point density across the survey.
#'
#' x and y are shifted to a whole-unit origin at the south-west corner
#' (subtraction only), so the viewer works in local coordinates and a mesh
#' keeps full precision in 32-bit floats. The origin and the form's CRS are
#' recorded on the widget as attribute `pointcore` (`origin`, `crs`, `n`,
#' `n_shown`); add the origin back to recover CRS coordinates.
#'
#' Controls: drag to rotate (2D: pan), shift-drag or right-drag to pan,
#' scroll or pinch to zoom, double-click to reset.
#'
#' @param x A point-cloud form from [read_points()], [read_ept()] or
#'   [points_transform()].
#' @param color Starting colour: `"auto"` (rgb when the returns carry it,
#'   else class when they carry a classification, else height), `"rgb"`,
#'   `"class"`, `"height"` or `"intensity"` (grey scale between the 2nd and
#'   98th percentile). The viewer's controls switch between rgb (or
#'   intensity), class and height.
#' @param mesh Optional triangle mesh to show with the points, such as a
#'   ground TIN from [points_tin()]: a list with `vertices` (`x`, `y`, `z`)
#'   and `triangles` (`v0`, `v1`, `v2`, 1-based rows of `vertices`), in the
#'   same CRS as `x`. Vertices are coloured from their return's rgb when the
#'   mesh has `input_row` and the returns have rgb, else by height. The
#'   viewer offers a Points / Mesh switch.
#' @param surface Starting 3D surface when `mesh` is given: `"points"` or
#'   `"mesh"`.
#' @param mode Starting view: `"3d"` or `"plan"`.
#' @param classes Classifications to keep, or `NULL` (default) for every
#'   return.
#' @param max_points Most returns to send to the browser; `Inf` sends all.
#' @param point_size Smallest point size in pixels.
#' @param height Widget height, a CSS size.
#' @returns A myIO htmlwidget, with attribute `pointcore`.
#' @export
#' @examples
#' if (requireNamespace("myIO", quietly = TRUE)) {
#'   f <- system.file("extdata", "example.laz", package = "rlas")
#'   p <- read_points(f)
#'   w <- points_view(p, color = "class")
#'   attr(w, "pointcore")$origin
#'   ## htmlwidgets::saveWidget(w, "cloud.html")
#' }
points_view <- function(x, color = c("auto", "rgb", "class", "height", "intensity"),
                        mesh = NULL, surface = c("points", "mesh"), mode = c("3d", "plan"),
                        classes = NULL, max_points = 1e6, point_size = 2,
                        height = "560px") {
  if (!requireNamespace("myIO", quietly = TRUE)) {
    stop("points_view() needs the myIO package: ",
         "remotes::install_github(\"mortonanalytics/myIO\")", call. = FALSE)
  }
  if (!inherits(x, "pointcore_points")) {
    stop("x must be a point-cloud form from read_points()", call. = FALSE)
  }
  color <- match.arg(color)
  surface <- match.arg(surface)
  mode <- match.arg(mode)
  if (!is.numeric(max_points) || length(max_points) != 1L || is.na(max_points) || max_points < 1) {
    stop("max_points must be a single number of at least 1", call. = FALSE)
  }

  P <- x$points
  n_all <- nrow(P)
  if (!is.null(classes)) {
    if (is.null(P$classification)) stop("classes given but the returns have no classification")
    P <- P[P$classification %in% classes, , drop = FALSE]
  }
  P <- P[is.finite(P$x) & is.finite(P$y) & is.finite(P$z), , drop = FALSE]
  if (nrow(P) == 0L) stop("no returns to show")
  n_kept <- nrow(P)
  if (n_kept > max_points) {
    k <- ceiling(n_kept / max_points)
    P <- P[seq(1L, n_kept, by = k), , drop = FALSE]
  }

  origin <- c(x = floor(min(P$x)), y = floor(min(P$y)), z = 0)
  d <- data.frame(x = P$x - origin[["x"]], y = P$y - origin[["y"]], z = P$z)
  mapping <- list(x_var = "x", y_var = "y", z_var = "z")

  has_rgb <- all(c("red", "green", "blue") %in% names(P))
  has_class <- !is.null(P$classification)
  if (color == "auto") color <- if (has_rgb) "rgb" else if (has_class) "class" else "height"
  if (color == "rgb" && !has_rgb) stop("color = \"rgb\" but the returns have no red, green, blue")
  if (color == "class" && !has_class) stop("color = \"class\" but the returns have no classification")
  if (color == "intensity" && is.null(P$intensity)) stop("color = \"intensity\" but the returns have no intensity")

  ## the viewer's photo-colour slot carries rgb, or intensity as grey
  if (color == "intensity" || (!has_rgb && !is.null(P$intensity))) {
    g <- grey_bytes(P$intensity)
    d$r <- d$g <- d$b <- g
    mapping <- c(mapping, list(red = "r", green = "g", blue = "b"))
  } else if (has_rgb) {
    rgb <- rgb_bytes(P$red, P$green, P$blue)
    d$r <- rgb[[1L]]
    d$g <- rgb[[2L]]
    d$b <- rgb[[3L]]
    mapping <- c(mapping, list(red = "r", green = "g", blue = "b"))
  }
  if (has_class) {
    d$class <- as.integer(P$classification)
    mapping$class <- "class"
  }

  options <- list(color = if (color == "intensity") "rgb" else color,
                  mode = mode, pointSize = point_size, surface = surface)
  if (has_class) {
    codes <- sort(unique(d$class))
    options$classColors <- as.list(stats::setNames(asprs_color(codes), codes))
    options$classNames <- as.list(stats::setNames(asprs_name(codes), codes))
  }
  if (!is.null(mesh)) options$mesh <- mesh_payload(mesh, origin, x$points)

  w <- myIO::myIO(height = height) |>
    myIO::addIoLayer(type = "pointcloud", label = "Point cloud", data = d,
                     mapping = mapping, options = options) |>
    myIO::setMargin(top = 0, bottom = 0, left = 0, right = 0) |>
    myIO::suppressAxis(xAxis = TRUE, yAxis = TRUE) |>
    myIO::suppressLegend()
  attr(w, "pointcore") <- list(origin = origin, crs = attr(x, "meshspec")$crs,
                               n = n_all, n_shown = nrow(d))
  w
}

## LAS colour is 16-bit by the specification but often written as 8-bit:
## scale down only when some channel is above 255
rgb_bytes <- function(r, g, b) {
  m <- max(r, g, b, na.rm = TRUE)
  f <- if (is.finite(m) && m > 255) 1 / 257 else 1
  lapply(list(r, g, b), function(v) {
    v <- round(v * f)
    v[!is.finite(v)] <- 0
    pmin(255L, pmax(0L, as.integer(v)))
  })
}

grey_bytes <- function(v) {
  lim <- stats::quantile(v, c(0.02, 0.98), na.rm = TRUE, names = FALSE)
  span <- if (lim[2] > lim[1]) lim[2] - lim[1] else 1
  g <- round((v - lim[1]) / span * 255)
  g[!is.finite(g)] <- 0
  pmin(255L, pmax(0L, as.integer(g)))
}

## ASPRS LAS 1.4 standard classes
asprs <- data.frame(
  class = c(0L, 1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L, 13L, 14L, 15L,
            16L, 17L, 18L),
  name = c("Never classified", "Unclassified", "Ground", "Low vegetation",
           "Medium vegetation", "High vegetation", "Building", "Low point (noise)",
           "Reserved", "Water", "Rail", "Road surface", "Reserved",
           "Wire guard", "Wire conductor", "Transmission tower",
           "Wire connector", "Bridge deck", "High noise"),
  color = c("#BBBBBB", "#777777", "#8C6D31", "#A6D96A", "#009E73", "#00573F",
            "#D55E00", "#FF00FF", "#999999", "#0072B2", "#6A3D9A", "#E69F00",
            "#999999", "#CC79A7", "#CC79A7", "#56B4E9", "#CC79A7", "#F0E442",
            "#FF0000"),
  stringsAsFactors = FALSE
)

asprs_name <- function(code) {
  nm <- asprs$name[match(code, asprs$class)]
  ifelse(is.na(nm), paste("Class", code), nm)
}

asprs_color <- function(code) {
  col <- asprs$color[match(code, asprs$class)]
  ifelse(is.na(col), "#999999", col)
}

## a triangle mesh as myIO's options$mesh: vertices shifted to the view's
## origin, 0-based indices, a colour per vertex
mesh_payload <- function(mesh, origin, points) {
  v <- mesh$vertices
  t <- mesh$triangles
  if (is.null(v) || is.null(t) || !all(c("x", "y", "z") %in% names(v)) ||
      !all(c("v0", "v1", "v2") %in% names(t))) {
    stop("mesh must have vertices (x, y, z) and triangles (v0, v1, v2)", call. = FALSE)
  }
  ok <- stats::complete.cases(t[c("v0", "v1", "v2")]) & stats::complete.cases(v[c("x", "y", "z")])[t$v0] &
    stats::complete.cases(v[c("x", "y", "z")])[t$v1] & stats::complete.cases(v[c("x", "y", "z")])[t$v2]
  t <- t[ok, , drop = FALSE]
  if (nrow(t) == 0L) stop("mesh has no triangles with finite vertices", call. = FALSE)
  cols <- NULL
  if (!is.null(v$input_row) && all(c("red", "green", "blue") %in% names(points))) {
    i <- v$input_row
    rgb <- rgb_bytes(points$red[i], points$green[i], points$blue[i])
    if (all(!is.na(i))) cols <- rgb
  }
  if (is.null(cols)) {
    lim <- range(v$z, na.rm = TRUE)
    s <- if (lim[2] > lim[1]) (v$z - lim[1]) / (lim[2] - lim[1]) else rep(0.5, nrow(v))
    s[!is.finite(s)] <- 0.5
    ramp <- grDevices::colorRamp(grDevices::terrain.colors(16))(s)
    cols <- lapply(1:3, function(k) as.integer(round(ramp[, k])))
  }
  enc <- function(x, size) jsonlite::base64_enc(writeBin(x, raw(), size = size, endian = "little"))
  list(
    nv = nrow(v),
    nf = nrow(t),
    positions = enc(as.numeric(rbind(v$x - origin[["x"]], v$y - origin[["y"]], v$z - origin[["z"]])), 4),
    colors = enc(as.integer(rbind(cols[[1L]], cols[[2L]], cols[[3L]])), 1),
    faces = enc(as.integer(rbind(t$v0, t$v1, t$v2) - 1L), 4)
  )
}
