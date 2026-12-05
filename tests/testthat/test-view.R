laz <- function() system.file("extdata", "example.laz", package = "rlas")

layer_options <- function(w) w$x$config$layers[[1]]$options

test_that("points_view packs the form into a myIO pointcloud layer", {
  skip_if_not_installed("myIO")
  p <- read_points(laz())
  w <- points_view(p)
  expect_s3_class(w, "htmlwidget")
  o <- layer_options(w)
  expect_equal(o$n, nrow(p$points))
  m <- attr(w, "pointcore")
  expect_equal(m$n, nrow(p$points))
  expect_equal(m$n_shown, nrow(p$points))
  expect_identical(m$crs, attr(p, "meshspec")$crs)
  ## bbox is local: the origin is subtracted from x and y, z is kept
  expect_equal(o$bbox[1] + m$origin[["x"]], min(p$points$x))
  expect_equal(o$bbox[3] + m$origin[["y"]], min(p$points$y))
  expect_equal(o$bbox[5], min(p$points$z))
  expect_true(o$bbox[1] >= 0 && o$bbox[1] < 1)
  ## no rgb in example.laz: auto colour is class, intensity fills the rgb slot
  expect_identical(o$color, "class")
  expect_false(is.null(o$rgb))
  expect_setequal(names(o$classNames), as.character(unique(p$points$classification)))
})

test_that("points_view thins to max_points and filters classes", {
  skip_if_not_installed("myIO")
  p <- read_points(laz())
  w <- points_view(p, max_points = 1000)
  expect_lte(attr(w, "pointcore")$n_shown, 1000)
  cl <- p$points$classification[1]
  g <- points_view(p, classes = cl)
  expect_equal(attr(g, "pointcore")$n_shown, sum(p$points$classification == cl))
  expect_error(points_view(p, color = "rgb"), "no red, green, blue")
})

test_that("16-bit LAS colour is scaled to bytes", {
  b <- rgb_bytes(c(0, 65535), c(257, 32896), c(0, 0))
  expect_equal(b[[1]], c(0L, 255L))
  expect_equal(b[[2]], c(1L, 128L))
  b8 <- rgb_bytes(c(0, 255), c(10, 20), c(0, 0))
  expect_equal(b8[[1]], c(0L, 255L))
})

test_that("a TIN goes in as a mesh with 0-based faces", {
  skip_if_not_installed("myIO")
  skip_if_not_installed("cdtr")
  skip_if_not_installed("geometry")
  p <- read_points(laz())
  tin <- points_tin(p, classes = NULL)
  w <- points_view(p, mesh = tin, surface = "mesh")
  mesh <- layer_options(w)$mesh
  expect_equal(mesh$nv, nrow(tin$vertices))
  expect_equal(mesh$nf, nrow(tin$triangles))
  f <- readBin(jsonlite::base64_dec(mesh$faces), "integer", n = 3 * mesh$nf, size = 4, endian = "little")
  expect_equal(min(f), 0L)
  expect_equal(f[1:3], unlist(tin$triangles[1, c("v0", "v1", "v2")], use.names = FALSE) - 1L)
  pos <- readBin(jsonlite::base64_dec(mesh$positions), "numeric", n = 3 * mesh$nv, size = 4, endian = "little")
  o <- attr(w, "pointcore")$origin
  expect_equal(pos[1] + o[["x"]], tin$vertices$x[1], tolerance = 1e-3)
})
