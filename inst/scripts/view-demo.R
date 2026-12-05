## A window of public USGS 3DEP lidar in the browser through myIO's WebGL
## point cloud layer: returns coloured by class, with the ground TIN as a
## switchable mesh. Needs myIO (mortonanalytics/myIO, GitHub main: the
## pointcloud layer is newer than the CRAN release), cdtr and geometry.
##
## Rscript inst/scripts/view-demo.R [outdir]
library(pointcore)

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else tempdir()
dir.create(out, showWarnings = FALSE, recursive = TRUE)

base <- "https://s3-us-west-2.amazonaws.com/usgs-lidar-public/AK_Juneau_2012"
cx <- -14963532.6
cy <- 8031006.5
bb <- c(cx - 200, cy - 200, cx + 200, cy + 200)

p <- read_ept(base, bb)                     # about 136,000 returns
p <- points_transform(p, "EPSG:32608")      # metres on the ground (UTM 8N)
tin <- points_tin(p, classes = 2L)          # ground returns only

w <- points_view(p, mesh = tin, color = "class")
str(attr(w, "pointcore"))
htmlwidgets::saveWidget(w, file.path(out, "juneau.html"), selfcontained = FALSE, libdir = "lib")
cat("wrote", file.path(out, "juneau.html"), "\n")
