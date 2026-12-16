## Code to prepare the `wm` dataset goes here.
## A 100 x 100 mask on [-1, 1]^2 whose TRUE cells form a unit disc.
## This reproduces the object stored in data/wm.rda.

w <- spatstat.geom::owin(c(-1, 1), c(-1, 1), mask = matrix(TRUE, 100, 100))
X <- spatstat.geom::raster.x(w)
Y <- spatstat.geom::raster.y(w)
wm <- spatstat.geom::owin(w$xrange, w$yrange, mask = (X^2 + Y^2 <= 1))

usethis::use_data(wm, overwrite = TRUE)
