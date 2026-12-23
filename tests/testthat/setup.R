# the climate fixtures stand for layers already cut to land
options(preENM.past_warning = FALSE)
# a new, empty folder for files written by a test
new_dir <- function() {
  d <- tempfile("preENM")
  dir.create(d)
  d
}
