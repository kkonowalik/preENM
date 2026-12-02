test_that("figure sizes are in pixels, and small values are read as inches", {
  png_size <- function(f) {
    b <- readBin(f, "raw", 24)
    c(width = sum(as.integer(b[17:20]) * 256^(3:0)),
      height = sum(as.integer(b[21:24]) * 256^(3:0)))
  }
  p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point()
  f <- tempfile(fileext = ".png")
  suppressMessages(save_figure(p, f, width = 900, height = 600))
  expect_equal(unname(png_size(f)), c(900, 600))
  # the former unit: 3 x 2 inches at 300 dpi
  .preenm_env$inch_note <- NULL
  f2 <- tempfile(fileext = ".png")
  expect_message(save_figure(p, f2, width = 3, height = 2), "now in pixels")
  expect_equal(unname(png_size(f2)), c(900, 600))
  # PDF: pixels at 300 per inch
  f3 <- tempfile(fileext = ".pdf")
  suppressMessages(save_figure(p, f3, width = 900, height = 600))
  expect_true(file.exists(f3))
  expect_equal(fig_inches(900, 7, 300), 3)
  expect_equal(fig_inches(NULL, 7, 300), 7)
})
