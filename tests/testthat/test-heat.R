# Heat index: formulas and bruce_heat_index() on hand-built predictions (no INLA)

fake_prediction <- function(fill, dates, S = 50, sd = 0, seed = 1) {
  set.seed(seed)
  tmpl <- terra::rast(nrows = 4, ncols = 5, xmin = 0, xmax = 5000, ymin = 0, ymax = 4000,
                      crs = "EPSG:31983")
  cells <- setdiff(seq_len(terra::ncell(tmpl)), c(1, 20))      # two cells outside the domain
  n <- length(cells)
  samples <- lapply(seq_along(dates), function(k) {
    base <- if (is.function(fill)) fill(k, n) else rep(fill, n)
    base + sd * matrix(stats::rnorm(n * S), n, S)
  })
  names(samples) <- as.character(dates)
  mk <- function(f) {
    r <- terra::rast(tmpl, nlyrs = length(dates))
    m <- matrix(NA_real_, terra::ncell(tmpl), length(dates))
    for (k in seq_along(dates)) m[cells, k] <- f(samples[[k]])
    terra::values(r) <- m; names(r) <- as.character(dates); r
  }
  structure(list(mean = mk(rowMeans), sd = mk(function(P) apply(P, 1, stats::sd)), quantiles = NULL,
                 samples = samples, cells = cells, template = tmpl, dates = dates, n_samples = S),
            class = "bruce_prediction")
}

test_that("relative humidity and heat index match known values", {
  expect_equal(rh_from_dewpoint(25, 25), 100)
  expect_equal(rh_from_dewpoint(25, 27), 100)                  # td above t: capped
  expect_equal(rh_from_dewpoint(30, 24), 70.2, tolerance = 0.01)
  # NWS table: 90 F and 70% -> 105-106 F (40.6-41.1 C)
  expect_true(abs(heat_index(32.22, rh = 70) - 40.8) < 0.5)
  # mild conditions: simple formula, close to the air temperature
  expect_true(abs(heat_index(20, rh = 50) - 20) < 1)
  # dew point and humidity give the same answer
  expect_equal(heat_index(33, td = 25), heat_index(33, rh = rh_from_dewpoint(33, 25)))
  # keeps the shape of a matrix
  m <- matrix(c(30, 32, 34, 36), 2)
  expect_equal(dim(heat_index(m, td = m - 6)), c(2L, 2L))
  expect_error(heat_index(30), "rh")
})

test_that("bruce_heat_index combines two predictions", {
  dates <- as.Date("2025-01-10") + 0:1
  p_t <- fake_prediction(function(k, n) seq(31, 36, length.out = n) + k, dates, sd = 1)
  p_td <- fake_prediction(24, dates, sd = 0.8, seed = 2)
  hi <- bruce_heat_index(p_t, p_td)
  expect_s3_class(hi, "bruce_heat_index")
  expect_s3_class(hi, "bruce_prediction")
  expect_equal(hi$dates, dates)
  expect_equal(names(hi$prob), c("p_ge_36", "p_ge_40", "p_ge_44"))
  v <- terra::values(hi$mean, mat = TRUE)
  expect_true(all(is.na(v[c(1, 20), ])))                       # outside the domain
  expect_true(all(!is.na(v[hi$cells, ])))
  # the mean map is the mean of the heat index of the samples
  h1 <- heat_index(p_t$samples[[1]], td = p_td$samples[[1]])
  expect_equal(v[hi$cells, 1], rowMeans(h1))
  # probabilities are ordered: P(>=36) >= P(>=40) >= P(>=44)
  p36 <- terra::values(hi$prob$p_ge_36, mat = FALSE)[hi$cells]
  p40 <- terra::values(hi$prob$p_ge_40, mat = FALSE)[hi$cells]
  p44 <- terra::values(hi$prob$p_ge_44, mat = FALSE)[hi$cells]
  expect_true(all(p36 >= p40 & p40 >= p44 & p36 <= 1 & p44 >= 0))
  # hotter cells get higher classes
  cl <- terra::values(hi$class, mat = TRUE)[hi$cells, 2]
  expect_true(all(diff(cl) >= 0))
  # long table for ggplot2
  tb <- as_tibble(hi)
  expect_true(all(c("x", "y", "date", "mean", "sd", "q0.05", "q0.95", "p_ge_36", "class") %in% names(tb)))
  expect_s3_class(tb$class, "factor")
  expect_equal(nrow(tb), length(hi$cells) * 2)
  expect_output(print(hi), "bruce_heat_index")
})

test_that("bruce_heat_index accepts a dew point raster with an uncertainty", {
  dates <- as.Date("2025-01-10") + 0:1
  p_t <- fake_prediction(34, dates, sd = 0.5)
  td_r <- terra::rast(p_t$template, nlyrs = 1); terra::values(td_r) <- 25
  exact <- bruce_heat_index(p_t, td_r, td_sd = 0)
  expect_equal(terra::values(exact$mean, mat = TRUE)[exact$cells, 1],
               rowMeans(heat_index(p_t$samples[[1]], td = 25)))
  fuzzy <- bruce_heat_index(p_t, td_r, td_sd = 1)
  sd_exact <- mean(terra::values(exact$sd, mat = FALSE), na.rm = TRUE)
  sd_fuzzy <- mean(terra::values(fuzzy$sd, mat = FALSE), na.rm = TRUE)
  expect_gt(sd_fuzzy, sd_exact)                                # dew point uncertainty widens the interval
  # a raster with one layer per date, named by date
  td2 <- c(td_r, td_r + 1); names(td2) <- format(dates)
  hi2 <- bruce_heat_index(p_t, td2)
  expect_equal(hi2$dates, dates)
  names(td2) <- c("a", "b")
  expect_error(bruce_heat_index(p_t, td2), "no layer")
})

test_that("bruce_heat_index explains what is missing", {
  dates <- as.Date("2025-01-10")
  p_t <- fake_prediction(34, dates)
  no_samples <- p_t; no_samples$samples <- NULL
  expect_error(bruce_heat_index(no_samples, p_t), "keep_samples = TRUE")
  other <- fake_prediction(25, dates); other$cells <- other$cells[-1]
  expect_error(bruce_heat_index(p_t, other), "same `grid`")
  expect_error(bruce_heat_index(p_t, fake_prediction(25, dates + 5)), "no date in common")
  expect_error(bruce_heat_index(p_t, p_t, labels = c("a", "b")), "one name more")
  expect_error(bruce_heat_index(p_t, 25), "SpatRaster")
})

test_that("bruce_zonal gives zone probabilities for a heat index", {
  dates <- as.Date("2025-01-10")
  p_t <- fake_prediction(function(k, n) rep(c(30, 37), length.out = n), dates, sd = 0.3)
  p_td <- fake_prediction(24, dates, sd = 0.3, seed = 3)
  hi <- bruce_heat_index(p_t, p_td)
  zones <- sf::st_sf(id = c("oeste", "leste"),
                     geometry = sf::st_sfc(sf::st_polygon(list(rbind(c(0, 0), c(2500, 0), c(2500, 4000), c(0, 4000), c(0, 0)))),
                                           sf::st_polygon(list(rbind(c(2500, 0), c(5000, 0), c(5000, 4000), c(2500, 4000), c(2500, 0)))),
                                           crs = 31983))
  z <- bruce_zonal(hi, zones, "id")
  expect_true(all(c("id", "date", "mean", "sd", "p_ge_36", "p_ge_40", "p_ge_44") %in% names(z)))
  expect_true(all(z$p_ge_36 >= z$p_ge_44))
  # any prediction can ask for thresholds
  zt <- bruce_zonal(p_t, zones, "id", thresholds = 33)
  expect_true("p_ge_33" %in% names(zt))
})
