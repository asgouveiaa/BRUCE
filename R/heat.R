#' Relative humidity from dew point
#'
#' Magnus formula (Alduchov and Eskridge 1996). Where the dew point is above
#' the temperature (possible when the two come from different maps), relative
#' humidity is capped at 100%.
#'
#' @param t Air temperature (degrees C). A vector or matrix.
#' @param td Dew point (degrees C), same shape as `t`.
#' @return Relative humidity (%), same shape as `t`.
#' @examples
#' rh_from_dewpoint(30, 24)   # about 70%
#' @export
rh_from_dewpoint <- function(t, td) {
  rh <- 100 * exp(17.625 * td / (243.04 + td)) / exp(17.625 * t / (243.04 + t))
  pmin(rh, 100)
}

#' Heat index
#'
#' The US National Weather Service heat index (Rothfusz regression with its
#' low- and high-humidity adjustments, and the simple formula for mild
#' conditions), in degrees C. Give either relative humidity or dew point.
#'
#' @param t Air temperature (degrees C). A vector or matrix.
#' @param rh Relative humidity (%), same shape as `t`.
#' @param td Dew point (degrees C), used when `rh` is not given.
#' @return Heat index (degrees C), same shape as `t`.
#' @references Rothfusz LP (1990). The heat index equation. NWS Technical
#'   Attachment SR 90-23. <https://www.wpc.ncep.noaa.gov/html/heatindex_equation.shtml>
#' @examples
#' heat_index(32, rh = 70)    # about 40 C
#' heat_index(32, td = 26)
#' @export
heat_index <- function(t, rh = NULL, td = NULL) {
  if (is.null(rh)) {
    if (is.null(td)) stop("Give `rh` (relative humidity, %) or `td` (dew point, C)", call. = FALSE)
    rh <- rh_from_dewpoint(t, td)
  }
  tf <- t * 9 / 5 + 32
  simple <- 0.5 * (tf + 61 + (tf - 68) * 1.2 + rh * 0.094)
  hi <- -42.379 + 2.04901523 * tf + 10.14333127 * rh - 0.22475541 * tf * rh -
    0.00683783 * tf^2 - 0.05481717 * rh^2 + 0.00122874 * tf^2 * rh +
    0.00085282 * tf * rh^2 - 0.00000199 * tf^2 * rh^2
  a1 <- which(rh < 13 & tf >= 80 & tf <= 112)
  hi[a1] <- hi[a1] - ((13 - rh[a1]) / 4) * sqrt((17 - abs(tf[a1] - 95)) / 17)
  a2 <- which(rh > 85 & tf >= 80 & tf <= 87)
  hi[a2] <- hi[a2] + ((rh[a2] - 85) / 10) * ((87 - tf[a2]) / 5)
  s <- which((simple + tf) / 2 < 80)
  hi[s] <- simple[s]
  (hi - 32) * 5 / 9
}

#' Heat index maps from a temperature and a dew point prediction
#'
#' Combines two predictions made with [bruce_predict()] (for example daily
#' maximum temperature and daily dew point, on the same grid) into heat index
#' maps with uncertainty. For each posterior sample, relative humidity comes
#' from the dew point ([rh_from_dewpoint()]) and the heat index from the NWS
#' formula ([heat_index()]). From the samples come the mean map, its standard
#' deviation and quantiles, the probability of reaching each threshold and the
#' most probable class.
#'
#' @param t A `bruce_prediction` of air temperature, made with
#'   `n_samples > 0` and `keep_samples = TRUE`.
#' @param td The dew point: a `bruce_prediction` made the same way and on the
#'   same grid as `t`, or a [terra::SpatRaster] from another method (one layer
#'   per date, named by date, or a single layer used for every date).
#' @param td_sd Only when `td` is a raster: its uncertainty (standard
#'   deviation, degrees C), a number or a raster like `td`. Samples are drawn
#'   from a normal distribution around `td`. `0` treats `td` as exact.
#' @param thresholds Heat index cut points (degrees C) for the probabilities
#'   and classes. The default, 36, 40 and 44, are the heat index bands of
#'   the Rio de Janeiro heat protocol.
#' @param labels Names of the classes defined by `thresholds` (one more than
#'   thresholds).
#' @param probs Quantiles of the heat index to return.
#' @param keep_samples Keep the heat index samples, needed by [bruce_zonal()]
#'   for the uncertainty of zone means and zone probabilities.
#' @param seed Seed for the samples drawn around a raster `td` (`NULL`:
#'   not fixed). Unused when `td` is a prediction.
#'
#' @details
#' **Which temperature and dew point.** The heat index of a heat alert is
#' usually the one at the hottest hour. With daily maps, a common choice is
#' the daily maximum temperature with a dew point representative of the
#' afternoon. In Rio de Janeiro, the dew point averaged over the hours around
#' the daily maximum reproduced the peak heat index better than the daily
#' median (`analises/rio/30_orvalho_hora_quente.R`); the daily median has
#' little bias but more scatter.
#'
#' **Independence.** The temperature and dew point models are fitted
#' separately, so their samples are paired as independent. Real errors of
#' temperature and dew point at one place may be correlated, so the interval
#' of the heat index is approximate. The mean map is not affected.
#'
#' **Classes.** The class of a cell is the most probable one across samples
#' (not the class of the mean). The heat protocol levels also depend on
#' duration and forecasts; the classes here are only the heat index bands.
#'
#' @return An object of class `bruce_heat_index` (also a `bruce_prediction`,
#'   so [bruce_zonal()] and `as_tibble()` work) with `mean`, `sd` and
#'   `quantiles` (SpatRasters, one layer per date), `prob` (a list with one
#'   SpatRaster per threshold: probability that the heat index is at or above
#'   it), `class` (SpatRaster with the number of the most probable class;
#'   names in `class_labels`), optionally `samples`, and the `thresholds`.
#' @seealso [heat_index()], [rh_from_dewpoint()], [bruce_zonal()]
#' @examples
#' \dontrun{
#' grade <- bruce_grid(city, 500, crs = fit_t)
#' p_t  <- bruce_predict(fit_tmax, grid = grade, n_samples = 200, keep_samples = TRUE)
#' p_td <- bruce_predict(fit_td,   grid = grade, n_samples = 200, keep_samples = TRUE)
#' hi <- bruce_heat_index(p_t, p_td)
#' hi
#' plot(hi$mean)                  # heat index
#' plot(hi$prob$p_ge_40)          # probability of 40 C or more
#' tab <- as_tibble(hi)           # one row per cell and date, for ggplot2
#' bruce_zonal(hi, bairros, "nome", weights = pop, thresholds = c(36, 40, 44))
#' }
#' @export
bruce_heat_index <- function(t, td, td_sd = 0, thresholds = c(36, 40, 44),
                             labels = c("< 36", "36-40", "40-44", ">= 44"),
                             probs = c(0.05, 0.95), keep_samples = TRUE, seed = 1) {
  if (!inherits(t, "bruce_prediction")) stop("`t` must be a prediction from bruce_predict()", call. = FALSE)
  need_samples <- function(p, nm) {
    if (is.null(p$samples)) {
      stop(sprintf("`%s` has no samples: predict it with n_samples > 0 and keep_samples = TRUE", nm),
           call. = FALSE)
    }
  }
  need_samples(t, "t")
  thresholds <- sort(as.numeric(thresholds))
  if (length(labels) != length(thresholds) + 1) {
    stop("`labels` must have one name more than `thresholds`", call. = FALSE)
  }
  tmpl <- t$template
  cells <- t$cells
  n <- length(cells)

  # ---- the dew point, as samples for each date of t --------------------------------
  if (inherits(td, "bruce_prediction")) {
    need_samples(td, "td")
    same_grid <- terra::compareGeom(tmpl, td$template, stopOnError = FALSE) && identical(cells, td$cells)
    if (!same_grid) {
      stop("`t` and `td` were predicted on different grids: use the same `grid` in both bruce_predict() calls",
           call. = FALSE)
    }
    dates <- t$dates[t$dates %in% td$dates]
    if (!length(dates)) stop("`t` and `td` have no date in common", call. = FALSE)
    S <- min(ncol(t$samples[[1]]), ncol(td$samples[[1]]))
    td_draws <- function(d) td$samples[[match(d, td$dates)]][, seq_len(S), drop = FALSE]
  } else if (inherits(td, "SpatRaster")) {
    S <- ncol(t$samples[[1]])
    td_r <- to_grid(td, tmpl)
    sd_r <- if (inherits(td_sd, "SpatRaster")) to_grid(td_sd, tmpl) else NULL
    if (is.null(sd_r) && (!is.numeric(td_sd) || length(td_sd) != 1 || td_sd < 0)) {
      stop("`td_sd` must be one number >= 0 or a raster", call. = FALSE)
    }
    layer_for <- function(r, d) {
      if (terra::nlyr(r) == 1) return(1L)
      k <- match(format(d), names(r))
      if (is.na(k)) stop("`td` has no layer named ", format(d), call. = FALSE)
      k
    }
    dates <- t$dates
    if (terra::nlyr(td_r) > 1) dates <- dates[format(dates) %in% names(td_r)]
    if (!length(dates)) stop("`td` has no layer named after the dates of `t`", call. = FALSE)
    if (!is.null(seed)) set.seed(seed)
    td_draws <- function(d) {
      m <- terra::values(td_r[[layer_for(td_r, d)]], mat = FALSE)[cells]
      s <- if (is.null(sd_r)) rep(td_sd, n) else terra::values(sd_r[[layer_for(sd_r, d)]], mat = FALSE)[cells]
      m + s * matrix(stats::rnorm(n * S), n, S)
    }
  } else {
    stop("`td` must be a prediction from bruce_predict() or a SpatRaster", call. = FALSE)
  }

  # ---- heat index, date by date ---------------------------------------------------------
  nd <- length(dates)
  empty <- function() matrix(NA_real_, terra::ncell(tmpl), nd)
  m_mean <- empty(); m_sd <- empty()
  m_q <- lapply(probs, function(p) empty())
  m_p <- lapply(thresholds, function(x) empty())
  m_class <- empty()
  samples <- if (keep_samples) vector("list", nd) else NULL
  for (k in seq_len(nd)) {
    d <- dates[k]
    Tm <- t$samples[[match(d, t$dates)]][, seq_len(S), drop = FALSE]
    H <- heat_index(Tm, td = td_draws(d))
    m_mean[cells, k] <- rowMeans(H)
    m_sd[cells, k] <- row_sd(H)
    qs <- row_quantiles(H, probs)
    for (j in seq_along(probs)) m_q[[j]][cells, k] <- qs[, j]
    for (j in seq_along(thresholds)) m_p[[j]][cells, k] <- rowMeans(H >= thresholds[j])
    # most probable class: share of samples in each class
    cls <- matrix(findInterval(H, thresholds) + 1L, n, S)
    share <- vapply(seq_along(labels), function(c) rowMeans(cls == c), numeric(n))
    if (n == 1) share <- matrix(share, nrow = 1)
    best <- max.col(share, ties.method = "first")
    best[is.na(rowMeans(H))] <- NA
    m_class[cells, k] <- best
    if (keep_samples) samples[[k]] <- H
  }
  if (keep_samples) names(samples) <- as.character(dates)

  to_rast <- function(m) {
    r <- terra::rast(tmpl, nlyrs = nd)
    terra::values(r) <- m
    names(r) <- as.character(dates)
    r
  }
  structure(list(mean = to_rast(m_mean), sd = to_rast(m_sd),
                 quantiles = stats::setNames(lapply(m_q, to_rast), paste0("q", probs)),
                 prob = stats::setNames(lapply(m_p, to_rast), paste0("p_ge_", thresholds)),
                 class = to_rast(m_class), class_labels = labels, thresholds = thresholds,
                 samples = samples, cells = cells, template = tmpl, dates = dates, n_samples = S,
                 td_source = if (inherits(td, "SpatRaster")) "raster" else "prediction"),
            class = c("bruce_heat_index", "bruce_prediction"))
}

# brings a raster to the template grid (bilinear), keeping layer names
to_grid <- function(r, tmpl) {
  nm <- names(r)
  if (!terra::same.crs(r, tmpl)) r <- terra::project(r, tmpl, method = "bilinear")
  if (!terra::compareGeom(r, tmpl, stopOnError = FALSE)) r <- terra::resample(r, tmpl, method = "bilinear")
  names(r) <- nm
  r
}

#' @method print bruce_heat_index
#' @export
print.bruce_heat_index <- function(x, ...) {
  cat(sprintf("<bruce_heat_index> %d day(s), %d cells, %d samples (dew point from a %s)\n",
              length(x$dates), length(x$cells), x$n_samples, x$td_source))
  cat("Classes:", paste(sprintf("%d = %s", seq_along(x$class_labels), x$class_labels), collapse = ", "), "\n")
  v <- terra::values(x$mean, mat = TRUE)[x$cells, , drop = FALSE]
  pr <- lapply(x$prob, function(r) terra::values(r, mat = TRUE)[x$cells, , drop = FALSE])
  tab <- data.frame(date = x$dates, mean = round(colMeans(v, na.rm = TRUE), 1),
                    max = round(apply(v, 2, max, na.rm = TRUE), 1))
  for (j in seq_along(pr)) {
    tab[[sprintf("area_%s", sub("p_ge_", "", names(pr)[j]))]] <- round(colMeans(pr[[j]] >= 0.5, na.rm = TRUE), 2)
  }
  cat("Per day: mean and max of the heat index map; area_X = share of the city where the heat index\n",
      "is X or more with probability >= 0.5\n", sep = "")
  print(tab, row.names = FALSE)
  invisible(x)
}
