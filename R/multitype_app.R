# ==============================================================================
# multitype_app.R
# Shiny explorer for the multitype M-LGCP engine. Mirrors the Gemini Neon
# single-page simulator: domain/sampling controls, per-type parameters, pairwise
# shifts, pattern preview, abundance/shift tables, and a grid of L(r)-r curves.
# ==============================================================================

multitype_app_presets <- function() {
  list(
    list(name = "1. All CSR", K = 3, N = 3500, W = 10,
         abund = c(10, 5, 1), sigma = c(0, 0, 0), phi = c(0.65, 0.65, 0.65),
         shift = matrix(c(0, -1, -1, -1, 0, -1, -1, -1, 0), 3, 3, byrow = TRUE)),
    list(name = "2. T1 Univ Only", K = 3, N = 3500, W = 10,
         abund = c(10, 5, 1), sigma = c(1.2, 0, 0), phi = c(0.65, 0.65, 0.65),
         shift = matrix(c(0, -1, -1, -1, 0, -1, -1, -1, 0), 3, 3, byrow = TRUE)),
    list(name = "3. T1 Univ; T2 Seg (No Univ)", K = 3, N = 3500, W = 10,
         abund = c(10, 5, 1), sigma = c(1.2, 0, 0), phi = c(0.65, 0.65, 0.65),
         shift = matrix(c(0, 1, -1, 1, 0, -1, -1, -1, 0), 3, 3, byrow = TRUE)),
    list(name = "4. T1&T2 Coloc; T3 Mod Seg", K = 3, N = 3500, W = 10,
         abund = c(10, 5, 1), sigma = c(1.2, 1.2, 0), phi = c(0.65, 0.65, 0.65),
         shift = matrix(c(0, 0.1, 0.8, 0.1, 0, 0.8, 0.8, 0.8, 0), 3, 3, byrow = TRUE)),
    list(name = "5. All Univ; T2&T3 Biv, Seg T1", K = 3, N = 3500, W = 10,
         abund = c(10, 5, 1), sigma = c(1.2, 1.2, 1.2), phi = c(0.65, 0.65, 0.65),
         shift = matrix(c(0, 0.9, 0.9, 0.9, 0, 0.25, 0.9, 0.25, 0), 3, 3, byrow = TRUE)),
    list(name = "Bonus: 5-Type TME", K = 5, N = 4500, W = 10,
         abund = c(15, 8, 5, 3, 2), sigma = c(1.3, 1.2, 1.1, 0, 0),
         phi = c(0.75, 0.65, 0.65, 0.65, 0.65),
         shift = matrix(c(
           0, 0.9, 0.85, 0.95, -1,
           0.9, 0, 0.15, -1, -1,
           0.85, 0.15, 0, -1, -1,
           0.95, -1, -1, 0, -1,
           -1, -1, -1, -1, 0), 5, 5, byrow = TRUE))
  )
}

multitype_app_colors <- function() {
  c("#94a3b8", "#f43f5e", "#38bdf8", "#4ade80", "#c084fc", "#fb923c")
}

multitype_app_theme <- function() {
  ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "#0f172a", colour = NA),
      panel.background = ggplot2::element_rect(fill = "#0b1220", colour = NA),
      panel.grid = ggplot2::element_line(colour = "#1e293b", linewidth = 0.2),
      panel.border = ggplot2::element_rect(colour = "#334155", fill = NA, linewidth = 0.4),
      text = ggplot2::element_text(colour = "#94a3b8"),
      axis.text = ggplot2::element_text(colour = "#94a3b8", size = 7),
      axis.title = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(colour = "#f8fafc", size = 10, face = "bold"),
      plot.subtitle = ggplot2::element_text(colour = "#94a3b8", size = 8),
      legend.background = ggplot2::element_rect(fill = "#0f172a", colour = NA),
      legend.text = ggplot2::element_text(colour = "#e2e8f0"),
      legend.title = ggplot2::element_blank()
    )
}

multitype_app_display_pair <- function(type_i, type_j, kind) {
  a <- sub("^Type_", "T", type_i)
  b <- sub("^Type_", "T", type_j)
  if (kind == "Univariate") paste0(a, " (Univariate)") else paste0(a, " vs ", b, " (Bivariate)")
}

multitype_app_grid <- function(W, phi, requested = "auto",
                               min_grid = 64L, max_grid = 512L) {
  requested <- as.character(requested)
  valid_phi <- phi[is.finite(phi) & phi > 0]
  min_phi <- if (length(valid_phi) > 0) min(valid_phi) else 1
  need <- 2 * W / min_phi
  if (identical(requested, "auto")) {
    n <- as.integer(max(min_grid, 2^ceiling(log2(max(need, min_grid)))))
    warning_msg <- ""
    if (n > max_grid) {
      warning_msg <- sprintf(
        "Automatic grid resolution was capped at %d; grid spacing may be too coarse for the smallest phi (%.2f).",
        max_grid, min_phi
      )
      n <- as.integer(max_grid)
    }
    return(list(n_grid = n, warning = warning_msg))
  }
  n <- suppressWarnings(as.integer(requested))
  if (length(n) != 1 || is.na(n) || n < 16L) {
    stop("`nGrid` must be 'auto' or an integer >= 16.")
  }
  warning_msg <- if (n < need) {
    sprintf("n_grid = %d is below the recommended %.0f for the smallest phi (%.2f).", n, ceiling(need), min_phi)
  } else {
    ""
  }
  list(n_grid = n, warning = warning_msg)
}

multitype_app_grab <- function(input, id, default = NA_real_) {
  v <- input[[id]]
  if (is.null(v) || length(v) == 0 || is.na(v[1])) return(default)
  suppressWarnings(as.numeric(v[1]))
}

multitype_app_choice <- function(input, id, default, choices) {
  v <- input[[id]]
  if (is.null(v) || length(v) == 0 || is.na(v[1])) return(default)
  v <- as.character(v[1])
  if (v %in% choices) v else default
}

multitype_app_prepare_params <- function(input) {
  K <- round(multitype_app_grab(input, "K", 3))
  if (!is.finite(K)) K <- 3
  K <- max(1, min(5, K))
  W <- multitype_app_grab(input, "W", 10)
  if (!is.finite(W)) W <- 10
  W <- max(2, W)
  N <- multitype_app_grab(input, "N", 3500)
  if (!is.finite(N)) N <- 3500
  N <- round(max(100, min(10000, N)))
  nRep <- round(multitype_app_grab(input, "nRep", 3))
  if (!is.finite(nRep)) nRep <- 3
  nRep <- max(1, min(15, nRep))
  rMax <- multitype_app_grab(input, "rMax", 2)
  if (!is.finite(rMax)) rMax <- 2
  rMax <- max(0.2, min(100, rMax))
  seed <- round(multitype_app_grab(input, "seed", 42))
  if (!is.finite(seed)) seed <- 42
  min_dist <- multitype_app_grab(input, "minDist", 0)
  if (!is.finite(min_dist)) min_dist <- 0
  min_dist <- max(0, min_dist)

  shape <- multitype_app_choice(input, "shape", "square", c("square", "circle"))
  total_mode <- multitype_app_choice(input, "totalMode", "poisson", c("poisson", "fixed"))
  label_mode <- multitype_app_choice(input, "labelMode", "exclusive", c("exclusive", "independent"))
  count_mode <- multitype_app_choice(input, "countMode", "pct", c("pct", "count"))

  abund_pct <- vapply(seq_len(K), function(k) {
    multitype_app_grab(input, paste0("abund_", k), NA_real_)
  }, numeric(1))
  counts <- vapply(seq_len(K), function(k) {
    multitype_app_grab(input, paste0("count_", k), NA_real_)
  }, numeric(1))
  sigma <- vapply(seq_len(K), function(k) {
    multitype_app_grab(input, paste0("sigma_", k), NA_real_)
  }, numeric(1))
  phi <- vapply(seq_len(K), function(k) {
    multitype_app_grab(input, paste0("phi_", k), NA_real_)
  }, numeric(1))

  shift <- matrix(-1, K, K)
  diag(shift) <- 0
  if (K > 1) {
    for (i in seq_len(K - 1)) {
      for (j in (i + 1):K) {
        v <- multitype_app_grab(input, sprintf("shift_%d_%d", i, j), -1)
        shift[i, j] <- shift[j, i] <- v
      }
    }
  }

  valid <- TRUE
  msg <- ""
  fail <- function(x) {
    if (valid) {
      valid <<- FALSE
      msg <<- x
    }
  }

  if (min_dist >= W) fail("Minimum distance (min_dist) must be smaller than the window width/diameter (W).")
  if (any(!is.finite(sigma)) || any(sigma < 0)) fail("Univariate sigma must be finite and >= 0.")
  if (any(!is.finite(phi)) || any(phi <= 0)) fail("Cluster scale phi must be finite and > 0.")
  if (any(!is.finite(shift)) || any(shift < -1 | shift > 1)) fail("Shift values must be between -1 and 1.")

  if (count_mode == "count") {
    if (label_mode == "independent") {
      fail("Exact counts are not supported with independent-Cox labelling.")
    } else if (total_mode != "fixed") {
      fail("Exact foreground counts require the Fixed total (n_cells) count mode.")
    }
    if (any(!is.finite(counts)) || any(counts < 0) || any(counts != round(counts))) {
      fail("Exact foreground counts must be finite non-negative integers.")
    } else if (sum(counts) < 1) {
      fail("At least one foreground cell count must be positive.")
    } else if (sum(counts) > N) {
      fail(sprintf("Foreground counts sum to %d, exceeding the fixed total N = %d.", sum(counts), N))
    }
    abund <- counts / N
  } else {
    if (any(!is.finite(abund_pct)) || any(abund_pct <= 0)) {
      fail("Abundances must be finite positive percentages.")
    } else if (label_mode == "exclusive" && sum(abund_pct) >= 100 - 1e-8) {
      fail(sprintf("Foreground sum is %.2f%%; exclusive mode needs a positive Background remainder (< 100%%).", sum(abund_pct)))
    } else if (label_mode == "independent" && sum(abund_pct) > 100 + 1e-8) {
      fail(sprintf("Foreground sum is %.2f%%; independent mode requires <= 100%%.", sum(abund_pct)))
    }
    abund <- abund_pct / 100
  }
  if (label_mode == "independent" && total_mode == "fixed") {
    fail("Independent-Cox mode is controlled by lambda; use the Poisson total mode.")
  }

  n_grid_requested <- multitype_app_choice(
    input, "nGrid", "auto", c("auto", "64", "128", "256", "512", "1024")
  )
  grid <- multitype_app_grid(W, phi, requested = n_grid_requested)
  area <- if (shape == "circle") pi * (W / 2)^2 else W^2
  lambda <- N / area
  n_cells <- if (label_mode == "exclusive" && total_mode == "fixed") N else NULL
  label_counts <- if (count_mode == "count") as.integer(round(counts)) else NULL
  background <- if (count_mode == "count") {
    (N - sum(counts)) / N
  } else {
    max(0, 1 - sum(abund))
  }

  list(
    K = K, W = W, shape = shape, area = area, N = N,
    total_mode = total_mode, label_mode = label_mode, count_mode = count_mode,
    nRep = nRep, rMax = rMax, seed = seed, min_dist = min_dist,
    abund = abund, counts = if (count_mode == "count") counts else NULL,
    background = background, sigma = sigma, phi = phi, shift = shift,
    n_grid = grid$n_grid, n_grid_requested = n_grid_requested,
    grid_warning = grid$warning, lambda = lambda,
    n_cells = n_cells, label_counts = label_counts,
    valid = valid, msg = msg
  )
}

multitype_app_simulate_raw <- function(params) {
  if (!isTRUE(params$valid)) return(list(ok = FALSE, msg = params$msg, params = params))
  K <- params$K
  cell_names <- paste0("Type_", seq_len(K))
  win <- if (params$shape == "circle") {
    spatstat.geom::disc(radius = params$W / 2, centre = c(params$W / 2, params$W / 2))
  } else {
    spatstat.geom::owin(c(0, params$W), c(0, params$W))
  }
  t0 <- proc.time()[["elapsed"]]
  sims <- lapply(seq_len(params$nRep), function(rep) {
    simulate_multitype_cells(
      win = win, lambda = params$lambda, abundances = params$abund,
      univar_strength = params$sigma, cluster_scale = params$phi,
      shift_mat = params$shift, cell_names = cell_names,
      n_grid = params$n_grid, seed = params$seed + (rep - 1) * 1009,
      store_grids = (rep == 1), use_cpp = TRUE,
      label_mode = params$label_mode,
      n_cells = params$n_cells,
      label_counts = params$label_counts,
      min_dist = if (params$min_dist > 0) params$min_dist else NULL
    )
  })
  r_max <- min(params$rMax, params$W * 0.25)
  elapsed_ms <- (proc.time()[["elapsed"]] - t0) * 1000
  list(ok = TRUE, sims = sims, cor_info = sims[[1]]$cor_info,
       elapsed_ms = elapsed_ms, cell_names = cell_names, params = params,
       win = win, r_max = r_max)
}

multitype_app_compute_curves <- function(raw, statistic = "L", reference = "theoretical") {
  if (!isTRUE(raw$ok)) return(raw)
  sims <- raw$sims
  params <- raw$params
  cell_names <- raw$cell_names
  r_max <- raw$r_max
  t0 <- proc.time()[["elapsed"]]
  R <- sims[[1]]$cor_info$R
  theory_params <- list(cell_names = cell_names, univar_strength = params$sigma,
                        cluster_scale = params$phi, R = R,
                        label_mode = params$label_mode)
  stat_list <- lapply(sims, function(s) {
    CalculateSpatialStats(
      s$ppp, stats = statistic, cell_names = cell_names,
      r_max = r_max, n_r = 26, correction_G = "none",
      reference = reference, params = theory_params
    )
  })
  stat_all <- do.call(rbind, lapply(seq_along(stat_list), function(i) {
    d <- stat_list[[i]]
    d$sim <- i
    d
  }))
  stat_all$theory <- if (reference == "theoretical" && statistic %in% c("L", "K")) {
    stat_all$theoretical - stat_all$csr
  } else {
    NA_real_
  }
  agg <- stats::aggregate(clustering ~ pair + type_i + type_j + kind + r,
                          data = stat_all,
                          FUN = function(x) c(mean = mean(x), sd = stats::sd(x)),
                          na.action = stats::na.pass)
  agg <- do.call(data.frame, agg)
  names(agg) <- c("pair", "type_i", "type_j", "kind", "r", "mean", "sd")
  agg$sd[is.na(agg$sd)] <- 0
  theory_agg <- stats::aggregate(
    theory ~ pair + r, data = stat_all,
    FUN = function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE),
    na.action = stats::na.pass
  )
  names(theory_agg)[names(theory_agg) == "theory"] <- "theory_contrast"
  ref_agg <- stats::aggregate(
    reference_used ~ pair + r, data = stat_all,
    FUN = function(x) if (length(x) == 0) NA_character_ else as.character(x[1]),
    na.action = stats::na.pass
  )
  agg <- merge(agg, theory_agg, by = c("pair", "r"), all.x = TRUE, sort = FALSE)
  agg <- merge(agg, ref_agg, by = c("pair", "r"), all.x = TRUE, sort = FALSE)
  agg$theory <- agg$theory_contrast
  agg$theory_contrast <- NULL
  agg$pair_display <- mapply(multitype_app_display_pair, agg$type_i, agg$type_j, agg$kind)
  agg <- agg[order(match(agg$type_i, cell_names), match(agg$type_j, cell_names), agg$r), , drop = FALSE]
  rownames(agg) <- NULL
  list(ok = TRUE, curves = agg, L = agg, statistic = statistic,
       reference = reference, r_vals = sort(unique(agg$r)),
       stat_elapsed_ms = (proc.time()[["elapsed"]] - t0) * 1000)
}

multitype_app_simulate <- function(params, statistic = "L", reference = "theoretical") {
  raw <- multitype_app_simulate_raw(params)
  if (!isTRUE(raw$ok)) return(raw)
  crv <- multitype_app_compute_curves(raw, statistic = statistic, reference = reference)
  c(raw, crv)
}

multitype_app_import_data <- function(dat, source_name = "uploaded CSV") {
  if (!is.data.frame(dat) || !all(c("x", "y", "cell_type") %in% names(dat))) {
    stop("CSV needs columns x, y, cell_type.")
  }
  dat$x <- suppressWarnings(as.numeric(dat$x))
  dat$y <- suppressWarnings(as.numeric(dat$y))
  dat$cell_type <- as.character(dat$cell_type)
  keep <- is.finite(dat$x) & is.finite(dat$y) & !is.na(dat$cell_type) & nzchar(dat$cell_type)
  dat <- dat[keep, , drop = FALSE]
  if (nrow(dat) < 10) stop("Not enough rows with finite coordinates and cell types.")

  fg_all <- unique(dat$cell_type)
  fg <- setdiff(fg_all, "Background")
  if (length(fg) < 1) stop("No foreground cell types found.")
  warning_msg <- ""
  extra_types <- FALSE
  if (length(fg) > 5) {
    warning_msg <- sprintf("Only the first 5 foreground types were used (%s); other types are not simulated.",
                           paste(fg[seq_len(5)], collapse = ", "))
    fg <- fg[seq_len(5)]
    extra_types <- TRUE
  }
  has_background <- "Background" %in% fg_all
  K <- length(fg)

  x <- dat$x - min(dat$x)
  y <- dat$y - min(dat$y)
  W <- max(max(x), max(y))
  if (!is.finite(W) || W <= 0) W <- 10
  W <- ceiling(W * 10) / 10
  dat2 <- data.frame(x = x, y = y, cell_type = dat$cell_type, stringsAsFactors = FALSE)
  win <- spatstat.geom::owin(c(0, W), c(0, W))

  est <- EstimateSimulationParameters(
    dat2, foreground_types = fg, win = win, stat = "L",
    r_max = W * 0.2, n_r = 22
  )
  abund_pct <- vapply(fg, function(t) mean(dat2$cell_type == t) * 100, numeric(1))
  if (!has_background) {
    abund_pct <- abund_pct / sum(abund_pct) * 100
  }

  mapped <- rep("Other", nrow(dat2))
  mapped[dat2$cell_type == "Background"] <- "Background"
  map <- stats::setNames(paste0("Type_", seq_len(K)), fg)
  in_fg <- dat2$cell_type %in% fg
  mapped[in_fg] <- unname(map[dat2$cell_type[in_fg]])
  lev <- c("Background", "Other", paste0("Type_", seq_len(K)))
  lev <- lev[lev %in% unique(mapped)]
  pp_real <- spatstat.geom::ppp(
    x = dat2$x, y = dat2$y, window = win,
    marks = factor(mapped, levels = lev)
  )

  list(
    pp = pp_real, source = source_name, n = nrow(dat2), W = W,
    K = K, foreground = fg, cell_names = paste0("Type_", seq_len(K)),
    abund_pct = abund_pct, est = est,
    r_max = min(round(W * 0.2, 2), W * 0.25),
    label_mode = if (has_background) "exclusive" else "independent",
    has_background = has_background, warning = warning_msg,
    extra_types = extra_types
  )
}

multitype_app_css <- function() {
  "
  body { background:#0b1220; color:#e2e8f0; font-family: system-ui, -apple-system, sans-serif; }
  .app-header { background:#111827; border-bottom:1px solid #1f2937; padding:10px 16px; }
  .app-header h1 { margin:0 0 8px 0; font-size:18px; color:#f8fafc; }
  .preset-bar { display:flex; flex-wrap:wrap; gap:6px; }
  .preset-bar .btn { background:#1f2937; color:#cbd5e1; border:1px solid #334155; font-size:11px; padding:4px 8px; }
  .preset-bar .btn:hover { background:#334155; color:#fff; }
  .layout { display:flex; gap:14px; padding:14px; align-items:flex-start; }
  .sidebar { width:390px; flex:0 0 390px; background:#111827; border:1px solid #1f2937; border-radius:10px; padding:12px; }
  .main { flex:1; min-width:0; display:flex; flex-direction:column; gap:14px; }
  .top-row { display:flex; gap:14px; align-items:stretch; }
  .top-row .card { flex:1; min-width:0; }
  .card { background:#111827; border:1px solid #1f2937; border-radius:10px; padding:12px; }
  .card h2 { margin:0 0 8px 0; font-size:13px; font-weight:700; color:#f1f5f9; display:flex; justify-content:space-between; align-items:center; }
  .card h2 span.sub, .hint { font-size:11px; font-weight:400; color:#94a3b8; }
  .sec-title { font-size:11px; text-transform:uppercase; letter-spacing:0.06em; color:#94a3b8; margin:12px 0 6px 0; border-bottom:1px solid #1f2937; padding-bottom:4px; }
  .sec-title:first-child { margin-top:0; }
  .grid-3 { display:grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap:8px; }
  .chk-row { display:flex; flex-wrap:wrap; gap:10px; align-items:center; margin-top:8px; }
  .ctrl-head, .ctrl-row { display:grid; grid-template-columns: 44px 1fr 1fr 1fr; gap:5px; align-items:center; }
  .ctrl-head { font-size:10px; color:#94a3b8; margin-bottom:2px; }
  .swatch { display:inline-block; width:9px; height:9px; border-radius:50%; margin-right:4px; }
  .swatch-label { font-size:11px; font-weight:700; color:#e2e8f0; white-space:nowrap; }
  .shift-grid { display:flex; flex-direction:column; gap:3px; }
  .shift-row { display:grid; grid-template-columns: 28px repeat(5, minmax(0, 1fr)); gap:3px; align-items:center; }
  .shift-head { font-size:10px; color:#94a3b8; text-align:center; }
  .sym-cell { text-align:center; font-size:11px; color:#94a3b8; background:#0f172a; border:1px solid #1f2937; border-radius:4px; padding:4px 0; }
  .form-group { margin-bottom:4px !important; }
  .control-label { font-size:10px; color:#94a3b8; margin-bottom:2px; }
  .form-control, select.form-control { background:#0f172a !important; color:#e2e8f0 !important; border:1px solid #334155 !important; font-size:11px; height:28px; padding:2px 6px; }
  select { background:#0f172a !important; color:#e2e8f0 !important; border:1px solid #334155 !important; font-size:11px; }
  .chk-row .checkbox { margin:0; }
  .btn { background:#1f2937; color:#e2e8f0; border:1px solid #334155; font-size:11px; }
  .btn-primary { background:#2563eb; border-color:#2563eb; }
  .badge { display:inline-block; padding:3px 7px; border-radius:10px; font-size:10px; margin-top:4px; }
  .badge.warn { background:#78350f; color:#fde68a; }
  .badge.ok { background:#14532d; color:#bbf7d0; }
  .stat-tbl { width:100%; border-collapse:collapse; font-size:11px; margin-bottom:8px; }
  .stat-tbl th, .stat-tbl td { padding:4px 6px; border-bottom:1px solid #1f2937; text-align:right; color:#e2e8f0; }
  .stat-tbl th:first-child, .stat-tbl td:first-child { text-align:left; }
  .stat-tbl th { color:#94a3b8; font-size:10px; }
  table.table { color:#e2e8f0; background:transparent; margin-bottom:8px; }
  table.table th, table.table td { border-bottom:1px solid #1f2937 !important; font-size:11px; color:#e2e8f0; }
  table.table th { color:#94a3b8; font-size:10px; }
  .hint { line-height:1.35; margin:4px 0 6px 0; }
  .shiny-input-container { width:100% !important; }
  @media (max-width: 950px) { .layout { flex-direction:column; } .sidebar { width:100%; flex:1 1 auto; } .top-row { flex-direction:column; } }
  "
}

multitype_app_ui <- function(presets) {
  boot <- presets[[5]]
  colors <- multitype_app_colors()
  abund_default <- c(10, 5, 1, 3, 2)
  count_default <- c(350, 175, 35, 105, 70)
  sigma_default <- c(1.2, 1.2, 1.2, 0, 0)
  phi_default <- rep(0.65, 5)
  shift_default <- matrix(-1, 5, 5)
  diag(shift_default) <- 0
  shift_default[1:boot$K, 1:boot$K] <- boot$shift

  type_row <- function(k) {
    shiny::conditionalPanel(
      condition = sprintf("input.K >= %d", k),
      shiny::div(class = "ctrl-row",
        shiny::div(class = "swatch-label",
                   shiny::tags$span(class = "swatch", style = sprintf("background:%s", colors[k + 1])),
                   sprintf("T%d", k)),
        shiny::conditionalPanel(
          condition = "input.countMode == 'pct'",
          shiny::numericInput(sprintf("abund_%d", k), label = NULL, value = abund_default[k], min = 0.1, max = 100, step = 0.5, width = "100%")
        ),
        shiny::conditionalPanel(
          condition = "input.countMode == 'count'",
          shiny::numericInput(sprintf("count_%d", k), label = NULL, value = count_default[k], min = 0, max = 10000, step = 1, width = "100%")
        ),
        shiny::numericInput(sprintf("sigma_%d", k), label = NULL, value = sigma_default[k], min = 0, max = 2.5, step = 0.1, width = "100%"),
        shiny::numericInput(sprintf("phi_%d", k), label = NULL, value = phi_default[k], min = 0.1, max = 5, step = 0.05, width = "100%")
      )
    )
  }
  shift_rows <- lapply(seq_len(5), function(i) {
    cells <- lapply(seq_len(5), function(j) {
      if (i == j) {
        shiny::tags$div(class = "sym-cell", "0")
      } else if (i < j) {
        shiny::conditionalPanel(
          condition = sprintf("input.K >= %d", j),
          shiny::numericInput(sprintf("shift_%d_%d", i, j), label = NULL, value = shift_default[i, j], min = -1, max = 1, step = 0.05, width = "100%")
        )
      } else {
        shiny::conditionalPanel(
          condition = sprintf("input.K >= %d", i),
          shiny::tags$div(class = "sym-cell", shiny::textOutput(sprintf("shift_mirror_%d_%d", i, j), inline = TRUE))
        )
      }
    })
    shiny::conditionalPanel(
      condition = sprintf("input.K >= %d", i),
      shiny::div(class = "shift-row", shiny::tags$div(class = "shift-head", sprintf("T%d", i)), cells)
    )
  })
  shiny::fluidPage(
    shiny::tags$head(shiny::tags$style(shiny::HTML(multitype_app_css()))),
    shiny::div(class = "app-header",
      shiny::tags$h1("scSpatialSIM Cell-Type Spatial Pattern Explorer"),
      shiny::div(class = "preset-bar",
        lapply(seq_along(presets), function(i) {
          shiny::actionButton(sprintf("preset%d", i), presets[[i]]$name, class = "btn")
        })
      )
    ),
    shiny::div(class = "layout",
      shiny::div(class = "sidebar",
        shiny::div(class = "sec-title", "Domain & Sampling"),
        shiny::div(class = "grid-3",
          shiny::numericInput("K", "Cell Types (1-5)", boot$K, min = 1, max = 5, step = 1),
          shiny::numericInput("W", "Window W", boot$W, min = 2, max = 100, step = 1),
          shiny::selectInput("shape", "Window", choices = c("Square" = "square", "Circular core" = "circle"), selected = "square")
        ),
        shiny::div(class = "grid-3", style = "margin-top:6px;",
          shiny::numericInput("N", "Total Cells N", boot$N, min = 100, max = 10000, step = 250),
          shiny::selectInput("totalMode", "N means", choices = c("Expected (Poisson)" = "poisson", "Fixed total (n_cells)" = "fixed"), selected = "poisson"),
          shiny::selectInput("labelMode", "Labels", choices = c("Exclusive + Background" = "exclusive", "Independent Cox" = "independent"), selected = "exclusive")
        ),
        shiny::div(class = "grid-3", style = "margin-top:6px;",
          shiny::numericInput("nRep", "MC Replicates", 3, min = 1, max = 15, step = 1),
          shiny::numericInput("rMax", "Max Radius r", 2.0, min = 0.5, max = 20, step = 0.2),
          shiny::numericInput("seed", "Seed", 42, min = 1, max = 99999, step = 1)
        ),
        shiny::div(class = "grid-3", style = "margin-top:6px;",
          shiny::selectInput("countMode", "Foreground input", choices = c("Abundance (%)" = "pct", "Exact counts" = "count"), selected = "pct"),
          shiny::numericInput("minDist", "Min distance", 0, min = 0, max = 20, step = 0.05),
          shiny::selectInput("nGrid", "Grid", choices = c("Auto" = "auto", "64" = "64", "128" = "128", "256" = "256", "512" = "512", "1024" = "1024"), selected = "auto")
        ),
        shiny::div(class = "hint",
          shiny::HTML("<b>Window:</b> W is side length (square) or diameter (circle). <b>N</b> is expected total for Poisson or exact total for fixed. Exact counts require fixed total and exclusive labels. Independent-Cox uses lambda and cannot use fixed total or exact counts. <b>Grid</b> auto-scales with W and the smallest phi; 512 is the automatic cap. <b>Min distance</b> applies hard-core thinning and can reduce the realized cell count.")
        ),
        shiny::div(class = "grid-3", style = "margin-top:6px;",
          shiny::selectInput("statistic", "Plotted statistic", choices = c("Besag L(r)-r" = "L", "Ripley K(r)" = "K", "Nearest-neighbor G(r)" = "G"), selected = "L"),
          shiny::selectInput("reference", "Null reference", choices = c("Theoretical CSR" = "theoretical", "Exact (permutation-free)" = "exact"), selected = "theoretical"),
          shiny::selectInput("heatType", "Heatmap", choices = c("None" = 0, "p(Type 1)" = 1, "p(Type 2)" = 2, "p(Type 3)" = 3, "p(Type 4)" = 4, "p(Type 5)" = 5), selected = 0, width = "100%")
        ),
        shiny::div(class = "chk-row",
          shiny::checkboxInput("showBg", "Show Background", value = TRUE),
          shiny::checkboxInput("showTheory", "M-LGCP theory (L/K)", value = TRUE),
          shiny::checkboxInput("showReal", "Real data overlay", value = TRUE)
        ),
        shiny::htmlOutput("bgInfo"),
        shiny::htmlOutput("simMsg"),
        shiny::htmlOutput("gridBadge"),
        shiny::div(class = "sec-title", "Per-Cell-Type Parameters"),
        shiny::div(class = "ctrl-head", shiny::tags$div("Type"), shiny::tags$div("Abund % / Count"), shiny::tags$div("Strength (sigma)"), shiny::tags$div("Scale (phi)")),
        lapply(1:5, type_row),
        shiny::div(class = "hint",
          shiny::HTML("<b>sigma</b> controls clustering strength (hot/cold contrast) and is not a probability; <b>phi</b> controls cluster scale/size in window units. Neither sets the number of clusters; if sigma = 0, phi has no visible effect. In count mode, each count is exact and the remaining fixed-total cells are Background.")
        ),
        shiny::div(class = "sec-title", "Pairwise Shift Matrix (K x K)"),
        shiny::div(class = "hint", shiny::HTML("<b>-1</b> = Independent &nbsp;|&nbsp; <b>0</b> = Colocalized &nbsp;|&nbsp; <b>0.5</b> = Neutral &nbsp;|&nbsp; <b>1</b> = Segregated")),
        shiny::div(class = "shift-grid",
          shiny::div(class = "shift-row",
            shiny::tags$div(class = "shift-head", ""),
            lapply(1:5, function(j) {
              shiny::conditionalPanel(
                condition = sprintf("input.K >= %d", j),
                shiny::tags$div(class = "shift-head", sprintf("T%d", j))
              )
            })
          ),
          shift_rows
        ),
        shiny::htmlOutput("psdBadge"),
        shiny::div(class = "sec-title", "Actions & Real-Data Extraction"),
        shiny::div(style = "display:flex; gap:8px; flex-wrap:wrap;",
          shiny::actionButton("newSeed", "New Random Seed", class = "btn btn-primary"),
          shiny::downloadButton("downloadCsv", "Export CSV", class = "btn")
        ),
        shiny::fileInput("csvFile", "Extract Params from Real CSV (x, y, cell_type)", accept = ".csv", buttonLabel = "Browse", placeholder = "No file selected"),
        shiny::textOutput("csvMsg")
      ),
      shiny::div(class = "main",
        shiny::div(class = "top-row",
          shiny::div(class = "card",
            shiny::tags$h2("Simulated Tissue Pattern", shiny::tags$span(class = "sub", shiny::textOutput("patMeta", inline = TRUE))),
            shiny::plotOutput("pattern", height = "380px")
          ),
          shiny::div(class = "card",
            shiny::tags$h2("Abundance & Interaction Summary", shiny::tags$span(class = "sub", shiny::textOutput("timeMeta", inline = TRUE))),
            shiny::tableOutput("abundTable"),
            shiny::tags$h2("Effective Shift Matrix", shiny::tags$span(class = "sub", "(after PSD check)")),
            shiny::tableOutput("effShiftTable"),
            shiny::div(class = "hint",
              shiny::HTML("<b>Reading L(r) - r:</b> Values &gt; 0 indicate clustering / colocalization; = 0 (dashed) indicates CSR / independence; &lt; 0 indicates segregation. Dotted line shows the analytical M-LGCP expectation for pairs with sigma &gt; 0. Shaded band = +/-1 SD when MC Replicates &gt; 1.")
            )
          )
        ),
        shiny::div(class = "card",
          shiny::tags$h2("Univariate & Bivariate Spatial Statistics", shiny::tags$span(class = "sub", shiny::textOutput("LMeta", inline = TRUE))),
          shiny::plotOutput("Lgrid", height = "880px"),
          shiny::div(class = "hint",
            shiny::HTML("<b>Reading the curves:</b> values &gt; 0 indicate clustering/colocalization, = 0 (dashed) is the chosen null, and &lt; 0 indicates segregation. The shaded band is +/-1 SD over MC replicates. The dotted analytical M-LGCP line is shown only for L/K with the theoretical reference. <b>Exact</b> references use the label-permutation null with locations fixed: K and L use the all-cell K (and its Besag transform); G uses the closed-form exact mean for raw G/Gcross. Exact G is evaluated with no edge correction; G with other corrections is not available with the exact reference.")
          ),
          shiny::div(class = "hint",
            shiny::HTML("<b>Real data:</b> uploaded CSV foreground types are mapped to T1..T5. The amber overlay uses the same statistic and reference selected above. Uploaded data use a square bounding-box window; fully classified data (no Background) switch to independent-Cox labelling automatically. The overlay is an empirical comparison, not a spatialTIME fit.")
          )
        )
      )
    )
  )
}

multitype_app_server <- function(input, output, session) {
  presets <- multitype_app_presets()
  csv_msg <- shiny::reactiveVal("")
  real_data <- shiny::reactiveVal(NULL)

  apply_preset <- function(idx) {
    p <- presets[[idx]]
    shiny::updateNumericInput(session, "K", value = p$K)
    shiny::updateNumericInput(session, "N", value = p$N)
    shiny::updateNumericInput(session, "W", value = p$W)
    shiny::updateSelectInput(session, "shape", selected = "square")
    shiny::updateSelectInput(session, "totalMode", selected = "poisson")
    shiny::updateSelectInput(session, "labelMode", selected = "exclusive")
    shiny::updateSelectInput(session, "countMode", selected = "pct")
    shiny::updateSelectInput(session, "nGrid", selected = "auto")
    shiny::updateSelectInput(session, "statistic", selected = "L")
    shiny::updateSelectInput(session, "reference", selected = "theoretical")
    shiny::updateNumericInput(session, "minDist", value = 0)
    shiny::updateCheckboxInput(session, "showTheory", value = TRUE)
    for (k in seq_len(p$K)) {
      shiny::updateNumericInput(session, paste0("abund_", k), value = p$abund[k])
      shiny::updateNumericInput(session, paste0("count_", k),
                                value = round(p$N * p$abund[k] / 100))
      shiny::updateNumericInput(session, paste0("sigma_", k), value = p$sigma[k])
      shiny::updateNumericInput(session, paste0("phi_", k), value = p$phi[k])
    }
    for (i in 1:4) {
      for (j in (i + 1):5) {
        shiny::updateNumericInput(session, sprintf("shift_%d_%d", i, j), value = -1)
      }
    }
    if (p$K > 1) {
      for (i in 1:(p$K - 1)) {
        for (j in (i + 1):p$K) {
          shiny::updateNumericInput(session, sprintf("shift_%d_%d", i, j), value = p$shift[i, j])
        }
      }
    }
    current_heat <- suppressWarnings(as.integer(input$heatType))
    if (!is.na(current_heat) && current_heat > p$K) {
      shiny::updateSelectInput(session, "heatType", selected = "0")
    }
    csv_msg("")
  }

  lapply(seq_along(presets), function(idx) {
    local({
      i <- idx
      shiny::observeEvent(input[[sprintf("preset%d", i)]], apply_preset(i))
    })
  })

  shiny::observeEvent(input$labelMode, {
    if (identical(input$labelMode, "independent")) {
      if (!identical(input$totalMode, "poisson")) {
        shiny::updateSelectInput(session, "totalMode", selected = "poisson")
      }
      if (!identical(input$countMode, "pct")) {
        shiny::updateSelectInput(session, "countMode", selected = "pct")
      }
    }
  })

  for (i in 2:5) {
    for (j in 1:(i - 1)) {
      local({
        ii <- i
        jj <- j
        output[[sprintf("shift_mirror_%d_%d", ii, jj)]] <- shiny::renderText({
          v <- input[[sprintf("shift_%d_%d", jj, ii)]]
          if (is.null(v) || length(v) == 0 || is.na(v)) "-1" else format(v)
        })
      })
    }
  }

  params_raw <- shiny::reactive(multitype_app_prepare_params(input))
  sim_params <- shiny::debounce(params_raw, 350)

  statistic <- shiny::reactive({
    multitype_app_choice(input, "statistic", "L", c("L", "K", "G"))
  })
  reference <- shiny::reactive({
    multitype_app_choice(input, "reference", "theoretical", c("theoretical", "exact"))
  })

  sim_raw <- shiny::reactive({
    p <- sim_params()
    if (!isTRUE(p$valid)) return(list(ok = FALSE, msg = p$msg, params = p))
    tryCatch(
      multitype_app_simulate_raw(p),
      error = function(e) list(ok = FALSE, msg = conditionMessage(e), params = p)
    )
  })

  sim_result <- shiny::reactive({
    raw <- sim_raw()
    if (!isTRUE(raw$ok)) return(raw)
    tryCatch({
      curves <- multitype_app_compute_curves(raw, statistic(), reference())
      if (!isTRUE(curves$ok)) return(curves)
      c(raw, curves)
    }, error = function(e) {
      c(raw, list(ok = FALSE, msg = conditionMessage(e)))
    })
  })

  output$bgInfo <- shiny::renderUI({
    p <- sim_params()
    if (!isTRUE(p$valid)) return(NULL)
    total_text <- if (p$total_mode == "fixed") "fixed" else "expected"
    shiny::HTML(sprintf(
      "Area = %.2f &nbsp;|&nbsp; lambda = %.2f cells/unit<sup>2</sup> &nbsp;|&nbsp; N is %s &nbsp;|&nbsp; Background target = %.1f%% &nbsp;|&nbsp; %s",
      p$area, p$lambda, total_text, p$background * 100,
      if (p$label_mode == "independent") "independent Cox" else "exclusive labels"
    ))
  })
  output$simMsg <- shiny::renderUI({
    res <- sim_result()
    if (isTRUE(res$ok)) return(NULL)
    shiny::tags$span(class = "badge warn", res$msg)
  })
  output$gridBadge <- shiny::renderUI({
    p <- sim_params()
    if (!isTRUE(p$valid)) return(NULL)
    if (nzchar(p$grid_warning)) {
      shiny::tags$span(class = "badge warn", p$grid_warning)
    } else {
      shiny::tags$span(class = "badge ok", sprintf(
        "Grid %d%s; smallest phi = %.2f", p$n_grid,
        if (identical(p$n_grid_requested, "auto")) " (auto)" else "", min(p$phi)
      ))
    }
  })

  output$pattern <- shiny::renderPlot(bg = "transparent", {
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    p <- res$params
    sim <- res$sims[[1]]
    colors <- multitype_app_colors()
    cell_names <- res$cell_names
    cols <- stats::setNames(colors[seq_len(p$K) + 1], cell_names)
    pgt <- ggplot2::ggplot()
    heat <- suppressWarnings(as.integer(input$heatType))
    if (!is.na(heat) && heat >= 1 && heat <= p$K) {
      grid <- sim$prob_grids[[heat]]
      if (!is.null(grid)) {
        gx <- sim$x_grid
        gy <- sim$y_grid
        hdf <- data.frame(x = rep(gx, times = length(gy)), y = rep(gy, each = length(gx)), prob = as.vector(grid))
        if (p$shape == "circle") {
          hdf$prob[!spatstat.geom::inside.owin(hdf$x, hdf$y, res$win)] <- NA_real_
        }
        pgt <- pgt + ggplot2::geom_raster(data = hdf, ggplot2::aes(x = x, y = y, fill = prob), alpha = 0.42) +
          ggplot2::scale_fill_gradient(low = "#0b1220", high = "#38bdf8", guide = "none")
      }
    }
    if (isTRUE(input$showBg)) {
      bg <- sim$df[sim$df$cell_type == "Background", , drop = FALSE]
      if (nrow(bg) > 0) {
        pgt <- pgt + ggplot2::geom_point(data = bg, ggplot2::aes(x = x, y = y), colour = "#94a3b8", alpha = 0.35, size = 0.4)
      }
    }
    fg <- sim$df[sim$df$cell_type != "Background", , drop = FALSE]
    pgt <- pgt + ggplot2::geom_point(data = fg, ggplot2::aes(x = x, y = y, colour = cell_type), size = 1.1) +
      ggplot2::scale_colour_manual(values = cols,
                                   labels = stats::setNames(paste0("T", seq_len(p$K)), cell_names), drop = TRUE) +
      ggplot2::coord_equal(xlim = c(0, p$W), ylim = c(0, p$W))
    if (p$shape == "circle") {
      theta <- seq(0, 2 * pi, length.out = 200)
      pgt <- pgt + ggplot2::annotate(
        "path", x = p$W / 2 + (p$W / 2) * cos(theta),
        y = p$W / 2 + (p$W / 2) * sin(theta),
        colour = "#64748b", linewidth = 0.4
      )
    }
    pgt <- pgt +
      multitype_app_theme() +
      ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "none")
    pgt
  })

  output$patMeta <- shiny::renderText({
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    sim <- res$sims[[1]]
    n_bg <- sum(sim$df$cell_type == "Background")
    cap_txt <- if (sim$cap_fraction > 0) sprintf(" | Capped: %.1f%%", sim$cap_fraction * 100) else ""
    sprintf("Realized N = %d | Background = %d%s", sim$n_points, n_bg, cap_txt)
  })
  output$timeMeta <- shiny::renderText({
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    sprintf("Computed in %.0f ms", res$elapsed_ms + res$stat_elapsed_ms)
  })
  real_curves <- shiny::reactive({
    rd <- real_data()
    if (is.null(rd)) return(NULL)
    raw <- sim_raw()
    r_max_real <- if (isTRUE(raw$ok)) min(raw$r_max, rd$r_max) else rd$r_max
    tryCatch({
      st <- CalculateSpatialStats(
        rd$pp, stats = statistic(), cell_names = rd$cell_names,
        r_max = r_max_real, n_r = 26, correction_G = "none",
        reference = reference()
      )
      st$display_pair <- mapply(multitype_app_display_pair, st$type_i, st$type_j, st$kind)
      st$contrast <- st$value - st$csr
      st
    }, error = function(e) NULL)
  })
  output$LMeta <- shiny::renderText({
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    n <- res$params$nRep
    stat_label <- switch(res$statistic, L = "L(r)-r", K = "K(r)", G = "G(r)")
    ref_label <- switch(res$reference,
      theoretical = "theoretical CSR",
      exact = if (res$statistic == "G") "exact permutation-free (raw G)" else "exact permutation-free"
    )
    txt <- sprintf("%s | %s | %d replicate%s | r in [0, %.2f]",
                   stat_label, ref_label, n, if (n > 1) "s" else "", res$r_max)
    real <- real_curves()
    rd <- real_data()
    if (isTRUE(input$showReal) && !is.null(real) && !is.null(rd)) {
      txt <- paste0(txt, sprintf(" | real: %s (n=%d)", rd$source, rd$n))
    }
    txt
  })

  output$abundTable <- shiny::renderTable({
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    sim <- res$sims[[1]]
    p <- res$params
    counts <- as.integer(table(factor(sim$df$cell_type, levels = c("Background", res$cell_names))))
    target_props <- c(p$background, p$abund)
    target_count <- target_props * p$N
    target_pct <- target_props * 100
    realized <- counts / sum(counts) * 100
    data.frame(
      Class = c("Background", paste("Type", seq_len(p$K))),
      Count = counts,
      Target = if (p$count_mode == "count") sprintf("%.0f", target_count) else sprintf("%.1f", target_count),
      `Target %` = sprintf("%.2f%%", target_pct),
      `Realized %` = sprintf("%.2f%%", realized),
      check.names = FALSE
    )
  }, striped = FALSE, bordered = FALSE, hover = FALSE, spacing = "xs")

  output$effShiftTable <- shiny::renderTable({
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    K <- res$params$K
    eff <- res$cor_info$effective_shift
    mat <- matrix("", K, K)
    for (i in seq_len(K)) {
      for (j in seq_len(K)) {
        val <- eff[i, j]
        mat[i, j] <- if (i == j) "0" else if (val < 0) "-1 (ind)" else sprintf("%.2f", val)
      }
    }
    df <- as.data.frame(mat, stringsAsFactors = FALSE)
    names(df) <- paste0("T", seq_len(K))
    rownames(df) <- paste0("T", seq_len(K))
    df
  }, rownames = TRUE, striped = FALSE, bordered = FALSE, hover = FALSE, spacing = "xs")

  output$psdBadge <- shiny::renderUI({
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    ci <- res$cor_info
    if (isTRUE(ci$was_projected)) {
      shiny::tags$span(class = "badge warn", sprintf("Projected to nearest PSD correlation (max delta rho = %.2f)", ci$max_cor_deviation))
    } else {
      shiny::tags$span(class = "badge ok", "Shift matrix is valid PSD")
    }
  })

  output$Lgrid <- shiny::renderPlot(bg = "transparent", {
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    show_theory <- isTRUE(input$showTheory)
    real <- real_curves()
    show_real <- isTRUE(input$showReal) && !is.null(real)
    curves <- res$curves
    keys <- curves[!duplicated(curves$pair_display),
                   c("pair_display", "type_i", "type_j", "kind")]
    plots <- lapply(seq_len(nrow(keys)), function(idx) {
      key <- keys[idx, , drop = FALSE]
      d <- curves[curves$pair_display == key$pair_display, , drop = FALSE]
      peak <- d$mean[which.max(abs(d$mean))]
      col <- if (key$kind == "Univariate") "#38bdf8" else "#fb7185"
      p <- ggplot2::ggplot(d, ggplot2::aes(x = r)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#64748b", linewidth = 0.3) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = mean - sd, ymax = mean + sd), fill = col, alpha = 0.18)
      if (show_theory && any(is.finite(d$theory))) {
        p <- p + ggplot2::geom_line(ggplot2::aes(y = theory), colour = "#f8fafc", linetype = "dotted", linewidth = 0.5)
      }
      p <- p + ggplot2::geom_line(ggplot2::aes(y = mean), colour = col, linewidth = 0.9)
      if (show_real) {
        dr <- real[real$type_i == key$type_i & real$type_j == key$type_j &
                     real$kind == key$kind, , drop = FALSE]
        if (nrow(dr) > 0) {
          p <- p + ggplot2::geom_line(data = dr, ggplot2::aes(x = r, y = contrast),
                                      colour = "#fbbf24", linewidth = 0.8)
        }
      }
      p + ggplot2::labs(title = key$pair_display, subtitle = sprintf("peak: %+.3f", peak)) +
        multitype_app_theme()
    })
    if (length(plots) == 1) {
      plots[[1]]
    } else {
      ggpubr::ggarrange(plotlist = plots, ncol = 3, nrow = ceiling(length(plots) / 3))
    }
  })

  output$downloadCsv <- shiny::downloadHandler(
    filename = function() paste0("simulated_K", input$K, "_seed", input$seed, ".csv"),
    content = function(file) {
      res <- sim_result()
      shiny::req(isTRUE(res$ok))
      sim <- res$sims[[1]]
      p <- res$params
      df <- data.frame(x = sim$df$x, y = sim$df$y, cell_type = sim$df$cell_type, check.names = FALSE)
      for (k in seq_len(p$K)) {
        df[[paste0("Type_", k)]] <- as.integer(sim$df$cell_type == paste0("Type_", k))
      }
      utils::write.csv(df, file, row.names = FALSE, quote = FALSE)
    }
  )

  shiny::observeEvent(input$newSeed, {
    shiny::updateNumericInput(session, "seed", value = sample.int(90000, 1))
  })

  shiny::observeEvent(input$csvFile, {
    shiny::req(input$csvFile)
    real_data(NULL)
    tryCatch({
      dat <- utils::read.csv(input$csvFile$datapath, check.names = FALSE, stringsAsFactors = FALSE)
      imp <- multitype_app_import_data(dat, input$csvFile$name)
      real_data(imp)
      if (nzchar(imp$warning)) {
        shiny::showNotification(imp$warning, type = "warning")
      }
      K <- imp$K
      est <- imp$est
      abund_pct <- imp$abund_pct
      shift_est <- est$shift_mat
      shiny::updateNumericInput(session, "K", value = K)
      shiny::updateNumericInput(session, "W", value = imp$W)
      shiny::updateNumericInput(session, "N", value = imp$n)
      shiny::updateNumericInput(session, "rMax", value = imp$r_max)
      shiny::updateSelectInput(session, "shape", selected = "square")
      shiny::updateSelectInput(session, "totalMode", selected = "poisson")
      shiny::updateSelectInput(session, "labelMode", selected = imp$label_mode)
      shiny::updateSelectInput(session, "countMode", selected = "pct")
      shiny::updateNumericInput(session, "minDist", value = 0)
      shiny::updateSelectInput(session, "nGrid", selected = "auto")
      shiny::updateSelectInput(session, "heatType", selected = "0")
      shiny::updateCheckboxInput(session, "showReal", value = TRUE)
      for (k in seq_len(K)) {
        shiny::updateNumericInput(session, paste0("abund_", k), value = round(abund_pct[k], 2))
        shiny::updateNumericInput(session, paste0("count_", k),
                                  value = round(imp$n * abund_pct[k] / 100))
        shiny::updateNumericInput(session, paste0("sigma_", k), value = est$univar_strength[k])
        shiny::updateNumericInput(session, paste0("phi_", k), value = est$cluster_scale[k])
      }
      for (i in 1:4) {
        for (j in (i + 1):5) {
          shiny::updateNumericInput(session, sprintf("shift_%d_%d", i, j), value = -1)
        }
      }
      if (K > 1) {
        for (i in 1:(K - 1)) {
          for (j in (i + 1):K) {
            shiny::updateNumericInput(session, sprintf("shift_%d_%d", i, j), value = shift_est[i, j])
          }
        }
      }
      csv_msg(sprintf(
        "Extracted %d types (%s) from %d cells; using %s labelling with N as an expected total.",
        K, paste(imp$foreground, collapse = ", "), imp$n,
        if (imp$label_mode == "independent") "independent-Cox" else "exclusive"
      ))
    }, error = function(e) {
      csv_msg(paste("Error:", conditionMessage(e)))
    })
  })
  output$csvMsg <- shiny::renderText(csv_msg())
}

#' Launch the cell-type Shiny explorer
#'
#' Builds an interactive Shiny explorer for the cell-type M-LGCP engine. The app
#' supports one to five cell types, square or circular windows, Poisson
#' intensity or exact-total sampling, exclusive or independent-Cox labelling,
#' exact foreground counts, hard-core thinning, and automatic latent-grid
#' resolution. Pattern and probability-grid previews, abundance and
#' effective-shift tables, pairwise shift controls, presets, CSV export, and
#' uploaded \code{x, y, cell_type} data with estimated parameters and empirical
#' overlays are included. The plotted statistic can be Besag's L(r)-r, Ripley's
#' K(r), or nearest-neighbour G(r), with either a theoretical CSR reference or an
#' exact permutation-free reference. Exact K/L use the all-cell K reference;
#' exact G uses the closed-form raw-G/Gcross permutation mean. Uploaded columns
#' of background (if present) are retained, and fully classified data switch to
#' independent-Cox labelling. The app uses a square bounding-box window for
#' uploaded data and is intended for exploration, not as a substitute for a
#' formal spatial model fit.
#'
#' \code{MultitypeApp()} and \code{RunMultitypeApp()} are retained as
#' compatibility aliases.
#'
#' @return A \code{shiny.appobj}.
#' @export
#' @examples
#' app <- CellTypeApp()
#' class(app)
CellTypeApp <- function() {
  shiny::shinyApp(
    ui = multitype_app_ui(multitype_app_presets()),
    server = multitype_app_server
  )
}

#' @rdname CellTypeApp
#' @export
MultitypeApp <- function() CellTypeApp()

#' Run the cell-type Shiny explorer
#'
#' @param launch.browser Whether to open the application in a web browser.
#' @param ... Further arguments passed to \code{\link[shiny]{runApp}}.
#'
#' @return Invisibly, the value returned by \code{shiny::runApp}.
#' @export
RunCellTypeApp <- function(launch.browser = TRUE, ...) {
  invisible(shiny::runApp(CellTypeApp(), launch.browser = launch.browser, ...))
}

#' @rdname RunCellTypeApp
#' @export
RunMultitypeApp <- function(launch.browser = TRUE, ...) {
  RunCellTypeApp(launch.browser = launch.browser, ...)
}
