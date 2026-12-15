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

multitype_app_simulate <- function(params) {
  K <- params$K
  cell_names <- paste0("Type_", seq_len(K))
  win <- spatstat.geom::owin(c(0, params$W), c(0, params$W))
  lambda <- params$N / (params$W^2)
  t0 <- proc.time()[["elapsed"]]
  sims <- lapply(seq_len(params$nRep), function(rep) {
    simulate_multitype_cells(
      win = win, lambda = lambda, abundances = params$abund,
      univar_strength = params$sigma, cluster_scale = params$phi,
      shift_mat = params$shift, cell_names = cell_names,
      n_grid = 64, seed = params$seed + (rep - 1) * 1009,
      store_grids = (rep == 1), use_cpp = TRUE
    )
  })
  r_max <- min(params$rMax, params$W * 0.25)
  L_list <- lapply(sims, function(s) {
    compute_all_L(s$ppp, cell_names, r_max = r_max, n_r = 26)
  })
  L_all <- do.call(rbind, lapply(seq_along(L_list), function(i) {
    d <- L_list[[i]]
    d$rep <- i
    d
  }))
  agg <- stats::aggregate(L_minus_r ~ pair + type_i + type_j + kind + r,
                          data = L_all, FUN = function(x) c(mean = mean(x), sd = stats::sd(x)))
  agg <- do.call(data.frame, agg)
  names(agg) <- c("pair", "type_i", "type_j", "kind", "r", "mean", "sd")
  agg$sd[is.na(agg$sd)] <- 0
  agg$pair_display <- mapply(multitype_app_display_pair, agg$type_i, agg$type_j, agg$kind)
  agg <- agg[order(match(agg$type_i, cell_names), match(agg$type_j, cell_names), agg$r), , drop = FALSE]
  cor_info <- sims[[1]]$cor_info
  R <- cor_info$R
  agg$theory <- 0
  for (row in seq_len(nrow(agg))) {
    ii <- match(agg$type_i[row], cell_names)
    jj <- match(agg$type_j[row], cell_names)
    agg$theory[row] <- theoretical_L_minus_r(
      agg$r[row], params$sigma[ii], params$sigma[jj],
      params$phi[ii], params$phi[jj], R[ii, jj]
    )
  }
  elapsed_ms <- (proc.time()[["elapsed"]] - t0) * 1000
  list(ok = TRUE, sims = sims, L = agg, cor_info = cor_info,
       elapsed_ms = elapsed_ms, cell_names = cell_names, params = params,
       r_max = r_max, r_vals = sort(unique(agg$r)))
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
        shiny::numericInput(sprintf("abund_%d", k), label = NULL, value = abund_default[k], min = 0.1, max = 90, step = 0.5, width = "100%"),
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
      shiny::tags$h1("scSpatialSIM Multi-Type Spatial Point Pattern Simulator & L(r) - r"),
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
          shiny::numericInput("N", "Total Cells N", boot$N, min = 300, max = 10000, step = 250)
        ),
        shiny::div(class = "grid-3", style = "margin-top:6px;",
          shiny::numericInput("nRep", "MC Replicates", 3, min = 1, max = 15, step = 1),
          shiny::numericInput("rMax", "Max Radius r", 2.0, min = 0.5, max = 20, step = 0.2),
          shiny::numericInput("seed", "Seed", 42, min = 1, max = 99999, step = 1)
        ),
        shiny::div(class = "chk-row",
          shiny::checkboxInput("showBg", "Show Background", value = TRUE),
          shiny::checkboxInput("showTheory", "M-LGCP Theory", value = TRUE),
          shiny::checkboxInput("showReal", "Real data overlay", value = TRUE),
          shiny::selectInput("heatType", "Heatmap", choices = c("None" = 0, "p(Type 1)" = 1, "p(Type 2)" = 2, "p(Type 3)" = 3, "p(Type 4)" = 4, "p(Type 5)" = 5), selected = 0, width = "150px")
        ),
        shiny::htmlOutput("bgInfo"),
        shiny::div(class = "sec-title", "Per-Cell-Type Parameters"),
        shiny::div(class = "ctrl-head", shiny::tags$div("Type"), shiny::tags$div("Abund %"), shiny::tags$div("Strength (sigma)"), shiny::tags$div("Scale (phi)")),
        lapply(1:5, type_row),
        shiny::div(class = "hint",
          shiny::HTML("<b>sigma</b> controls clustering strength (hot/cold contrast) and is not a probability; <b>phi</b> controls cluster scale/size in window units. Neither sets the number of clusters; if sigma = 0, phi has no visible effect.")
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
          shiny::tags$h2("Univariate & Bivariate Besag's L(r) - r", shiny::tags$span(class = "sub", shiny::textOutput("LMeta", inline = TRUE))),
          shiny::plotOutput("Lgrid", height = "880px"),
          shiny::div(class = "hint",
            shiny::HTML("Uploaded real data (amber line) are shown using the same translation-corrected Besag's L(r) - r estimand as the simulation, with theoretical CSR = 0. This is not the same as spatialTIME's exact-CSR-centred K statistic or a permutation-free G statistic; those use different centring/reference definitions.")
          )
        )
      )
    )
  )
}

multitype_app_server <- function(input, output, session) {
  presets <- multitype_app_presets()
  csv_msg <- shiny::reactiveVal("")
  real_curves <- shiny::reactiveVal(NULL)

  apply_preset <- function(idx) {
    p <- presets[[idx]]
    shiny::updateNumericInput(session, "K", value = p$K)
    shiny::updateNumericInput(session, "N", value = p$N)
    shiny::updateNumericInput(session, "W", value = p$W)
    for (k in seq_len(p$K)) {
      shiny::updateNumericInput(session, paste0("abund_", k), value = p$abund[k])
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

  grab <- function(id, default = NA_real_) {
    v <- input[[id]]
    if (is.null(v) || length(v) == 0 || is.na(v)) return(default)
    suppressWarnings(as.numeric(v))
  }

  params_raw <- shiny::reactive({
    K <- round(grab("K", 3))
    if (!is.finite(K)) K <- 3
    K <- max(1, min(5, K))
    W <- grab("W", 10)
    N <- grab("N", 3500)
    nRep <- grab("nRep", 3)
    rMax <- grab("rMax", 2)
    seed <- grab("seed", 42)
    if (!is.finite(W)) W <- 10
    W <- max(2, W)
    if (!is.finite(N)) N <- 3500
    N <- max(200, min(10000, round(N)))
    if (!is.finite(nRep)) nRep <- 3
    nRep <- max(1, min(15, round(nRep)))
    if (!is.finite(rMax)) rMax <- 2
    rMax <- max(0.2, rMax)
    if (!is.finite(seed)) seed <- 42
    seed <- round(seed)
    abund_pct <- vapply(seq_len(K), function(k) grab(paste0("abund_", k)), numeric(1))
    sigma <- vapply(seq_len(K), function(k) grab(paste0("sigma_", k)), numeric(1))
    phi <- vapply(seq_len(K), function(k) grab(paste0("phi_", k)), numeric(1))
    shift <- matrix(-1, K, K)
    diag(shift) <- 0
    if (K > 1) {
      for (i in 1:(K - 1)) {
        for (j in (i + 1):K) {
          v <- grab(sprintf("shift_%d_%d", i, j))
          shift[i, j] <- shift[j, i] <- v
        }
      }
    }
    valid <- TRUE
    msg <- ""
    if (any(!is.finite(abund_pct)) || any(abund_pct <= 0)) {
      valid <- FALSE
      msg <- "Abundances must be positive numbers (percent)."
    }
    if (valid && sum(abund_pct) >= 99) {
      valid <- FALSE
      msg <- sprintf("Foreground sum is %.1f%% (>= 99%%). Lower abundances!", sum(abund_pct))
    }
    if (valid && (any(!is.finite(sigma)) || any(sigma < 0))) {
      valid <- FALSE
      msg <- "Univariate sigma must be finite and >= 0."
    }
    if (valid && (any(!is.finite(phi)) || any(phi <= 0))) {
      valid <- FALSE
      msg <- "Cluster scale phi must be finite and > 0."
    }
    if (valid && (any(!is.finite(shift)) || any(shift < -1 | shift > 1))) {
      valid <- FALSE
      msg <- "Shift values must be between -1 and 1."
    }
    list(K = K, W = W, N = N, nRep = nRep, rMax = rMax, seed = seed,
         abund = abund_pct / 100, sigma = sigma, phi = phi, shift = shift,
         valid = valid, msg = msg)
  })
  sim_params <- shiny::debounce(params_raw, 350)

  sim_result <- shiny::reactive({
    p <- sim_params()
    if (!isTRUE(p$valid)) return(list(ok = FALSE, msg = p$msg, params = p))
    tryCatch(
      multitype_app_simulate(p),
      error = function(e) list(ok = FALSE, msg = conditionMessage(e), params = p)
    )
  })

  output$bgInfo <- shiny::renderUI({
    p <- sim_params()
    if (!isTRUE(p$valid)) return(shiny::tags$span(class = "badge warn", p$msg))
    bg_pct <- (1 - sum(p$abund)) * 100
    shiny::HTML(sprintf("Background: %.1f%% &nbsp;|&nbsp; Expected lambda = %.1f cells / unit<sup>2</sup>", bg_pct, p$N / (p$W^2)))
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
      ggplot2::coord_equal(xlim = c(0, p$W), ylim = c(0, p$W)) +
      multitype_app_theme() +
      ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "none")
    pgt
  })

  output$patMeta <- shiny::renderText({
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    sim <- res$sims[[1]]
    sprintf("N = %d | Capped: %.1f%%", sim$n_points, sim$cap_fraction * 100)
  })
  output$timeMeta <- shiny::renderText({
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    sprintf("Computed in %.0f ms", res$elapsed_ms)
  })
  output$LMeta <- shiny::renderText({
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    n <- res$params$nRep
    txt <- sprintf("%d replicate%s | r in [0, %.2f]", n, if (n > 1) "s" else "", res$r_max)
    real <- real_curves()
    if (isTRUE(input$showReal) && !is.null(real)) {
      txt <- paste0(txt, sprintf(" | real: %s (n=%d)", real$source, real$n))
    }
    txt
  })

  output$abundTable <- shiny::renderTable({
    res <- sim_result()
    shiny::req(isTRUE(res$ok))
    sim <- res$sims[[1]]
    p <- res$params
    counts <- as.integer(table(factor(sim$df$cell_type, levels = c("Background", res$cell_names))))
    target <- c((1 - sum(p$abund)) * 100, p$abund * 100)
    realized <- counts / sum(counts) * 100
    data.frame(
      Class = c("Background", paste("Type", seq_len(p$K))),
      Count = counts,
      `Target %` = sprintf("%.1f%%", target),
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
    L <- res$L
    keys <- L[!duplicated(L$pair_display), c("pair_display", "type_i", "type_j", "kind")]
    plots <- lapply(seq_len(nrow(keys)), function(idx) {
      key <- keys[idx, , drop = FALSE]
      d <- L[L$pair_display == key$pair_display, , drop = FALSE]
      peak <- d$mean[which.max(abs(d$mean))]
      col <- if (key$kind == "Univariate") "#38bdf8" else "#fb7185"
      p <- ggplot2::ggplot(d, ggplot2::aes(x = r)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#64748b", linewidth = 0.3) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = mean - sd, ymax = mean + sd), fill = col, alpha = 0.18)
      if (show_theory) {
        p <- p + ggplot2::geom_line(ggplot2::aes(y = theory), colour = "#f8fafc", linetype = "dotted", linewidth = 0.5)
      }
      p <- p + ggplot2::geom_line(ggplot2::aes(y = mean), colour = col, linewidth = 0.9)
      if (show_real) {
        dr <- real$L[real$L$type_i == key$type_i & real$L$type_j == key$type_j &
                       real$L$kind == key$kind, , drop = FALSE]
        if (nrow(dr) > 0) {
          p <- p + ggplot2::geom_line(data = dr, ggplot2::aes(x = r, y = L_minus_r),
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
    real_curves(NULL)
    tryCatch({
      dat <- utils::read.csv(input$csvFile$datapath, check.names = FALSE, stringsAsFactors = FALSE)
      if (!all(c("x", "y", "cell_type") %in% names(dat))) {
        stop("CSV needs columns x, y, cell_type.")
      }
      dat <- dat[is.finite(dat$x) & is.finite(dat$y), , drop = FALSE]
      if (nrow(dat) < 10) stop("Not enough rows with finite coordinates.")
      fg_all <- unique(as.character(dat$cell_type))
      fg <- setdiff(fg_all, "Background")
      if (length(fg) < 1) stop("No foreground cell types found.")
      if (length(fg) > 5) {
        fg <- fg[seq_len(5)]
        shiny::showNotification("Only the first 5 foreground cell types were used.", type = "warning")
      }
      x <- dat$x - min(dat$x)
      y <- dat$y - min(dat$y)
      W <- max(max(x), max(y))
      if (!is.finite(W) || W <= 0) W <- 10
      W <- ceiling(W * 10) / 10
      dat2 <- data.frame(x = x, y = y, cell_type = as.character(dat$cell_type), stringsAsFactors = FALSE)
      win <- spatstat.geom::owin(c(0, W), c(0, W))
      est <- EstimateSimulationParameters(
        dat2, foreground_types = fg, win = win, stat = "L",
        r_max = W * 0.2, n_r = 22
      )
      K <- length(fg)
      abund_pct <- vapply(fg, function(t) mean(dat2$cell_type == t) * 100, numeric(1))
      shift_est <- est$shift_mat
      r_max_real <- min(round(W * 0.2, 2), W * 0.25)
      pp_real <- spatstat.geom::ppp(dat2$x, dat2$y, window = win,
                                    marks = factor(dat2$cell_type))
      real_L <- compute_all_L(pp_real, fg, r_max = r_max_real, n_r = 26)
      real_L$type_i <- paste0("Type_", match(real_L$type_i, fg))
      real_L$type_j <- paste0("Type_", match(real_L$type_j, fg))
      real_L$pair <- mapply(multitype_app_display_pair, real_L$type_i, real_L$type_j, real_L$kind)
      real_curves(list(L = real_L, source = input$csvFile$name, n = nrow(dat2),
                       W = W, r_max = r_max_real))
      shiny::updateNumericInput(session, "K", value = K)
      shiny::updateNumericInput(session, "W", value = W)
      shiny::updateNumericInput(session, "N", value = nrow(dat2))
      shiny::updateNumericInput(session, "rMax", value = round(W * 0.2, 2))
      shiny::updateSelectInput(session, "heatType", selected = "0")
      for (k in seq_len(K)) {
        shiny::updateNumericInput(session, paste0("abund_", k), value = round(abund_pct[k], 2))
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
      csv_msg(sprintf("Extracted %d types (%s) from %d cells and loaded into simulator.",
                      K, paste(fg, collapse = ", "), nrow(dat2)))
    }, error = function(e) {
      csv_msg(paste("Error:", conditionMessage(e)))
    })
  })
  output$csvMsg <- shiny::renderText(csv_msg())
}

#' Launch the multitype Shiny explorer
#'
#' Builds a Shiny application that mirrors the Gemini Neon single-page multitype
#' simulator: domain and sampling controls, per-cell-type abundance, sigma and
#' phi inputs, a symmetric pairwise shift matrix, pattern and probability-grid
#' previews, abundance and effective-shift tables, and a grid of empirical,
#' Monte Carlo, and theoretical L(r) - r curves that update as parameters are
#' changed. Preset scenarios, CSV export, and extraction of parameters from an
#' uploaded \code{x, y, cell_type} CSV are included; uploaded data are also
#' overlaid as empirical curves in amber using the same translation-corrected
#' Besag L(r) - r estimand as the simulation (theoretical CSR = 0, not
#' spatialTIME's exact-CSR-centred K or a permutation-free G statistic).
#'
#' @return A \code{shiny.appobj}.
#' @export
#' @examples
#' app <- MultitypeApp()
#' class(app)
MultitypeApp <- function() {
  shiny::shinyApp(
    ui = multitype_app_ui(multitype_app_presets()),
    server = multitype_app_server
  )
}

#' Run the multitype Shiny explorer
#'
#' @param launch.browser Whether to open the application in a web browser.
#' @param ... Further arguments passed to \code{\link[shiny]{runApp}}.
#'
#' @return Invisibly, the value returned by \code{shiny::runApp}.
#' @export
RunMultitypeApp <- function(launch.browser = TRUE, ...) {
  invisible(shiny::runApp(MultitypeApp(), launch.browser = launch.browser, ...))
}
