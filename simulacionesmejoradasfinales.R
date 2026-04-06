# ============================================================
#  Monte Carlo comparison of three stochastic logistic models
#  RS  = Roberts-Saha
#  HU  = Ding-Xu-Hu (with treatment, one noise term)
#  ZFC = Proposed model (two non-collinear noises)
#
#  Objective:
#   Simulate the 4 regimes:
#      (i)  all three models in extinction
#      (ii) only RS in persistence
#      (iii) RS and HU in persistence, ZFC in extinction
#      (iv) all three models in persistence
#
#  Method:
#   - Euler-Maruyama + Monte Carlo
#   - Trajectories (top row)
#   - Empirical long-run distribution vs numerical stationary density
#     when the model is persistent (bottom row)
#
#  Note:
#   - For ZFC we simulate the reduced SDE equivalent in law:
#       dZ_t = f(Z_t) dt + G(Z_t) dW_t
#   - To avoid artificial numerical absorption at 0 and 1,
#     the process is projected onto [eps, 1-eps].
# ============================================================

# ---------------------------
# Packages
# ---------------------------
packages <- c("ggplot2", "patchwork", "dplyr", "knitr", "scales")
for (p in packages) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)

library(ggplot2)
library(patchwork)
library(dplyr)
library(knitr)
library(scales)

set.seed(2026)

# ---------------------------
# Palette and theme
# ---------------------------
okabe_ito_palette <- c(
  black     = "#000000",
  orange    = "#E69F00",
  skyblue   = "#56B4E9",
  blue      = "#0072B2",
  vermilion = "#D55E00",
  green     = "#009E73",
  yellow    = "#F0E442",
  purple    = "#CC79A7",
  grey      = "#999999"
)

model_colors <- c(
  RS  = okabe_ito_palette["orange"],
  HU  = okabe_ito_palette["blue"],
  ZFC = okabe_ito_palette["vermilion"]
)

# Short panel names to avoid clipping
model_names <- c(
  RS  = "RS",
  HU  = "HU",
  ZFC = "ZFC"
)

R0_labels <- c(
  RS  = "R0^RS",
  HU  = "R0^HU",
  ZFC = "R0^ZFC"
)

theme_q1 <- function(){
  theme_minimal(base_size = 13) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title       = element_text(face = "bold"),
      plot.subtitle    = element_text(size = 10),
      strip.text       = element_text(face = "bold"),
      legend.position  = "top",
      axis.title.x     = element_text(margin = margin(t = 6)),
      axis.title.y     = element_text(margin = margin(r = 6))
    )
}

# ---------------------------
# Common parameters
# ---------------------------
common_params <- list(
  p     = 0.20,
  B     = 0.50,
  C     = 1.00,
  alpha = 0.00,
  gamma = 0.20,
  rho   = 0.50,
  sigma = 0.60
)

# Auxiliary quantities
common_params$D       <- (common_params$rho * common_params$C)^2
common_params$sigma2  <- common_params$sigma^2
common_params$base_ep <- (1 - common_params$p) * common_params$B

# ---------------------------
# Scenarios realizing the 4 regimes
#
# D   = 0.25
# 2g  = 0.40
# s^2 = 0.36
#
# Boundaries:
#   Delta = D                    -> R0_RS  = 1
#   Delta = D + 2gamma           -> R0_HU  = 1
#   Delta = D + 2gamma + sigma^2 -> R0_ZFC = 1
# ---------------------------
scenarios <- list(
  list(
    name      = "Regime I",
    label     = "Extinction in all three models",
    Delta     = 0.15,
    z0        = 0.20,
    T_max     = 80,
    dt        = 0.10,
    condition = "R0^RS < 1, R0^HU < 1, R0^ZFC < 1"
  ),
  list(
    name      = "Regime II",
    label     = "Only RS is persistent",
    Delta     = 0.45,
    z0        = 0.20,
    T_max     = 220,
    dt        = 0.10,
    condition = "R0^RS > 1, R0^HU < 1, R0^ZFC < 1"
  ),
  list(
    name      = "Regime III",
    label     = "RS and HU are persistent; ZFC is extinct",
    Delta     = 0.80,
    z0        = 0.50,
    T_max     = 220,
    dt        = 0.10,
    condition = "R0^RS > 1, R0^HU > 1, R0^ZFC < 1"
  ),
  list(
    name      = "Regime IV",
    label     = "Persistence in all three models",
    Delta     = 1.20,
    z0        = 0.80,
    T_max     = 220,
    dt        = 0.10,
    condition = "R0^RS > 1, R0^HU > 1, R0^ZFC > 1"
  )
)

# Recover beta0 from Delta:
# Delta = 2[(beta0*C - alpha) - (1-p)B]
# beta0 = (Delta/2 + (1-p)B + alpha)/C
complete_scenario <- function(sc, pars){
  sc$beta0 <- (sc$Delta / 2 + (1 - pars$p) * pars$B + pars$alpha) / pars$C
  sc
}

scenarios <- lapply(scenarios, complete_scenario, pars = common_params)

# ---------------------------
# Stochastic reproduction numbers
# ---------------------------
R0_RS <- function(beta0, pars){
  2 * ((beta0 * pars$C - pars$alpha) - (1 - pars$p) * pars$B) /
    ((pars$rho * pars$C)^2)
}

R0_HU <- function(beta0, pars){
  2 * ((beta0 * pars$C - pars$alpha) - (1 - pars$p) * pars$B - pars$gamma) /
    ((pars$rho * pars$C)^2)
}

R0_ZFC <- function(beta0, pars){
  2 * ((beta0 * pars$C - pars$alpha) - (1 - pars$p) * pars$B - pars$gamma) /
    (((pars$rho * pars$C)^2) + pars$sigma^2)
}

R0_model <- function(model, beta0, pars){
  if (model == "RS")  return(R0_RS(beta0, pars))
  if (model == "HU")  return(R0_HU(beta0, pars))
  if (model == "ZFC") return(R0_ZFC(beta0, pars))
  stop("Unknown model.")
}

classify_regime <- function(R0, tol = 1e-8){
  if (R0 > 1 + tol) return("Persistence")
  if (R0 < 1 - tol) return("Extinction")
  return("Threshold")
}

# ---------------------------
# Drift and diffusion
# ---------------------------
drift_model <- function(z, model, pars, beta0){
  a_RS <- (pars$p - 1) * pars$B
  a_HU <- (pars$p - 1) * pars$B - pars$gamma
  b    <- beta0 * pars$C - pars$alpha
  
  if (model == "RS"){
    return(a_RS * z + b * z * (1 - z))
  }
  if (model %in% c("HU", "ZFC")){
    return(a_HU * z + b * z * (1 - z))
  }
  stop("Unknown model.")
}

diffusion_model <- function(z, model, pars){
  kappa <- pars$rho * pars$C
  
  if (model %in% c("RS", "HU")){
    return(kappa * z * (1 - z))
  }
  if (model == "ZFC"){
    return(z * (1 - z) * sqrt(kappa^2 + pars$sigma^2 * (1 - 2 * z)^2))
  }
  stop("Unknown model.")
}

# ---------------------------
# Euler-Maruyama
# ---------------------------
simulate_path_EM <- function(model, z_initial, dt, steps, pars, beta0,
                             eps = 1e-6){
  z <- numeric(steps + 1)
  z[1] <- z_initial
  
  for (t in 1:steps){
    dW <- rnorm(1, mean = 0, sd = sqrt(dt))
    mu <- drift_model(z[t], model, pars, beta0)
    sg <- diffusion_model(z[t], model, pars)
    
    z_next <- z[t] + mu * dt + sg * dW
    
    # Soft projection to avoid artificial absorption
    z[t + 1] <- max(eps, min(1 - eps, z_next))
  }
  z
}

simulate_mc_model <- function(model, pars, beta0, z0, T_max, dt,
                              N_statistics = 220, eps = 1e-6){
  steps <- as.integer(T_max / dt)
  time  <- seq(0, T_max, by = dt)
  
  M <- replicate(
    N_statistics,
    simulate_path_EM(
      model     = model,
      z_initial = z0,
      dt        = dt,
      steps     = steps,
      pars      = pars,
      beta0     = beta0,
      eps       = eps
    )
  )
  
  list(time = time, M = M)
}

# ---------------------------
# Numerical utilities
# ---------------------------
trapz_base <- function(x, y){
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

# Generic numerical stationary density:
# pi(z) \propto [1/G(z)^2] exp{ \int 2f/G^2 }
stationary_density_numeric <- function(model, pars, beta0,
                                       eps = 1e-4,
                                       n_grid = 3000){
  R0 <- R0_model(model, beta0, pars)
  if (!is.finite(R0) || R0 <= 1) return(NULL)
  
  z_grid <- seq(eps, 1 - eps, length.out = n_grid)
  
  f_vals <- drift_model(z_grid, model, pars, beta0)
  G_vals <- diffusion_model(z_grid, model, pars)
  G2     <- pmax(G_vals^2, 1e-14)
  
  q_vals <- 2 * f_vals / G2
  
  cum_int <- c(0, cumsum(diff(z_grid) * (head(q_vals, -1) + tail(q_vals, -1)) / 2))
  cum_int <- cum_int - max(cum_int)
  
  kernel <- exp(cum_int) / G2
  Zconst <- trapz_base(z_grid, kernel)
  
  data.frame(
    z  = z_grid,
    pi = kernel / Zconst
  )
}

# ---------------------------
# Plots
# ---------------------------
plot_trajectories_from_mc <- function(sim_obj, model, pars, beta0,
                                      panel_title,
                                      N_paths_to_show = 60,
                                      show_median = TRUE,
                                      show_IQR = TRUE,
                                      x_break = NULL,
                                      thinning = 10){
  
  time <- sim_obj$time
  M    <- sim_obj$M
  R0   <- R0_model(model, beta0, pars)
  colm <- model_colors[model]
  namm <- model_names[model]
  
  if (is.null(x_break)){
    x_break <- max(10, floor(max(time) / 4))
  }
  
  idx     <- seq(1, length(time), by = thinning)
  time_th <- time[idx]
  
  keep <- sample(seq_len(ncol(M)),
                 size = min(N_paths_to_show, ncol(M)))
  M_viz <- M[idx, keep, drop = FALSE]
  
  df_lines <- data.frame(
    time = rep(time_th, times = ncol(M_viz)),
    z    = as.vector(M_viz),
    path = rep(seq_len(ncol(M_viz)), each = length(time_th))
  )
  
  median_vals <- apply(M[idx, , drop = FALSE], 1, median)
  q25_vals    <- apply(M[idx, , drop = FALSE], 1, quantile, probs = 0.25)
  q75_vals    <- apply(M[idx, , drop = FALSE], 1, quantile, probs = 0.75)
  
  df_stats <- data.frame(
    time = time_th,
    med  = median_vals,
    q25  = q25_vals,
    q75  = q75_vals
  )
  
  ggplot() +
    { if (show_IQR)
      geom_ribbon(
        data = df_stats,
        aes(x = time, ymin = q25, ymax = q75),
        fill = "grey85"
      ) } +
    geom_line(
      data = df_lines,
      aes(x = time, y = z, group = path),
      color = okabe_ito_palette["grey"],
      alpha = 0.30,
      linewidth = 0.30
    ) +
    { if (show_median)
      geom_line(
        data = df_stats,
        aes(x = time, y = med),
        color = colm,
        linewidth = 1.05
      ) } +
    scale_x_continuous(
      limits = c(0, max(time)),
      breaks = seq(0, max(time), by = x_break),
      labels = scales::label_number(accuracy = 1)
    ) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2)) +
    labs(
      x = "Time",
      y = "z(t)",
      title = paste0(namm, ": trajectories"),
      subtitle = paste0(R0_labels[model], " = ", sprintf("%.3f", R0))
    ) +
    theme_q1() +
    theme(
      axis.text.x   = element_text(size = 9),
      plot.title    = element_text(hjust = 0, size = 10, face = "bold",
                                   margin = margin(b = 2)),
      plot.subtitle = element_text(size = 8.5, margin = margin(b = 4)),
      plot.margin   = margin(8, 10, 8, 10)
    )
}

plot_hist_or_pi <- function(sim_obj, model, pars, beta0,
                            panel_title,
                            tail_fraction = 0.5,
                            tail_skip = 20){
  
  M    <- sim_obj$M
  R0   <- R0_model(model, beta0, pars)
  colm <- model_colors[model]
  namm <- model_names[model]
  
  i0  <- max(2, floor(nrow(M) * (1 - tail_fraction)))
  idx <- unique(c(i0, seq(i0, nrow(M), by = tail_skip)))
  z_tail <- as.numeric(M[idx, , drop = FALSE])
  
  p_base <- ggplot(data.frame(z = z_tail), aes(x = z)) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = 60,
      fill  = okabe_ito_palette["yellow"],
      color = "white"
    ) +
    coord_cartesian(xlim = c(0, 1)) +
    labs(
      x = "z",
      y = "Density",
      title = paste0(namm, ": long-run distribution"),
      subtitle = paste0(R0_labels[model], " = ", sprintf("%.3f", R0))
    ) +
    theme_q1() +
    theme(
      plot.title    = element_text(hjust = 0, size = 10, face = "bold",
                                   margin = margin(b = 2)),
      plot.subtitle = element_text(size = 8.5, margin = margin(b = 4)),
      plot.margin   = margin(8, 10, 8, 10)
    )
  
  if (R0 > 1){
    df_pi <- stationary_density_numeric(model, pars, beta0)
    
    mean_emp  <- mean(z_tail)
    mean_theo <- trapz_base(df_pi$z, df_pi$z * df_pi$pi)
    m2_theo   <- trapz_base(df_pi$z, (df_pi$z^2) * df_pi$pi)
    sd_theo   <- sqrt(max(0, m2_theo - mean_theo^2))
    
    return(
      p_base +
        geom_line(
          data = df_pi,
          aes(x = z, y = pi),
          inherit.aes = FALSE,
          color = colm,
          linewidth = 1.05
        ) +
        geom_vline(
          xintercept = mean_theo,
          color = okabe_ito_palette["vermilion"],
          linewidth = 1.00,
          linetype = "solid"
        ) +
        geom_vline(
          xintercept = mean_theo - sd_theo,
          color = okabe_ito_palette["vermilion"],
          linewidth = 0.90,
          linetype = "dotted"
        ) +
        geom_vline(
          xintercept = mean_theo + sd_theo,
          color = okabe_ito_palette["vermilion"],
          linewidth = 0.90,
          linetype = "dotted"
        ) +
        geom_vline(
          xintercept = mean_emp,
          color = okabe_ito_palette["black"],
          linewidth = 0.90,
          linetype = "longdash"
        ) +
        labs(
          subtitle = paste0(
            R0_labels[model], " = ", sprintf("%.3f", R0),
            "\nEmpirical vs stationary"
          )
        )
    )
  }
  
  if (abs(R0 - 1) <= 1e-8){
    return(
      p_base +
        labs(
          subtitle = paste0(
            R0_labels[model], " = ", sprintf("%.3f", R0),
            "\nCritical case"
          )
        )
    )
  }
  
  p_base +
    labs(
      subtitle = paste0(
        R0_labels[model], " = ", sprintf("%.3f", R0),
        "\nExtinction regime"
      )
    )
}

# ---------------------------
# Summary table of scenarios
# ---------------------------
regime_table <- bind_rows(
  lapply(scenarios, function(sc){
    beta0 <- sc$beta0
    R_RS  <- R0_RS(beta0, common_params)
    R_HU  <- R0_HU(beta0, common_params)
    R_ZFC <- R0_ZFC(beta0, common_params)
    
    data.frame(
      Case       = sc$name,
      Label      = sc$label,
      Delta      = sc$Delta,
      beta0      = beta0,
      z0         = sc$z0,
      Tmax       = sc$T_max,
      dt         = sc$dt,
      R0_RS      = R_RS,
      R0_HU      = R_HU,
      R0_ZFC     = R_ZFC,
      Regime_RS  = classify_regime(R_RS),
      Regime_HU  = classify_regime(R_HU),
      Regime_ZFC = classify_regime(R_ZFC),
      Condition  = sc$condition,
      stringsAsFactors = FALSE
    )
  })
)

# Basic algebraic check
stopifnot(all(regime_table$R0_HU < regime_table$R0_RS))

print(regime_table)

# ---------------------------
# Create figure by scenario
# ---------------------------
create_scenario_figure <- function(sc, pars,
                                   N_statistics = 220,
                                   N_paths_to_show = 60,
                                   tail_fraction = 0.5,
                                   tail_skip = 20,
                                   thinning = 10){
  
  beta0 <- sc$beta0
  T_max <- sc$T_max
  dt    <- sc$dt
  z0    <- sc$z0
  
  models <- c("RS", "HU", "ZFC")
  
  sims <- lapply(models, function(mod){
    simulate_mc_model(
      model        = mod,
      pars         = pars,
      beta0        = beta0,
      z0           = z0,
      T_max        = T_max,
      dt           = dt,
      N_statistics = N_statistics
    )
  })
  names(sims) <- models
  
  plots_traj <- lapply(models, function(mod){
    plot_trajectories_from_mc(
      sim_obj         = sims[[mod]],
      model           = mod,
      pars            = pars,
      beta0           = beta0,
      panel_title     = sc$name,
      N_paths_to_show = N_paths_to_show,
      show_median     = TRUE,
      show_IQR        = TRUE,
      x_break         = max(10, floor(T_max / 4)),
      thinning        = thinning
    )
  })
  
  plots_den <- lapply(models, function(mod){
    plot_hist_or_pi(
      sim_obj       = sims[[mod]],
      model         = mod,
      pars          = pars,
      beta0         = beta0,
      panel_title   = sc$name,
      tail_fraction = tail_fraction,
      tail_skip     = tail_skip
    )
  })
  
  title_main <- paste0(sc$name, ": ", sc$label)
  
  subtitle_main <- paste0(
    sc$condition,
    "\nDelta = ", sprintf("%.2f", sc$Delta),
    "   |   beta0 = ", sprintf("%.3f", beta0),
    "   |   z0 = ", sprintf("%.2f", z0)
  )
  
  figure <- (plots_traj[[1]] | plots_traj[[2]] | plots_traj[[3]]) /
    (plots_den[[1]]  | plots_den[[2]]  | plots_den[[3]]) +
    plot_annotation(
      title = title_main,
      subtitle = subtitle_main,
      theme = theme(
        plot.title = element_text(face = "bold", size = 14, margin = margin(b = 4)),
        plot.subtitle = element_text(size = 10, margin = margin(b = 8))
      )
    )
  
  list(figure = figure, sims = sims)
}

# ---------------------------
# Figures 1--4
# ---------------------------
results_figures <- lapply(scenarios, function(sc){
  create_scenario_figure(
    sc               = sc,
    pars             = common_params,
    N_statistics     = 220,
    N_paths_to_show  = 60,
    tail_fraction    = 0.5,
    tail_skip        = 20,
    thinning         = 10
  )
})

figure_1 <- results_figures[[1]]$figure
figure_2 <- results_figures[[2]]$figure
figure_3 <- results_figures[[3]]$figure
figure_4 <- results_figures[[4]]$figure

print(figure_1)
print(figure_2)
print(figure_3)
print(figure_4)

# ---------------------------
# LaTeX table
# ---------------------------
latex_table <- knitr::kable(
  regime_table %>%
    mutate(
      across(c(Delta, beta0, z0, Tmax, dt, R0_RS, R0_HU, R0_ZFC),
             ~ round(., 3))
    ),
  format   = "latex",
  booktabs = TRUE,
  caption  = "Simulation scenarios and stochastic threshold values for the three models.",
  label    = "tab:comparacion_tres_modelos"
)

# ---------------------------
# Export
# ---------------------------
output_dir <- "D:/Descargas abril"
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

print(paste("Output directory:", output_dir))

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

timestamp_now <- function() format(Sys.time(), "%Y%m%d_%H%M%S")
sanitize_name <- function(x) gsub("[^A-Za-z0-9_\\-]", "_", x)

save_plot <- function(plot_obj, base, width, height, png_height = NULL, dpi = 300){
  base <- sanitize_name(base)
  ts <- timestamp_now()
  
  file_pdf <- file.path(output_dir, paste0(base, "_", ts, ".pdf"), fsep = "/")
  file_png <- file.path(output_dir, paste0(base, "_", ts, ".png"), fsep = "/")
  
  if (is.null(png_height)) png_height <- height
  
  try({
    ggsave(
      filename = file_pdf,
      plot     = plot_obj,
      width    = width,
      height   = height,
      device   = pdf_device
    )
    print(paste("Saved:", file_pdf))
  }, silent = TRUE)
  
  ggsave(
    filename = file_png,
    plot     = plot_obj,
    width    = width,
    height   = png_height,
    dpi      = dpi
  )
  print(paste("Saved:", file_png))
}

# Save figures
save_plot(figure_1, "Figure_1_Regime_I_All_Extinct",       width = 13.5, height = 8.5)
save_plot(figure_2, "Figure_2_Regime_II_Only_RS_Persists", width = 13.5, height = 8.5)
save_plot(figure_3, "Figure_3_Regime_III_RS_HU_Persist",   width = 13.5, height = 8.5)
save_plot(figure_4, "Figure_4_Regime_IV_All_Persist",      width = 13.5, height = 8.5)

# Save LaTeX table
file_tex <- file.path(output_dir, "table_three_model_regimes.tex", fsep = "/")
writeLines(latex_table, file_tex)
print(paste("LaTeX table saved to:", file_tex))