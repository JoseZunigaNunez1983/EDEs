# ============================================================
#  SIS Estocástico (reducción de ruido) — Monte Carlo + Euler–Maruyama
#  Fig. 2.1: Extinción (R0s<1) — trayectorias, Tmax=20
#  Fig. 2.2: Persistencia (R0s>1) — trayectorias (arriba) & densidades estacionarias (abajo), Tmax=300
#  Fig. 2.3: Umbral R0s=1 — trayectorias (arriba) & densidad empírica final (abajo), Tmax=300
#  Paleta Okabe–Ito, paneles limpios.
#  + Diagnóstico: se guarda a archivo (CSV + TXT) el % de pasos que requieren proyección a [0,1]
#  + Corrección solicitada: se eliminan títulos internos globales de las figuras
#    (la información debe ir en el caption en LaTeX).
#  + MODIFICACIÓN ADICIONAL: en la Figura 2.3 se oculta el título del panel superior
# ============================================================

# ---------------------------
# Paquetes utilizados
# ---------------------------
paquetes <- c("ggplot2", "patchwork", "dplyr", "knitr", "scales")
for (p in paquetes) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2)
library(patchwork)
library(dplyr)
library(knitr)
library(scales)

seed_base <- 2025
set.seed(seed_base)

# ---------------------------
# Estilo y paleta de colores
# ---------------------------
paleta_okabe_ito <- c(
  negro     = "#000000",
  naranja   = "#E69F00",
  cielo     = "#56B4E9",
  azulado   = "#0072B2",
  bermellon = "#D55E00",
  verde     = "#009E73",
  amarillo  = "#F0E442",
  purpura   = "#CC79A7",
  gris      = "#999999"
)

tema_q1 <- function(){
  theme_minimal(base_size = 13) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title       = element_text(face = "bold"),
      strip.text       = element_text(face = "bold"),
      legend.position  = "top",
      axis.title.x     = element_text(margin = margin(t = 6)),
      axis.title.y     = element_text(margin = margin(r = 6))
    )
}

# ---------------------------
# Modelo
# ---------------------------

# R0s = beta/(mu+gamma) - rho^2/(2*(mu+gamma))
calcular_R0s <- function(beta, mu, gamma, rho){
  beta/(mu + gamma) - rho^2/(2*(mu + gamma))
}

# Deriva del SDE en z(t):
# b(z) = beta*z*(1-z) - (mu+gamma)*z + (sigma^2/2)*z*(1-z)*(1-2z)
deriva_b <- function(z, beta, mu, gamma, sigma){
  beta*z*(1 - z) - (mu + gamma)*z + (sigma^2/2)*z*(1 - z)*(1 - 2*z)
}

# ---------------------------
# Simulación con Euler–Maruyama
# ---------------------------
# Esquema EM clásico 1D: z_{n+1} = z_n + b(z_n)*dt + h(z_n)*dW_n
# Aquí: h(z) = kappa * z * (1 - z), con kappa = sqrt(sigma^2 + rho^2)
simular_trayectoria_EM <- function(z_inicial, dt, pasos, beta, mu, gamma, sigma, rho, diag = FALSE){
  kappa <- sqrt(sigma^2 + rho^2)
  z <- numeric(pasos + 1)
  z[1] <- z_inicial
  
  out_count <- 0L
  
  for (t in 1:pasos){
    dW <- rnorm(1, mean = 0, sd = sqrt(dt))
    z_prox <- z[t] +
      deriva_b(z[t], beta, mu, gamma, sigma)*dt +
      kappa * z[t]*(1 - z[t]) * dW
    
    if (z_prox < 0 || z_prox > 1) out_count <- out_count + 1L
    
    # Proyección a [0,1]
    z[t+1] <- max(0, min(1, z_prox))
  }
  
  if (diag) return(list(z = z, out_count = out_count, out_rate = out_count/pasos))
  z
}

# ---------------------------
# Diagnóstico: se guarda a archivo (CSV + TXT)
# ---------------------------
diagnostico_proyeccion <- function(caso, T_max, dt, N_estadisticos = 200){
  pasos <- as.integer(T_max/dt)
  
  res <- replicate(
    N_estadisticos,
    simular_trayectoria_EM(
      z_inicial = caso$z0, dt = dt, pasos = pasos,
      beta = caso$beta, mu = caso$mu, gamma = caso$gamma,
      sigma = caso$sigma, rho = caso$rho,
      diag = TRUE
    ),
    simplify = FALSE
  )
  
  out_counts <- sapply(res, `[[`, "out_count")
  out_rate_total <- sum(out_counts) / (N_estadisticos * pasos)
  
  data.frame(
    Caso       = caso$nombre,
    Tmax       = T_max,
    dt         = dt,
    pasos      = pasos,
    N          = N_estadisticos,
    proy_total = sum(out_counts),
    proy_rate  = out_rate_total,
    proy_pct   = 100*out_rate_total,
    stringsAsFactors = FALSE
  )
}

# ---------------------------
# Densidad estacionaria teórica π(z) y momentos (solo persistencia)
# ---------------------------
obtener_m_j_ell <- function(beta, mu, gamma, sigma, rho){
  den <- sigma^2 + rho^2
  m   <- (2*beta - 2*(mu+gamma) + sigma^2) / den
  j   <- (-2*beta + 2*(mu+gamma) + sigma^2) / den
  ell <-  2*(mu+gamma) / den
  list(m = m, j = j, ell = ell)
}

pi_sin_normalizar <- function(z, m, j, ell){
  z <- pmin(pmax(z, 1e-9), 1 - 1e-9)
  z^(m - 2) * (1 - z)^(j - 2) * exp(-ell/(1 - z))
}

constante_normalizacion_pi <- function(m, j, ell){
  valor <- integrate(
    function(x) pi_sin_normalizar(x, m, j, ell),
    lower = 0, upper = 1,
    rel.tol = 1e-8,
    subdivisions = 8000
  )$value
  1/valor
}

pi_numerica <- function(z, m, j, ell){
  K <- constante_normalizacion_pi(m, j, ell)
  K * pi_sin_normalizar(z, m, j, ell)
}

momento_teorico <- function(r, m, j, ell){
  K <- constante_normalizacion_pi(m, j, ell)
  integrate(
    function(x) x^r * K * pi_sin_normalizar(x, m, j, ell),
    lower = 0, upper = 1,
    rel.tol = 1e-8,
    subdivisions = 8000
  )$value
}

# ---------------------------
# Gráficos — utilidades
# ---------------------------

# Trayectorias para un caso
graficar_trayectorias_caso <- function(caso, T_max, dt = 0.1,
                                       N_estadisticos = 300,
                                       N_trayectorias_mostrar = 60,
                                       mostrar_mediana = TRUE,
                                       mostrar_IQR = TRUE,
                                       salto_eje_x = 10,
                                       thinning = 10){
  z0 <- caso$z0
  pasos <- as.integer(T_max/dt)
  tiempo <- seq(0, T_max, by = dt)
  
  M <- replicate(
    N_estadisticos,
    simular_trayectoria_EM(
      z_inicial = z0, dt = dt, pasos = pasos,
      beta = caso$beta, mu = caso$mu, gamma = caso$gamma,
      sigma = caso$sigma, rho = caso$rho
    )
  )
  
  idx <- seq(1, length(tiempo), by = thinning)
  tiempo_thin <- tiempo[idx]
  
  mantener <- sample(seq_len(ncol(M)), size = min(N_trayectorias_mostrar, ncol(M)))
  M_viz <- M[, mantener, drop = FALSE]
  
  df_lineas <- data.frame(
    time = rep(tiempo_thin, times = ncol(M_viz)),
    z    = as.vector(M_viz[idx, , drop = FALSE]),
    path = rep(seq_len(ncol(M_viz)), each = length(tiempo_thin))
  )
  
  z_en_t <- split(as.vector(M[idx, , drop = FALSE]),
                  rep(seq_along(tiempo_thin), each = ncol(M)))
  mediana <- sapply(z_en_t, median)
  q25     <- sapply(z_en_t, quantile, 0.25)
  q75     <- sapply(z_en_t, quantile, 0.75)
  df_estad <- data.frame(time = tiempo_thin, med = mediana, q25 = q25, q75 = q75)
  
  # Se mantienen solo etiquetas de panel (A1, A2, ..., B1, ..., Threshold)
  titulo_panel <- if (!is.null(caso$etiqueta)) caso$etiqueta else caso$nombre
  
  ggplot() +
    { if (mostrar_IQR)
      geom_ribbon(
        data = df_estad,
        aes(x = time, ymin = q25, ymax = q75),
        fill = "grey85"
      ) } +
    geom_line(
      data = df_lineas,
      aes(x = time, y = z, group = path),
      color = paleta_okabe_ito["gris"],
      alpha = 0.30,
      linewidth = 0.30
    ) +
    { if (mostrar_mediana)
      geom_line(
        data = df_estad,
        aes(x = time, y = med),
        color = paleta_okabe_ito["azulado"],
        linewidth = 1.05
      ) } +
    scale_x_continuous(
      limits = c(0, T_max),
      breaks = seq(0, T_max, by = salto_eje_x),
      labels = scales::label_number(accuracy = 1)
    ) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2)) +
    labs(x = "Time", y = "z(t)", title = titulo_panel) +
    tema_q1() +
    theme(
      axis.text.x = element_text(size = 9),
      plot.title  = element_text(hjust = 0, size = 11, face = "bold")
    )
}

# Histograma de la cola temporal vs π(z)
graficar_hist_vs_pi <- function(caso, T_max = 300, dt = 0.1,
                                N_estadisticos = 160,
                                fraccion_cola = 0.5,
                                salto_cola = 20){
  z0 <- caso$z0
  pasos <- as.integer(T_max/dt)
  R0s <- calcular_R0s(caso$beta, caso$mu, caso$gamma, caso$rho)
  
  M <- replicate(
    N_estadisticos,
    simular_trayectoria_EM(
      z_inicial = z0, dt = dt, pasos = pasos,
      beta = caso$beta, mu = caso$mu, gamma = caso$gamma,
      sigma = caso$sigma, rho = caso$rho
    )
  )
  
  i0 <- max(2, floor(nrow(M)*(1 - fraccion_cola)))
  idx <- seq(i0, nrow(M), by = salto_cola)
  z_cola <- as.numeric(M[idx, , drop = FALSE])
  
  pars <- obtener_m_j_ell(caso$beta, caso$mu, caso$gamma, caso$sigma, caso$rho)
  m <- pars$m; j <- pars$j; ell <- pars$ell
  
  titulo_panel <- if (!is.null(caso$etiqueta)) caso$etiqueta else caso$nombre
  
  if (!is.finite(R0s) || R0s <= 1 || !is.finite(m) || m <= 1){
    return(
      ggplot() +
        annotate(
          "text", x = 0.5, y = 0.5,
          label = paste0("No stationary density (R0s \u2264 1)"),
          size = 4.5
        ) +
        labs(x = "z", y = "Density", title = titulo_panel) +
        tema_q1() +
        theme(plot.title = element_text(hjust = 0, size = 11, face = "bold"))
    )
  }
  
  media_teo  <- momento_teorico(1, m, j, ell)
  m2_teo     <- momento_teorico(2, m, j, ell)
  var_teo    <- max(0, m2_teo - media_teo^2)
  sd_teo     <- sqrt(var_teo)
  media_emp  <- mean(z_cola)
  
  z_grid <- seq(0.001, 0.999, length.out = 600)
  df_pi  <- data.frame(z = z_grid, pi = pi_numerica(z_grid, m, j, ell))
  
  ggplot(data.frame(z = z_cola), aes(x = z)) +
    geom_histogram(
      aes(y = after_stat(..density..)),
      bins = 60,
      fill  = paleta_okabe_ito["amarillo"],
      color = "white"
    ) +
    geom_line(
      data = df_pi,
      aes(x = z, y = pi),
      color = paleta_okabe_ito["azulado"],
      linewidth = 1.05
    ) +
    geom_vline(
      xintercept = media_teo,
      color = paleta_okabe_ito["bermellon"],
      linewidth = 1.05,
      linetype = "solid"
    ) +
    geom_vline(
      xintercept = media_teo - sd_teo,
      color = paleta_okabe_ito["bermellon"],
      linewidth = 0.9,
      linetype  = "dotted"
    ) +
    geom_vline(
      xintercept = media_teo + sd_teo,
      color = paleta_okabe_ito["bermellon"],
      linewidth = 0.9,
      linetype  = "dotted"
    ) +
    geom_vline(
      xintercept = media_emp,
      color = paleta_okabe_ito["negro"],
      linewidth = 0.9,
      linetype  = "longdash"
    ) +
    coord_cartesian(xlim = c(0, 1)) +
    labs(x = "z", y = "Density", title = titulo_panel) +
    tema_q1() +
    theme(plot.title = element_text(hjust = 0, size = 11, face = "bold"))
}

# Histograma final para el caso umbral
graficar_hist_final <- function(caso, T_max = 300, dt = 0.1,
                                N_estadisticos = 200,
                                fraccion_cola  = 0.2,
                                salto_cola     = 5){
  z0 <- caso$z0
  pasos <- as.integer(T_max/dt)
  M <- replicate(
    N_estadisticos,
    simular_trayectoria_EM(
      z_inicial = z0, dt = dt, pasos = pasos,
      beta = caso$beta, mu = caso$mu, gamma = caso$gamma,
      sigma = caso$sigma, rho = caso$rho
    )
  )
  i0 <- max(2, floor(nrow(M)*(1 - fraccion_cola)))
  idx <- seq(i0, nrow(M), by = salto_cola)
  z_final <- as.numeric(M[idx, , drop = FALSE])
  
  ggplot(data.frame(z = z_final), aes(x = z)) +
    geom_histogram(
      aes(y = after_stat(..density..)),
      bins  = 60,
      fill  = paleta_okabe_ito["amarillo"],
      color = "white"
    ) +
    coord_cartesian(xlim = c(0,1)) +
    labs(x = "z", y = "Density") +
    tema_q1()
}

# ---------------------------
# Casos
# ---------------------------

# Fig. 2.1 — Extinción (R0s<1), Tmax=20
casos_A <- {
  tmp <- list(
    list(nombre = "A1", beta = 0.60, mu = 0.55, gamma = 0.40, sigma = 0.40, rho = 0.60, z0 = 0.10),
    list(nombre = "A2", beta = 0.55, mu = 0.55, gamma = 0.45, sigma = 0.40, rho = 0.70, z0 = 0.20),
    list(nombre = "A3", beta = 0.65, mu = 0.60, gamma = 0.45, sigma = 0.60, rho = 0.70, z0 = 0.80),
    list(nombre = "A4", beta = 0.70, mu = 0.60, gamma = 0.45, sigma = 0.30, rho = 0.80, z0 = 0.50),
    list(nombre = "A5", beta = 0.50, mu = 0.50, gamma = 0.45, sigma = 0.50, rho = 0.85, z0 = 0.30),
    list(nombre = "A6", beta = 0.68, mu = 0.60, gamma = 0.45, sigma = 0.40, rho = 0.85, z0 = 0.70)
  )
  lapply(tmp, function(c){
    c$R0s      <- calcular_R0s(c$beta, c$mu, c$gamma, c$rho)
    c$etiqueta <- c$nombre
    c
  })
}

# Fig. 2.2 — Persistencia (R0s>1), Tmax=300
casos_B <- {
  tmp <- list(
    list(nombre = "B1", beta = 1.20, mu = 0.30, gamma = 0.50, sigma = 0.40, rho = 0.50, z0 = 0.10),
    list(nombre = "B2", beta = 1.50, mu = 0.30, gamma = 0.50, sigma = 0.40, rho = 0.50, z0 = 0.30),
    list(nombre = "B3", beta = 1.20, mu = 0.20, gamma = 0.40, sigma = 0.40, rho = 0.50, z0 = 0.50),
    list(nombre = "B4", beta = 1.20, mu = 0.30, gamma = 0.50, sigma = 0.40, rho = 0.20, z0 = 0.70),
    list(nombre = "B5", beta = 1.40, mu = 0.30, gamma = 0.50, sigma = 0.40, rho = 0.40, z0 = 0.90),
    list(nombre = "B6", beta = 1.35, mu = 0.25, gamma = 0.45, sigma = 0.60, rho = 0.40, z0 = 0.20)
  )
  lapply(tmp, function(c){
    c$R0s      <- calcular_R0s(c$beta, c$mu, c$gamma, c$rho)
    c$etiqueta <- c$nombre
    c
  })
}

# Fig. 2.3 — Umbral (R0s = 1)
crear_caso_umbral <- function(mu = 0.30, gamma = 0.50, rho = 0.50,
                              sigma = 0.40, z0 = 0.50){
  beta_umbral <- (mu + gamma) + (rho^2)/2
  c <- list(
    nombre = "Umbral",
    beta   = beta_umbral,
    mu     = mu,
    gamma  = gamma,
    sigma  = sigma,
    rho    = rho,
    z0     = z0
  )
  c$R0s      <- calcular_R0s(c$beta, c$mu, c$gamma, c$rho)
  c$etiqueta <- "Threshold"
  c
}
caso_D <- crear_caso_umbral()

# ---------------------------
# Diagnóstico: guardar a archivo (CSV + TXT)
# ---------------------------
directorio_diag <- "D:/Descargas abril"
directorio_diag <- normalizePath(directorio_diag, winslash = "/", mustWork = FALSE)
dir.create(directorio_diag, recursive = TRUE, showWarnings = FALSE)

ts_diag <- format(Sys.time(), "%Y%m%d_%H%M%S")
archivo_diag_csv <- file.path(directorio_diag, paste0("diagnostico_proyeccion_", ts_diag, ".csv"), fsep = "/")
archivo_diag_txt <- file.path(directorio_diag, paste0("diagnostico_proyeccion_resumen_", ts_diag, ".txt"), fsep = "/")

set.seed(seed_base)

diag_A <- bind_rows(lapply(casos_A, diagnostico_proyeccion, T_max = 20,  dt = 0.05, N_estadisticos = 120))
diag_B <- bind_rows(lapply(casos_B, diagnostico_proyeccion, T_max = 300, dt = 0.1,  N_estadisticos = 80))
diag_D <- diagnostico_proyeccion(caso_D, T_max = 300, dt = 0.1, N_estadisticos = 80)

diag_proyeccion <- bind_rows(diag_A, diag_B, diag_D)

write.csv(diag_proyeccion, archivo_diag_csv, row.names = FALSE)

total_proy  <- sum(diag_proyeccion$proy_total)
total_pasos <- sum(diag_proyeccion$N * diag_proyeccion$pasos)
pct_global  <- 100 * total_proy / total_pasos

resumen <- c(
  "DIAGNOSTICO: proyeccion a [0,1] (se cuenta cuando z_prox sale de [0,1] antes de proyectar)",
  sprintf("Archivo CSV: %s", archivo_diag_csv),
  "",
  sprintf("Proyecciones totales = %d", total_proy),
  sprintf("Pasos totales        = %d", total_pasos),
  sprintf("%% global proyeccion   = %.10f%%", pct_global)
)
writeLines(resumen, archivo_diag_txt)

print(paste("Diagnostics CSV saved to:", archivo_diag_csv))
print(paste("Diagnostics TXT saved to:", archivo_diag_txt))

set.seed(seed_base)

# ---------------------------
# Figuras (sin títulos globales internos)
# ---------------------------

# FIGURA 2.1 — Extinción
graficos_A <- lapply(
  casos_A, graficar_trayectorias_caso,
  T_max = 20,
  dt    = 0.05,
  N_estadisticos         = 250,
  N_trayectorias_mostrar = 200,
  mostrar_mediana = FALSE,
  mostrar_IQR     = FALSE,
  salto_eje_x     = 5,
  thinning        = 5
)

figura_1 <- (graficos_A[[1]] | graficos_A[[2]] | graficos_A[[3]]) /
  (graficos_A[[4]] | graficos_A[[5]] | graficos_A[[6]])
print(figura_1)

# FIGURA 2.2 — Persistencia
graficos_B <- lapply(
  casos_B, graficar_trayectorias_caso,
  T_max = 300,
  dt    = 0.1,
  N_estadisticos         = 220,
  N_trayectorias_mostrar = 60,
  mostrar_mediana = TRUE,
  mostrar_IQR     = TRUE,
  salto_eje_x     = 100,
  thinning        = 10
)

graficos_C <- lapply(
  casos_B, graficar_hist_vs_pi,
  T_max = 300,
  dt    = 0.1,
  N_estadisticos = 160,
  fraccion_cola  = 0.5,
  salto_cola     = 20
)

figura_2 <- (graficos_B[[1]] | graficos_B[[2]] | graficos_B[[3]]) /
  (graficos_C[[1]] | graficos_C[[2]] | graficos_C[[3]]) /
  (graficos_B[[4]] | graficos_B[[5]] | graficos_B[[6]]) /
  (graficos_C[[4]] | graficos_C[[5]] | graficos_C[[6]])
print(figura_2)

# FIGURA 2.3 — Umbral
# ÚNICA MODIFICACIÓN: se oculta el título del panel superior para que no aparezca "Threshold"
figura_3_arriba <- graficar_trayectorias_caso(
  caso_D,
  T_max = 300,
  dt    = 0.1,
  N_estadisticos         = 220,
  N_trayectorias_mostrar = 60,
  mostrar_mediana = TRUE,
  mostrar_IQR     = TRUE,
  salto_eje_x     = 100,
  thinning        = 10
) +
  theme(plot.title = element_blank())

figura_3_abajo <- graficar_hist_final(
  caso_D,
  T_max = 300,
  dt    = 0.1,
  N_estadisticos = 200,
  fraccion_cola  = 0.2,
  salto_cola     = 5
)

figura_3 <- figura_3_arriba / figura_3_abajo
print(figura_3)

# ---------------------------
# Tabla de parámetros (para la tesis)
# ---------------------------
casos_a_tabla <- function(lista_casos, figura, T_max, dt){
  do.call(rbind, lapply(seq_along(lista_casos), function(i){
    c <- lista_casos[[i]]
    data.frame(
      Figura = figura,
      Panel  = c$nombre,
      beta   = c$beta,
      mu     = c$mu,
      gamma  = c$gamma,
      sigma  = c$sigma,
      rho    = c$rho,
      z0     = c$z0,
      R0s    = round(calcular_R0s(c$beta, c$mu, c$gamma, c$rho), 3),
      Tmax   = T_max,
      dt     = dt,
      stringsAsFactors = FALSE
    )
  }))
}

tabla_1 <- casos_a_tabla(casos_A, figura = "2.1", T_max = 20,  dt = 0.05)
tabla_2 <- casos_a_tabla(casos_B, figura = "2.2", T_max = 300, dt = 0.1)
tabla_3 <- casos_a_tabla(list(caso_D), figura = "2.3", T_max = 300, dt = 0.1)

tabla_parametros <- bind_rows(tabla_1, tabla_2, tabla_3) %>%
  select(Figura, Panel, beta, mu, gamma, sigma, rho, z0, R0s, Tmax, dt)

tabla_latex <- knitr::kable(
  tabla_parametros,
  format   = "latex",
  booktabs = TRUE,
  caption  = "Parámetros del modelo usados en las simulaciones Monte Carlo con Euler--Maruyama.",
  label    = "tab:simparams",
  col.names = c("Figura", "Panel", "$\\beta$", "$\\mu$", "$\\gamma$", "$\\sigma$", "$\\rho$",
                "$z_0$", "$R_0^{\\mathrm{s}}$", "$T_{\\max}$", "$\\Delta t$")
)

# ---------------------------
# Exportación
# ---------------------------
directorio_salida <- "D:/Descargas abril"
directorio_salida <- normalizePath(directorio_salida, winslash = "/", mustWork = FALSE)
dir.create(directorio_salida, recursive = TRUE, showWarnings = FALSE)
print(paste("Output directory:", directorio_salida))

dispositivo_pdf <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
marca_tiempo <- function() format(Sys.time(), "%Y%m%d_%H%M%S")
sanear_nombre <- function(x) gsub("[、]", "_", x)

guardar_grafico <- function(grafico, base, ancho, alto, alto_png = NULL, dpi = 300){
  base <- sanear_nombre(base)
  ts <- marca_tiempo()
  archivo_pdf <- file.path(directorio_salida, paste0(base, "_", ts, ".pdf"), fsep = "/")
  archivo_png <- file.path(directorio_salida, paste0(base, "_", ts, ".png"), fsep = "/")
  if (is.null(alto_png)) alto_png <- alto
  
  try({
    ggsave(filename = archivo_pdf, plot = grafico,
           width = ancho, height = alto, device = dispositivo_pdf)
    print(paste("Saved:", archivo_pdf))
  }, silent = TRUE)
  
  ggsave(filename = archivo_png, plot = grafico,
         width = ancho, height = alto_png, dpi = dpi)
  print(paste("Saved:", archivo_png))
}

guardar_grafico(figura_1, "Figura_2_1_Extincion_T20",          ancho = 11, alto = 7)
guardar_grafico(figura_2, "Figura_2_2_Persistencia_T300",      ancho = 11, alto = 14)
guardar_grafico(figura_3, "Figura_2_3_Umbral_R0s1_T300",       ancho = 11, alto = 10)

archivo_tex <- file.path(directorio_salida, sanear_nombre("parametros_figuras.tex"), fsep = "/")
writeLines(tabla_latex, archivo_tex)
print(paste("LaTeX table saved to:", archivo_tex))
