
# ==============================================================================
# STAŁE ŚRODOWISKO DO BADANIA MOCY TESTÓW NORMALNOŚCI
# Alternatywy: Sulewski P., Stoltmann D. (2025)
# ==============================================================================

if (!requireNamespace("PearsonDS", quietly = TRUE)) {
  install.packages("PearsonDS")
}


# 3. Lista wariantów do przetestowania
params_list <- list(
  "Nar (0, 1)"           = c(0, 1),
  "Nar (0, 0)"           = c(0, 0),
  "Nar (1, 0)"           = c(1, 0),
  "Nar (1, 1)"           = c(1, 1),
  "Hazen (0.5, 0.5)"     = c(0.5, 0.5),
  "Bloom (0.375, 0.375)" = c(0.375, 0.375),
  "Filliben (0.3175, 0.3175)" = c(0.3175, 0.3175),
  "Beta (0.3, 0.3)" = c(0.3, 0.3),
  "Prawie_nar (0.9, 0)"  = c(0.9, 0),
  "Prawie_nar (0, 0.9)"  = c(0, 0.9),
  "Prawie_nar (0.9, 0.9)"= c(0.9, 0.9),
  "Prawie_nar (0.1, 0.1)"= c(0.1, 0.1),
  "Prawie_nar (0.9, 0.1)"= c(0.9, 0.1),
  "Prawie_nar (0.1, 0.9)"= c(0.1, 0.9),
  "Prawie_nar (0, 0.1)"  = c(0, 0.1),
  "Prawie_nar (0.1, 0)"  = c(0.1, 0)
)

# ==============================================================================
# 1. GENERATORY ROZKŁADÓW ALTERNATYWNYCH
# ==============================================================================

make_ES_generator <- function(gamma1, gamma2) {
  grid <- seq(-10, 10, length.out = 40001) # 40001, 200001, 1000001
  polynomial <- 1 +
    gamma1 / 6 * (grid^3 - 3 * grid) +
    gamma2 / 24 * (grid^4 - 6 * grid^2 + 3)
  density <- dnorm(grid) * polynomial
  if (min(density) < -1e-10) {
    stop("Ujemna gęstość ES dla parametrów: ", gamma1, ", ", gamma2)
  }
  density <- pmax(density, 0)
  dx <- diff(grid)
  cdf <- c(0, cumsum((density[-1] + density[-length(density)]) * dx / 2))
  cdf <- cdf / max(cdf)
  keep <- !duplicated(cdf)
  cdf_unique <- cdf[keep]
  grid_unique <- grid[keep]
  
  function(n) {
    u <- runif(n)
    approx(x = cdf_unique, y = grid_unique, xout = u, rule = 2, ties = "ordered")$y
  }
}

r_Pearson <- function(n, gamma1, gamma2) {
  PearsonDS::rpearson(n, moments = c(0, 1, gamma1, gamma2 + 3))
}

r_NM <- function(n, mu1, sigma1, mu2, sigma2, omega) {
  component <- runif(n) < omega
  x <- numeric(n)
  x[component] <- rnorm(sum(component), mean = mu1, sd = sigma1)
  x[!component] <- rnorm(sum(!component), mean = mu2, sd = sigma2)
  x
}

r_PC <- function(n, mu, sigma, c) {
  z <- rnorm(n)
  mu + sigma * sign(z) * abs(z)^(1 / c)
}

r_NDPC <- function(n, mu1, sigma1, mu2, sigma2, c2, omega) {
  component <- runif(n) < omega
  x <- numeric(n)
  x[component] <- rnorm(sum(component), mean = mu1, sd = sigma1)
  x[!component] <- r_PC(sum(!component), mu = mu2, sigma = sigma2, c = c2)
  x
}

r_PCM <- function(n, mu1, sigma1, c1, mu2, sigma2, c2, omega) {
  component <- runif(n) < omega
  x <- numeric(n)
  x[component] <- r_PC(sum(component), mu1, sigma1, c1)
  x[!component] <- r_PC(sum(!component), mu2, sigma2, c2)
  x
}

r_Laplace <- function(n, mu, sigma) {
  u <- runif(n)
  mu - sigma * sign(u - 0.5) * log(1 - 2 * abs(u - 0.5))
}

r_LM <- function(n, mu1, sigma1, mu2, sigma2, omega) {
  component <- runif(n) < omega
  x <- numeric(n)
  x[component] <- r_Laplace(sum(component), mu1, sigma1)
  x[!component] <- r_Laplace(sum(!component), mu2, sigma2)
  x
}

r_SB <- function(n, a, b, c, d) {
  z <- rnorm(n)
  c + d * plogis((z - a) / b)
}

r_SU <- function(n, a, b, c, d) {
  z <- rnorm(n)
  c + d * sinh((z - a) / b)
}

r_EECK <- function(n, a, b) {
  magnitude <- rbeta(n, shape1 = 1 / b, shape2 = a + 1)^(1 / b)
  signs <- sample(c(-1, 1), size = n, replace = TRUE)
  signs * magnitude
}

r_EP <- function(n, a, b, c) {
  T <- rgamma(n, shape = 1 / c, rate = 1)
  signs <- sample(c(-1, 1), size = n, replace = TRUE)
  a + b * signs * (c * T)^(1 / c)
}

# ------------------------------------------------------------------------------
# 1.11. SKEW PLASTICISING COMPONENT NORMAL I (SPCN1)
# ------------------------------------------------------------------------------
# Gęstość (Sulewski & Stoltmann, 2025):
# f(x; c, d) = 2 * c * |x|^(c-1) * phi(|x|^c) * Phi(sign(x*d) * |x*d|^c)
# Tablicowanie dystrybuanty na siatce zapewnia błyskawiczne losowanie MC.

make_SPCN1_generator <- function(c, d) {
  grid <- seq(-10, 10, length.out = 40001) # 40001, 200001, 1000001
  
  abs_x <- abs(grid)
  term1 <- ifelse(abs_x == 0 & c == 1, 1, abs_x^(c - 1))
  xd <- grid * d
  
  # Obliczenia w skali logarytmicznej (log = TRUE) zapobiegają utracie precyzji w ogonach
  log_dens <- log(2 * c) + log(term1) + dnorm(abs_x^c, log = TRUE) + 
    pnorm(sign(xd) * abs(xd)^c, log.p = TRUE)
  
  density <- exp(log_dens)
  density[!is.finite(density)] <- 0
  
  dx <- diff(grid)
  cdf <- c(0, cumsum((density[-1] + density[-length(density)]) * dx / 2))
  cdf <- cdf / max(cdf)
  
  keep <- !duplicated(cdf)
  cdf_unique <- cdf[keep]
  grid_unique <- grid[keep]
  
  function(n) {
    u <- runif(n)
    approx(x = cdf_unique, y = grid_unique, xout = u, rule = 2, ties = "ordered")$y
  }
}


make_SPCN2_generator <- function(c, d) {
  function(n) {
    u <- runif(n)
    z <- qnorm(u^(1 / d))
    sign(z) * (abs(z)^(1 / c))
  }
}



# ==============================================================================
# 12. NORMAL LOGISTIC MIXTURE (NLM)
# Mieszanina N(mu1, sigma1) z wagą w oraz Logistic(mu2, sigma2) z wagą (1 - w)
# ==============================================================================
r_NLM <- function(n, mu1, sigma1, mu2, sigma2, w) {
  is_norm <- runif(n) < w
  out <- numeric(n)
  n_norm <- sum(is_norm)
  
  if (n_norm > 0) {
    out[is_norm] <- rnorm(n_norm, mean = mu1, sd = sigma1)
  }
  if (n_norm < n) {
    out[!is_norm] <- rlogis(n - n_norm, location = mu2, scale = sigma2)
  }
  out
}



# ==============================================================================
# 15. GENERALIZED GAMMA (GG)
# Transformacja potęgowa standardowego rozkładu Gamma: X = a * (Gamma(c, 1))^(1/b)
# ==============================================================================
r_GG <- function(n, a, b, c) {
  a * (rgamma(n, shape = c, rate = 1))^(1 / b)
}

# ==============================================================================
# 16. BIMODAL EXPONENTIAL POWER (BEP)
# Transformacja zmiennej y = |(x - a)/b|^c ~ Gamma((d + 1)/c, 1) z losowym znakiem
# ==============================================================================
r_BEP <- function(n, a, b, c, d) {
  y <- rgamma(n, shape = (d + 1) / c, rate = 1)
  signs <- ifelse(runif(n) < 0.5, -1, 1)
  a + signs * b * (y^(1 / c))
}

# ==============================================================================
# 17. BIMODAL SYMMETRIC POWER NORMAL (BSPN)
# Dokładna metoda odwrotnej dystrybuanty (CDF) na podstawie symetrii wokół 0:
# Dla u ~ U(0, 1): |X| = Phi^(-1)( ((1 + (2^a - 1)*u) / 2^a)^(1/a) )
# ==============================================================================
r_BSPN <- function(n, a) {
  
  stopifnot(n >= 0, a != 0, is.finite(a))
  
  u <- runif(n)
  
  # Obliczenie logarytmu prawdopodobieństwa
  if (a > 0) {
    log_p <- log1p(-(1 - 2^(-a)) * (1 - u)) / a
  } else {
    log_p <- (log1p(-(1 - 2^a) * u) - a * log(2)) / a
  }
  
  p_abs <- exp(log_p)
  
  # Zabezpieczenie przed błędami numerycznymi
  p_abs <- pmin(pmax(p_abs, 0.5), 1 - .Machine$double.eps)
  
  signs <- sample(c(-1, 1), n, replace = TRUE)
  
  signs * qnorm(p_abs)
}



# ==============================================================================
# 2. LISTA ALTERNATYW Z PUBLIKACJI
# ==============================================================================

get_publication_alternatives <- function() {
  list(
    "Normalny_H0" = function(n) rnorm(n),
    
    # ==========================================================================
    # 1. EDGEWORTH SERIES (ES) - Tabela A1 (Grupy A-C; grupy D-H mają ujemne PDF)
    # ==========================================================================
    # Grupa A
    "ES_A_0.8"   = make_ES_generator(0.4, 3.33),
    "ES_A_0.85"  = make_ES_generator(0.3, 2.499),
    "ES_A_0.9"   = make_ES_generator(0.2, 1.666),
    # Grupa B
    "ES_B_0.8"   = make_ES_generator(-0.4, 3.33),
    "ES_B_0.85"  = make_ES_generator(-0.3, 2.499),
    "ES_B_0.9"   = make_ES_generator(-0.2, 1.666),
    # Grupa C
    "ES_C_0.8"   = make_ES_generator(0, 3.428),
    "ES_C_0.85"  = make_ES_generator(0, 2.571),
    "ES_C_0.9"   = make_ES_generator(0, 1.71),
    
    # ==========================================================================
    # 2. PEARSON (P) - Tabela A2 (Grupy A-H)
    # ==========================================================================
    # Grupa A
    "P_A_0.5"    = function(n) r_Pearson(n, 2.04, 4.1),
    "P_A_0.75"   = function(n) r_Pearson(n, 1.62, 3.845),
    "P_A_0.9"    = function(n) r_Pearson(n, 0.9, 2),
    # Grupa B
    "P_B_0.5"    = function(n) r_Pearson(n, -2.04, 4.1),
    "P_B_0.75"   = function(n) r_Pearson(n, -1.62, 3.845),
    "P_B_0.9"    = function(n) r_Pearson(n, -0.9, 2),
    # Grupa C
    "P_C_0.9"    = function(n) r_Pearson(n, 0, 11.2),
    "P_C_0.925"  = function(n) r_Pearson(n, 0, 3.65),
    "P_C_0.95"   = function(n) r_Pearson(n, 0, 1.521),
    # Grupa D
    "P_D_0.5"    = function(n) r_Pearson(n, 0, -1.695),
    "P_D_0.75"   = function(n) r_Pearson(n, 0, -1.315),
    "P_D_0.9"    = function(n) r_Pearson(n, 0, -0.89),
    # Grupa E
    "P_E_0.5"    = function(n) r_Pearson(n, 0.985, -0.5),
    "P_E_0.75"   = function(n) r_Pearson(n, 0.715, -0.475),
    "P_E_0.9"    = function(n) r_Pearson(n, 0.515, -0.2),
    # Grupa F
    "P_F_0.5"    = function(n) r_Pearson(n, -0.985, -0.5),
    "P_F_0.75"   = function(n) r_Pearson(n, -0.715, -0.475),
    "P_F_0.9"    = function(n) r_Pearson(n, -0.515, -0.2),
    # Grupa G
    "P_G_0.5"    = function(n) r_Pearson(n, 1.164, 0),
    "P_G_0.75"   = function(n) r_Pearson(n, 0.879, 0),
    "P_G_0.9"    = function(n) r_Pearson(n, 0.578, 0),
    # Grupa H
    "P_H_0.5"    = function(n) r_Pearson(n, -1.164, 0),
    "P_H_0.75"   = function(n) r_Pearson(n, -0.879, 0),
    "P_H_0.9"    = function(n) r_Pearson(n, -0.578, 0),
    
    # ==========================================================================
    # 3. NORMAL MIXTURE (NM) - Tabela A3 (Grupy A-H)
    # ==========================================================================
    # Grupa A
    "NM_A_0.5"   = function(n) r_NM(n, 0.572, 2.472, 5.614, 3.454, 0.787),
    "NM_A_0.75"  = function(n) r_NM(n, -0.215, 1.254, 1.979, 1.99, 0.639),
    "NM_A_0.9"   = function(n) r_NM(n, 0.497, 1.376, -0.268, 0.884, 0.612),
    # Grupa B
    "NM_B_0.5"   = function(n) r_NM(n, 0.502, 2.019, 1.708, 0.953, 0.36),
    "NM_B_0.75"  = function(n) r_NM(n, 0.06, 1.437, 1.004, 0.609, 0.634),
    "NM_B_0.9"   = function(n) r_NM(n, 0.709, 0.368, -0.072, 1.115, 0.193),
    # Grupa C
    "NM_C_0.5"   = function(n) r_NM(n, 0.519, 6.599, 0.519, 1.058, 0.665),
    "NM_C_0.75"  = function(n) r_NM(n, 0.137, 0.581, 0.137, 2.391, 0.294),
    "NM_C_0.9"   = function(n) r_NM(n, 0.1, 0.988, 0.1, 1.543, 0.532),
    # Grupa D
    "NM_D_0.5"   = function(n) r_NM(n, -0.511, 1.353, 4.293, 1.021, 0.551),
    "NM_D_0.75"  = function(n) r_NM(n, 2.707, 0.013, 0.017, 1.125, 0.238),
    "NM_D_0.9"   = function(n) r_NM(n, 1.243, 0.621, -0.39, 0.811, 0.347),
    # Grupa E
    "NM_E_0.5"   = function(n) r_NM(n, -0.475, 2.22, 5.318, 2.427, 0.721),
    "NM_E_0.75"  = function(n) r_NM(n, -0.019, 1.369, 2.979, 1.15, 0.829),
    "NM_E_0.9"   = function(n) r_NM(n, 2.635, 0.35, -0.015, 1.166, 0.038),
    # Grupa F
    "NM_F_0.5"   = function(n) r_NM(n, -0.692, 0.705, 2.1, 0.679, 0.324),
    "NM_F_0.75"  = function(n) r_NM(n, -0.055, 1.277, 1.781, 0.443, 0.775),
    "NM_F_0.9"   = function(n) r_NM(n, -0.09, 1.08, -1.581, 0.92, 0.9),
    # Grupa G
    "NM_G_0.5"   = function(n) r_NM(n, 2.686, 3.099, -0.964, 2.217, 0.471),
    "NM_G_0.75"  = function(n) r_NM(n, -0.56, 1.465, 1.411, 1.45, 0.8),
    "NM_G_0.9"   = function(n) r_NM(n, -0.286, 1.114, 0.984, 1.105, 0.801),
    # Grupa H
    "NM_H_0.5"   = function(n) r_NM(n, 2.425, 1.101, 0.272, 1.693, 0.526),
    "NM_H_0.75"  = function(n) r_NM(n, 0.864, 1.125, -1.339, 1.241, 0.735),
    "NM_H_0.9"   = function(n) r_NM(n, 0.429, 1.078, -0.364, 1.228, 0.434),
    
    # ==========================================================================
    # 4. NORMAL DISTRIBUTION WITH PLASTICIZING COMPONENT (NDPC) - Tabela A4
    # ==========================================================================
    # Grupa A
    "NDPC_A_0.5"  = function(n) r_NDPC(n, 1.194, 0.601, 2.186, 2.592, 2, 0.666),
    "NDPC_A_0.75" = function(n) r_NDPC(n, 0.265, 0.415, 0.996, 1.541, 1.16, 0.313),
    "NDPC_A_0.9"  = function(n) r_NDPC(n, 0.173, 0.358, 0.289, 1.268, 1.132, 0.198),
    # Grupa B
    "NDPC_B_0.5"  = function(n) r_NDPC(n, -1.321, 1.842, 0.741, 0.459, 2.56, 0.287),
    "NDPC_B_0.75" = function(n) r_NDPC(n, 0.539, 0.632, -1.078, 2.061, 1.174, 0.741),
    "NDPC_B_0.9"  = function(n) r_NDPC(n, -0.966, 1.824, 0.259, 0.889, 1.1, 0.26),
    # Grupa C
    "NDPC_C_0.5"  = function(n) r_NDPC(n, 1.308, 0.656, 1.308, 3.261, 2, 0.613),
    "NDPC_C_0.75" = function(n) r_NDPC(n, 0.571, 1.023, 0.571, 1.962, 1.15, 0.505),
    "NDPC_C_0.9"  = function(n) r_NDPC(n, -0.097, 1.332, -0.097, 1.058, 1.1, 0.614),
    # Grupa D
    "NDPC_D_0.5"  = function(n) r_NDPC(n, -0.692, 2.203, -0.692, 2.544, 1.759, 0.25),
    "NDPC_D_0.75" = function(n) r_NDPC(n, 0.323, 1.312, 0.605, 1.335, 1.2, 0.01),
    "NDPC_D_0.9"  = function(n) r_NDPC(n, 0.179, 0.494, 0.179, 1.163, 1.426, 0.443),
    # Grupa E
    "NDPC_E_0.5"  = function(n) r_NDPC(n, 0.675, 0.284, 2.122, 1.968, 2.104, 0.374),
    "NDPC_E_0.75" = function(n) r_NDPC(n, 0.423, 1.032, 1.058, 2.077, 1.815, 0.494),
    "NDPC_E_0.9"  = function(n) r_NDPC(n, -0.134, 0.993, 0.671, 1.211, 1.479, 0.583),
    # Grupa F
    "NDPC_F_0.5"  = function(n) r_NDPC(n, 1.609, 0.59, 0.322, 2.194, 1.609, 0.309),
    "NDPC_F_0.75" = function(n) r_NDPC(n, 0.617, 0.737, 0.129, 1.752, 1.465, 0.332),
    "NDPC_F_0.9"  = function(n) r_NDPC(n, -0.046, 1.156, 1.261, 0.799, 1.87, 0.876),
    # Grupa G
    "NDPC_G_0.5"  = function(n) r_NDPC(n, 1.88, 2.736, -0.848, 1.122, 6.437, 0.679),
    "NDPC_G_0.75" = function(n) r_NDPC(n, 2.419, 1.56, 0.237, 1.384, 1.476, 0.074),
    "NDPC_G_0.9"  = function(n) r_NDPC(n, 0.055, 0.702, 0.474, 1.586, 1.328, 0.473),
    # Grupa H
    "NDPC_H_0.5"  = function(n) r_NDPC(n, 1.642, 1.247, 0.202, 2.681, 1.428, 0.554),
    "NDPC_H_0.75" = function(n) r_NDPC(n, -1.246, 1.326, 0.858, 1.103, 1.242, 0.313),
    "NDPC_H_0.9"  = function(n) r_NDPC(n, -0.115, 1.286, 0.306, 1.091, 1.093, 0.465),
    
    # ==========================================================================
    # 5. PLASTICIZING COMPONENT MIXTURE (PCM) - Tabela A5 (Grupy A-H)
    # ==========================================================================
    # Grupa A
    "PCM_A_0.5"   = function(n) r_PCM(n, 1.415, 1.684, 2.194, 11.252, 5.474, 2.331, 0.9),
    "PCM_A_0.75"  = function(n) r_PCM(n, 0.444, 0.899, 1.602, 1.653, 2.506, 1.876, 0.64),
    "PCM_A_0.9"   = function(n) r_PCM(n, -0.076, 1.056, 1.1, 0.701, 1.646, 1.095, 0.71),
    # Grupa B
    "PCM_B_0.5"   = function(n) r_PCM(n, 1.366, 0.572, 1.11, 0.502, 1.669, 1.253, 0.658),
    "PCM_B_0.75"  = function(n) r_PCM(n, 0.67, 0.425, 1.576, -0.323, 1.696, 1.05, 0.349),
    "PCM_B_0.9"   = function(n) r_PCM(n, -0.204, 2.209, 1.205, 0.133, 1.139, 1.05, 0.076),
    # Grupa C
    "PCM_C_0.5"   = function(n) r_PCM(n, 1.597, 2.518, 1.263, 1.596, 0.856, 1.285, 0.526),
    "PCM_C_0.75"  = function(n) r_PCM(n, 0.012, 0.274, 1.256, 0.012, 2.046, 1.01, 0.183),
    "PCM_C_0.9"   = function(n) r_PCM(n, 0.127, 1.089, 1.01, 0.127, 0.183, 1.01, 0.863),
    # Grupa D
    "PCM_D_0.5"   = function(n) r_PCM(n, 1.631, 0.893, 1.05, 1.632, 2.104, 1.554, 0.498),
    "PCM_D_0.75"  = function(n) r_PCM(n, 0.639, 1.576, 1.167, 0.64, 1.085, 1.199, 0.163),
    "PCM_D_0.9"   = function(n) r_PCM(n, 0.666, 1.123, 4.041, 0.233, 1.069, 1.05, 0.01),
    # Grupa E
    "PCM_E_0.5"   = function(n) r_PCM(n, 1.472, 0.782, 1.11, 0.236, 0.291, 3.203, 0.692),
    "PCM_E_0.75"  = function(n) r_PCM(n, -0.196, 0.341, 1.064, 0.613, 0.758, 1.204, 0.153),
    "PCM_E_0.9"   = function(n) r_PCM(n, 0.722, 0.703, 1.304, -0.57, 0.598, 1.05, 0.455),
    # Grupa F
    "PCM_F_0.5"   = function(n) r_PCM(n, 0.261, 1.419, 1.909, 3.099, 0.744, 1.567, 0.57),
    "PCM_F_0.75"  = function(n) r_PCM(n, 0.037, 1.295, 1.076, 1.316, 1.171, 1.654, 0.485),
    "PCM_F_0.9"   = function(n) r_PCM(n, 0.201, 0.121, 1.573, 0.184, 1.177, 1.161, 0.066),
    # Grupa G
    "PCM_G_0.5"   = function(n) r_PCM(n, 1.088, 0.894, 3.782, 1.969, 2.71, 1.792, 0.55),
    "PCM_G_0.75"  = function(n) r_PCM(n, 1.515, 2.553, 3.55, 0.07, 1.328, 1.619, 0.07),
    "PCM_G_0.9"   = function(n) r_PCM(n, -0.034, 1.072, 1.159, 1.146, 1.51, 1.301, 0.756),
    # Grupa H
    "PCM_H_0.5"   = function(n) r_PCM(n, 0.816, 1.867, 1.24, 1.787, 1.272, 1.05, 0.278),
    "PCM_H_0.75"  = function(n) r_PCM(n, -0.364, 1.889, 1.057, 0.29, 1.413, 1.05, 0.527),
    "PCM_H_0.9"   = function(n) r_PCM(n, 0.286, 0.405, 1.27, -0.263, 1.261, 1.05, 0.112),
    
    # ==========================================================================
    # 6. LAPLACE MIXTURE (LM) - Tabela A6 (Grupy A-H)
    # ==========================================================================
    # Grupa A
    "LM_A_0.5"    = function(n) r_LM(n, 4.521, 7.174, -0.757, 1.959, 0.313),
    "LM_A_0.75"   = function(n) r_LM(n, 1.169, 1.491, -0.019, 0.849, 0.56),
    "LM_A_0.9"    = function(n) r_LM(n, 0.452, 0.818, -0.947, 0.482, 0.762),
    # Grupa B
    "LM_B_0.5"    = function(n) r_LM(n, -0.358, 0.405, -2.549, 2.309, 0.234),
    "LM_B_0.75"   = function(n) r_LM(n, 0.94, 0.335, -0.571, 1.585, 0.122),
    "LM_B_0.9"    = function(n) r_LM(n, -0.736, 0.911, 0.04, 0.878, 0.132),
    # Grupa C
    "LM_C_0.5"    = function(n) r_LM(n, 1.445, 1.571, -2.516, 1.87, 1),
    "LM_C_0.75"   = function(n) r_LM(n, 0.246, 0.844, -0.59, 0.905, 0.043),
    "LM_C_0.9"    = function(n) r_LM(n, 0.319, 0.86, -0.21, 0.874, 0.222),
    # Grupa D
    "LM_D_0.5"    = function(n) r_LM(n, -6.131, 0.945, -0.386, 1.54, 0.366),
    "LM_D_0.6"    = function(n) r_LM(n, -4.898, 0.343, -0.415, 1.234, 0.29),
    "LM_D_0.7"    = function(n) r_LM(n, 2.115, 0.07, -0.512, 0.822, 0.208),
    # Grupa E
    "LM_E_0.5"    = function(n) r_LM(n, 7.186, 1.509, -0.869, 0.58, 0.309),
    "LM_E_0.6"    = function(n) r_LM(n, -1.711, 0.177, 0.773, 0.823, 0.421),
    "LM_E_0.75"   = function(n) r_LM(n, 1.023, 0.358, -0.118, 0.348, 0.428),
    # Grupa F
    "LM_F_0.4"    = function(n) r_LM(n, -3.863, 0.348, 1.522, 1.359, 0.248),
    "LM_F_0.45"   = function(n) r_LM(n, 0.006, 0.065, 0.703, 0.189, 0.227),
    "LM_F_0.5"    = function(n) r_LM(n, -0.466, 0.161, 0.08, 0.159, 0.48),
    # Grupa G
    "LM_G_0.5"    = function(n) r_LM(n, 2.309, 1.022, -1.1, 0.418, 0.391),
    "LM_G_0.6"    = function(n) r_LM(n, -0.208, 1.335, 7.917, 1.899, 0.712),
    "LM_G_0.75"   = function(n) r_LM(n, 0.679, 0.702, -1.434, 0.642, 0.532),
    # Grupa H
    "LM_H_0.4"    = function(n) r_LM(n, -9.234, 0.124, 1.581, 2.321, 0.161),
    "LM_H_0.45"   = function(n) r_LM(n, -1.322, 0.83, 2.398, 1.181, 0.291),
    "LM_H_0.5"    = function(n) r_LM(n, 0.81, 0.479, 2.254, 0.229, 0.736),
    # ==========================================================================
    # 7. JOHNSON SB - Tabela A7 (Grupy A-B, D-H; brak grupy C)
    # ==========================================================================
    # Grupa A
    "SB_A_0.5"    = function(n) r_SB(n, 1.972, 1.819, -0.45, 4),
    "SB_A_0.75"   = function(n) r_SB(n, 2.482, 2.23, -1.665, 7.423),
    "SB_A_0.9"    = function(n) r_SB(n, 3.092, 2.702, -2.908, 12.271),
    # Grupa B
    "SB_B_0.5"    = function(n) r_SB(n, -4.086, 2.097, -5.424, 6.348),
    "SB_B_0.75"   = function(n) r_SB(n, -2.614, 2.258, -5.722, 7.58),
    "SB_B_0.9"    = function(n) r_SB(n, -1.992, 2.198, -6.446, 8.974),
    # Grupa D
    "SB_D_0.5"    = function(n) r_SB(n, 0, 3.149, -2.116, 4.115),
    "SB_D_0.75"   = function(n) r_SB(n, 0, 3.958, -4.707, 9.414),
    "SB_D_0.9"    = function(n) r_SB(n, 0, 4.304, -8.154, 15.856),
    # Grupa E
    "SB_E_0.5"    = function(n) r_SB(n, 0.664, 0.45, -0.027, 4.679),
    "SB_E_0.75"   = function(n) r_SB(n, 0.834, 0.754, -0.727, 3.258),
    "SB_E_0.9"    = function(n) r_SB(n, 0.867, 2.297, -4.627, 10.828),
    # Grupa F
    "SB_F_0.5"    = function(n) r_SB(n, -0.716, 0.448, -0.622, 1.618),
    "SB_F_0.75"   = function(n) r_SB(n, -1.044, 1.22, -4.394, 5.493),
    "SB_F_0.9"    = function(n) r_SB(n, -1.202, 1.515, -4.252, 6.217),
    # Grupa G
    "SB_G_0.5"    = function(n) r_SB(n, 1.64, 2.044, -3.761, 8.045),
    "SB_G_0.75"   = function(n) r_SB(n, 1.825, 2.345, -1.984, 6.623),
    "SB_G_0.9"    = function(n) r_SB(n, 2.952, 4.082, -5.487, 16.27),
    # Grupa H
    "SB_H_0.5"    = function(n) r_SB(n, -1.357, 1.565, -1.601, 3.202),
    "SB_H_0.75"   = function(n) r_SB(n, -2.046, 2.695, -5.081, 7.468),
    "SB_H_0.9"    = function(n) r_SB(n, -2.068, 2.73, -7.098, 10.398),
    # ==========================================================================
    # 8. JOHNSON SU - Tabela A8 (Grupy A-C, E-H; brak grupy D)
    # ==========================================================================
    # Grupa A
    "SU_A_0.5"    = function(n) r_SU(n, -1.246, 2.021, 0.257, 0.731),
    "SU_A_0.75"   = function(n) r_SU(n, -0.569, 2.063, -1.301, 2.625),
    "SU_A_0.9"    = function(n) r_SU(n, -0.11, 2.762, -0.069, 3.319),
    # Grupa B
    "SU_B_0.5"    = function(n) r_SU(n, 2.502, 2.889, 2.029, 3.828),
    "SU_B_0.75"   = function(n) r_SU(n, 2.564, 3.308, 2.137, 1.902),
    "SU_B_0.9"    = function(n) r_SU(n, 2.296, 5.558, 2.36, 6.031),
    # Grupa C
    "SU_C_0.5"    = function(n) r_SU(n, 0, 1.821, -1.617, 3.096),
    "SU_C_0.75"   = function(n) r_SU(n, 0, 1.829, -0.205, 2.967),
    "SU_C_0.9"    = function(n) r_SU(n, 0, 3.372, 0.204, 2.935),
    # Grupa E
    "SU_E_0.5"    = function(n) r_SU(n, -22.518, 45.262, -11.095, 19.766),
    "SU_E_0.6"    = function(n) r_SU(n, 1.29, 40.539, -0.294, -17.564),
    "SU_E_0.75"   = function(n) r_SU(n, 0.244, 21.027, -0.134, -12.383),
    # Grupa F
    "SU_F_0.3"    = function(n) r_SU(n, 0.861, 18.997, -1.158, 14.674),
    "SU_F_0.4"    = function(n) r_SU(n, 0.756, 3.676, 0.166, 0.819),
    "SU_F_0.5"    = function(n) r_SU(n, 13.843, 36.36, 4.174, 11.623),
    # Grupa G
    "SU_G_0.4"    = function(n) r_SU(n, -9.342, 11.021, -1.575, 1.981),
    "SU_G_0.5"    = function(n) r_SU(n, -23.944, 18.041, -8.486, 5.409),
    "SU_G_0.6"    = function(n) r_SU(n, -9.349, 85.071, -3.763, 35.754),
    # Grupa H
    "SU_H_0.3"    = function(n) r_SU(n, 0.738, 49.723, 3.6, 73.029),
    "SU_H_0.4"    = function(n) r_SU(n, 2.547, 7.276, 0.835, 1.65),
    "SU_H_0.5"    = function(n) r_SU(n, 4.211, 10.507, 1.959, 3.55),
    # ==========================================================================
    # 9. EXTENDED EASILY CHANGEABLE KURTOSIS (EECK) - Tabela A9 (Grupy C-D)
    # ==========================================================================
    # Grupa C
    "EECK_C_0.5"  = function(n) r_EECK(n, 46.018, 1.043),
    "EECK_C_0.75" = function(n) r_EECK(n, 40.914, 1.366),
    "EECK_C_0.9"  = function(n) r_EECK(n, 10.676, 1.184),
    # Grupa D
    "EECK_D_0.5"  = function(n) r_EECK(n, 60.495, 4.846),
    "EECK_D_0.75" = function(n) r_EECK(n, 48.76, 2.738),
    "EECK_D_0.9"  = function(n) r_EECK(n, 48.76, 2.211),
    # ==========================================================================
    # 10. EXPONENTIAL POWER (EP) - Tabela A10 (Grupy C-D)
    # ==========================================================================
    # Grupa C
    "EP_C_0.5"    = function(n) r_EP(n, -0.796, 2.985, 1.609),
    "EP_C_0.75"   = function(n) r_EP(n, 0.611, 1.385, 1.695),
    "EP_C_0.9"    = function(n) r_EP(n, 0.251, 1.033, 1.785),
    # Grupa D
    "EP_D_0.5"    = function(n) r_EP(n, -0.611, 3.71, 28.792),
    "EP_D_0.75"   = function(n) r_EP(n, -0.673, 1.198, 3.828),
    "EP_D_0.9"    = function(n) r_EP(n, -0.05, 1.272, 3.117),
    # ==========================================================================
    # 11. SKEW PLASTICISING COMPONENT NORMAL I (SPCN1) - Tabela 6 (Grupy A-B, D-H)
    # ==========================================================================
    # Grupa A
    "SPCN1_A_0.5"  = make_SPCN1_generator(2.682, -1.141),
    "SPCN1_A_0.75" = make_SPCN1_generator(1, 1),
    "SPCN1_A_0.9"  = make_SPCN1_generator(0.999, 0.325),
    # Grupa B
    "SPCN1_B_0.5"  = make_SPCN1_generator(2.71, 1.144),
    "SPCN1_B_0.75" = make_SPCN1_generator(1.012, -0.975),
    "SPCN1_B_0.9"  = make_SPCN1_generator(1, -0.181),
    # Grupa D
    "SPCN1_D_0.5"  = make_SPCN1_generator(1.101, 0),
    "SPCN1_D_0.75" = make_SPCN1_generator(1.069, -0.952),
    "SPCN1_D_0.9"  = make_SPCN1_generator(1.038, 0),
    # Grupa E
    "SPCN1_E_0.5"  = make_SPCN1_generator(1.372, 4.472),
    "SPCN1_E_0.75" = make_SPCN1_generator(1.77, -0.351),
    "SPCN1_E_0.9"  = make_SPCN1_generator(1.126, -0.246),
    # Grupa F
    "SPCN1_F_0.5"  = make_SPCN1_generator(1.741, 0.314),
    "SPCN1_F_0.75" = make_SPCN1_generator(1.237, 0.413),
    "SPCN1_F_0.9"  = make_SPCN1_generator(1.023, 0.33),
    # Grupa G
    "SPCN1_G_0.5"  = make_SPCN1_generator(1.012, 0.833),
    "SPCN1_G_0.75" = make_SPCN1_generator(1.017, 0.93),
    "SPCN1_G_0.9"  = make_SPCN1_generator(1, 0.291),
    # Grupa H
    "SPCN1_H_0.5"  = make_SPCN1_generator(1.487, 2.851),
    "SPCN1_H_0.75" = make_SPCN1_generator(1, -0.213),
    "SPCN1_H_0.9"  = make_SPCN1_generator(1, -0.168),
    
    # ==========================================================================
    # 11B. SKEW PLASTICISING COMPONENT NORMAL II (SPCN2) - Tabela 6 (Grupy A-H)
    # ==========================================================================
    # Grupa A
    "SPCN2_A_0.5"  = make_SPCN2_generator(1, 4.853),
    "SPCN2_A_0.75" = make_SPCN2_generator(1, 1.652),
    "SPCN2_A_0.9"  = make_SPCN2_generator(1, 1.322),
    # Grupa B (brak 0.75 i 0.9 - wybrano 0.4, 0.5, 0.6)
    "SPCN2_B_0.4"  = make_SPCN2_generator(1.71, 4.575),
    "SPCN2_B_0.5"  = make_SPCN2_generator(2.127, 2.633),
    "SPCN2_B_0.6"  = make_SPCN2_generator(1.098, 3.076),
    # Grupa C (brak 0.75 i 0.9 - wybrano 0.4, 0.5, 0.6)
    "SPCN2_C_0.4"  = make_SPCN2_generator(1.101, 3.329),
    "SPCN2_C_0.5"  = make_SPCN2_generator(1.092, 2.943),
    "SPCN2_C_0.6"  = make_SPCN2_generator(1.095, 3.092),
    # Grupa D
    "SPCN2_D_0.5"  = make_SPCN2_generator(3.268, 1),
    "SPCN2_D_0.75" = make_SPCN2_generator(1.072, 1.623),
    "SPCN2_D_0.9"  = make_SPCN2_generator(1.07, 1.292),
    # Grupa E (brak 0.75 i 0.9 - wybrano 0.5, 0.6, 0.7)
    "SPCN2_E_0.5"  = make_SPCN2_generator(1.029, 1.739),
    "SPCN2_E_0.6"  = make_SPCN2_generator(1.038, 2.18),
    "SPCN2_E_0.7"  = make_SPCN2_generator(1.07, 2.283),
    # Grupa F
    "SPCN2_F_0.5"  = make_SPCN2_generator(1.457, 2.639),
    "SPCN2_F_0.75" = make_SPCN2_generator(1.085, 1.965),
    "SPCN2_F_0.9"  = make_SPCN2_generator(1.135, 1.166),
    # Grupa G
    "SPCN2_G_0.5"  = make_SPCN2_generator(1.008, 1.471),
    "SPCN2_G_0.75" = make_SPCN2_generator(1.006, 1.371),
    "SPCN2_G_0.9"  = make_SPCN2_generator(1.005, 1.319),
    # Grupa H (brak 0.75 i 0.9 - wybrano 0.4, 0.5, 0.6)
    "SPCN2_H_0.4"  = make_SPCN2_generator(1.117, 3.002),
    "SPCN2_H_0.5"  = make_SPCN2_generator(2.325, 2.348),
    "SPCN2_H_0.6"  = make_SPCN2_generator(1.126, 3.015),
    

    # ==========================================================================
    # 12. NORMAL LOGISTIC MIXTURE (NLM) - Rozkład 1 (Grupy A-H)
    # ==========================================================================
    # Grupa A
    "NLM_A_0.5"   = function(n) r_NLM(n, 4.586, 7.191, -0.461, 1.622, 0.19),
    "NLM_A_0.75"  = function(n) r_NLM(n, 0.894, 1.937, -0.176, 0.222, 0.571),
    "NLM_A_0.9"   = function(n) r_NLM(n, 0.584, 1.316, -0.096, 0.482, 0.577),
    # Grupa B
    "NLM_B_0.5"   = function(n) r_NLM(n, 1.552, 1.343, -1.018, 2.616, 0.785),
    "NLM_B_0.75"  = function(n) r_NLM(n, -0.184, 1.817, 0.667, 0.787, 0.541),
    "NLM_B_0.9"   = function(n) r_NLM(n, 0.15, 1.034, -0.109, 1.594, 0.836),
    # Grupa C
    "NLM_C_0.5"   = function(n) r_NLM(n, 1.122, 2.987, 1.122, 1.65, 0.555),
    "NLM_C_0.75"  = function(n) r_NLM(n, 0.5, 1.38, 0.5, 2.156, 0.87),
    "NLM_C_0.9"   = function(n) r_NLM(n, 0.1, 1.121, 0.1, 1.756, 0.9),
    # Grupa D
    "NLM_D_0.5"   = function(n) r_NLM(n, 2.664, 1.103, 0.28, 1.333, 0.352),
    "NLM_D_0.75"  = function(n) r_NLM(n, 0.772, 1.253, -1.236, 0.706, 0.899),
    "NLM_D_0.9"   = function(n) r_NLM(n, 0.952, 0.489, 0.008, 0.682, 0.12),
    # Grupa E
    "NLM_E_0.5"   = function(n) r_NLM(n, 2.917, 1.445, 0.207, 1.5, 0.292),
    "NLM_E_0.75"  = function(n) r_NLM(n, 0.717, 1.373, -0.531, 1.017, 0.826),
    "NLM_E_0.9"   = function(n) r_NLM(n, 0.286, 1.097, -0.578, 0.771, 0.9),
    # Grupa F
    "NLM_F_0.5"   = function(n) r_NLM(n, 0.9, 1.452, 3.184, 0.306, 0.663),
    "NLM_F_0.75"  = function(n) r_NLM(n, -0.738, 1.134, 1.141, 0.916, 0.447),
    "NLM_F_0.9"   = function(n) r_NLM(n, 0.347, 0.966, -1.265, 0.737, 0.847),
    # Grupa G
    "NLM_G_0.5"   = function(n) r_NLM(n, 0.131, 0.191, 2.38, 1.824, 0.393),
    "NLM_G_0.75"  = function(n) r_NLM(n, 1.419, 1.558, -0.332, 0.321, 0.649),
    "NLM_G_0.9"   = function(n) r_NLM(n, -0.049, 0.982, 1.642, 0.994, 0.781),
    # Grupa H
    "NLM_H_0.5"   = function(n) r_NLM(n, 1.558, 1.02, -2.125, 0.982, 0.794),
    "NLM_H_0.75"  = function(n) r_NLM(n, 0.769, 1.037, -1.115, 1.083, 0.762),
    "NLM_H_0.9"   = function(n) r_NLM(n, -0.071, 0.854, 0.669, 0.714, 0.496),
    
    
   
    
    # ==========================================================================
    # 15. GENERALIZED GAMMA (GG) - Rozkład 4 (Grupy A-B, D-H; brak grupy C)
    # ==========================================================================
    # Grupa A
    "GG_A_0.5"    = function(n) r_GG(n, 2.515, 1.284, 3.443),
    "GG_A_0.75"   = function(n) r_GG(n, 2.363, 1.65, 6.555),
    "GG_A_0.9"    = function(n) r_GG(n, 1.769, 1.713, 11.493),
    # Grupa B
    "GG_B_0.5"    = function(n) r_GG(n, 5.638, 8.346, 5.479),
    "GG_B_0.75"   = function(n) r_GG(n, 5.791, 6.104, 3.653),
    "GG_B_0.9"    = function(n) r_GG(n, 6.587, 5.223, 2.323),
    # Grupa D
    "GG_D_0.5"    = function(n) r_GG(n, 5.502, 3.412, 1.385),
    "GG_D_0.75"   = function(n) r_GG(n, 6.347, 3.307, 1.786),
    "GG_D_0.9"    = function(n) r_GG(n, 4.895, 3.14, 3.589),
    # Grupa E
    "GG_E_0.5"    = function(n) r_GG(n, 7.933, 2.393, 1.142),
    "GG_E_0.75"   = function(n) r_GG(n, 4.213, 2.247, 3.632),
    "GG_E_0.9"    = function(n) r_GG(n, 2.523, 2.227, 11.717),
    # Grupa F
    "GG_F_0.5"    = function(n) r_GG(n, 6.288, 4.685, 0.913),
    "GG_F_0.75"   = function(n) r_GG(n, 7.49, 4.311, 1.411),
    "GG_F_0.9"    = function(n) r_GG(n, 5.95, 3.923, 2.747),
    # Grupa G
    "GG_G_0.5"    = function(n) r_GG(n, 5.977, 2.19, 1.284),
    "GG_G_0.75"   = function(n) r_GG(n, 3.583, 2.048, 4.326),
    "GG_G_0.9"    = function(n) r_GG(n, 2.564, 2.024, 8.354),
    # Grupa H
    "GG_H_0.5"    = function(n) r_GG(n, 10.007, 6.289, 0.805),
    "GG_H_0.75"   = function(n) r_GG(n, 7.935, 5.349, 1.262),
    "GG_H_0.9"    = function(n) r_GG(n, 7.002, 5.125, 1.474),
    
    # ==========================================================================
    # 16. BIMODAL EXPONENTIAL POWER (BEP) - Rozkład 5 (Grupy C-D)
    # ==========================================================================
    # Grupa C
    "BEP_C_0.5"   = function(n) r_BEP(n, 0, 2.114, 1, 0.317),
    "BEP_C_0.75"  = function(n) r_BEP(n, 0.635, 0.998, 1.113, 0.169),
    "BEP_C_0.9"   = function(n) r_BEP(n, 0.227, 1.008, 1.401, 0.229),
    # Grupa D
    "BEP_D_0.5"   = function(n) r_BEP(n, -2.606, 2.55, 5.235, 4.915),
    "BEP_D_0.75"  = function(n) r_BEP(n, -0.66, 1.984, 4.588, 0),
    "BEP_D_0.9"   = function(n) r_BEP(n, -0.036, 1.224, 2.039, 0.387),
    
    # ==========================================================================
    # 17. BIMODAL SYMMETRIC POWER NORMAL (BSPN) - Rozkład 7 (Grupy C-D)
    # ==========================================================================
    # Grupa C
    "BSPN_C_0.5"  = function(n) r_BSPN(n, -5.884),
    "BSPN_C_0.75" = function(n) r_BSPN(n, -1.959),
    "BSPN_C_0.9"  = function(n) r_BSPN(n, -0.16),
    # Grupa D
    "BSPN_D_0.5"  = function(n) r_BSPN(n, 9.796),
    "BSPN_D_0.75" = function(n) r_BSPN(n, 4.276),
    "BSPN_D_0.9"  = function(n) r_BSPN(n, 2.207)
    
  )
}

# ==============================================================================
# 3. TESTY REFERENCYJNE (WSZYSTKIE PRZEKSZTAŁCONE NA PRAWOPRZYDZIELNE: stat > crit)
# ==============================================================================

# 3.1. Shapiro-Wilk (1 - W, aby odrzucać dla dużych wartości)
stat_SW <- function(x) {
  1 - as.numeric(shapiro.test(x)$statistic)
}

# 3.2. Shapiro-Francia (1 - W', korelacja z oczekiwanymi kwantylami normalnymi)
stat_SF <- function(x) {
  n <- length(x)
  x_sorted <- sort(x)
  # Przybliżenie Bloma dla statystyk pozycyjnych (standard dla SF)
  m <- qnorm((1:n - 0.375) / (n + 0.25))
  W_prime <- cor(x_sorted, m)^2
  1 - W_prime
}

# 3.3. Jarque-Bera (czysta statystyka JB)
stat_JB <- function(x) {
  n <- length(x)
  m1 <- mean(x)
  m2 <- mean((x - m1)^2)
  m3 <- mean((x - m1)^3)
  m4 <- mean((x - m1)^4)
  S <- m3 / (m2^(3/2))
  K <- m4 / (m2^2)
  (n / 6) * (S^2 + 0.25 * (K - 3)^2)
}

# 3.4. KS-Lilliefors (D)
stat_KS <- function(x) {
  z <- (x - mean(x)) / sd(x)
  suppressWarnings(as.numeric(ks.test(z, "pnorm")$statistic))
}

# 3.5. Anderson-Darling (A^2 z poprawką Stephensa dla nieznanych parametrów)
stat_AD <- function(x) {
  n <- length(x)
  z <- sort((x - mean(x)) / sd(x))
  p <- pnorm(z)
  # Zabezpieczenie przed log(0) przy skrajnych wartościach odstających
  p <- pmin(pmax(p, 1e-15), 1 - 1e-15)
  i <- 1:n
  A2 <- -n - mean((2 * i - 1) * (log(p) + log(1 - rev(p))))
  A2 * (1 + 0.75 / n + 2.25 / (n^2))
}

# 3.6. Cramér-von Mises (W^2 z poprawką Stephensa)
stat_CvM <- function(x) {
  n <- length(x)
  z <- sort((x - mean(x)) / sd(x))
  p <- pnorm(z)
  i <- 1:n
  W2 <- sum((p - (2 * i - 1) / (2 * n))^2) + 1 / (12 * n)
  W2 * (1 + 0.5 / n)
}

# 3.7. Watson (U^2 - modyfikacja CvM niezmiennicza na przesunięcie)
stat_Watson <- function(x) {
  n <- length(x)
  z <- sort((x - mean(x)) / sd(x))
  p <- pnorm(z)
  i <- 1:n
  W2 <- sum((p - (2 * i - 1) / (2 * n))^2) + 1 / (12 * n)
  W2 - n * (mean(p) - 0.5)^2
}

# 3.8. Kuiper (V = D+ + D-)
stat_Kuiper <- function(x) {
  n <- length(x)
  z <- sort((x - mean(x)) / sd(x))
  p <- pnorm(z)
  i <- 1:n
  D_plus  <- max(i / n - p)
  D_minus <- max(p - (i - 1) / n)
  D_plus + D_minus
}


# ==============================================================================
# 4. UNIWERSALNY SILNIK SYMULACYJNY I ZAPIS DO CSV
# ==============================================================================

save_results <- function(res_mat, filename, sig_level, n, M_crit, M_power) {
  meta_line <- sprintf(
    "sig=;%g;; n=;%d;; Mcrit=;%d;; Mpower=;%d",
    sig_level, n, M_crit, M_power
  )
  writeLines(meta_line, con = filename)
  
  df_out <- cbind(
    Rozklad = rownames(res_mat),
    as.data.frame(round(res_mat, 4))
  )
  
  suppressWarnings(
    write.table(
      df_out, file = filename, sep = ";", dec = ".",
      row.names = FALSE, col.names = TRUE, append = TRUE
    )
  )
}

# custom_tests: nazwana lista funkcji postaci function(x) -> statystyka testowa
# Zakłada odrzucenie H0 dla dużych wartości statystyki (stat > crit_val)
run_power_benchmark <- function(custom_tests, n, sig_level, M_crit, M_power, 
                                output_file, cache_file) {
  
  if (file.exists(output_file)) {
    stop("Plik już istnieje: ", output_file)
  }
  
  # Automatyczne utworzenie folderów docelowych (np. wyniki_mocy/ oraz CV/)
  dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
  dir.create(dirname(cache_file), showWarnings = FALSE, recursive = TRUE)
  
  alternatives <- get_publication_alternatives()
  
  ref_tests <- list(
    "Shapiro-Wilk"     = stat_SW,
    "Shapiro-Francia"  = stat_SF,
    "Jarque-Bera"      = stat_JB,
    "KS-Lilliefors"    = stat_KS,
    "Anderson-Darling" = stat_AD,
    "Cramer-von-Mises" = stat_CvM,
    "Watson"           = stat_Watson,
    "Kuiper"           = stat_Kuiper
  )
  
  all_tests <- c(custom_tests, ref_tests)
  col_names <- names(all_tests)
  
  results <- matrix(NA_real_, nrow = length(alternatives), ncol = length(col_names))
  rownames(results) <- names(alternatives)
  colnames(results) <- col_names
  
  cat("\n=== ROZPOCZYNAM SYMULACJE MOCY ===\n")
  total_start <- Sys.time()
  
  for (j in seq_along(all_tests)) {
    t_name <- names(all_tests)[j]
    stat_fn <- all_tests[[j]]
    test_start <- Sys.time()
    
    cat(sprintf("\n[%d/%d] Test: %s | Start: %s\n", 
                j, length(all_tests), t_name, format(test_start, "%H:%M:%S")))
    
    crit <- get_or_compute_crit(
      test_name = t_name,
      stat_fn = stat_fn,
      n = n,
      sig_level = sig_level,
      M_crit = M_crit,
      cache_file = cache_file
    )
    
    for (i in seq_along(alternatives)) {
      rejections <- replicate(M_power, stat_fn(alternatives[[i]](n)) > crit)
      results[i, t_name] <- mean(rejections)
    }
    save_results(results, output_file, sig_level, n, M_crit, M_power)
    
    test_end <- Sys.time()
    elapsed <- as.numeric(difftime(test_end, test_start, units = "secs"))
    cat(sprintf("[%d/%d] Zakończono: %s | Godzina: %s (czas trwania: %.1f s)\n", 
                j, length(all_tests), t_name, format(test_end, "%H:%M:%S"), elapsed))
  }
  
  total_elapsed <- as.numeric(difftime(Sys.time(), total_start, units = "mins"))
  cat(sprintf("\nZakończono całość o %s (łączny czas: %.2f min). Wyniki w: %s\n\n", 
              format(Sys.time(), "%H:%M:%S"), total_elapsed, output_file))
  #print(round(results, 4))
  invisible(results)
}





# Pomocnicza funkcja wymuszająca usunięcie folderu blokady na Windows/Dropbox
remove_lock_dir <- function(lock_dir) {
  if (!dir.exists(lock_dir)) return(invisible(TRUE))
  
  # Próba bezpośredniego usunięcia z force = TRUE
  suppressWarnings(unlink(lock_dir, recursive = TRUE, force = TRUE))
  
  # Jeśli Dropbox/Windows chwilowo trzyma uchwyt, odczekaj 0.1 s i ponów
  if (dir.exists(lock_dir)) {
    Sys.sleep(0.1)
    suppressWarnings(unlink(lock_dir, recursive = TRUE, force = TRUE))
  }
  invisible(!dir.exists(lock_dir))
}

with_file_lock <- function(target_file, action_fn, wait_sec = 5, max_retries = 6, stale_sec = 30) {
  parent_dir <- dirname(target_file)
  if (!dir.exists(parent_dir)) {
    dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  lock_dir <- paste0(target_file, ".lock")
  
  for (attempt in seq_len(max_retries)) {
    # Usuń osieroconą blokadę starszą niż stale_sec sekund
    if (dir.exists(lock_dir)) {
      lock_age <- as.numeric(difftime(Sys.time(), file.info(lock_dir)$mtime, units = "secs"))
      if (!is.na(lock_age) && lock_age > stale_sec) {
        remove_lock_dir(lock_dir)
      }
    }
    
    # Próba założenia blokady
    if (suppressWarnings(dir.create(lock_dir))) {
      # Zabezpieczenie na wypadek błędu wewnątrz action_fn
      on.exit(remove_lock_dir(lock_dir), add = TRUE)
      
      res <- action_fn()
      
      # Jawne, natychmiastowe usunięcie blokady zaraz po odczycie/zapisie
      remove_lock_dir(lock_dir)
      
      return(list(success = TRUE, result = res))
    }
    
    if (attempt < max_retries) {
      Sys.sleep(wait_sec + runif(1, 0, 0.5))
    }
  }
  
  list(success = FALSE, result = NULL)
}

# Pomocnicza funkcja do bezpiecznego wczytania bazy cache
read_crit_cache <- function(cache_file) {
  cache <- read.table(
    cache_file, header = TRUE, sep = ";", dec = ".",
    stringsAsFactors = FALSE, check.names = FALSE
  )
  cache$n         <- as.numeric(cache$n)
  cache$sig_level <- as.numeric(gsub(",", ".", as.character(cache$sig_level)))
  cache$M_crit    <- as.numeric(cache$M_crit)
  cache$crit_val  <- as.numeric(gsub(",", ".", as.character(cache$crit_val)))
  cache
}

get_or_compute_crit <- function(test_name, stat_fn, n, sig_level, M_crit, 
                                cache_file = "critical_values_cache.csv") {
  
  # 1. PRÓBA ODCZYTU Z BAZY
  read_attempt <- with_file_lock(cache_file, function() {
    if (!file.exists(cache_file)) return(NULL)
    
    cache <- read_crit_cache(cache_file)
    
    match_idx <- which(
      cache$Test == test_name &
        cache$n == n &
        abs(cache$sig_level - sig_level) < 1e-12 &
        cache$M_crit == M_crit
    )
    
    if (length(match_idx) > 0) cache$crit_val[match_idx[1]] else NULL
  })
  
  if (read_attempt$success && !is.null(read_attempt$result)) {
    val <- read_attempt$result
    cat(sprintf("Pobrano wartość krytyczną z pliku (%s): %.6f\n", cache_file, val))
    return(val)
  }
  
  if (!read_attempt$success) {
    cat("Plik cache zablokowany przez inny proces — liczę samodzielnie...\n")
  } else {
    cat("Brak wpisu w cache — wyznaczam wartość krytyczną Monte Carlo...\n")
  }
  
  # 2. WYLICZENIE WARTOŚCI KRYTYCZNEJ
  stats_H0 <- replicate(M_crit, stat_fn(rnorm(n)))
  val <- as.numeric(quantile(stats_H0, probs = 1 - sig_level, names = FALSE))
  cat(sprintf("Wyliczona wartość krytyczna: %.6f\n", val))
  
  # 3. PRÓBA DOPISANIA DO BAZY
  write_attempt <- with_file_lock(cache_file, function() {
    already_exists <- FALSE
    if (file.exists(cache_file)) {
      cache <- read_crit_cache(cache_file)
      already_exists <- any(
        cache$Test == test_name &
          cache$n == n &
          abs(cache$sig_level - sig_level) < 1e-12 &
          cache$M_crit == M_crit
      )
    }
    
    if (!already_exists) {
      new_row <- data.frame(
        Test = test_name,
        n = n,
        sig_level = sig_level,
        M_crit = M_crit,
        crit_val = val,
        stringsAsFactors = FALSE
      )
      file_exists <- file.exists(cache_file)
      suppressWarnings(
        write.table(
          new_row, file = cache_file, sep = ";", dec = ".",
          row.names = FALSE, col.names = !file_exists, append = file_exists
        )
      )
      return("SAVED")
    }
    return("SKIPPED_DUPLICATE")
  })
  
  if (write_attempt$success) {
    if (write_attempt$result == "SAVED") {
      cat(sprintf("Zapisano nową wartość krytyczną do: %s\n", cache_file))
    } else {
      cat("Inny proces zdążył już zapisać ten wpis — pomijam duplikat.\n")
    }
  } else {
    cat("Nie udało się uzyskać dostępu do zapisu w cache (plik zajęty) — kontynuuję bez zapisu.\n")
  }
  
  return(val)
}

