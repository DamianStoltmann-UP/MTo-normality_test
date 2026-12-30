# ==============================================================================
# URUCHOMIENIE SYMULACJI DLA TESTU MTo(alpha, beta)
# ==============================================================================

set.seed(2026)

# Bezpieczne ustawienie katalogu roboczego (działa w RStudio, Background Jobs i Rscript)
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  ctx_path <- rstudioapi::getActiveDocumentContext()$path
  if (nzchar(ctx_path)) setwd(dirname(ctx_path))
}


# Import stałego środowiska
source("benchmark_env.R")

# 1. Konfiguracja
n <- 10
sig_level <- 0.05
M_crit <- 10^6
M_power <- 10^5
test_name <- "MTo"

output_file <- sprintf(
  "wyniki_mocy/%s_sig-%g_n-%d_Mcrit-%d_Mpower-%d.csv",
  test_name, sig_level, n, M_crit, M_power
)

# 2. Definicja statystyki testowej MTo
calc_MTo <- function(x, alpha = 0, beta = 1) {
  n <- length(x)
  z <- sort((x - mean(x)) / sd(x))
  i <- 1:n
  p_i <- (i - alpha) / (n - alpha - beta + 1)
  arg <- (1 + pnorm(z)) / (1 + p_i)
  h_val <- ((arg - 1) / (arg + 1))^2
  mean(h_val)
}


# Zamiana parametrów na listę jednoargumentowych funkcji f(x)
tests_to_run <- lapply(params_list, function(p) {
  force(p)
  function(x) calc_MTo(x, alpha = p[1], beta = p[2])
})

# 4. Uruchomienie całego badania
wyniki <- run_power_benchmark(
  custom_tests = tests_to_run,
  n = n,
  sig_level = sig_level,
  M_crit = M_crit,
  M_power = M_power,
  output_file = output_file,
  cache_file = file.path(getwd(), sprintf("CV/critical_values_cache_%s.csv", test_name))
)
