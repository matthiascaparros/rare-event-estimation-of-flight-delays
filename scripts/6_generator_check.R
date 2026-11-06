# Check the Student t mixture generator against the closed-form marginal tail (exact)
source("algo/mixture.R")

# load the best result from the previous scripts
res <- readRDS("results/fit_log_t_k4_nu6_shift99.rds")

data_resume <- readRDS("results/data_resume.rds")

set.seed(13)

N <- 10^7 # because p ~ 10^(-4)

z <- rmix_student_t(N, res$p, res$mu, res$Sigma, res$nu)

# we come back to y with the inverse transformation
y <- exp(z) - res$shift

# Departure

departure_check <- data.frame(threshold = data_resume$quantiles_dep)

p_simulated_dep <- sapply(departure_check$threshold, function(c) mean(y[,1] > c))
departure_check$p_simulated <- p_simulated_dep

p_exact_dep <- sapply(departure_check$threshold, function(c)
            marginal_tail_t(res$p, res$mu, res$Sigma, log(c+res$shift), 1, res$nu))
departure_check$p_exact <- p_exact_dep

mcse_dep <- sqrt((p_simulated_dep * (1 - p_simulated_dep)) / N)
departure_check$mcse <- mcse_dep

diff_over_mcse_dep <- (p_simulated_dep - p_exact_dep) / mcse_dep
departure_check$diff_over_mcse <- diff_over_mcse_dep

cat("\nGenerator check: departure delays (simulated vs closed-form tail)\n")
print(departure_check)
write.csv(departure_check, "results/generator_check_dep.csv", row.names = FALSE)

# Arrival

arrival_check <- data.frame(threshold = data_resume$quantiles_arr)

p_simulated_arr <- sapply(arrival_check$threshold, function(c) mean(y[,2] > c))
arrival_check$p_simulated <- p_simulated_arr

p_exact_arr <- sapply(arrival_check$threshold, function(c)
            marginal_tail_t(res$p, res$mu, res$Sigma, log(c+res$shift), 2, res$nu))
arrival_check$p_exact <- p_exact_arr

mcse_arr <- sqrt((p_simulated_arr * (1 - p_simulated_arr)) / N)
arrival_check$mcse <- mcse_arr

diff_over_mcse_arr <- (p_simulated_arr - p_exact_arr) / mcse_arr
arrival_check$diff_over_mcse <- diff_over_mcse_arr

cat("\nGenerator check: arrival delays (simulated vs closed-form tail)\n")
# check if |diff_over_mcse| < 2
print(arrival_check)
write.csv(arrival_check, "results/generator_check_arr.csv", row.names = FALSE)