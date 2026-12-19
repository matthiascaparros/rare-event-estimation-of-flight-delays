# The flights are simulated from the fitted model, so the true probabilities are known.
# We then compare the empirical proportion with our model estimator
# (using relative bias and relative RMSE) for two different sample sizes n

source("algo/em_student.R")
source("algo/mixture.R")

res <- readRDS("results/fit_log_t_k4_nu6_shift99.rds")
joint_check <- read.csv("results/joint_check.csv")
flights <- read.csv("data/jfk_flights.csv")

c1 <- joint_check$c1
c2 <- joint_check$c2

n_data <- nrow(flights)
N_is <- 10^5
N <- 200
n_grid <- round(n_data * c(1/12, 1/4))

set.seed(27)

ref <- replicate(10, p_joint(res, c1, c2, 10^6))
p_ref <- rowMeans(ref)
se_ref <- apply(ref, 1, sd) / sqrt(10)

one_replicate <- function(n) {
    z_star <- rmix_student_t(n, res$p, res$mu, res$Sigma, res$nu)
    y_star <- exp(z_star) - res$shift
    empirical_prop <- sapply(1:3, function(i) mean((y_star[,1] > c1[i]) &
                            (y_star[,2] > c2[i])))
    model <- p_joint(em_refit_t(z_star, res), c1, c2, N_is)
    return(c(emp_prop = empirical_prop, model = model))
}

time <- system.time({
    draws <- vector("list", length(n_grid))
    for (j in seq_along(n_grid)) {
        draws[[j]] <- replicate(N, one_replicate(n_grid[j]))
    }
})
cat("\nComputation time of the simulation study (in s)\n")
print(time)
saveRDS(draws, "results/simulation_draws.rds")

summarize_reps <- function(theta, p, se_p) {
    n_mc <- length(theta)
    rel_err <- theta / p - 1
    sq_err <- rel_err^2
    rel_rmse <- sqrt(mean(sq_err))
    c(rel_bias = mean(rel_err),
        rel_bias_se = sqrt(var(rel_err)/ n_mc + (se_p / p)^2),
        rel_rmse = rel_rmse,
        rel_rmse_se = sd(sq_err) / sqrt(n_mc) / (2 *rel_rmse))
}

rows <- list()
for (j in seq_along(n_grid)) {
    for (i in 1:3) {
        for (est in c("emp_prop", "model")) {
            theta <- draws[[j]][paste0(est, i),]
            rows[[length(rows) + 1]] <- data.frame(n = n_grid[j], level = joint_check$level[i],
                                        expected_count = n_grid[j] * p_ref[i], estimator = est,
                                        as.list(summarize_reps(theta, p_ref[i], se_ref[i])),
                                        rel_rmse_binomial = sqrt((1 - p_ref[i]) /(n_grid[j] * p_ref[i])))
        }
    }
}
sim_results <- do.call(rbind, rows)

cat("\nEmpirical proportion vs model estimator of the simulation study\n")
print(sim_results, digits = 5)
write.csv(sim_results, "results/simulation_study.csv", row.names = FALSE)
