# We simulate n flights from the fitted model, refit the mixture by EM
# and compute the three joint probabilities again,
# to get their bias, standard error and the 95% intervals

source("algo/em_student.R")
source("algo/mixture.R")

res <- readRDS("results/fit_log_t_k4_nu6_shift99.rds")
joint_check <- read.csv("results/joint_check.csv")

c1 <- joint_check$c1
c2 <- joint_check$c2

flights <- read.csv("data/jfk_flights.csv")

n <- nrow(flights)

R <- 2000
N_is <- 10^6

# set the number of cores you want to use. My pc has 8 cores so
# I have set 7 cores in order to keep working with other applications
cores <- if (.Platform$OS.type == "windows") 1 else 7 # mclapply does not work with more than 1 core on Windows

one_replicate <- function(seed) {
    set.seed(seed)
    z_star <- rmix_student_t(n, res$p, res$mu, res$Sigma, res$nu)
    fit_star <- em_refit_t(z_star, res)
    return(p_joint(fit_star, c1, c2, N_is))
}

set.seed(9)
p_hat <- rowMeans(replicate(10, p_joint(res, c1, c2, N_is)))
time <- system.time(p_star <- do.call(cbind, parallel::mclapply(1:R, one_replicate, mc.cores = cores)))
cat("\nComputation time of the bootstrap (in s)\n")
print(time)
write.csv(t(p_star), "results/bootstrap.csv", row.names = FALSE)

bias_boot <- rowMeans(p_star) - p_hat
se_boot <- apply(p_star, 1, sd)
bias_boot_se <- se_boot / sqrt(R)
k_lo <- R * 0.05 / 2
k_hi <- R * (1 - 0.05 / 2)
ci_lo <- sapply(1:3, function(i) sort(p_star[i, ])[k_lo])
ci_hi <- sapply(1:3, function(i) sort(p_star[i, ])[k_hi])

bootstrap_ci <- data.frame(level = joint_check$level, c1 = c1, c2 = c2, p_hat = p_hat,
                            bias_boot = bias_boot, bias_boot_se = bias_boot_se, se_boot = se_boot,
                            rel_se_boot = se_boot / p_hat, ci_lo = ci_lo, ci_hi = ci_hi)

cat("\nParametric bootstrap of the joint probabilities\n")
print(bootstrap_ci, digits = 5)
write.csv(bootstrap_ci, "results/bootstrap_ci.csv", row.names = FALSE)
