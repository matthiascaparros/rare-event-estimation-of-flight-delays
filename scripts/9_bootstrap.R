source("algo/em_student.R")
source("algo/mixture.R")

res <- readRDS("results/fit_log_t_k4_nu6_shift99.rds")
joint_check <- read.csv("results/joint_check.csv")

c1 <- joint_check$c1
c2 <- joint_check$c2

flights <- read.csv("data/jfk_flights.csv")

n <- nrow(flights)

R <- 50 # 50 first quick result 
N_is <- 10^6

p_joint <- function(fit) {
    sapply(1:3, function(i) is_joint_proba(fit, c1[i], c2[i], N_is)$estim)
}

one_replicate <- function() {
    z_star <- rmix_student_t(n, res$p, res$mu, res$Sigma, res$nu)
    fit_star <- em_fit_t(z_star, res$p, res$mu, res$Sigma, res$nu, tol = 10^(-8))
    ord <- order(fit_star$mu[,1])
    fit_star$p <- fit_star$p[ord]
    fit_star$mu <- fit_star$mu[ord, , drop = FALSE]
    fit_star$Sigma <- fit_star$Sigma[ord]
    fit_star$shift <- res$shift
    return(p_joint(fit_star))
}

set.seed(9)
p_hat <- p_joint(res)
time <- system.time(p_star <- replicate(R, one_replicate()))
cat("\nComputation time of the bootstrap (s)\n")
print(time)
write.csv(t(p_star), "results/bootstrap.csv", row.names = FALSE)

bias_boot <- rowMeans(p_star) - p_hat
se_boot <- apply(p_star, 1, sd)
k_lo <- R * 0.05 / 2
k_hi <- R * (1 - 0.05 / 2)
ci_lo <- sapply(1:3, function(i) sort(p_star[i, ])[k_lo])
ci_hi <- sapply(1:3, function(i) sort(p_star[i, ])[k_hi])

bootstrap_ci <- data.frame(level = joint_check$level, c1 = c1, c2 = c2, p_hat = p_hat,
                            bias_boot = bias_boot, se_boot = se_boot,
                            rel_se_boot = se_boot / p_hat, ci_lo = ci_lo, ci_hi = ci_hi)

cat("\nParametric bootstrap of the joint probabilities\n")
print(bootstrap_ci, digits = 5)
write.csv(bootstrap_ci, "results/bootstrap_ci.csv", row.names = FALSE)
