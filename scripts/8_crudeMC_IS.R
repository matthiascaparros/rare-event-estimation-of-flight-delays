# Compare crude Monte Carlo and importance sampling on the three joint probabilities
# P(D > c1, A > c2), with the same number of draws N

source("algo/em_student.R")
source("algo/mixture.R")

res <- readRDS("results/fit_log_t_k4_nu6_shift99.rds")
joint_check <- read.csv("results/joint_check.csv")

c1 <- joint_check$c1
c2 <- joint_check$c2
p_mod <- joint_check$p_mod

target_err <- 0.10
N <- ceiling(1 / (target_err^2 * joint_check$level[1]))

est_crude <- se_crude <- est_is <- se_is <- var_ratio <- max_weight <- numeric(3)

set.seed(2005)

for (i in 1:3) {
    a <- log(c(c1[i], c2[i]) + res$shift)

    # Crude Monte Carlo
    z <- rmix_student_t(N, res$p, res$mu, res$Sigma, res$nu)
    h <- (z[,1] > a[1]) & (z[,2] > a[2])
    est_crude[i] <- mean(h)
    se_crude[i] <- sqrt(p_mod[i] * (1 - p_mod[i]) / N)

    # Proposal g = 0.5 f + 0.5 q, weights w = f/g
    p_g <- c(0.5 * res$p, 0.5)
    mu_g <- rbind(res$mu, a)
    Sigma_g <- c(res$Sigma, list(res$Sigma[[length(res$p)]]))

    # Importance sampling. We draw from g and reweight by w = f/g
    z_g <- rmix_student_t(N, p_g, mu_g, Sigma_g, res$nu)
    h_g <- (z_g[,1] > a[1]) & (z_g[,2] > a[2])
    w <- exp(log_dmix_t(z_g, res$p, res$mu, res$Sigma, res$nu)
            - log_dmix_t(z_g, p_g, mu_g, Sigma_g, res$nu))
    est_is[i] <- mean(h_g*w)
    se_is[i] <- sd(h_g*w) / sqrt(N)

    var_ratio[i] <- (p_mod[i] * (1 - p_mod[i])) / var(h_g * w)
    max_weight[i] <- max(w[h_g])
}

mc_vs_is <- data.frame(level = joint_check$level, p_mod = p_mod,
                       est_crude = est_crude, se_crude = se_crude,
                       relative_se_crude = se_crude / p_mod,
                       est_is = est_is, se_is = se_is,
                       relative_se_is = se_is / p_mod,
                       var_ratio = var_ratio, max_weight = max_weight)

cat("\nCrude Monte Carlo vs Importance Sampling\n")
print(mc_vs_is, digits = 5)
write.csv(mc_vs_is, "results/mc_vs_is.csv", row.names = FALSE)
