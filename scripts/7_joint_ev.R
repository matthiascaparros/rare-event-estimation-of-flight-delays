# Choose the thresholds c1 and c2 from the fitted model, so that P(D > c1, A > c2) is about
# 10^(-2), 10^(-3) and 10^(-4), and compare these probabilities with the observed proportions

source("algo/mixture.R")

res <- readRDS("results/fit_log_t_k4_nu6_shift99.rds")

data <- read.csv("data/jfk_flights.csv")

y <- as.matrix(data[, c("dep_delay", "arr_delay")])

n <- nrow(y)
N <- 10^7

set.seed(13)

z <- rmix_student_t(N, res$p, res$mu, res$Sigma, res$nu)
y_sim1 <- exp(z) - res$shift 

levels <- c(10^(-2), 10^(-3), 10^(-4))

c1 <- sapply(levels, function(alpha) round(quantile(y_sim1[,1], 1-2*alpha)))
c2 <- sapply(1:3, function(i) round(median(y_sim1[y_sim1[,1] > c1[i], 2])))

set.seed(28)

z <- rmix_student_t(N, res$p, res$mu, res$Sigma, res$nu)
y_sim2 <- exp(z) - res$shift 


p_mod <- sapply(1:3, function(i) mean(y_sim2[,1] > c1[i] & y_sim2[,2] > c2[i]))
mcse_mod <- sqrt((p_mod * (1 - p_mod)) / N)
joint_marg_ratio <- p_mod / sapply(1:3, function(i) mean(y_sim2[,1] > c1[i]))

count <- sapply(1:3, function(i) sum(y[,1] > c1[i] & y[,2] > c2[i]))
obs <- count / n
se <- sqrt(obs * (1 - obs) / n)

joint_check <- data.frame(level = levels, c1 = c1, c2 = c2,
                          p_mod = p_mod, mcse_mod = mcse_mod,
                          joint_marg_ratio = joint_marg_ratio,
                          count = count, obs = obs,
                          ci_low = obs - 1.96 * se, ci_up = obs + 1.96 * se)
joint_check$ratio <- joint_check$p_mod / joint_check$obs
joint_check$in_ci <- (joint_check$p_mod >= joint_check$ci_low) & (joint_check$p_mod <= joint_check$ci_up)

cat("\nJoint event check, simulated model vs observed\n")
print(joint_check, digits = 5)
write.csv(joint_check, "results/joint_check.csv", row.names = FALSE)
