# We simulate datasets from the fitted model and we count how many
# 95% normal bootstrap intervals contain the true probability p_ref

source("algo/em_student.R")
source("algo/mixture.R")

res <- readRDS("results/fit_log_t_k4_nu6_shift99.rds")
joint_check <- read.csv("results/joint_check.csv")
flights <- read.csv("data/jfk_flights.csv")

c1 <- joint_check$c1
c2 <- joint_check$c2

n <- round(nrow(flights) / 12) # about one month of flights
N <- 100
R <- 200
N_is <- 10^5 # so the script takes less time and the error is still small

# set the number of cores you want to use. My pc has 8 cores so
# I have set 7 cores in order to keep working with other applications
cores <- if (.Platform$OS.type == "windows") 1 else 7 # mclapply does not work with more than 1 core on Windows

set.seed(27062003)
p_ref <- rowMeans(replicate(10, p_joint(res, c1, c2, 10^6)))

one_replicate <- function(fit) {
    z_star <- rmix_student_t(n, fit$p, fit$mu, fit$Sigma, fit$nu)
    tryCatch(p_joint(em_refit_t(z_star, fit),c1, c2, N_is), error = function(e) rep(NA, 3))
}

one_study <- function(seed) {
    set.seed(seed)
    z <- rmix_student_t(n, res$p, res$mu, res$Sigma, res$nu)
    fit <- em_refit_t(z, res)
    p_hat <- p_joint(fit, c1, c2, N_is)
    p_star <- replicate(R, one_replicate(fit))
    bias_boot <- rowMeans(p_star, na.rm = TRUE) - p_hat
    se_boot <- apply(p_star, 1, sd, na.rm = TRUE)
    return(abs(p_hat - bias_boot - p_ref) <= 1.96 * se_boot)
}

cover <- do.call(cbind, parallel::mclapply(1:N, one_study, mc.cores = cores))
coverage <- rowMeans(cover)

coverage_results <- data.frame(n = n,level = joint_check$level, coverage = coverage,
                                coverage_se = sqrt(coverage * (1 - coverage) / N))

cat("\nCoverage of the 95% normal bootstrap intervals\n")
print(coverage_results, digits = 5)
write.csv(coverage_results, "results/coverage_study.csv", row.names = FALSE)