# Fit a k-component bivariate student t mixture by EM to the JFK delays from several k-means different starts

source("algo/em_gauss.R")
source("algo/em_student.R")
source("algo/mixture.R")

data <- read.csv("data/jfk_flights.csv")

y <- as.matrix(data[, c("dep_delay", "arr_delay")])
k <- 2
starts <- 5

data_resume <- readRDS("results/data_resume.rds")

for (nu in c(2, 5, 10)) {
    fits <- vector("list", starts)
    final_ll <- numeric(starts)

    time <- system.time({
        for (i in 1:starts) {
            set.seed(i)
            start <- em_start_kmeans(y, k)
            fits[[i]] <- em_fit_t(y, start$p, start$mu, start$Sigma, nu)
            final_ll[i] <- fits[[i]]$ll
        }
    })
    cat("\nComputation time for all the different starts (s)\n")
    print(time)


    starts_results <- data.frame(start = 1:starts, ll = final_ll,
        iterations = sapply(fits, function(fit) fit$iterations),
        converged  = sapply(fits, function(fit) fit$converged))
    cat("\nLog-likelihood of each start / Number of iterations of the EM / Convergence of the EM\n")
    print(starts_results)

    best_fit <- fits[[which.max(final_ll)]]

    ord <- order(best_fit$mu[, 1])
    best_fit$p <- best_fit$p[ord]
    best_fit$mu <- best_fit$mu[ord, , drop = FALSE]
    best_fit$Sigma <- best_fit$Sigma[ord]
    best_fit$r <- best_fit$r[,ord]

    cat("\nMixing weights\n")
    print(round(best_fit$p, 3))
    cat("\nMeans: Departure delays / Arrival delays\n")
    print(round(best_fit$mu, 1))
    cat("\nScale matrices\n")
    print(lapply(best_fit$Sigma, round, 1))

    saveRDS(best_fit, paste0("results/fit_t_k", k, "_nu", nu, ".rds"))

    c_quant_dep <- data_resume$quantiles_dep
    model_dep <- sapply(c_quant_dep, function(c)
                    marginal_tail_t(best_fit$p, best_fit$mu, best_fit$Sigma, c, 1, nu))
    tail_dep <- tail_table(y, c_quant_dep, 1, model_dep)
    cat("\nTail of Departure delay\n")
    print(tail_dep)

    c_quant_arr <- data_resume$quantiles_arr
    model_arr <- sapply(c_quant_arr, function(c)
                    marginal_tail_t(best_fit$p, best_fit$mu, best_fit$Sigma, c, 2, nu))
    tail_arr <- tail_table(y, c_quant_arr, 2, model_arr)
    cat("\nTail of Arrival delay\n")
    print(tail_arr)

    write.csv(tail_dep, paste0("results/tail_dep_t_k", k, "_nu", nu, ".csv"), row.names = FALSE)
    write.csv(tail_arr, paste0("results/tail_arr_t_k", k, "_nu", nu, ".csv"), row.names = FALSE)
}
