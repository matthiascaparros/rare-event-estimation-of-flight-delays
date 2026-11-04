# Fit a k-component bivariate Gaussian mixture by EM to the JFK delays from several k-means different starts

source("algo/em.R")
source("algo/mixture.R")

data <- read.csv("data/jfk_flights.csv")

y <- as.matrix(data[, c("dep_delay", "arr_delay")])
k <- 4
starts <- 5

fits <- vector("list", starts)
final_ll <- numeric(starts)

time <- system.time({
    for (i in 1:starts) {
        set.seed(i)
        start <- em_start_kmeans(y, k)
        fits[[i]] <- em_fit(y, start$p, start$mu, start$Sigma)
        final_ll[i] <- fits[[i]]$ll
    }
})
print(time)

starts_results <- data.frame(start = 1:starts, ll = final_ll,
    iterations = sapply(fits, function(fit) fit$iterations),
    converged  = sapply(fits, function(fit) fit$converged))
print(starts_results)

best_fit <- fits[[which.max(final_ll)]]

ord <- order(best_fit$mu[, 1])
best_fit$p <- best_fit$p[ord]
best_fit$mu <- best_fit$mu[ord, , drop = FALSE]
best_fit$Sigma <- best_fit$Sigma[ord]
best_fit$r <- best_fit$r[,ord]

print(round(best_fit$p, 3))
print(round(best_fit$mu, 1))
print(lapply(best_fit$Sigma, round, 1))

saveRDS(best_fit, paste0("results/fit_k", k, ".rds"))

data_resume <- readRDS("results/data_resume.rds")

c_quant_dep <- data_resume$quantiles_dep
tail_dep <- data.frame(threshold = c_quant_dep,
    observed  = sapply(c_quant_dep, function(c) mean(y[,1] > c)),
    fitted    = sapply(c_quant_dep,
    function(c) marginal_tail(best_fit$p, best_fit$mu, best_fit$Sigma, c, 1)))
tail_dep$ratio <- tail_dep$fitted / tail_dep$observed
print(tail_dep)

c_quant_arr <- data_resume$quantiles_arr
tail_arr <- data.frame(threshold = c_quant_arr,
    observed  = sapply(c_quant_arr, function(c) mean(y[,2] > c)),
    fitted    = sapply(c_quant_arr,
    function(c) marginal_tail(best_fit$p, best_fit$mu, best_fit$Sigma, c, 2)))
tail_arr$ratio <- tail_arr$fitted / tail_arr$observed
print(tail_arr)

write.csv(tail_dep, paste0("results/tail_dep_K", k, ".csv"), row.names = FALSE)
write.csv(tail_arr, paste0("results/tail_arr_K", k, ".csv"), row.names = FALSE)
