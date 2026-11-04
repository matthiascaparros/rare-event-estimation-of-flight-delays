# Closed-form marginal tail P(Y_j > c) under a bivariate Gaussian mixture (j = 1: Departure, j = 2: Arrivals)
marginal_tail <- function(p, mu, Sigma, c, j) {
    total <- 0
    k <- length(p)
    for (i in 1:k) {
        total   <- total + p[i] * pnorm(c, mu[i,j], sqrt(Sigma[[i]][j,j]), lower.tail = FALSE)
    }
    return(total)
}