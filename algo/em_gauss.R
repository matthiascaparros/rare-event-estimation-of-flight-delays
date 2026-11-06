# log-density of N2(mu, Sigma) for each row of y (normal 2-dimension)
log_dnorm2 <- function(y, mu, Sigma) {
    y <- matrix(y, ncol = 2)
    quad <- mahalanobis(y, center = mu, cov = Sigma)
    return(-log(2 * pi) - 0.5 * log(det(Sigma)) - 0.5 * quad)
} 

# E-step: responsibilities r and log-likelihood ll
e_step <- function(y, p, mu, Sigma) {
    n <- nrow(y)
    k <- length(p)
    a <- matrix(NA, nrow = n, ncol = k)
    for (i in 1:k) {
        a[,i] <- log(p[i]) + log_dnorm2(y, mu[i, ], Sigma[[i]])
    }
    m <- apply(a, 1, max)
    ll_i <- m + log(rowSums(exp(a - m)))
    r <- exp(a - ll_i)
    ll <- sum(ll_i)
    return(list(r = r, ll = ll))
}

# M-step: updated p, mu and Sigma
m_step <- function(y, r) {
    k <- ncol(r)
    n <- colSums(r)
    p <- n / nrow(y)
    mu <- matrix(NA, nrow = k, ncol = 2)
    Sigma <- vector("list", k)
    for (i in 1:k) {
        mu[i,] <- (r[,i] %*% y) / n[i]
        Z <- sweep(y,2,mu[i,])
        Sigma[[i]] <- (t(Z) %*% (Z * r[,i])) / n[i]
    }
    return(list(p = p, mu = mu, Sigma = Sigma))
}

# Starting values for EM using k-means partition turned into "hard" responsibilities
em_start_kmeans <- function(y, k) {
    km <- kmeans(y, centers = k, nstart = 10)
    grp <- km$cluster
    n <- nrow(y)
    r <- matrix(0, nrow = n, ncol = k)
    for (i in 1:k) {
        r[,i] <- as.numeric(grp == i)
    }
    return(m_step(y,r))
} 

# EM for a bivariate Gaussian mixture: alternates E-steps and M-steps until relative change in ll < tol
em_fit <- function(y, p, mu, Sigma, max_it = 1000, tol = 10^(-10)) {
    e <- e_step(y, p, mu, Sigma)
    ll_trace <- c(e$ll)
    cv <- FALSE
    for (it in 1:max_it) {
        m <- m_step(y,e$r)
        p <- m$p
        mu <- m$mu
        Sigma <- m$Sigma
        if (any(p * nrow(y) < 1)) {
            stop("an effective component count is 0")
        }
        if (any(sapply(Sigma, det) < 10^(-10))) {
            stop("a covariance matrix is not positive definite.")
        }
        e <- e_step(y, p, mu, Sigma)
        ll_trace <- c(ll_trace, e$ll)
        if (e$ll - ll_trace[it] < -abs(ll_trace[it]) * 10^(-10)) {
            stop("decreasing log-likelihood")
        }
        if (e$ll - ll_trace[it] < abs(ll_trace[it]) * tol) {
            cv <- TRUE
            break
        }
    }
    if (!cv) {
        warning("EM did not converge")
    }
    return(list(p = p, mu = mu, Sigma = Sigma, r = e$r, ll = e$ll,
                ll_trace = ll_trace, iterations = length(ll_trace) - 1,
                converged = cv))
}