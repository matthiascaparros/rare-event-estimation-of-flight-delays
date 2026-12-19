# log-density of Student t distribution
log_dt2 <- function(y, mu, Sigma, nu) {
    y <- matrix(y, ncol = 2)
    quad <- mahalanobis(y, center = mu, cov = Sigma)
    return(-log(2*pi) - 0.5 * log(det(Sigma)) -((nu + 2) / 2) * log1p(quad / nu))
} 

# E-step: responsibilities r, weights u and log-likelihood ll
e_step_t <- function(y, p, mu, Sigma, nu) {
    n <- nrow(y)
    k <- length(p)
    a <- matrix(NA, nrow = n, ncol = k)
    u <- matrix(NA, nrow = n, ncol = k)
    for (i in 1:k) {
        a[,i] <- log(p[i]) + log_dt2(y, mu[i, ], Sigma[[i]], nu)
        quad <- mahalanobis(y, center = mu[i, ], cov = Sigma[[i]])
        u[,i] <- (nu +2)/(nu + quad)
    }
    m <- do.call(pmax, as.data.frame(a))
    ll_i <- m + log(rowSums(exp(a - m)))
    r <- exp(a - ll_i)
    ll <- sum(ll_i)
    return(list(r = r, u = u, ll = ll))
}

# M-step: updated p, mu and Sigma
m_step_t <- function(y, r, u) {
    k <- ncol(r)
    n <- colSums(r)
    p <- n / nrow(y)
    mu <- matrix(NA, nrow = k, ncol = 2)
    Sigma <- vector("list", k)
    for (i in 1:k) {
        w <- r[,i] * u[,i] 
        mu[i,] <- (w %*% y) / sum(w)
        Z <- sweep(y,2,mu[i,])
        Sigma[[i]] <- (t(Z) %*% (Z * w)) / n[i]
    }
    return(list(p = p, mu = mu, Sigma = Sigma))
}

# EM for a bivariate t mixture: alternates E-steps and M-steps until relative change in ll < tol
em_fit_t <- function(y, p, mu, Sigma, nu, max_it = 1000, tol = 10^(-10)) {
    e <- e_step_t(y, p, mu, Sigma,nu)
    ll_trace <- c(e$ll)
    cv <- FALSE
    for (it in 1:max_it) {
        m <- m_step_t(y,e$r, e$u)
        p <- m$p
        mu <- m$mu
        Sigma <- m$Sigma
        if (any(p * nrow(y) < 1)) {
            stop("an effective component count is 0")
        }
        if (any(sapply(Sigma, det) < 10^(-10))) {
            stop("a covariance matrix is not positive definite.")
        }
        e <- e_step_t(y, p, mu, Sigma,nu)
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
    return(list(p = p, mu = mu, Sigma = Sigma, nu = nu, r = e$r, ll = e$ll,
                ll_trace = ll_trace, iterations = length(ll_trace) - 1,
                converged = cv))
}

# Refit the Student t mixture by EM on the new data z
em_refit_t <- function(z, fit, tol = 10^(-8)) {
    new_fit <- em_fit_t(z, fit$p, fit$mu, fit$Sigma, fit$nu, tol = tol)
    ord <- order(new_fit$mu[,1])
    new_fit$p <- new_fit$p[ord]
    new_fit$mu <- new_fit$mu[ord, , drop = FALSE]
    new_fit$Sigma <- new_fit$Sigma[ord]
    new_fit$shift <- fit$shift
    return(new_fit)
}
