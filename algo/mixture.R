# Closed-form marginal tail P(Y_j > c) under a bivariate Gaussian mixture (j = 1: Departure, j = 2: Arrivals)
marginal_tail <- function(p, mu, Sigma, c, j) {
    total <- 0
    k <- length(p)
    for (i in 1:k) {
        total   <- total + p[i] * pnorm(c, mu[i,j], sqrt(Sigma[[i]][j,j]), lower.tail = FALSE)
    }
    return(total)
}

# Closed-form marginal tail P(Y_j > c) under a bivariate Student t mixture (j = 1: Departure, j = 2: Arrivals)
marginal_tail_t <- function(p, mu, Sigma, c, j, nu) {
    total <- 0
    k <- length(p)
    for (i in 1:k) {
        thresh <- (c - mu[i,j]) / sqrt(Sigma[[i]][j,j])
        total   <- total + p[i] * pt(thresh, df = nu, lower.tail = FALSE)
    }
    return(total)
}

# Tail table with 95% confidence intervals
tail_table <- function(y, thresh, j, model) {
    n <- nrow(y)
    count <- sapply(thresh, function(c) sum(y[,j] > c))
    obs <- count / n
    se <- sqrt(obs * (1 - obs)/ n)
    table <- data.frame(thresh = thresh, count = count, obs = obs,
            ci_low = obs - 1.96 * se, ci_up = obs + 1.96 * se,
            model = model)
    table$ratio <- table$model / table$obs
    table$in_ci <- table$model >= table$ci_low & table$model <= table$ci_up
    return(table)
}

# Draw of n flights from a bivariate Student t mixture (common df nu); returns an n x 2 matrix
rmix_student_t <- function(n, p, mu, Sigma, nu) {
    k <- length(p)
    component <- sample(1:k, n, replace = TRUE, prob = p)
    z <- matrix(NA, nrow = n, ncol = 2)
    for (i in 1:k) {
        index <- which(component == i)
        z[index,] <- mvtnorm::rmvt(length(index), sigma = Sigma[[i]], df = nu, delta = mu[i,])
    }
    return(z)
}

# Log-density of a bivariate Student t mixture at each row of y
log_dmix_t <- function(y, p, mu, Sigma, nu) {
    n <- nrow(y)
    k <- length(p)
    a <- matrix(NA, nrow = n, ncol = k)
    for (i in 1:k) {
        a[,i] <- log(p[i]) + log_dt2(y, mu[i, ], Sigma[[i]], nu)
    }
    m <- do.call(pmax, as.data.frame(a))
    ll_i <- m + log(rowSums(exp(a - m)))
    return(ll_i)
}

# Importance sampling estimate of P(D > c1, A > c2) under a fitted log-Student t mixture (using N draws)
is_joint_proba <- function(fit, c1, c2, N) {
    a <- log(c(c1, c2) + fit$shift)

    # Proposal g = 0.5 f + 0.5 q, weights w = f/g
    p_g <- c(0.5 * fit$p, 0.5)
    mu_g <- rbind(fit$mu, a)
    Sigma_g <- c(fit$Sigma, list(fit$Sigma[[length(fit$p)]]))

    # Importance sampling. We draw from g and reweight by w = f/g
    z_g <- rmix_student_t(N, p_g, mu_g, Sigma_g, fit$nu)
    h_g <- (z_g[,1] > a[1]) & (z_g[,2] > a[2])
    w <- exp(log_dmix_t(z_g, fit$p, fit$mu, fit$Sigma, fit$nu)
            - log_dmix_t(z_g, p_g, mu_g, Sigma_g, fit$nu))
    return(list(estim = mean(h_g * w), se = sd(h_g * w) / sqrt(N)))
}

# Importance sampling estimates of the three joint probabilities P(D > c1, A > c2), one for each level
p_joint <- function(fit, c1, c2, N) {
    sapply(1:3, function(i) is_joint_proba(fit, c1[i], c2[i], N)$estim)
}