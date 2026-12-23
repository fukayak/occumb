
        for (m in 1:M_phi) {
            alpha[i, m] <- spec_eff[i, m_phi[m]]
        }
        for (m in 1:M_theta) {
            beta[i, m]  <- spec_eff[i, m_theta[m]]
        }
        for (m in 1:M_psi) {
            gamma[i, m] <- spec_eff[i, m_psi[m]]
        }

        spec_eff[i, 1:M] ~ dmnorm(Mu[1:M], cholesky = Sigma_chol[1:M, 1:M], prec_param = 0)
    }

    # Priors
    for (m in 1:M) {
        Mu[m] ~ dnorm(0, prior_prec)
    }

    # LKJ(1) prior (i.e., uniform prior over correlation matrices), specified for
    # the upper triangular Cholesky factor (rho_chol) of the correlation matrix
    rho_chol[1:M, 1:M] ~ dlkj_corr_cholesky(1, M)

    # Upper triangular Cholesky factor of the covariance matrix:
    # Sigma = t(Sigma_chol) %*% Sigma_chol
    for (m1 in 1:M) {
        for (m2 in 1:M) {
            Sigma_chol[m1, m2] <- rho_chol[m1, m2] * sigma[m2]
        }
    }

    # Correlation coefficients
    for (m1 in 1:(M - 1)) {
        for (m2 in (m1 + 1):M) {
            rho[rho_index[m1, m2]] <- inprod(rho_chol[1:m1, m1], rho_chol[1:m1, m2])
        }
    }

    for (m in 1:M) {
        sigma[m] ~ dunif(0, prior_ulim)
    }

