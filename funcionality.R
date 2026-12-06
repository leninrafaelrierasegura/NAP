supported_rational_orders <- function() {
    tables <- grep("^m_brasil[0-9]+t$", ls(asNamespace("rSPDE")), value = TRUE)
    sort(as.integer(sub("^m_brasil([0-9]+)t$", "\\1", tables)))
}

rational_coefficients <- function(m, beta) {
    stopifnot(length(m) == 1L, is.finite(m), m %in% supported_rational_orders(), length(beta) == 1L, is.finite(beta),
        beta > 0, beta < 1)
    table <- get(paste0("m_brasil", m, "t"), envir = asNamespace("rSPDE"))
    tolerance <- 32 * .Machine$double.eps * max(1, abs(beta))
    index <- which(abs(table$alpha - beta) <= tolerance)
    value <- function(column) {
        if (length(index) == 1L)
            table[[column]][index]
        else stats::approx(table$alpha, table[[column]], xout = beta)$y
    }
    poles <- vapply(paste0("p", seq_len(m)), value, numeric(1))
    residues <- vapply(paste0("r", seq_len(m)), value, numeric(1))
    constant <- value("k")
    if (any(!is.finite(c(poles, residues, constant))) || any(poles >= 0) || any(residues <= 0) || constant < 0 ||
        anyDuplicated(poles))
        stop("BRASIL table at m = ", m, ", beta = ", beta, " requires distinct negative poles, positive residues, and a nonnegative constant.")
    index <- order(poles)
    list(poles = unname(poles[index]), residues = unname(residues[index]), constant = unname(constant), m = as.integer(m),
        beta = beta)
}

reciprocal_rational <- function(y, coefficients) {
    stopifnot(all(is.finite(y)), all(y > 0))
    coefficients$constant + as.numeric((1/outer(y, coefficients$poles, "-")) %*% coefficients$residues)
}

time_step_partial_fractions <- function(coefficients, time_step, scaling) {
    strength <- time_step * scaling
    stopifnot(length(strength) == 1L, is.finite(strength), strength > 0)
    p <- coefficients$poles
    r <- coefficients$residues
    constant <- coefficients$constant
    poles <- numeric(length(p))
    denominator <- function(y) constant + strength + sum(r/(y - p))
    for (i in seq_along(p)) {
        upper <- p[i]
        lower <- if (i == 1L)
            2 * upper
        else p[i - 1L]
        if (i == 1L)
            while (denominator(lower) <= 0) lower <- 2 * lower
        width <- upper - lower
        normalized <- function(t) {
            if (t == 0 && i > 1L)
                return(.Machine$double.xmax)
            if (t == 1)
                return(-.Machine$double.xmax)
            denominator(lower + width * t)
        }
        root <- stats::uniroot(normalized, c(0, 1), tol = 2 * .Machine$double.eps, maxiter = 1000L)$root
        poles[i] <- lower + width * root
    }
    residues <- vapply(poles, function(z) strength/sum(r/(z - p)^2), numeric(1))
    remainder <- constant/(constant + strength)
    stopifnot(all(is.finite(c(poles, residues, remainder))), all(poles < 0), all(residues > 0), remainder >= 0,
        remainder < 1)
    y <- 10^seq(0, 12, length.out = 257L)
    inverse <- reciprocal_rational(y, coefficients)
    expected <- inverse/(inverse + strength)
    actual <- remainder + as.numeric((1/outer(y, poles, "-")) %*% residues)
    reconstruction_error <- max(abs(actual - expected))
    if (reconstruction_error > 2e-12)
        stop("Inaccurate BRASIL time-step partial fractions: ", reconstruction_error)
    list(p = poles, r = residues, k = remainder, reconstruction_error = reconstruction_error)
}

positive_scalar <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
}

shifted_operator <- function(G, C, beta, kappa, gamma_star, m, time_step,
                                    diffusion = 1) {
    gamma <- max(kappa^2, gamma_star)
    L <- G + kappa^2 * C
    mean_factor <- 1 / (1 + time_step * diffusion * kappa^(2 * beta))
    op <- list(C = C, beta = beta, m = m, time_step = time_step, diffusion = diffusion,
               L = L, gamma = gamma, mean_factor = mean_factor)
    if (beta == 1) {
        op$LHS <- C + time_step * diffusion * L
    } else {
        normalized <- L / gamma
        op$coefficients <- rational_coefficients(m, beta)
        transfer <- time_step_partial_fractions(op$coefficients, time_step, diffusion * gamma^beta)
        op$poles <- transfer$p
        op$residues <- transfer$r
        op$remainder <- transfer$k
        op$reconstruction_error <- transfer$reconstruction_error
        op$partial_fraction_terms <- lapply(transfer$p, function(pole) normalized - pole * C)
    }
    op
}

make_time_grid <- function(T_final, target_step) {
    stopifnot(positive_scalar(T_final), positive_scalar(target_step))
    N <- max(1, ceiling(T_final/target_step))
    list(N = N, time_step = T_final/N, times = seq(0, T_final, length.out = N + 1))
}

prepare_reference_error <- function(Psi, reference_C, reference_basis) {
    E <- as.matrix(reference_basis)
    stopifnot(nrow(Psi) == nrow(reference_C), nrow(E) == nrow(Psi))
    metric <- Matrix::forceSymmetric(as(Matrix::Matrix(Matrix::crossprod(Psi, reference_C %*% Psi), sparse = TRUE),
        "CsparseMatrix"))
    weighted_basis <- reference_C %*% E
    cross <- Matrix::crossprod(Psi, weighted_basis)
    exact_gram <- as.matrix(Matrix::crossprod(E, weighted_basis))
    rm(weighted_basis)
    factor <- Matrix::Cholesky(metric, LDL = FALSE)
    projection <- as.matrix(Matrix::solve(factor, cross, system = "A"))
    residual <- E - as.matrix(Psi %*% projection)
    list(metric = metric, projection = projection,
         residual_gram = as.matrix(Matrix::crossprod(residual, reference_C %*% residual)),
         exact_gram = exact_gram)
}

average_sine_forcing <- function(time_seq, A = 1, omega = pi) {
    dt <- diff(time_seq)
    stopifnot(length(time_seq) >= 2L, all(is.finite(time_seq)), all(dt > 0))
    midpoint <- head(time_seq, -1) + dt/2
    z <- omega * dt/2
    sinc_z <- rep(1, length(z))
    nonzero <- z != 0
    sinc_z[nonzero] <- sin(z[nonzero])/z[nonzero]
    averages <- A * sin(omega * midpoint) * sinc_z
    c(0, averages)
}

decayed_sine_convolution <- function(t, rate, A = 1, omega = pi) {
    stopifnot(all(is.finite(t)), all(t >= 0), length(rate) == 1L, is.finite(rate), rate >= 0, is.finite(A), is.finite(omega))
    z <- (rate + (0+1i) * omega) * t
    small <- Mod(z) < 0.5
    answer <- numeric(length(t))
    if (any(small)) {
        zz <- z[small]
        term <- rep(1 + (0+0i), length(zz))
        series <- rep(0 + (0+0i), length(zz))
        for (k in 1:24) {
            term <- term * zz/(k + 1)
            series <- series + term
        }
        answer[small] <- A * exp(-rate * t[small]) * t[small] * Im(series)
    }
    if (any(!small)) {
        tt <- t[!small]
        answer[!small] <- A * Im((exp((0+1i) * omega * tt) - exp(-rate * tt))/(rate + (0+1i) * omega))
    }
    answer
}

compile_sampled_solver <- function(cache_dir=tempdir()) {
    target <- environment(compile_sampled_solver)
    if (!exists("sampled_evolve_cpp", envir=target, inherits=FALSE))
        Rcpp::sourceCpp(code=r"----(
// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppEigen.h>
#include <memory>
#include <vector>
#include <cmath>
#include <limits>
using Eigen::VectorXd;
using Eigen::MatrixXd;
using Eigen::SparseMatrix;
typedef Eigen::SimplicialLLT<SparseMatrix<double> > SmoothFactor;

// [[Rcpp::export]]
Rcpp::List sampled_evolve_cpp(
    const Eigen::MappedSparseMatrix<double>& C_in,
    Rcpp::List matrices, VectorXd residues, double remainder,
    VectorXd initial, VectorXd load, VectorXd forcing,
    MatrixXd projection,
    const Eigen::MappedSparseMatrix<double>& metric_in,
    MatrixXd residual_gram, MatrixXd exact_gram, MatrixXd coefficients,
    Rcpp::IntegerVector target_steps, VectorXd weights,
    double tau, double forcing_mean, bool split_mean, double mean_factor,
    double exact_mass_initial, double exact_mass_rate, bool monitor_mass) {
    Eigen::setNbThreads(1);
    SparseMatrix<double> C=C_in, metric=metric_in;
    const int n=C.rows(), modes=projection.cols();
    // An empty projection means the reference is already on the solver mesh.
    const bool nodal_reference=modes==0;
    const int samples=target_steps.size(), m=residues.size();
    SmoothFactor mass_factor;
    if (remainder!=0) {
        mass_factor.compute(C);
        if (mass_factor.info()!=Eigen::Success)
            Rcpp::stop("Mass factorization failed.");
    }
    std::vector<std::unique_ptr<SmoothFactor> > factors;
    for (int i=0;i<m;++i) {
        SparseMatrix<double> A=Rcpp::as<SparseMatrix<double> >(matrices[i]);
        factors.emplace_back(new SmoothFactor());
        factors.back()->compute(A);
        if (factors.back()->info()!=Eigen::Success)
            Rcpp::stop("Shifted factorization failed.");
    }

    // Advance the centered component and restore the scalar backward Euler mean.
    VectorXd u=initial, rhs(n), next(n);
    const VectorXd c_one=C*VectorXd::Ones(n);
    const double volume=c_one.sum();
    const auto advance = [&](double forcing_value) {
        rhs.noalias()=C*u;
        rhs.noalias()+=tau*load*forcing_value;
        if (forcing_mean!=0) rhs.noalias()+=tau*forcing_mean*c_one;
        double next_mean=0;
        if (split_mean) {
            const double rhs_mean=rhs.sum()/volume;
            rhs.noalias()-=rhs_mean*c_one;
            next_mean=mean_factor*rhs_mean;
        }
        if (remainder!=0) next=remainder*mass_factor.solve(rhs);
        else next.setZero();
        for (int i=0;i<m;++i)
            next.noalias()+=residues[i]*factors[i]->solve(rhs);
        if (split_mean) {
            const double residual_mean=c_one.dot(next)/volume;
            next.array()+=next_mean-residual_mean;
        }
        u.swap(next);
    };

    // Measure the error at samples sharing the current solver state.
    VectorXd delta(n), metric_product(n), anchor(modes), shift(modes), mean(modes);
    VectorXd centered(modes), deviation(modes), residual_product(modes);
    MatrixXd scatter(modes,modes);
    const auto sampled_squared_error = [&](int first, int last) {
        double value=0;
        if (nodal_reference) {
            for (int q=first;q<last;++q) {
                delta.noalias()=u-coefficients.col(q);
                metric_product.noalias()=metric*delta;
                value+=weights[q]*delta.dot(metric_product);
            }
        } else {
            long double weight_sum=0;
            for (int q=first;q<last;++q) weight_sum+=weights[q];
            const double weight=static_cast<double>(weight_sum);
            anchor=coefficients.col(first);
            shift.setZero();
            for (int q=first;q<last;++q) {
                if ((q & 4095)==0) Rcpp::checkUserInterrupt();
                centered=coefficients.col(q)-anchor;
                shift.noalias()+=(weights[q]/weight)*centered;
            }
            mean=anchor+shift;
            scatter.setZero();
            for (int q=first;q<last;++q) {
                centered=coefficients.col(q)-anchor;
                deviation=std::sqrt(weights[q])*(centered-shift);
                scatter.noalias()+=deviation*deviation.transpose();
            }
            delta.noalias()=u-projection*mean;
            metric_product.noalias()=metric*delta;
            residual_product.noalias()=residual_gram*mean;
            const double variance=exact_gram.cwiseProduct(scatter).sum();
            value=weight*(delta.dot(metric_product)+mean.dot(residual_product))+variance;
        }
        return std::max(value,0.0);
    };

    // The nonzero-mean studies request both mass diagnostics.
    const double load_sum=monitor_mass ? load.sum() : 0;
    const bool exact_mass_checked=monitor_mass && std::isfinite(exact_mass_initial) && std::isfinite(exact_mass_rate);
    double expected_mass=c_one.dot(initial), max_mass_error=0;
    double max_exact_mass_error=exact_mass_checked ? std::abs(expected_mass-exact_mass_initial) : NA_REAL;
    const auto measure_mass = [&](int step) {
        expected_mass=mean_factor*(expected_mass+tau*(load_sum*forcing[step]+forcing_mean*volume));
        const double mass=c_one.dot(u);
        max_mass_error=std::max(max_mass_error,std::abs(mass-expected_mass));
        if (exact_mass_checked) {
            const double exact_mass=exact_mass_initial+exact_mass_rate*(step*tau);
            max_exact_mass_error=std::max(max_exact_mass_error,std::abs(mass-exact_mass));
        }
    };

    int step=0, first=0;
    double total=0, compensation=0;
    while (first<samples) {
        const int goal=target_steps[first];
        while (step<goal) {
            if ((step & 4095)==0) Rcpp::checkUserInterrupt();
            advance(forcing[++step]);
            if (monitor_mass) measure_mass(step);
        }
        int last=first+1;
        while (last<samples && target_steps[last]==goal) ++last;
        const double adjusted=sampled_squared_error(first,last)-compensation;
        const double updated=total+adjusted;
        compensation=(updated-total)-adjusted;
        total=updated;
        first=last;
    }
    if (!std::isfinite(total)) Rcpp::stop("The accumulated squared error is not finite.");
    return Rcpp::List::create(Rcpp::Named("error")=std::sqrt(total),
        Rcpp::Named("final_state")=u, Rcpp::Named("solver_steps")=step,
        Rcpp::Named("max_mass_error")=max_mass_error,
        Rcpp::Named("max_exact_mass_error")=max_exact_mass_error,
        Rcpp::Named("exact_mass_checked")=exact_mass_checked,
        Rcpp::Named("final_mass")=c_one.dot(u),
        Rcpp::Named("mass_checked")=monitor_mass);
}
)----", env=target, cacheDir=cache_dir, showOutput=FALSE, verbose=FALSE)
    invisible(TRUE)
}

solve_evolution <- function(op, grid, initial, load, forcing, reference_grid,
                                 coefficients, projection = NULL, forcing_mean=0,
                                 split_mean=TRUE, exact_mass_initial=NA_real_, exact_mass_rate=NA_real_,
                                 monitor_mass = is.finite(exact_mass_initial) && is.finite(exact_mass_rate)) {
    mean_factor <- if (split_mean) op$mean_factor else 1
    nodal_reference <- is.null(projection)
    stopifnot(isTRUE(all.equal(grid$time_step, op$time_step)),
              reference_grid$times[1L] == grid$times[1L],
              tail(reference_grid$times, 1L) == tail(grid$times, 1L))
    times <- reference_grid$times[-1L]
    weights <- diff(reference_grid$times)
    coef <- as.matrix(coefficients(times))
    targets <- as.integer(findInterval(times,grid$times,left.open=TRUE))
    stopifnot(length(initial) == nrow(op$C), length(load) == length(initial),
              length(forcing) == length(grid$times), ncol(coef) == length(times),
              all(is.finite(weights) & weights > 0), targets[1L] >= 1L,
              tail(targets, 1L) == grid$N)
    compile_sampled_solver()
    matrices <- if(op$beta==1) list(op$LHS) else op$partial_fraction_terms
    residues <- if(op$beta==1) 1 else op$residues
    remainder <- if(op$beta==1) 0 else op$remainder
    general <- function(x) methods::as(methods::as(x,"generalMatrix"),"CsparseMatrix")
    if (nodal_reference) {
        empty <- matrix(0, 0, 0)
        projection <- list(projection = matrix(0, length(initial), 0), metric = op$C,
                           residual_gram = empty, exact_gram = empty)
    }
    stopifnot(nrow(projection$projection) == length(initial),
              identical(dim(projection$metric), dim(op$C)),
              nrow(coef) == if (nodal_reference) length(initial) else ncol(projection$projection))
    sampled_evolve_cpp(general(op$C),lapply(matrices,general),residues,remainder,
        as.numeric(initial),as.numeric(load),as.numeric(forcing),projection$projection,
        general(projection$metric),projection$residual_gram,projection$exact_gram,coef,
        targets,weights,grid$time_step,forcing_mean,split_mean,mean_factor,
        exact_mass_initial,exact_mass_rate,monitor_mass)
}

gauss_legendre <- function(order = 10L) {
    stopifnot(positive_scalar(order), order == floor(order), order >= 2)
    j <- seq_len(order - 1L)
    J <- matrix(0, order, order)
    J[cbind(j, j + 1L)] <- J[cbind(j + 1L, j)] <- j/sqrt(4*j^2 - 1)
    ee <- eigen(J, symmetric = TRUE)
    ii <- order(ee$values)
    list(x = ee$values[ii], w = 2 * ee$vectors[1L, ii]^2)
}

assemble_load <- function(mesh, fun, quadrature = gauss_legendre()) {
    out <- numeric(nrow(mesh$C))
    for (j in seq_len(nrow(mesh$elements))) {
        e <- mesh$elements[j, ]
        s <- (quadrature$x + 1)/2
        x <- e$a + (e$b - e$a) * s
        values <- rep_len(fun(e$edge, x), length(x))
        stopifnot(all(is.finite(values)))
        w <- quadrature$w * (e$b - e$a)/2
        out[e$left] <- out[e$left] + sum(w * values * (1-s))
        out[e$right] <- out[e$right] + sum(w * values * s)
    }
    out
}

first_loop_sine <- function(edge, x) if (edge == 2L) sin(2*pi*x) else rep(0, length(x))

tadpole_data <- function(mesh) {
    c_one <- as.numeric(mesh$C %*% rep(1, nrow(mesh$C)))
    phi_load <- assemble_load(mesh, first_loop_sine)
    # Enforce the analytically known zero integral at quadrature roundoff.
    phi_load <- phi_load - sum(phi_load)/sum(c_one) * c_one
    initial_load <- spatial_load <- c_one + phi_load
    initial <- as.numeric(Matrix::solve(mesh$C, initial_load))
    list(mesh = mesh, C = mesh$C, G = mesh$G, initial = initial,
         initial_load = initial_load, spatial_load = spatial_load, phi_load = phi_load)
}

l2_norm <- function(C, u) {
    sqrt(max(0, sum(u * as.numeric(C %*% u))))
}

discrete_spectrum <- function(C, G, kappa = 0, max_dimension = 1200L) {
    n <- nrow(C)
    stopifnot(positive_scalar(max_dimension), n >= 2L,
              n <= max_dimension, n == ncol(C), identical(dim(C), dim(G)))
    # Twenty dense n-by-n arrays is a conservative peak-storage estimate.
    estimated_dense_mib <- 20 * 8 * as.double(n)^2/1024^2
    R <- chol(as.matrix(C))
    Rinv <- backsolve(R, diag(n))
    S <- crossprod(Rinv, as.matrix(G) %*% Rinv)
    c_one <- as.numeric(C %*% rep(1, n))
    volume <- sum(c_one)
    z <- as.numeric(R %*% rep(1, n))/sqrt(volume)
    W <- qr.Q(qr(matrix(z, ncol = 1L)), complete = TRUE)[, -1L, drop = FALSE]
    reduced <- crossprod(W, S %*% W)
    ee <- eigen((reduced + t(reduced))/2, symmetric = TRUE)
    ii <- order(ee$values)
    stopifnot(all(is.finite(ee$values)), all(ee$values > 0))
    unshifted <- c(0, ee$values[ii])
    values <- unshifted + kappa^2
    V <- cbind(rep(1/sqrt(volume), n),
               backsolve(R, W %*% ee$vectors[, ii, drop = FALSE]))
    GV <- as.matrix(G %*% V)
    CV <- as.matrix(C %*% V)
    residual <- GV - sweep(CV, 2L, unshifted, `*`)
    denominator <- Matrix::norm(G, "I") * sqrt(colSums(V^2)) +
                   unshifted * sqrt(colSums(CV^2))
    relative_residual <- max(sqrt(colSums(residual^2))/pmax(denominator, 1))
    orthogonality <- max(abs(crossprod(V, CV) - diag(n)))
    if (relative_residual > 1e-10 || orthogonality > 1e-10)
        stop("FEM eigensystem failed residual/orthogonality checks.")
    list(values = values, vectors = V, diagnostics = data.frame(
        dimension = n, positive_gap = unshifted[2L], eigenvalue_min = min(values),
        eigenvalue_max = max(values), relative_residual = relative_residual,
        C_orthogonality_error = orthogonality, estimated_dense_mib = estimated_dense_mib))
}

mode_table <- function(max_mode = 21L) {
    table <- data.frame(k = 0L, kind = "constant")
    for (k in seq_len(max_mode)) {
        table <- rbind(table, data.frame(k = k, kind = "phi"))
        if (k %% 2L == 0L) table <- rbind(table, data.frame(k = k, kind = "psi"))
    }
    table[seq_len(max_mode), ]
}

mode_trig <- function(mode, edge) {
    k <- mode$k
    A <- B <- 0
    if (k==0L) A <- 1/sqrt(3)
    else if (mode$kind=="psi") A <- (if (edge==1L) (-1)^(k/2) else 1)/sqrt(3/2)
    else {
        normalization <- if (k%%2L==1L) sqrt(3) else 1
        if (edge==1L) A <- -2*sinpi(k/2)/normalization else B <- 1/normalization
    }
    c(A=A, B=B)
}

mode_basis <- function(locations, modes) {
    table <- mode_table(max(modes))
    vapply(modes, function(j) {
        out <- numeric(nrow(locations))
        for (edge in 1:2) {
            ids <- which(locations[,1L]==edge)
            x <- locations[ids,2L]*c(1,2)[edge]
            ab <- mode_trig(table[j,],edge)
            out[ids] <- ab[1L]*cos(table$k[j]*pi*x/2) + ab[2L]*sin(table$k[j]*pi*x/2)
        }
        out
    }, numeric(nrow(locations)))
}

trig_hat_pair <- function(a,b,w,A,B) {
    h <- b-a
    z <- w*h/2
    theta <- w*(a+b)/2
    S <- Q <- numeric(length(z))
    small <- abs(z)<0.001
    S[small] <- 1-z[small]^2/6+z[small]^4/120-z[small]^6/5040
    Q[small] <- z[small]/3-z[small]^3/30+z[small]^5/840-z[small]^7/45360
    S[!small] <- sin(z[!small])/z[!small]
    Q[!small] <- (sin(z[!small])-z[!small]*cos(z[!small]))/z[!small]^2
    v <- A*cos(theta)+B*sin(theta)
    q <- A*sin(theta)-B*cos(theta)
    cbind(h/2*(S*v+Q*q), h/2*(S*v-Q*q))
}

mode_load <- function(mesh, j) {
    mode <- mode_table(j)[j,]
    elements <- mesh$elements
    pair <- matrix(0,nrow(elements),2L)
    for (edge in 1:2) {
        ids <- which(elements$edge==edge)
        ab <- mode_trig(mode,edge)
        pair[ids,] <- trig_hat_pair(elements$a[ids],elements$b[ids],
                                         mode$k*pi/2,ab[1L],ab[2L])
    }
    summed <- rowsum(c(pair[,1L],pair[,2L]), c(elements$left,elements$right), reorder=FALSE)
    load <- numeric(nrow(mesh$C))
    load[as.integer(rownames(summed))] <- summed[,1L]
    if (mode$k>0) {
        c_one <- as.numeric(mesh$C %*% rep(1,nrow(mesh$C)))
        load <- load-sum(load)/sum(c_one)*c_one
    }
    load
}

smooth_data <- function(mesh, initial_modes=c(5L,6L,8:21), initial_amplitude=10,
                               forcing_amplitude=10, initial_mean=0, forcing_mean=0) {
    stopifnot(length(initial_modes)>=1L, !anyDuplicated(initial_modes),
              all(initial_modes>=2L), all(initial_modes==as.integer(initial_modes)),
              all(is.finite(c(initial_amplitude,forcing_amplitude,initial_mean,forcing_mean))))
    C <- mesh$C
    c_one <- as.numeric(C %*% rep(1,nrow(C)))
    loads <- vapply(initial_modes,function(j) mode_load(mesh,j),numeric(nrow(C)))
    b0 <- initial_mean*c_one+initial_amplitude/sqrt(length(initial_modes))*rowSums(loads)
    initial <- as.numeric(Matrix::solve(C,b0))
    list(mesh=mesh, C=C, G=mesh$G, initial=initial,
         spatial_load=forcing_amplitude*mode_load(mesh,7L),
         initial_modes=initial_modes, initial_amplitude=initial_amplitude,
         forcing_amplitude=forcing_amplitude, initial_mean=initial_mean, forcing_mean=forcing_mean)
}

smooth_reference <- function(locations, data, alpha, diffusion, A = 1, omega = pi,
                                    basis = NULL, kappa = 0) {
    modes <- sort(unique(c(data$initial_modes, 7L)))
    include_mean <- data$initial_mean != 0 || data$forcing_mean != 0
    if (is.null(basis)) {
        basis <- mode_basis(locations, modes)
        if (include_mean) basis <- cbind(basis, 1)
    }
    table <- mode_table(max(modes))
    rates <- diffusion * (kappa^2 + (table$k[modes] * pi / 2)^2)^(alpha / 2)
    mean_rate <- diffusion * kappa^alpha
    initial <- data$initial_amplitude / sqrt(length(data$initial_modes)) *
        (modes %in% data$initial_modes)

    forcing_row <- match(7L, modes)
    coefficients <- function(t) {
        out <- matrix(0, nrow = length(rates), ncol = length(t))
        for (j in seq_along(rates))
            out[j, ] <- initial[j] * exp(-rates[j] * t)
        out[forcing_row, ] <- out[forcing_row, ] + data$forcing_amplitude *
            decayed_sine_convolution(t, rates[forcing_row], A, omega)
        if (!include_mean) return(out)
        mean <- if (mean_rate == 0) data$initial_mean + data$forcing_mean * t
                else data$initial_mean * exp(-mean_rate * t) -
                    data$forcing_mean * expm1(-mean_rate * t) / mean_rate
        rbind(out, mean)
    }
    list(basis = basis, coefficients = coefficients, rates = rates)
}

sampled_mean_error <- function(grid, ref_grid, forcing_mean, graph_length = 3) {
    times <- ref_grid$times[-1L]
    steps <- findInterval(times, grid$times, left.open = TRUE)
    difference <- forcing_mean * (grid$times[steps + 1L] - times)
    graph_length * sum(diff(ref_grid$times) * difference^2)
}

map_cases <- function(cases, FUN, workers = 1L) {
    run <- function(case) tryCatch(list(value = FUN(case)),
        error = function(e) list(error = conditionMessage(e)))
    values <- if (workers > 1L && length(cases) > 1L && .Platform$OS.type == "unix") {
        parallel::mclapply(cases, run, mc.cores = min(workers, length(cases)), mc.preschedule = FALSE)
    } else lapply(cases, run)

    failed <- which(vapply(values, function(result) !is.list(result) || !is.null(result$error), logical(1)))
    if (length(failed)) {
        result <- values[[failed[1L]]]
        detail <- if (is.list(result)) result$error else as.character(result)
        stop("Experiment case ", failed[1L], " failed: ", paste(detail, collapse = " "), call. = FALSE)
    }
    lapply(values, `[[`, "value")
}

discrete_be_coefficients <- function(data,spectrum,grid,alpha,diffusion,A=1,omega=pi) {
    V <- spectrum$vectors
    y <- as.numeric(Matrix::crossprod(V,data$C %*% data$initial))
    f <- as.numeric(Matrix::crossprod(V,data$spatial_load))
    c_one <- as.numeric(data$C %*% rep(1,nrow(data$C)))
    fc <- as.numeric(Matrix::crossprod(V,data$forcing_mean*c_one))
    rates <- diffusion*spectrum$values^(alpha/2)
    H <- 1/(1+grid$time_step*rates)
    forcing <- average_sine_forcing(grid$times,A,omega)
    coefficients <- matrix(0,length(y),grid$N+1L); coefficients[,1L] <- y
    for(k in seq_len(grid$N)) {
        y <- H*(y+grid$time_step*(f*forcing[k+1L]+fc))
        coefficients[,k+1L] <- y
    }
    list(coefficients = coefficients, forcing = forcing, modal_load = f,
         modal_constant_load = fc, rates = rates, alpha = alpha, diffusion = diffusion)
}

zero_shift_order_diagnostics <- function(data, spectrum, grid, reference, op, value, alpha) {
    n <- nrow(data$C)
    gamma_star <- op$gamma
    diffusion <- op$diffusion
    m <- op$m
    H <- rep(1,n)
    if(alpha==2) H <- 1/(1+grid$time_step*diffusion*spectrum$values)
    else {
        S <- reciprocal_rational(spectrum$values[-1L]/gamma_star,op$coefficients)
        H[-1L] <- S/(S+grid$time_step*diffusion*gamma_star^(alpha/2))
    }
    y <- reference$coefficients[,1L]; total <- 0
    for(k in seq_len(grid$N)) {
        y <- H*(y+grid$time_step*(reference$modal_load*reference$forcing[k+1L]+reference$modal_constant_load))
        dy <- y-reference$coefficients[,k+1L]
        total <- total+grid$time_step*sum(dy^2)
    }
    modal_error <- sqrt(total)
    gap <- l2_norm(data$C,value$final_state-as.numeric(spectrum$vectors %*% y))
    data.frame(alpha=alpha,m=m,axis=m,error=value$error,product_error=modal_error,
        absolute_error_disagreement=abs(value$error-modal_error),final_state_gap_C=gap,
        max_mass_error=value$max_mass_error,max_exact_mass_error=value$max_exact_mass_error)
}

study_result <- function(result, cfg, notebook_file, started) {
    result$mass_error_definition <- list(
        max_mass_error="maximum absolute mass residual against accumulated discrete recurrence",
        max_exact_mass_error="max over every time node including t0 of abs(1^T C U_k - 3*(initial_mean+forcing_mean*t_k))")
    result$parameters <- cfg
    source_files <- c("funcionality.Rmd", notebook_file)
    result$source_hashes <- setNames(tools::md5sum(here::here(source_files)), source_files)
    result$package_versions <- vapply(c("Matrix", "rSPDE", "Rcpp", "RcppEigen"),
        function(package) as.character(utils::packageVersion(package)), character(1))
    result$elapsed_seconds <- proc.time()[["elapsed"]]-started
    result$generated_at <- format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z",tz="Asia/Riyadh")
    result$error_definition <- if(cfg$study=="m") "isolated discrete BE space-time error"
        else "sampled continuum-reference space-time error, consistent reference mass"
    result
}

gets.graph.tadpole <- function(h) {
    theta <- seq(-pi, pi, length.out = 10000L)
    edges <- list(rbind(c(0, 0), c(1, 0)),
        cbind(1 + 1/pi + cos(theta)/pi, sin(theta)/pi))
    graph <- MetricGraph::metric_graph$new(edges = edges, verbose = 0)
    graph$set_manual_edge_lengths(edge_lengths = c(1, 2))
    graph$build_mesh(h = h)
    graph
}

metricgraph_mesh <- function(graph) {
    points <- graph$mesh$PtE
    lengths <- graph$get_edge_lengths()
    elements <- do.call(rbind, lapply(1:2, function(edge) {
        ids <- which(points[, 1L] == edge)
        ids <- ids[order(points[ids, 2L])]
        x <- c(0, lengths[edge] * points[ids, 2L], lengths[edge])
        nodes <- c(edge, 2L + ids, 2L)
        data.frame(edge = edge, left = head(nodes, -1L), right = tail(nodes, -1L),
                   a = head(x, -1L), b = tail(x, -1L))
    }))
    list(C = graph$mesh$C, G = graph$mesh$G, elements = elements)
}

isolated_rational_rates <- function(eigenvalues, alpha, op) {
    if (alpha == 2) return(op$diffusion * eigenvalues)
    op$diffusion * op$gamma^(alpha / 2) / reciprocal_rational(eigenvalues / op$gamma, op$coefficients)
}

isolated_beta_bracket <- function(m,beta) {
  table <- get(paste0("m_brasil",m,"t"),asNamespace("rSPDE"))
  grid <- table$alpha; tolerance <- 32*.Machine$double.eps*max(1,abs(beta))
  list(exact=any(abs(grid-beta)<=tolerance),lower=max(grid[grid<=beta+tolerance]),
       upper=min(grid[grid>=beta-tolerance]))
}

positive_shift_order_diagnostics <- function(data, spectrum, reference, grid, op, sparse,
                                                    started, excitation_tolerance = 1e-8) {
    m <- op$m
    constant <- 1L
    rates <- reference$rates
    rates[-constant] <- isolated_rational_rates(spectrum$values[-constant], reference$alpha, op)
    mu <- 1/(1 + grid$time_step * rates)
    mu[constant] <- op$mean_factor
    y <- reference$coefficients[, 1L]
    spectral_total <- spectral_compensation <- 0
    for (k in seq_len(grid$N)) {
        forcing <- reference$forcing[k + 1L]
        y <- mu * (y + grid$time_step * reference$modal_load * forcing)
        dy <- reference$coefficients[, k + 1L] - y
        value <- grid$time_step * sum(dy^2)
        adjusted <- value - spectral_compensation
        updated <- spectral_total + adjusted
        spectral_compensation <- (updated - spectral_total) - adjusted
        spectral_total <- updated
    }
    sparse_error <- sparse$error
    product_error <- sqrt(max(0, spectral_total))
    gap <- sparse$final_state - as.numeric(spectrum$vectors %*% y)
    final_gap <- sqrt(max(0, sum(gap * (data$C %*% gap))))
    excited <- abs(reference$coefficients[, 1L]) > excitation_tolerance * max(abs(reference$coefficients[, 1L])) |
        abs(reference$modal_load) > excitation_tolerance * max(abs(reference$modal_load))
    relative_rate_error <- rates/reference$rates - 1
    bracket <- if (reference$alpha == 2)
        list(exact = TRUE, lower = 1, upper = 1)
    else isolated_beta_bracket(m,reference$alpha/2)
    data.frame(alpha = reference$alpha, diffusion = reference$diffusion, m = m, error = sparse_error, product_error = product_error,
        absolute_error_disagreement = abs(sparse_error - product_error), relative_error_disagreement = abs(sparse_error -
            product_error)/max(product_error, .Machine$double.xmin), final_state_gap_C = final_gap, max_relative_rate_error_full = max(abs(relative_rate_error)),
        max_relative_rate_error_excited = if (any(excited))
            max(abs(relative_rate_error[excited]))
        else 0, excited_numerical_modes = sum(excited), coefficient_source = "brasil", coefficient_beta_exact = bracket$exact,
        beta_exact_in_package_table = bracket$exact, beta_table_lower = bracket$lower, beta_table_upper = bracket$upper, elapsed_seconds = proc.time()[["elapsed"]] -
            started)
}

constant_forcing_response <- function(rate,t,N=NULL) {
    if(rate==0) return(1+t)
    log_decay <- if(is.null(N)) -rate*t else -N*log1p(rate*t/N)
    exp(log_decay)-expm1(log_decay)/rate
}

convergence_panel_style <- function(alpha_values) {
    levels <- as.character(alpha_values)
    colors <- setNames(scales::hue_pal()(length(levels)), levels)
    list(
        ggplot2::scale_color_manual(values = colors, limits = levels,
            labels = paste0("$", formatC(alpha_values, format = "f", digits = 1), "$"),
            name = "$\\alpha$", drop = FALSE),
        ggplot2::theme_minimal(base_size = 11, base_family = "serif"),
        ggplot2::theme(plot.title = ggplot2::element_text(size = 12),
            legend.position = "bottom",
            plot.background = ggplot2::element_rect(fill = "white", colour = NA)),
        ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1, byrow = TRUE,
            keywidth = grid::unit(0.65, "cm")))
    )
}

convergence_latex_number <- function(x) {
    exponent <- floor(log10(x))
    sprintf("%g\\cdot10^{%d}", x / 10^exponent, exponent)
}

save_convergence_panel <- function(plot, png_file, pdf_file = NULL) {
    build_dir <- tempfile("rafdmg-panel-")
    dir.create(build_dir)
    on.exit(unlink(build_dir, recursive = TRUE))
    previous <- options(tikzMetricsDictionary = file.path(tempdir(), "rafdmg-tikz-metrics"))
    on.exit(options(previous), add = TRUE)

    tex_file <- file.path(build_dir, "panel.tex")
    tikzDevice::tikz(tex_file, standAlone = TRUE, width = 6.3, height = 4.2,
        documentDeclaration = "\\documentclass[tikz,border=0pt]{standalone}",
        packages = c("\\usepackage{tikz}", "\\usetikzlibrary{calc}",
            "\\usepackage[T1]{fontenc}", "\\usepackage[sc]{mathpazo}", "\\usepackage{amsmath}"))
    tryCatch(print(plot), finally = grDevices::dev.off())

    log_file <- file.path(build_dir, "build.log")
    status <- system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error",
        paste0("-output-directory=", shQuote(build_dir)), shQuote(tex_file)),
        stdout = log_file, stderr = log_file)
    if (status != 0L) stop(paste(tail(readLines(log_file), 20), collapse = "\n"))

    pdf <- file.path(build_dir, "panel.pdf")
    dir.create(dirname(png_file), recursive = TRUE, showWarnings = FALSE)
    status <- system2("pdftoppm", c("-png", "-singlefile", "-r", "300",
        shQuote(pdf), shQuote(tools::file_path_sans_ext(png_file))))
    if (status != 0L) stop("Could not save ", png_file)
    if (!is.null(pdf_file)) {
        dir.create(dirname(pdf_file), recursive = TRUE, showWarnings = FALSE)
        if (!file.copy(pdf, pdf_file, overwrite = TRUE)) stop("Could not save ", pdf_file)
    }
    invisible(png_file)
}

show_saved_png <- function(path) {
    if (isTRUE(getOption("knitr.in.progress"))) {
        return(knitr::include_graphics(path))
    }

    grid::grid.newpage()
    grid::grid.raster(png::readPNG(path))
}
