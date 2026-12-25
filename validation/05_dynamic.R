# Dynamic model (Section 4.5): a state-space model of the log-ratio of goal rates implied by the odds, estimated with a Kalman
# filter.   Writes work/dynamic.rds and work/weekly_coefficient.rds.   About 6 minutes with 12 cores.
#   D_k = log(lambda_H / lambda_A) of the 1-X-2 probabilities (rho = 0) = h + s_i - s_j + e;  s_i: random walk, sigma_d per matchday
#   Start of a season: s_i ~ N(phi * strength at the end of the previous season, sigma_z^2). The teams that are new in the division start at
#   the average (previous strength 0). No Elo rating is used.
#   G_k = log(lambda_H * lambda_A) = c + u_i + u_j + e, with the same scheme (it only affects the draws)
# Parameters by maximum likelihood with the seasons before each one (from 2006/07). Same blocks and use of the published odds of
# block b as in 04_forecasts.R.
source("validation/common.R", encoding = "UTF-8")
N_SIM_VAL <- as.integer(Sys.getenv("N_SIM", 4000))

obs <- map_dfr(names(DIVISIONS), function(d) imap_dfr(readRDS(work_file("matches", d))$matches, function(m, s) {
  ok <- !is.na(m$s1); lh <- la <- rep(NA_real_, nrow(m))
  l <- implied_rates(m$s1[ok], m$s2[ok], 0, rep(1.4, sum(ok)), rep(1.1, sum(ok))); lh[ok] <- l$lh; la[ok] <- l$la
  m |> transmute(division = d, season = s, block, home, away, i, j, res, s1, sx, D = log(lh / la), G = log(lh * la)) }))
by_season <- split(obs, list(obs$division, obs$season), sep = "|")

# Filter of one season. sign = -1 (D) or +1 (G); m0, v0: initial mean and variance of the teams; c0, vc: constant (h or c); weekly: coefficient of
# the strengths per matchday (1 in the model of the paper)
kalman <- function(m, y, sign, m0, v0, c0, vc, sd_d, sd_e, sd_c = 0.005, keep = FALSE, weekly = 1) {
  n <- length(m0); x <- c(m0, c0); P <- diag(c(v0, vc)); ll <- 0; before <- 0; played <- 0; states <- list()
  for (b in sort(unique(m$block))) {
    k <- which(m$block == b); J <- played / (n / 2); dJ <- J - before; before <- J; played <- played + length(k)
    if (dJ > 0 && weekly != 1) { w <- c(rep(weekly^dJ, n), 1); x <- x * w; P <- P * outer(w, w) }
    if (dJ > 0) diag(P) <- diag(P) + c(rep(sd_d^2, n), sd_c^2) * dJ
    k <- k[!is.na(y[k])]; nk <- length(k)
    if (nk) {
      H <- matrix(0, nk, n + 1); H[cbind(1:nk, m$i[k])] <- 1; H[cbind(1:nk, m$j[k])] <- sign; H[, n + 1] <- 1
      PH <- P %*% t(H); S <- H %*% PH; diag(S) <- diag(S) + sd_e^2; U <- chol(S); r <- y[k] - drop(H %*% x)
      z <- backsolve(U, r, transpose = TRUE); W <- backsolve(U, t(PH), transpose = TRUE)
      ll <- ll - sum(log(diag(U))) - sum(z^2) / 2 - nk * log(2 * pi) / 2; x <- x + drop(crossprod(W, z)); P <- P - crossprod(W)
    }
    if (keep) states[[as.character(b)]] <- list(m = x, P = P, J = J)
  }
  list(ll = ll, m = x, states = states)
}
# Strengths at the end of each season (diffuse start): known when the next one starts
end_of <- map(by_season, function(m) {
  t <- sort(unique(c(m$home, m$away))); n <- length(t)
  a <- kalman(m, m$D, -1, rep(0, n), rep(0.36, n), 0.35, 0.04, 0.04, 0.10); b <- kalman(m, m$G, 1, rep(0, n), rep(0.02, n), 0.1, 0.25, 0.01, 0.08)
  list(s = setNames(a$m[1:n] - mean(a$m[1:n]), t), u = setNames(b$m[1:n], t), h = a$m[n + 1], c = b$m[n + 1]) })
info <- function(d, s) {
  prev <- SEASONS[match(s, SEASONS) - 1]; m <- by_season[[paste(d, s, sep = "|")]]; t <- sort(unique(c(m$home, m$away)))
  f1 <- end_of[[paste(d, prev, sep = "|")]]; stays <- t %in% names(f1$s)
  list(m = m, teams = t, x = unname(ifelse(stays, f1$s[t], 0)), u = unname(ifelse(stays, f1$u[t], 0)), h = f1$h, c = f1$c)
}
INFO <- list(); for (d in names(DIVISIONS)) for (s in SEASONS[-1]) INFO[[paste(d, s, sep = "|")]] <- info(d, s)

# Parameters: phi, log sigma_z, log sigma_d, log sigma_e
START_D <- list(second = c(0.8, log(c(0.15, 0.04, 0.1))), first = c(0.9, log(c(0.15, 0.035, 0.1))))
START_G <- c(0.7, log(c(0.06, 0.008, 0.07)))
filter_d <- function(th, z, ...) kalman(z$m, z$m$D, -1, th[1] * z$x, rep(exp(2 * th[2]), length(z$x)), z$h, 0.03^2, exp(th[3]), exp(th[4]), ...)
filter_g <- function(th, z, ...) kalman(z$m, z$m$G, 1, th[1] * z$u, rep(exp(2 * th[2]), length(z$u)), z$c, 0.08^2, exp(th[3]), exp(th[4]), ...)
fit_dynamic <- function(d, s) {
  zz <- INFO[paste(d, SEASONS[SEASONS >= "0607" & SEASONS < s], sep = "|")]
  run <- function(f, th0, sd) optim(th0, function(th) {
    v <- tryCatch(-sum(vapply(zz, function(z) f(th, z)$ll, 0)), error = function(e) Inf) + sum(((th - th0) / sd)^2) / 2; if (is.finite(v)) v else 1e6
  }, method = "BFGS", control = list(maxit = 60, reltol = 1e-7))$par
  list(D = run(filter_d, START_D[[d]], c(0.5, 1, 1, 1)), G = run(filter_g, START_G, c(0.5, 1, 1, 1)))
}

one_season <- function(d, s) {
  set.seed(as.integer(s) + 7); th <- fit_dynamic(d, s); z <- INFO[[paste(d, s, sep = "|")]]; m <- z$m; n <- length(z$teams)
  fD <- filter_d(th$D, z, keep = TRUE); fG <- filter_g(th$G, z, keep = TRUE); sd_d <- exp(th$D[3]); sd_e <- exp(th$D[4])
  PH <- c("1" = 3, "X" = 1, "2" = 0)[m$res]; PA <- c("1" = 0, "X" = 1, "2" = 3)[m$res]
  add <- function(k, a, b) as.numeric(rowsum(c(a, b, numeric(n)), c(m$i[k], m$j[k], 1:n)))
  final <- add(seq_len(nrow(m)), PH, PA); grid <- seq(-3, 3, by = 0.02); ng <- length(grid)
  pr <- function(D, g) { q <- probs_fast(exp((g + D) / 2), exp((g - D) / 2), 0); cbind(q$p1, q$px) }
  map_dfr(names(fD$states), function(nb) {
    b <- as.integer(nb); e <- fD$states[[nb]]; eg <- fG$states[[nb]]$m
    pl <- which(m$block < b); own <- which(m$block == b); la <- which(m$block > b); current <- add(pl, PH[pl], PA[pl]); nl <- length(la)
    g <- eg[n + 1] + eg[m$i] + eg[m$j]; Dm <- e$m[n + 1] + e$m[m$i] - e$m[m$j]; R <- tabulate(c(m$i[la], m$j[la]), n)
    po <- cbind(m$s1[own], m$sx[own]); na <- is.na(po[, 1]); if (any(na)) po[na, ] <- pr(Dm[own][na], g[own][na])
    p <- matrix(0, 0, 2)
    if (nl) {      # probabilities averaged over the uncertainty of the match: state + half of the way + noise
      H <- matrix(0, nl, n + 1); H[cbind(1:nl, m$i[la])] <- 1; H[cbind(1:nl, m$j[la])] <- -1; H[, n + 1] <- 1
      v <- rowSums((H %*% e$P) * H) + sd_e^2 + 2 * sd_d^2 * mean(R) / 2
      zq <- c(-1.7320508, 0, 1.7320508); wq <- c(1, 4, 1) / 6; p <- Reduce(`+`, map(1:3, ~ wq[.x] * pr(Dm[la] + zq[.x] * sqrt(v), g[la])))
    }
    q <- rbind(po, p); k <- c(own, la); model <- current + add(k, 3 * q[, 1] + q[, 2], 3 * (1 - q[, 1] - q[, 2]) + q[, 2])
    # Interval: strengths drawn from N(m, P) + mean of the walk over the remaining matches; results drawn
    U <- matrix(runif((length(own) + nl) * N_SIM_VAL), ncol = N_SIM_VAL)
    play <- function(M, k, p1, p12, U) { x1 <- (U < p1) + 0; x12 <- (U < p12) + 0
      r <- rowsum(rbind(x12 + 2 * x1, 3 - 2 * x12 - x1), c(m$i[k], m$j[k])); M[as.integer(rownames(r)), ] <- M[as.integer(rownames(r)), ] + r; M }
    M <- play(matrix(current, n, N_SIM_VAL), own, po[, 1], po[, 1] + po[, 2], U[seq_along(own), , drop = FALSE])
    if (nl) {
      dev <- t(chol(e$P[1:n, 1:n] + diag(1e-10, n))) %*% matrix(rnorm(n * N_SIM_VAL), n) + change_sd(R, sd_d, 0) * matrix(rnorm(n * N_SIM_VAL), n)
      D <- Dm[la] + dev[m$i[la], , drop = FALSE] - dev[m$j[la], , drop = FALSE]
      T1 <- pr(rep(grid, each = nl), rep(g[la], ng)); ix <- pmin(pmax(round((D - grid[1]) / 0.02), 0), ng - 1); ix <- seq_len(nl) + nl * ix
      M <- play(M, la, matrix(T1[ix, 1], nl), matrix(T1[ix, 1] + T1[ix, 2], nl), U[length(own) + 1:nl, , drop = FALSE])
    }
    qq <- apply(M, 1, quantile, c(.05, .95), names = FALSE)
    tibble(division = d, season = s, b, J = e$J, team = z$teams, final, dynamic = model, p05 = qq[1, ], p95 = qq[2, ])
  })
}
todo <- expand_grid(d = names(DIVISIONS), s = rev(EVAL)); cl <- start_cluster()
clusterExport(cl, c("N_SIM_VAL", "INFO", "START_D", "START_G", "kalman", "filter_d", "filter_g", "fit_dynamic", "one_season"))
r <- bind_rows(clusterMap(cl, one_season, todo$d, todo$s, .scheduling = "dynamic")); stopCluster(cl)
saveRDS(r, work_file("dynamic"))

# Weekly coefficient on the strengths of Lopez, Matthews and Baumer (2018), estimated together with the other parameters for each season
weekly_coefficient <- function(d, s) {
  zz <- INFO[paste(d, SEASONS[SEASONS >= "0607" & SEASONS < s], sep = "|")]; th0 <- c(START_D[[d]], 0); sd <- c(0.5, 1, 1, 1, 50)      # 1 + th[5] / 100, practically without prior
  th <- optim(th0, function(th) { v <- tryCatch(-sum(vapply(zz, function(z) filter_d(th[1:4], z, weekly = 1 + th[5] / 100)$ll, 0)), error = function(e) Inf) + sum(((th - th0) / sd)^2) / 2; if (is.finite(v)) v else 1e6 },
              method = "BFGS", control = list(maxit = 60, reltol = 1e-9))$par
  tibble(division = d, season = s, weekly_coefficient = 1 + th[5] / 100, phi = th[1])
}
cl <- start_cluster(); clusterExport(cl, c("INFO", "START_D", "kalman", "filter_d", "weekly_coefficient"))
w <- bind_rows(clusterMap(cl, weekly_coefficient, todo$d, todo$s, .scheduling = "dynamic")) |> arrange(division, season); stopCluster(cl); saveRDS(w, work_file("weekly_coefficient"))
r |> group_by(division) |> summarise(error = mean(abs(dynamic - final)), coverage = mean(final >= p05 & final <= p95)) |> print()
