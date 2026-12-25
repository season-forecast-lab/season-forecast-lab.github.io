# *Market* model with a home advantage of each team (Section 4.1): h + e_i, with the penalty ETA_HOME * sum(e^2). The rest is the *Market* model:
# same values of xi, xi_0 and eta, and the odds of the previous season while J < J_START.
# It also measures how much the home advantage differs between teams according to the odds.
# Writes work/home_<division>.rds        About one minute with 12 cores.
source("validation/common.R", encoding = "UTF-8")
ETA_HOME <- 0.5

# As fit_fast(), with 3 + 3n parameters: mu, h, rho before tanh, a, d, e
fit_home <- function(m, ref_date, xi, n, p0 = NULL) {
  m <- m[!is.na(m$s1), ]; i <- m$i; j <- m$j; w <- exp(-xi * pmax(0, as.numeric(ref_date - m$date)))
  ou <- !is.na(m$su); under <- ifelse(ou, m$su, 0); over <- ifelse(ou, 1 - m$su, 0); k <- seq_len(n); zero <- numeric(n); last <- NULL
  evaluate <- function(p) {
    if (!is.null(last) && identical(last$p, p)) return(last)
    tr <- tanh(p[3]); a <- p[3 + k]; d <- p[3 + n + k]; e <- p[3 + 2 * n + k]
    q <- probs_fast(exp(p[1] + p[2] + e[i] + a[i] - d[j]), exp(p[1] + a[j] - d[i]), 0.2 * tr, deriv = TRUE)
    f <- -sum(w * (m$s1 * log(q$p1) + m$sx * log(q$px) + m$s2 * log(q$p2) + under * log(q$pu) + over * log(1 - q$pu))) + ETA * sum(a^2 + d^2) + ETA_HOME * sum(e^2)
    u1 <- w * m$s1 / q$p1; ux <- w * m$sx / q$px; u2 <- w * m$s2 / q$p2; uu <- w * (under / q$pu - over / (1 - q$pu))
    gh <- u1 * q$d1h + ux * q$dxh + u2 * q$d2h + uu * q$duh; ga <- u1 * q$d1a + ux * q$dxa + u2 * q$d2a + uu * q$dua
    last <<- list(p = p, f = f, g = c(-sum(gh) - sum(ga), -sum(gh), -sum(q$K * (u1 - 2 * ux + u2)) * 0.2 * (1 - tr^2),
      -rowsum(c(gh, ga, zero), c(i, j, k))[, 1] + 2 * ETA * a, rowsum(c(gh, ga, zero), c(j, i, k))[, 1] + 2 * ETA * d, -rowsum(c(gh, zero), c(i, k))[, 1] + 2 * ETA_HOME * e))
    last
  }
  run <- function(p) suppressWarnings(optim(p, function(p) evaluate(p)$f, function(p) evaluate(p)$g, method = "BFGS", control = list(maxit = 1000, reltol = 1e-10)))
  if (is.null(p0)) p0 <- c(log(1.1), 0.2, 0, numeric(3 * n)) else p0[3] <- max(-0.5, min(0.5, p0[3]))
  o <- run(p0); if (abs(o$par[3]) > 2) { p <- o$par; p[3] <- 0; o2 <- run(p); if (o2$value < o$value) o <- o2 }      # rho saturated: see fit_fast()
  o$par
}

# Probabilities (home win, draw) of the matches after each block of a season
one_season <- function(s) {
  m <- matches[[s]]; ix <- index[[s]]$later; before <- filter(matches[[SEASONS[match(s, SEASONS) - 1]]], !is.na(s1)) |> mutate(block = 0)
  teams <- sort(unique(c(m$home, m$away))); all_teams <- c(teams, setdiff(sort(unique(c(before$home, before$away))), teams)); n_all <- length(all_teams)
  a <- bind_rows(before, m) |> mutate(i = match(home, all_teams), j = match(away, all_teams)); r <- matrix(NA_real_, nrow(ix), 2); p0 <- NULL; early0 <- TRUE
  for (b in sort(unique(ix$b))) {
    early <- sum(m$block < b) / (n / 2) < J_START; N <- if (early) n_all else n; if (early != early0) p0 <- NULL; early0 <- early
    u <- if (early) a[a$block <= b, ] else m[m$block <= b, ]; u$su[u$block == b] <- NA                             # the live odds of the next round include 1-X-2 only
    p <- fit_home(u, min(m$date[m$block == b]), if (early) XI_START else XI, N, p0); p0 <- p
    k <- which(ix$b == b); i <- m$i[ix$row[k]]; j <- m$j[ix$row[k]]; A <- p[3 + 1:N]; D <- p[3 + N + 1:N]; E <- p[3 + 2 * N + 1:N]
    y <- probs_fast(exp(p[1] + p[2] + E[i] + A[i] - D[j]), exp(p[1] + A[j] - D[i]), 0.2 * tanh(p[3])); r[k, ] <- cbind(y$p1, y$px)
  }
  r
}

# Home advantage of each team in a season according to the odds: how much better than the fit the odds make it at home than away, in the log of
# the ratio of goal rates (the common part is 2h). Measured in the two halves of the season
home_effect <- function(s) {
  x <- matches[[s]] |> filter(!is.na(s1)); f <- fit_fast(x, max(x$date), 0, n); r <- goal_rates(f, x$i, x$j); l <- implied_rates(x$s1, x$s2, f$rho, r$lh, r$la)
  x$v <- log(l$lh / l$la) - log(r$lh / r$la); x$half <- ifelse(x$date <= median(x$date), 1, 2)
  map_dfr(1:2, function(q) { y <- x[x$half == q, ]; tibble(season = s, half = q, k = seq_len(n), common = 2 * f$h, effect = as.numeric(tapply(y$v, factor(y$i, 1:n), mean)) + as.numeric(tapply(y$v, factor(y$j, 1:n), mean))) })
}

cl <- start_cluster(min(CORES, length(EVAL)))
for (division in divisions_arg()) {
  z <- readRDS(work_file("matches", division)); matches <- z$matches; index <- z$index; n <- z$n
  clusterExport(cl, c("matches", "index", "n", "ETA_HOME", "fit_home"))
  later <- parLapplyLB(cl, rev(EVAL), one_season, chunk.size = 1); names(later) <- rev(EVAL); stopifnot(!anyNA(unlist(later)))
  saveRDS(list(later = later[EVAL], effect = bind_rows(parLapply(cl, SEASONS, home_effect))), work_file("home", division)); message(DIVISIONS[[division]]$name, ": ready")
}
stopCluster(cl)
