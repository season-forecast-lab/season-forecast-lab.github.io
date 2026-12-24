# Goal-based model used for comparison (Sections 5.3 and 6.1): a Dixon-Coles model fitted to the scores of both divisions together, in
# the season in progress and the three years before it, with a half-life of one year. It is fitted before every block, with the
# matches already played only.   Writes work/goals_<division>.rds        About 10 minutes with 12 cores.
#   Strengths   a_i = u_i + k_a * F_i and d_i = v_i + k_d * F_i, with F_i = 1 for the teams that play in the first division this season.
#               The penalty sum(u^2 + v^2) / (2 sigma^2) shrinks each team towards the mean of its group, so a team promoted
#               from the third tier without recent matches starts with the average strength of the teams outside the first division
#   sigma       chosen for each season and division by the ranked probability score of the previous seasons (from 2006/07)
source("validation/common.R", encoding = "UTF-8")
HALF_LIFE <- 365; YEARS_BEFORE <- 3; SIGMAS <- c(0.1, 0.2, 0.4, 0.8, 1.6)
GOAL_SEASONS <- SEASONS[SEASONS >= "0607"]
Z <- map(set_names(names(DIVISIONS)), ~ readRDS(work_file("matches", .x)))
results <- map_dfr(c(OLD_SEASONS, SEASONS), function(s) bind_rows(read_results("SP1", s), read_results("SP2", s))) |> filter(date >= as.Date("2001-07-01"))

# m: i, j, hg, ag; w: weights; first: 1 for the teams of the first division. par: mu, h, rho before tanh, k_a, k_d, u, v
fit_two_divisions <- function(m, w, first, sigma, par) {
  n <- length(first); i <- m$i; j <- m$j; k <- 1:n; zero <- numeric(n); last <- NULL
  c00 <- m$hg == 0 & m$ag == 0; c01 <- m$hg == 0 & m$ag == 1; c10 <- m$hg == 1 & m$ag == 0; c11 <- m$hg == 1 & m$ag == 1
  value <- function(p) {
    if (!is.null(last) && identical(last$p, p)) return(last)
    rho <- 0.2 * tanh(p[3]); u <- p[5 + k]; v <- p[5 + n + k]; a <- u + p[4] * first; d <- v + p[5] * first
    lh <- exp(p[1] + p[2] + a[i] - d[j]); la <- exp(p[1] + a[j] - d[i])
    t <- pmax(1 - c00 * lh * la * rho + c01 * lh * rho + c10 * la * rho - c11 * rho, 1e-6)
    f <- -sum(w * (log(t) + m$hg * log(lh) - lh + m$ag * log(la) - la)) + sum(u^2) / (2 * sigma^2) + sum(v^2) / (2 * sigma^2)
    gh <- w * (m$hg - lh + (-c00 * lh * la * rho + c01 * lh * rho) / t); ga <- w * (m$ag - la + (-c00 * lh * la * rho + c10 * la * rho) / t)
    gr <- sum(w * (-c00 * lh * la + c01 * lh + c10 * la - c11) / t) * 0.2 * (1 - tanh(p[3])^2)
    gA <- rowsum(c(gh, ga, zero), c(i, j, k))[, 1]; gD <- -rowsum(c(gh, ga, zero), c(j, i, k))[, 1]
    last <<- list(p = p, f = f, g = c(-sum(gh + ga), -sum(gh), -gr, -sum(gA * first), -sum(gD * first), -gA + u / sigma^2, -gD + v / sigma^2)); last
  }
  p <- optim(par, function(p) value(p)$f, function(p) value(p)$g, method = "BFGS", control = list(maxit = 300, reltol = 1e-8))$par
  list(par = p, q = list(mu = p[1], h = p[2], rho = 0.2 * tanh(p[3]), a = p[5 + k] + p[4] * first, d = p[5 + n + k] + p[5] * first))
}

# Probabilities (home win, draw) of the matches after each block of a season, in the two divisions
one_task <- function(tk) {
  s <- tk$s; teams <- lapply(Z, function(z) sort(unique(c(z$matches[[s]]$home, z$matches[[s]]$away))))
  start <- min(do.call(c, lapply(Z, function(z) min(z$matches[[s]]$date))))
  h <- results[results$date >= start - YEARS_BEFORE * 365 & results$season <= s, ]
  all_teams <- unique(c(unlist(teams), h$home, h$away)); h$i <- match(h$home, all_teams); h$j <- match(h$away, all_teams)
  first <- as.numeric(all_teams %in% teams$first)
  lapply(set_names(names(Z)), function(d) {
    m <- Z[[d]]$matches[[s]]; ix <- Z[[d]]$index[[s]]$later; pos <- match(teams[[d]], all_teams); r <- matrix(NA_real_, nrow(ix), 2)
    par <- c(0.1, 0.3, -0.3, 0.1, 0.1, numeric(2 * length(all_teams)))
    for (b in sort(unique(ix$b))) {
      ref <- min(m$date[m$block == b]); w <- 0.5^(as.numeric(ref - h$date) / HALF_LIFE); use <- h$date < ref & w > 0.01
      f <- fit_two_divisions(h[use, ], w[use], first, tk$sigma, par); par <- f$par; q <- f$q; q$a <- q$a[pos]; q$d <- q$d[pos]
      k <- which(ix$b == b); l <- goal_rates(q, m$i[ix$row[k]], m$j[ix$row[k]]); x <- probs_fast(l$lh, l$la, q$rho); r[k, ] <- cbind(x$p1, x$px)
    }
    r })
}

tasks <- expand_grid(sigma = SIGMAS, s = GOAL_SEASONS)
cl <- start_cluster(); clusterExport(cl, c("Z", "results", "HALF_LIFE", "YEARS_BEFORE", "fit_two_divisions"))
pred <- parLapplyLB(cl, transpose(as.list(tasks)), one_task, chunk.size = 1); stopCluster(cl)

for (d in names(Z)) {
  score <- sapply(SIGMAS, function(sg) sapply(GOAL_SEASONS, function(s) {
    p <- pred[[which(tasks$sigma == sg & tasks$s == s)]][[d]]; o <- Z[[d]]$matches[[s]]$res[Z[[d]]$index[[s]]$later$row]; stopifnot(!anyNA(p))
    sum((p[, 1] - (o == "1"))^2 + (p[, 1] + p[, 2] - (o != "2"))^2) / 2 }))
  chosen <- sapply(set_names(EVAL), function(s) SIGMAS[which.min(colSums(score[GOAL_SEASONS < s, , drop = FALSE]))])
  saveRDS(list(sigma = chosen, later = imap(chosen, function(sg, s) pred[[which(tasks$sigma == sg & tasks$s == s)]][[d]])), work_file("goals", d))
  cat(DIVISIONS[[d]]$name, "- sigma of each season:", paste(season_label(names(chosen)), chosen, sep = " ", collapse = ", "), "\n")
}
