# *Goals* model (Section 4.4): a Dixon-Coles model fitted to the scores of the matches of the league, in the season in progress and the
# previous one, with a half-life of one year. Each league is fitted separately, before every block, with the matches already played.
# A team that was not in the league in the previous season starts at the average, because of the penalty eta * sum(a^2 + d^2).
# eta: the value with the lowest ranked probability score in the two leagues together, 2006/07-2025/26 (Section 5.2).
# `three` repeats the chosen model with the three previous seasons instead of one (Section 6.1).
# Writes work/goals_<division>.rds and results/goals_eta.csv        About 5 minutes with 12 cores.
source("validation/common.R", encoding = "UTF-8")
HALF_LIFE <- 365; ETAS <- 1 / (2 * c(1.6, 0.8, 0.4, 0.2, 0.1)^2)                # 0.2, 0.8, 3.1, 12.5 and 50
GOAL_SEASONS <- SEASONS[SEASONS >= "0607"]; ALL <- c(OLD_SEASONS, SEASONS)
Z <- map(set_names(names(DIVISIONS)), ~ readRDS(work_file("matches", .x)))
results <- map_dfr(ALL[ALL >= "0304" & ALL < "9000"], function(s) bind_rows(read_results("SP1", s), read_results("SP2", s)))

# m: i, j, hg, ag; w: weights; par: mu, h, rho before tanh, a, d
fit_goals <- function(m, w, n, eta, par) {
  i <- m$i; j <- m$j; k <- seq_len(n); zero <- numeric(n); last <- NULL
  c00 <- m$hg == 0 & m$ag == 0; c01 <- m$hg == 0 & m$ag == 1; c10 <- m$hg == 1 & m$ag == 0; c11 <- m$hg == 1 & m$ag == 1
  value <- function(p) {
    if (!is.null(last) && identical(last$p, p)) return(last)
    q <- unpack(p, n); l <- goal_rates(q, i, j); lh <- l$lh; la <- l$la; rho <- q$rho
    t <- pmax(1 - c00 * lh * la * rho + c01 * lh * rho + c10 * la * rho - c11 * rho, 1e-6)
    f <- -sum(w * (log(t) + m$hg * log(lh) - lh + m$ag * log(la) - la)) + eta * sum(q$a^2 + q$d^2)
    gh <- w * (m$hg - lh + (-c00 * lh * la * rho + c01 * lh * rho) / t); ga <- w * (m$ag - la + (-c00 * lh * la * rho + c10 * la * rho) / t)
    gr <- sum(w * (-c00 * lh * la + c01 * lh + c10 * la - c11) / t) * 0.2 * (1 - tanh(p[3])^2)
    g_att <- rowsum(c(gh, ga, zero), c(i, j, k))[, 1]; g_def <- -rowsum(c(gh, ga, zero), c(j, i, k))[, 1]
    last <<- list(p = p, f = f, g = c(-sum(gh + ga), -sum(gh), -gr, -g_att + 2 * eta * q$a, -g_def + 2 * eta * q$d)); last
  }
  unpack(optim(par, function(p) value(p)$f, function(p) value(p)$g, method = "BFGS", control = list(maxit = 300, reltol = 1e-8))$par, n)
}

# Probabilities (home win, draw) of the matches after each block of a season
one_task <- function(tk) {
  m <- Z[[tk$d]]$matches[[tk$s]]; ix <- Z[[tk$d]]$index[[tk$s]]$later; teams <- sort(unique(c(m$home, m$away))); s <- match(tk$s, ALL)
  h <- results[results$div == FD_DIVISION[[tk$d]] & results$season %in% ALL[(s - tk$before):s], ]
  all_teams <- c(teams, setdiff(sort(unique(c(h$home, h$away))), teams)); h$i <- match(h$home, all_teams); h$j <- match(h$away, all_teams)
  n <- length(all_teams); r <- matrix(NA_real_, nrow(ix), 2); par <- c(0.1, 0.3, -0.3, numeric(2 * n))
  for (b in sort(unique(ix$b))) {
    ref <- min(m$date[m$block == b]); use <- h$date < ref
    q <- fit_goals(h[use, ], 0.5^(as.numeric(ref - h$date[use]) / HALF_LIFE), n, tk$eta, par); par <- q$par
    k <- which(ix$b == b); l <- goal_rates(q, m$i[ix$row[k]], m$j[ix$row[k]]); x <- probs_fast(l$lh, l$la, q$rho); r[k, ] <- cbind(x$p1, x$px)
  }
  r
}
run <- function(tasks) parLapplyLB(cl, transpose(as.list(tasks)), one_task, chunk.size = 1)
cl <- start_cluster(); clusterExport(cl, c("Z", "results", "HALF_LIFE", "ALL", "fit_goals"))
tasks <- expand_grid(eta = ETAS, d = names(Z), s = GOAL_SEASONS, before = 1); pred <- run(tasks)

score <- tasks |> mutate(sum = map2_dbl(pred, seq_along(pred), function(p, k) {
  o <- Z[[d[k]]]$matches[[s[k]]]$res[Z[[d[k]]]$index[[s[k]]]$later$row]; stopifnot(!anyNA(p)); sum((p[, 1] - (o == "1"))^2 + (p[, 1] + p[, 2] - (o != "2"))^2) / 2 }), n = map_int(pred, nrow))
table <- bind_rows(mutate(score, division = d), mutate(score, division = "both")) |> group_by(division, eta) |> summarise(rps = sum(sum) / sum(n), .groups = "drop")
write_csv(table, "results/goals_eta.csv"); both <- filter(table, division == "both"); eta <- both$eta[which.min(both$rps)]
tasks3 <- expand_grid(eta = eta, d = names(Z), s = EVAL, before = 3); pred3 <- run(tasks3); stopCluster(cl)
for (dv in names(Z)) saveRDS(list(eta = eta, later = map(set_names(EVAL), ~ pred[[which(tasks$eta == eta & tasks$d == dv & tasks$s == .x)]]),
                                  three = map(set_names(EVAL), ~ pred3[[which(tasks3$d == dv & tasks3$s == .x)]])), work_file("goals", dv))
cat("eta:", eta, "\n"); print(pivot_wider(table, names_from = division, values_from = rps))
