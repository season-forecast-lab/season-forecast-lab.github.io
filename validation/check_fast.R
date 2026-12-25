# Checks that probs_fast() agrees with outcome_probs(), its gradient with a numerical one, and simulate_fast() with simulate_season().   About one minute.
source("validation/common.R", encoding = "UTF-8")
set.seed(1); lh <- runif(500, 0.3, 3.5); la <- runif(500, 0.3, 3.5)
a <- outcome_probs(lh, la, -0.08); b <- probs_fast(lh, la, -0.08, deriv = TRUE)
cat("Probabilities, maximum difference:", max(abs(a - cbind(b$p1, b$px, b$p2, b$pu))), "\n")
# fit_market() with outcome_probs() and a numerical gradient
fit_numeric <- function(m, ref_date, n) {
  w <- exp(-XI * pmax(0, as.numeric(ref_date - m$date))); m <- m[!is.na(m$s1), ]; w <- w[!is.na(m$s1)]; ou <- !is.na(m$su); su <- ifelse(ou, m$su, 0.5)
  loss <- function(par) { q <- unpack(par, n); l <- goal_rates(q, m$i, m$j); p <- outcome_probs(l$lh, l$la, q$rho)
    -sum(w * (m$s1 * log(p[, "p1"]) + m$sx * log(p[, "px"]) + m$s2 * log(p[, "p2"]) + ou * (su * log(p[, "under"]) + (1 - su) * log(1 - p[, "under"])))) + ETA * sum(q$a^2 + q$d^2) }
  unpack(optim(start_values(n), loss, method = "BFGS", control = list(maxit = 500))$par, n)
}
for (d in names(DIVISIONS)) {
  div <- DIVISIONS[[d]]; z <- readRDS(work_file("matches", d)); m <- z$matches[["2526"]]; n <- z$n; pl <- m[m$date < as.Date("2025-12-25"), ]
  teams <- sort(unique(c(m$home, m$away))); ref <- max(pl$date) + 1; q1 <- fit_market(pl, ref, n); q2 <- fit_numeric(pl, ref, n)
  pend <- pending_matches(pl, teams); p1 <- predict_matches(q1, pend); p2 <- predict_matches(q2, pend)
  cat(div$name, "- fit, maximum difference in the probabilities:", signif(max(abs(p1$p1 - p2$p1), abs(p1$px - p2$px)), 2), "\n")
  s1 <- simulate_season(q1, pend, standings(pl), teams, teams[is_reserve_team(teams)], 10000, zones = div$zones, n_relegated = div$n_relegated, drift = 0.037, early_sd = 0.05)
  R <- tabulate(c(pend$i, pend$j), n)
  s2 <- simulate_fast(p1$p1, p1$px, pend$i, pend$j, rep(TRUE, nrow(pend)), q1, points_won(pl, n), cbind(change_sd(R, 0.037, 0.05)), is_reserve_team(teams), div$zones, div$n_relegated, 10000)
  s1 <- s1[match(teams, s1$team), ]
  cat(div$name, "- simulation, maximum difference: interval", max(abs(s1$p05 - s2$p05), abs(s1$p95 - s2$p95)), "points; relegation", round(max(abs(s1$relegation - s2$relegation)), 3), "\n")
}
