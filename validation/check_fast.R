# Checks that the fast functions of common.R agree with the ones of R/model.R used in production.   About one minute.
source("validation/common.R", encoding = "UTF-8")
set.seed(1); lh <- runif(500, 0.3, 3.5); la <- runif(500, 0.3, 3.5)
a <- outcome_probs(lh, la, -0.08); b <- probs_fast(lh, la, -0.08, deriv = TRUE)
cat("Probabilities, maximum difference:", max(abs(a - cbind(b$p1, b$px, b$p2, b$pu))), "\n")
for (d in names(DIVISIONS)) {
  div <- DIVISIONS[[d]]; z <- readRDS(work_file("matches", d)); m <- z$matches[["2526"]]; n <- z$n; pl <- m[m$date < as.Date("2025-12-25"), ]
  teams <- sort(unique(c(m$home, m$away))); ref <- max(pl$date) + 1; q1 <- fit_market(pl, ref, n); q2 <- fit_fast(pl, ref, XI, n)
  pend <- pending_matches(pl, teams); p1 <- predict_matches(q1, pend); p2 <- predict_matches(q2, pend)
  cat(div$name, "- fit, maximum difference in the probabilities:", signif(max(abs(p1$p1 - p2$p1), abs(p1$px - p2$px)), 2), "\n")
  s1 <- simulate_season(q1, pend, standings(pl), teams, teams[is_reserve_team(teams)], 10000, zones = div$zones, n_relegated = div$n_relegated, drift = 0.037, early_sd = 0.05)
  R <- tabulate(c(pend$i, pend$j), n)
  s2 <- simulate_fast(p1$p1, p1$px, pend$i, pend$j, rep(TRUE, nrow(pend)), q1, points_won(pl, n), cbind(change_sd(R, 0.037, 0.05)), is_reserve_team(teams), div$zones, div$n_relegated, 10000)
  s1 <- s1[match(teams, s1$team), ]
  cat(div$name, "- simulation, maximum difference: interval", max(abs(s1$p05 - s2$p05), abs(s1$p95 - s2$p95)), "points; relegation", round(max(abs(s1$relegation - s2$relegation)), 3), "\n")
}
