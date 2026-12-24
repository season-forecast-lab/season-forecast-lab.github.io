# Time of a single fit under production conditions (Section 6.5): one process, idle computer, current season, numerical gradient and no
# warm start. Median of three runs.   Writes results/timing.csv.   About 20 minutes.
source("validation/common.R", encoding = "UTF-8")
fit_market_squared <- function(m, ref_date, n, xi, eta) {      # fit_market() with squared error instead of cross-entropy
  m <- m[!is.na(m$odds_1) & !is.na(m$odds_x) & !is.na(m$odds_2), ]; w <- exp(-xi * pmax(0, as.numeric(ref_date - m$date)))
  p <- remove_margin_shin(m$odds_1, m$odds_x, m$odds_2); ou <- with(m, cbind(1 / odds_under, 1 / odds_over)); ou <- ou / rowSums(ou); has <- !is.na(ou[, 1])
  loss <- function(par) {
    q <- unpack(par, n); l <- goal_rates(q, m$i, m$j); pr <- outcome_probs(l$lh, l$la, q$rho)
    e <- (p[, 1] - pr[, "p1"])^2 + (p[, 2] - pr[, "px"])^2 + (p[, 3] - pr[, "p2"])^2
    sum(w * (e + ifelse(has, (ou[, 1] - pr[, "under"])^2 + (ou[, 2] - (1 - pr[, "under"]))^2, 0))) + eta * sum(q$a^2 + q$d^2)
  }
  unpack(optim(start_values(n), loss, method = "BFGS", control = list(maxit = 500))$par, n)
}
XIS <- c(0, 0.02, 0.04, 0.06, 0.08, 0.12); clock <- function(f) median(replicate(3, system.time(f())[["elapsed"]]))
r <- map_dfr(names(DIVISIONS), function(d) {
  f <- tempfile(fileext = ".csv"); download.file(sprintf(FD_URL, "2627", FD_DIVISION[[d]]), f, mode = "wb", quiet = TRUE); m <- read_football_data(f)
  t <- sort(unique(c(m$home, m$away))); n <- length(t); m <- mutate(m, i = match(home, t), j = match(away, t)); ref <- max(m$date) + 1
  bind_rows(expand_grid(xi = XIS, penalty = c(0.001, 0.01, 0.1, 1)) |> mutate(model = "cross-entropy", seconds = map2_dbl(xi, penalty, ~ clock(function() fit_market(m, ref, n, .x, .y)))),
            expand_grid(xi = XIS, penalty = c(0.0002, 0.002, 0.02, 0.2)) |> mutate(model = "squared error", seconds = map2_dbl(xi, penalty, ~ clock(function() fit_market_squared(m, ref, n, .x, .y)))),
            expand_grid(xi = c(0, 0.005, 0.01, 0.015, 0.025, 0.04), penalty = c(0.1, 0.2, 0.3, 0.5, 1)) |>      # goals model: sigma
              mutate(model = "goals", seconds = map2_dbl(xi, penalty, ~ clock(function() fit_goals(m, ref, n, .x, .y))))) |> mutate(division = d, matches = nrow(m), .before = 1) })
write_csv(r, "results/timing.csv")
