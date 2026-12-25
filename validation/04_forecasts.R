# Forecasts of the final points, with their intervals and zone probabilities, before every block of 2006/07-2025/26 (evaluated from
# 2008/09).   Writes work/drift_<division>.rds, work/forecasts_<division>.rds and results/validation_<division>.csv
#   Drift     sigma_d for each season, measured in the previous seasons (Section 4.7)
#   Fixed     all-season values, those of the daily system: xi = 0.04, eta = 0.01; for J < 3, xi_0 = 0.01 with the odds of the previous season
#   Rolling   every value chosen with the previous seasons only: xi, xi_0 and eta by the ranked probability score of the later
#             matches; sigma_d; and the rule for sigma_0 (or no strength change) by the interval score of
#             the intervals issued in the previous seasons
# About 10 minutes per division with 12 cores. N_SIM: simulated seasons per block and variant (4000 by default).
source("validation/common.R", encoding = "UTF-8")
N_SIM_VAL <- as.integer(Sys.getenv("N_SIM", 4000))
EARLY_SDS <- c(0, 0.05, 0.10, 0.15, 0.20, 0.25)
SIM <- SEASONS[SEASONS >= "0607"]

for (division in divisions_arg()) {
  t0 <- Sys.time(); clock <- function(x) message(sprintf("  [%s] %s: %.0f s", division, x, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  div <- DIVISIONS[[division]]; z <- readRDS(work_file("matches", division)); matches <- z$matches; n <- z$n; per_day <- n / 2
  zone_names <- names(div$zones); production <- if (division == "second") "production" else "none"
  cl <- start_cluster()

  # ---------- Drift: strengths a + d fitted (xi = 0) to windows of four matchdays; the variance of their change grows linearly with
  # the distance between windows, and its slope is sigma_d^2
  win <- map_dfr(SEASONS, function(s) tibble(s = s, from = seq(1, 2 * (n - 1) - 3, by = 2)))
  clusterExport(cl, c("matches", "win", "per_day", "n"))
  win$x <- parLapplyLB(cl, seq_len(nrow(win)), function(k) {
    m <- matches[[win$s[k]]] |> mutate(day = ceiling(row_number() / per_day)); m <- m[m$day >= win$from[k] & m$day < win$from[k] + 4, ]
    q <- fit_fast(m, max(m$date), 0, n); x <- q$a + q$d; x - mean(x) })
  pairs <- win |> inner_join(win, by = "s", relationship = "many-to-many") |> filter(from.y > from.x) |>
    transmute(s, lag = from.y - from.x, to = from.y, v = map2_dbl(x.x, x.y, ~ mean((.y - .x)^2)))
  slope <- function(ss) sqrt(max(coef(lm(v ~ lag, data = filter(pairs, s %in% ss)))[2], 0))
  drift <- map_dbl(set_names(SEASONS), function(s) if (s == SEASONS[1]) NA_real_ else slope(SEASONS[SEASONS < s]))
  saveRDS(list(drift = drift, drift_all = slope(SEASONS), pairs = pairs), work_file("drift", division))
  clock("drift")

  # ---------- Selection of xi, xi_0 and eta with the previous seasons: xi counts for J >= 3 and xi_0 for J < 3; eta, for both
  g <- readRDS(work_file("grid", division)); st <- readRDS(work_file("start", division))
  cfg <- g$tasks |> filter(model == "cross-entropy") |> distinct(xi, eta); cfg0 <- st$tasks |> filter(arm == "start") |> distinct(xi, eta)
  task_of <- function(x, e, s) which(g$tasks$model == "cross-entropy" & g$tasks$season == s & g$tasks$xi == x & g$tasks$eta == e)
  start_of <- function(x, e, s) which(st$tasks$arm == "start" & st$tasks$season == s & st$tasks$xi == x & st$tasks$eta == e)
  score <- function(m, s, k) { r <- matches[[s]]$res[z$index[[s]]$later$row[k]]; sum((m[k, 1] - (r == "1"))^2 + (m[k, 1] + m[k, 2] - (r != "2"))^2) / 2 }
  late <- sapply(SEASONS, function(s) map2_dbl(cfg$xi, cfg$eta, ~ score(g$pred[[task_of(.x, .y, s)]]$later, s, z$index[[s]]$later$J >= J_START)))
  early <- sapply(SEASONS[-1], function(s) map2_dbl(cfg0$xi, cfg0$eta, ~ score(st$pred[[start_of(.x, .y, s)]]$later, s, z$index[[s]]$later$J < J_START)))
  choose <- function(s) {
    prev <- SEASONS[SEASONS < s]; if (any(prev >= "0607")) prev <- prev[prev >= "0607"]
    a <- cfg |> mutate(v = rowSums(late[, prev, drop = FALSE])) |> group_by(eta) |> slice_min(v, n = 1, with_ties = FALSE) |> ungroup()
    # 2006/07 is chosen with 2005/06 only, which has no earlier odds: that season is forecast without them (xi_0 = NA)
    b <- if (identical(prev, "0506")) distinct(cfg0, eta) |> mutate(xi0 = NA_real_, v0 = 0) else
      cfg0 |> mutate(v0 = rowSums(early[, prev, drop = FALSE])) |> group_by(eta) |> slice_min(v0, n = 1, with_ties = FALSE) |> ungroup() |> rename(xi0 = xi)
    inner_join(a, b, by = "eta") |> slice_min(v + v0, n = 1, with_ties = FALSE) |> transmute(s = s, xi, xi0, eta)
  }
  rolling <- map_dfr(SIM, choose)
  fixed <- tibble(s = SIM, xi = XI, xi0 = XI_START, eta = ETA)
  clock("selection")

  # ---------- Forecasts and simulations. Block b uses its published odds; later blocks, the model
  input <- map(set_names(SIM), function(s) {
    m <- function(cf) { x <- cf[cf$s == s, ]; g$pred[[task_of(x$xi, x$eta, s)]] }
    m0 <- function(cf) { x <- cf[cf$s == s, ]; if (!is.na(x$xi0)) st$pred[[start_of(x$xi0, x$eta, s)]] }
    list(m = matches[[s]], ix = z$index[[s]], start = list(fixed = m0(fixed), rolling = m0(rolling)), cf = list(fixed = fixed[fixed$s == s, ], rolling = rolling[rolling$s == s, ]),
         pred = list(fixed = m(fixed), rolling = m(rolling)), teams = sort(unique(c(matches[[s]]$home, matches[[s]]$away))), drift = drift[[s]]) })
  rm(g, st); invisible(gc())
  one_task <- function(tk) {
    x <- input[[tk$s]]; m <- x$m; cf <- x$cf[[tk$arm]]; reserve <- is_reserve_team(x$teams); p0 <- NULL; final <- points_won(m, n)
    do.call(rbind, lapply(sort(tk$blocks), function(b) {
      played <- m[m$block < b, ]; own <- m[m$block == b, ]; J <- nrow(played) / per_day; own_1x2 <- own; own_1x2$su <- NA_real_
      early <- J < J_START && !is.null(x$start[[tk$arm]]); pred <- if (early) x$start[[tk$arm]] else x$pred[[tk$arm]]
      if (early) q <- pred$fits[[as.character(b)]] else { q <- fit_fast(rbind(played, own_1x2), min(own$date), cf$xi, n, cf$eta, p0); p0 <<- q$par }   # goal rates and rho
      ko <- x$ix$own$b == b; kl <- x$ix$later$b == b; later <- m[x$ix$later$row[kl], ]
      po <- cbind(own$s1, own$sx); na <- is.na(po[, 1]); po[na, ] <- pred$own[ko, , drop = FALSE][na, ]    # without odds: the model
      pr <- rbind(po, pred$later[kl, , drop = FALSE]); stopifnot(!anyNA(pr))
      i <- c(own$i, later$i); j <- c(own$j, later$j); changes <- rep(c(FALSE, TRUE), c(nrow(own), nrow(later)))
      expected <- function(p1, px) as.numeric(rowsum(c(3 * p1 + px, 3 * (1 - p1 - px) + px, numeric(n)), c(i, j, seq_len(n))))
      current <- points_won(played, n); k <- length(i); R <- tabulate(c(i[changes], j[changes]), n)
      variants <- c("none", if (division == "second" && tk$arm == "fixed") "production", sprintf("s%.2f", EARLY_SDS))
      sds <- sapply(variants, function(v) if (v == "none") rep(0, n) else if (v == "production") change_sd(R, div$drift, early_season_sd(J, div$early))
                    else change_sd(R, x$drift, as.numeric(substring(v, 2))))
      set.seed(1000 * (as.integer(tk$s) %% 1e6) + b)
      r <- simulate_fast(pr[, 1], pr[, 2], i, j, changes, q, current, sds, reserve, div$zones, div$n_relegated, N_SIM_VAL)
      data.frame(season = tk$s, arm = tk$arm, b = b, J = J, team = x$teams[r$k], variant = variants[r$v], final = final[r$k], current = current[r$k],
                 model = (current + expected(pr[, 1], pr[, 2]))[r$k], chance = (current + expected(rep(1/3, k), rep(1/3, k)))[r$k],
                 previous_odds = early, r[, setdiff(names(r), c("k", "v"))])
    }))
  }
  todo <- list_flatten(pmap(expand_grid(s = SIM, arm = c("fixed", "rolling")), function(s, arm) { bl <- sort(unique(matches[[s]]$block))
    map(1:4, ~ list(s = s, arm = arm, blocks = bl[seq(.x, length(bl), 4)])) }))
  clusterExport(cl, c("input", "EARLY_SDS", "N_SIM_VAL", "division", "div"))
  res <- as_tibble(do.call(rbind, parLapplyLB(cl, todo, one_task, chunk.size = 1))) |> arrange(arm, season, b, variant); stopCluster(cl)
  clock("simulations")

  # Actual final table, with the tie-break rules
  actual <- map_dfr(SIM, function(s) { m <- matches[[s]]; t <- sort(unique(c(m$home, m$away))); set.seed(1)
    simulate_season(list(rho = 0), m[0, c("home", "away", "i", "j")], standings(m), t, t[is_reserve_team(t)], 1, played = m, zones = div$zones, n_relegated = div$n_relegated) |>
      select(team, position = pos05, all_of(zone_names), relegation) |> rename_with(~ paste0(.x, "_actual"), -team) |> mutate(season = s) })

  # ---------- Rule of the intervals chosen with the previous seasons (interval score of the intervals of the rolling arm)
  d <- res |> filter(arm == "rolling") |> mutate(is = interval_score(p05, p95, final))
  cand <- imap_dfr(RULES, function(f, nm) (if (is.null(f)) filter(d, variant == "none") else filter(d, variant == sprintf("s%.2f", f(J)))) |> mutate(rule = nm))
  chosen <- map_dfr(EVAL, function(s) cand |> filter(season < s) |> group_by(rule) |> summarise(is = sum(is) / n()) |>
                      slice_min(is, n = 1, with_ties = FALSE) |> transmute(season = s, rule))
  issued <- inner_join(cand, chosen, by = c("season", "rule"))
  # Reference with equal teams: 1-X-2 frequencies of the league in the previous seasons
  equal <- map_dfr(EVAL, function(s) { fr <- prop.table(table(factor(unlist(map(matches[SEASONS < s], "res")), c("1", "X", "2")))); m <- matches[[s]]
    map_dfr(sort(unique(m$block)), function(b) { x <- m[m$block >= b, ]
      tibble(season = s, b = b, team = input[[s]]$teams, eq = tabulate(x$i, n) * (3 * fr[["1"]] + fr[["X"]]) + tabulate(x$j, n) * (3 * fr[["2"]] + fr[["X"]])) }) })
  final <- (if (division == "second") issued else filter(d, variant == "none", season %in% EVAL)) |> inner_join(equal, by = c("season", "b", "team")) |>
    transmute(season = season_label(season), block = b, J = round(J, 3), to_go = round(2 * (n - 1) - J, 3), team, previous_odds, final, current,
              model = round(model, 3), chance = round(chance, 3), equal_teams = round(current + eq, 3), p05, p95) |>
    arrange(season, block, team)
  write_csv(final, sprintf("results/validation_%s.csv", division))
  saveRDS(list(res = res, actual = actual, rolling = rolling, chosen = chosen, production = production, zones = zone_names), work_file("forecasts", division))

  x <- res |> filter(variant == "none", season %in% EVAL) |> mutate(err = abs(model - final), err_chance = abs(chance - final))
  cat(sprintf("\n%s, mean absolute error in the final points: fixed %.3f, rolling %.3f, chance %.3f\n", div$name, mean(x$err[x$arm == "fixed"]),
              mean(x$err[x$arm == "rolling"]), mean(x$err_chance)))
  v <- res |> filter(arm == "fixed", variant == .env$production, season %in% EVAL)
  cat(sprintf("90%% interval of the production settings: coverage %.1f%%, interval score %.2f\n", 100 * mean(v$final >= v$p05 & v$final <= v$p95),
              mean(interval_score(v$p05, v$p95, v$final))))
}
