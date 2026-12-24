# Forecasts of the final points, with their intervals and zone probabilities, before every block of 2006/07-2025/26 (evaluated from
# 2008/09).   Writes work/drift_<division>.rds, work/forecasts_<division>.rds and results/validation_<division>.csv
#   Drift     sigma_d for each season, measured in the previous seasons (Section 4.6)
#   Fixed     production settings: xi = 0.04, eta = 0.01, Elo weight omega exp(-kappa J) of each division for J < 3
#   Rolling   every parameter chosen with the previous seasons only: xi, eta and the Elo weights by the ranked probability score
#             of the later matches; sigma_d; and the rule for sigma_0 (or no strength change) by the interval score of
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
    transmute(s, lag = from.y - from.x, v = map2_dbl(x.x, x.y, ~ mean((.y - .x)^2)))
  slope <- function(ss) sqrt(max(coef(lm(v ~ lag, data = filter(pairs, s %in% ss)))[2], 0))
  drift <- map_dbl(set_names(SEASONS), function(s) if (s == SEASONS[1]) NA_real_ else slope(SEASONS[SEASONS < s]))
  saveRDS(list(drift = drift, drift_all = slope(SEASONS), pairs = pairs), work_file("drift", division))
  clock("drift")

  # ---------- Selection of xi, eta and the Elo weights with the previous seasons
  g <- readRDS(work_file("grid", division)); elo <- readRDS(work_file("elo", division))$pred$own
  cfg <- g$tasks |> filter(model == "cross-entropy") |> distinct(xi, eta)
  task_of <- function(c, s) which(g$tasks$model == "cross-entropy" & g$tasks$season == s & g$tasks$xi == cfg$xi[c] & g$tasks$eta == cfg$eta[c])
  # With J < 3, RPS = 1/2 sum[(a + w da)^2 + (b + w db)^2], w = w0 exp(-kappa J): three sums for each value of J are enough
  terms <- map(set_names(SEASONS), function(s) {
    ix <- z$index[[s]]$later; r <- matches[[s]]$res[ix$row]; el <- elo[[s]]$later; o1 <- r == "1"; o12 <- r != "2"; early <- ix$J < ELO_J_MAX
    map(seq_len(nrow(cfg)), function(c) {
      m <- g$pred[[task_of(c, s)]]$later; a <- m[, 1] - o1; b <- m[, 1] + m[, 2] - o12
      list(n = length(o1), late = sum(a[!early]^2 + b[!early]^2) / 2, J = ix$J[early], a = a[early], b = b[early],
           da = el[early, 1] - m[early, 1], db = el[early, 1] + el[early, 2] - m[early, 1] - m[early, 2]) }) })
  choose <- function(s) {
    prev <- SEASONS[SEASONS < s]; with_elo <- any(prev >= "0607"); if (with_elo) prev <- prev[prev >= "0607"]   # 2005/06 has no Elo model
    r <- map_dfr(seq_len(nrow(cfg)), function(c) {
      l <- map(prev, ~ terms[[.x]][[c]]); get <- function(x) unlist(map(l, x)); J <- get("J"); sums <- function(x) as.numeric(rowsum(x, J))
      nn <- sum(map_dbl(l, "n")); late <- sum(map_dbl(l, "late")); u <- sort(unique(J))
      A <- sums(get("a")^2 + get("b")^2); B <- sums(get("a") * get("da") + get("b") * get("db")); C <- sums(get("da")^2 + get("db")^2)
      if (!with_elo) return(tibble(c = c, w0 = 0, kappa = 0, rps = (late + sum(A) / 2) / nn))
      f <- function(p) { w <- p[1] * exp(-p[2] * u); (late + sum(A + 2 * w * B + w^2 * C) / 2) / nn }
      o <- map(list(c(0.9, 0.5), c(0.5, 0.05), c(0.3, 3)), ~ optim(.x, f, method = "L-BFGS-B", lower = c(0, 0), upper = c(1, 5), control = list(factr = 1e3)))
      o <- o[[which.min(map_dbl(o, "value"))]]; tibble(c = c, w0 = o$par[1], kappa = o$par[2], rps = o$value) })
    r |> slice_min(rps, n = 1, with_ties = FALSE) |> transmute(s = s, xi = cfg$xi[c], eta = cfg$eta[c], w0, kappa, c)
  }
  rolling <- map_dfr(SIM, choose)
  fixed <- tibble(s = SIM, xi = XI, eta = ETA, w0 = div$elo_weight[["omega"]], kappa = div$elo_weight[["kappa"]], c = which(cfg$xi == XI & cfg$eta == ETA))
  clock("selection")

  # ---------- Forecasts and simulations. Block b uses its published odds; later blocks, the market model and the Elo
  input <- map(set_names(SIM), function(s) {
    m <- function(cf) g$pred[[task_of(cf$c[cf$s == s], s)]]
    list(m = matches[[s]], ix = z$index[[s]], elo = elo[[s]]$later, cf = list(fixed = fixed[fixed$s == s, ], rolling = rolling[rolling$s == s, ]),
         pred = list(fixed = m(fixed), rolling = m(rolling)), teams = sort(unique(c(matches[[s]]$home, matches[[s]]$away))), drift = drift[[s]]) })
  rm(g, terms); invisible(gc())
  one_task <- function(tk) {
    x <- input[[tk$s]]; m <- x$m; cf <- x$cf[[tk$arm]]; pred <- x$pred[[tk$arm]]; reserve <- is_reserve_team(x$teams); p0 <- NULL; final <- points_won(m, n)
    do.call(rbind, lapply(sort(tk$blocks), function(b) {
      played <- m[m$block < b, ]; own <- m[m$block == b, ]; J <- nrow(played) / per_day; own_1x2 <- own; own_1x2$su <- NA_real_
      q <- fit_fast(rbind(played, own_1x2), min(own$date), cf$xi, n, cf$eta, p0); p0 <<- q$par          # goal rates and rho
      ko <- x$ix$own$b == b; kl <- x$ix$later$b == b; later <- m[x$ix$later$row[kl], ]
      po <- cbind(own$s1, own$sx); na <- is.na(po[, 1]); po[na, ] <- pred$own[ko, , drop = FALSE][na, ]    # without odds: the model
      M <- pred$later[kl, , drop = FALSE]; E <- x$elo[kl, , drop = FALSE]; w <- if (J < ELO_J_MAX) cf$w0 * exp(-cf$kappa * J) else 0
      pr <- rbind(po, if (w > 0 && nrow(M)) w * E + (1 - w) * M else M)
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
                 elo_used = w > 0, r[, setdiff(names(r), c("k", "v"))])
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
      select(team, all_of(zone_names), relegation) |> rename_with(~ paste0(.x, "_actual"), -team) |> mutate(season = s) })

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
    transmute(season = season_label(season), block = b, J = round(J, 3), to_go = round(2 * (n - 1) - J, 3), team, elo_used, final, current,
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
