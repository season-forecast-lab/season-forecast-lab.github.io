# Tables behind the tables and figures of the paper (see README.md), from the files written by the previous scripts.
# Writes results/*.csv.   About one minute.
source("validation/common.R", encoding = "UTF-8")
STAGES <- c("0", "1-2", "3-4", "5-9", "10-19", "20-29", "30+")
stage <- function(J) as.character(cut(J, c(-Inf, 1, 3, 5, 10, 20, 30, Inf), right = FALSE, labels = STAGES))
stage5 <- function(J) as.character(cut(J, c(-Inf, 3, 10, 20, 30, Inf), right = FALSE, labels = c("J 0-2", "J 3-9", "J 10-19", "J 20-29", "J 30+")))
rps <- function(p1, px, o1, o12) ((p1 - o1)^2 + (p1 + px - o12)^2) / 2

tables_of <- function(division) {
  out <- list(); txt <- list(); note <- function(key, value) txt[[length(txt) + 1]] <<- tibble(key = key, value = as.numeric(value))
  z <- readRDS(work_file("matches", division)); g <- readRDS(work_file("grid", division)); goals <- readRDS(work_file("goals", division)); s0 <- readRDS(work_file("start", division)); e <- readRDS(work_file("elo", division))$pred
  hm <- readRDS(work_file("home", division)); av <- readRDS(work_file("available_odds", division))
  fo <- readRDS(work_file("forecasts", division)); dr <- readRDS(work_file("drift", division)); div <- DIVISIONS[[division]]
  P <- z$matches; IX <- z$index; n <- z$n; NJ <- 2 * (n - 1)
  task <- function(md, s, x = NULL, e = NULL) which(g$tasks$model == md & g$tasks$season == s & g$tasks$xi %in% x & g$tasks$eta %in% e)
  start <- function(s, x = XI_START, e = ETA, arm = "start") s0$pred[[which(s0$tasks$arm == arm & s0$tasks$season == s & s0$tasks$xi == x & s0$tasks$eta == e)]]

  # ---------- Probabilities of the matches after block b. N: only the season in progress; P: *Market* (J < 3, also the previous season with xi_0);
  # S: xi_0 = 0.04; L: xi_0 all season; T: three previous seasons; G and H: *Goals* with one and three previous seasons; E: *Elo*;
  # O: ordered logit with the Elo ratings; A: *Market* with a home advantage of each team
  later <- map_dfr(EVAL, function(s) {
    m <- P[[s]]; ix <- IX[[s]]$later; N <- g$pred[[task("cross-entropy", s, XI, ETA)]]$later; first <- ix$J < J_START
    with_start <- function(x) { x[!first, ] <- N[!first, ]; x }
    M <- with_start(start(s)$later); S <- with_start(start(s, XI)$later); L <- start(s, arm = "long")$later; Th <- with_start(start(s, arm = "three")$later)
    G <- goals$later[[s]]; H <- goals$three[[s]]; E <- e$own[[s]]$later; O <- e$logit[[s]]; A <- hm$later[[s]]
    tibble(s = s, b = ix$b, J = ix$J, i = m$i[ix$row], j = m$j[ix$row], res = m$res[ix$row], N1 = N[, 1], Nx = N[, 2], M1 = M[, 1], Mx = M[, 2], S1 = S[, 1], Sx = S[, 2],
           L1 = L[, 1], Lx = L[, 2], T1 = Th[, 1], Tx = Th[, 2], G1 = G[, 1], Gx = G[, 2], H1 = H[, 1], Hx = H[, 2], E1 = E[, 1], Ex = E[, 2],
           O1 = O[, 1], Ox = O[, 2], A1 = A[, 1], Ax = A[, 2])
  }) |> mutate(o1 = res == "1", o12 = res != "2")
  stopifnot(!anyNA(later))
  arm <- function(k) list(p1 = later[[paste0(k, "1")]], px = later[[paste0(k, "x")]]); wg <- pmin(0.10 * later$J / NJ, 1)
  arms <- list(elo = arm("E"), market = arm("M"), goals = arm("G"), without_previous = arm("N"), short_memory = arm("S"), long_memory = arm("L"), three_seasons = arm("T"),
               goals_three_seasons = arm("H"), with_goals = list(p1 = wg * later$G1 + (1 - wg) * later$M1, px = wg * later$Gx + (1 - wg) * later$Mx),
               ordered_logit = arm("O"), own_home_advantage = arm("A"),
               uniform = list(p1 = rep(1/3, nrow(later)), px = rep(1/3, nrow(later))))
  rps_arm <- map(arms, ~ rps(.x$p1, .x$px, later$o1, later$o12))

  # ---------- Points: known part (current + block b with its odds) + expected points of the later matches
  base <- map_dfr(SEASONS, function(s) { m <- P[[s]]; final <- points_won(m, n)
    map_dfr(sort(unique(m$block)), function(b) {
      own <- m[m$block == b, ]; pl <- m[m$block < b, ]; p <- cbind(own$s1, own$sx, own$s2); p[is.na(p)] <- 1/3; cur <- points_won(pl, n)
      tibble(s = s, b = b, J = nrow(pl) / (n / 2), k = 1:n, final = final, current = cur, played = tabulate(c(pl$i, pl$j), n),
             known = cur + as.numeric(rowsum(c(3 * p[, 1] + p[, 2], 3 * p[, 3] + p[, 2], numeric(n)), c(own$i, own$j, 1:n)))) }) })
  B <- filter(base, s %in% EVAL); st <- stage(B$J); key <- paste(B$s, B$b, B$k)
  gg <- c(match(paste(later$s, later$b, later$i), key), match(paste(later$s, later$b, later$j), key), seq_len(nrow(B)))
  error <- function(p1, px) abs(B$known + as.numeric(rowsum(c(3 * p1 + px, 3 * (1 - p1 - px) + px, numeric(nrow(B))), gg)) - B$final)
  err <- map(arms, ~ error(.x$p1, .x$px)); err$uniform <- abs(B$current + 4 / 3 * (NJ - B$played) - B$final)
  note("error_half_season", mean(err$market[abs(NJ - B$J - NJ / 2) <= 1])); note("blocks", n_distinct(paste(B$s, B$b)))

  by_stage <- function(x, J, name) tibble(stage = c(stage(J), rep("Total", length(x))), x = c(x, x)) |> group_by(stage) |> summarise("{name}" := mean(x), .groups = "drop")
  # error_low, error_high: 95% bootstrap interval over seasons (only for all the forecasts together)
  out$accuracy_by_stage <- imap_dfr(err, ~ by_stage(.x, B$J, "error") |> mutate(forecast = .y) |>
      left_join(transmute(bootstrap_seasons(B$s, .x), stage = "Total", error_low = low, error_high = high), by = "stage")) |>
    left_join(imap_dfr(rps_arm, ~ mutate(by_stage(.x, later$J, "rps"), forecast = .y)), by = c("forecast", "stage")) |> relocate(forecast)
  out$error_curve <- imap_dfr(err, ~ tibble(forecast = .y, to_go = round(NJ - B$J), x = .x)) |> group_by(forecast, to_go) |> summarise(error = mean(x), .groups = "drop")
  pairs <- list("Without odds of the previous season" = c("without_previous", "market"), "xi_0 = 0.04 instead of 0.01" = c("short_memory", "market"),
                "xi_0 = 0.01 all season" = c("long_memory", "market"), "Adding Goals all season" = c("with_goals", "market"),
                "Three previous seasons" = c("three_seasons", "market"), "Goals with three previous seasons - Goals" = c("goals_three_seasons", "goals"),
                "Goals - Elo" = c("goals", "elo"), "Ordered logit - Elo" = c("ordered_logit", "elo"), "Home advantage of each team" = c("own_home_advantage", "market"), "Market - uniform" = c("market", "uniform"))
  out$ablation <- imap_dfr(pairs, function(p, nm) { d <- err[[p[1]]] - err[[p[2]]]
    bind_rows(map_dfr(c("0", "1-2", "3-4"), ~ mutate(bootstrap_seasons(B$s[st == .x], d[st == .x]), stage = .x)), mutate(bootstrap_seasons(B$s, d), stage = "Total")) |> mutate(comparison = nm, .before = 1) })

  # Overreaction of the market to runs of good or bad results (Section 7.4): the remaining points of a team above the forecast, per match, are
  # regressed on the points won so far above those expected from the odds, per match; the forecasts are corrected with the slope of the previous seasons
  luck <- map_dfr(names(IX)[names(IX) >= "0607"], function(s) { m <- P[[s]]; t <- sort(unique(m$home)); map_dfr(sort(unique(m$block)), function(b) { y <- m[m$block < b & !is.na(m$s1), ]
    tibble(season = s, b = b, team = t, luck = points_won(y, n) - as.numeric(rowsum(c(3 * y$s1 + y$sx, 3 * y$s2 + y$sx, numeric(n)), c(y$i, y$j, 1:n)))) }) })
  lk <- fo$res |> filter(arm == "fixed", variant == "none") |> inner_join(luck, by = c("season", "b", "team")) |> mutate(rest = NJ - J) |> filter(J >= 3, rest >= 1) |> mutate(y = (final - model) / rest, x = luck / J)
  lk <- map_dfr(EVAL, function(s) { k <- coef(lm(y ~ 0 + x, filter(lk, season < s), weights = rest))[[1]]; filter(lk, season == s) |> mutate(slope = k, dif = abs(model + k * x * rest - final) - abs(model - final)) })
  note("overreaction_slope", unique(lk$slope[lk$season == max(EVAL)]))
  out$ablation <- bind_rows(out$ablation, mutate(bootstrap_seasons(lk$season, lk$dif), stage = "J >= 3", comparison = "Correcting the overreaction of the market"))

  # ---------- Ranked probability score of every value of xi and eta (J >= 3) and of xi_0 and eta (J < 3), 2006/07-2025/26; rolling selection
  total <- function(pred, ok) { v <- map(SEASONS[-1], function(s) { ix <- IX[[s]]$later; k <- ok(ix$J); r <- P[[s]]$res[ix$row[k]]; m <- pred(s)[k, ]; rps(m[, 1], m[, 2], r == "1", r != "2") }); mean(unlist(v)) }
  out$parameter_surface <- bind_rows(
    g$tasks |> distinct(criterion = model, xi, eta) |> mutate(rps = pmap_dbl(list(criterion, xi, eta), function(md, x, h) total(function(s) g$pred[[task(md, s, x, h)]]$later, function(J) J >= J_START))),
    s0$tasks |> filter(arm == "start") |> distinct(xi, eta) |> mutate(criterion = "start (xi_0)", rps = map2_dbl(xi, eta, function(x, h) total(function(s) start(s, x, h)$later, function(J) J < J_START))))
  rl <- fo$res |> filter(variant == "none", season %in% EVAL) |> mutate(error = abs(model - final)) |> select(season, b, team, arm, error) |> pivot_wider(names_from = arm, values_from = error)
  out$rolling_selection <- mutate(bootstrap_seasons(rl$season, rl$rolling - rl$fixed), measure = "points", fixed = mean(rl$fixed), rolling = mean(rl$rolling)); stopifnot(abs(mean(rl$fixed) - mean(err$market)) < 1e-3)
  out$selected_parameters <- fo$rolling |> filter(s %in% EVAL) |> transmute(season = s, xi, xi_0 = xi0, eta)

  # ---------- Other figures quoted in the text
  gap <- sapply(2:length(SEASONS), function(k) as.numeric(min(P[[k]]$date) - max(P[[k - 1]]$date))); note("weight_last_match_previous_season", median(exp(-XI_START * gap)))
  # Pooling the published odds of block b with the model: weight v of the model, optimal and chosen with the previous seasons
  ob <- map_dfr(SEASONS[-1], function(s) {
    m <- P[[s]]; ix <- IX[[s]]$own; M <- g$pred[[task("cross-entropy", s, XI, ETA)]]$own; k <- ix$J < J_START; M[k, ] <- start(s)$own[k, ]; r <- m$res[ix$row]; s1 <- m$s1[ix$row]; sx <- m$sx[ix$row]
    m1 <- M[, 1]; mx <- M[, 2]
    tibble(s = s, a = s1 - (r == "1"), b = s1 + sx - (r != "2"), da = m1 - s1, db = m1 + mx - s1 - sx) }) |> filter(!is.na(a))
  v_opt <- function(x) min(1, max(0, -sum(x$a * x$da + x$b * x$db) / sum(x$da^2 + x$db^2)))
  ho <- map_dfr(EVAL, function(ss) { v <- v_opt(filter(ob, s < ss)); x <- filter(ob, s == ss); tibble(d = ((x$a + v * x$da)^2 + (x$b + v * x$db)^2 - x$a^2 - x$b^2) / 2) })
  note("pool_published_odds_weight", v_opt(ob)); note("pool_published_odds_dif_rps", mean(ho$d))

  # ---------- Intervals: production settings, rule for sigma_0 chosen with the previous seasons, and no strength change
  zn <- c(fo$zones, "relegation"); d <- fo$res |> filter(arm == "fixed") |> left_join(fo$actual, by = c("season", "team"))
  d$brier <- rowSums(sapply(zn, function(q) (d[[q]] - d[[paste0(q, "_actual")]])^2), na.rm = TRUE)
  d <- d |> mutate(inside = final >= p05 & final <= p95, is = interval_score(p05, p95, final), stage = stage5(J))
  cand <- imap_dfr(RULES, function(f, nm) (if (is.null(f)) filter(d, variant == "none") else filter(d, variant == sprintf("s%.2f", f(J)))) |> mutate(rule = nm))
  chosen <- map_dfr(EVAL, function(s) { r <- cand |> filter(season < s) |> group_by(rule) |> summarise(is = mean(is), .groups = "drop") |> slice_min(is, n = 1, with_ties = FALSE); filter(cand, season == s, rule == r$rule) })
  prod <- filter(d, variant == fo$production, season %in% EVAL)
  ev <- bind_rows(mutate(chosen, calibration = "chosen with previous seasons"), mutate(prod, calibration = "production"), mutate(filter(d, variant == "none", season %in% EVAL), calibration = "none"))
  ev <- bind_rows(ev, mutate(ev, stage = "Total"))
  # 95% bootstrap intervals over seasons, and differences with respect to the simulations without strength changes
  by_season <- ev |> group_by(calibration, stage, season) |> summarise(coverage = mean(inside), interval_score = mean(is), brier = mean(brier), size = n(), .groups = "drop")
  ci <- function(x, size) { b <- bootstrap_seasons(seq_along(x), x, size); c(b$low, b$high) }
  out$intervals <- ev |> group_by(calibration, stage) |> summarise(coverage = mean(inside), interval_score = mean(is), brier = mean(brier), .groups = "drop") |>
    left_join(by_season |> group_by(calibration, stage) |> summarise(coverage_low = ci(coverage, size)[1], coverage_high = ci(coverage, size)[2],
                                                                     interval_score_low = ci(interval_score, size)[1], interval_score_high = ci(interval_score, size)[2], .groups = "drop"), by = c("calibration", "stage"))
  out$interval_differences <- expand_grid(calibration = c("production", "chosen with previous seasons"), measure = c("coverage", "interval_score", "brier"), stage = unique(by_season$stage)) |>
    pmap_dfr(function(calibration, measure, stage) { x <- by_season[by_season$stage == stage, ]; a <- x[x$calibration == calibration, ]; b <- x[x$calibration == "none", ]
      stopifnot(all(a$season == b$season), all(a$size == b$size)); mutate(bootstrap_seasons(a$season, a[[measure]] - b[[measure]], a$size), calibration = calibration, measure = measure, stage = stage, .before = 1) })
  out$interval_rules <- distinct(chosen, season, rule)
  out$drift <- tibble(season = names(dr$drift), drift = unname(dr$drift), drift_all = dr$drift_all,      # and without the windows that reach the last four matchdays
                      drift_without_last_matchdays = sqrt(coef(lm(v ~ lag, filter(dr$pairs, to < max(to) - 2)))[[2]]))
  out$drift_by_lag <- dr$pairs |> group_by(lag) |> summarise(variance = mean(v), n = n())
  note("drift_r2", summary(lm(variance ~ lag, out$drift_by_lag, weights = n))$r.squared)

  # 90% ranges of final positions: coverage, and share of the simulations inside the ranges and inside the intervals of the points
  rg <- bind_rows(mutate(prod, calibration = "production"), mutate(filter(d, variant == "none", season %in% EVAL), calibration = "none")) |> mutate(inside_range = position_actual >= pos05 & position_actual <= pos95)
  out$position_ranges <- bind_rows(rg, mutate(rg, stage = "Total")) |> group_by(calibration, stage) |>
    summarise(coverage = mean(inside_range), coverage_low = bootstrap_seasons(season, inside_range)$low, coverage_high = bootstrap_seasons(season, inside_range)$high, positions = mean(pos95 - pos05 + 1),
              share_of_simulations = mean(share_positions), share_of_simulations_points = mean(share_points), .groups = "drop")

  # ---------- Odds available for the matches that have not been played (Section 6.5)
  av <- av |> mutate(error = abs(model - final), inside = final >= p05 & final <= p95, is = interval_score(p05, p95, final)); nx <- filter(av, information == "next block")
  out$available_odds <- map_dfr(unique(av$information), function(i) { x <- filter(av, information == i); stopifnot(all(x$season == nx$season), all(x$b == nx$b), all(x$k == nx$k))
    mutate(bootstrap_seasons(x$season, x$error - nx$error), information = i, error = mean(x$error), error_before_matchday_3 = mean(x$error[x$J < 3]), coverage = mean(x$inside), interval_score = mean(x$is), .before = 1) })

  # ---------- Variance of the goals of each team in a season divided by their mean, and differences in home advantage between teams (Section 4.1)
  gl <- bind_rows(P, .id = "s"); vr <- function(t, g) mean(tapply(g, paste(gl$s, t), function(x) var(x) / mean(x)))
  note("goals_variance_to_mean_home", vr(gl$home, gl$hg)); note("goals_variance_to_mean_away", vr(gl$away, gl$ag))
  ef <- pivot_wider(hm$effect, names_from = half, values_from = effect, names_prefix = "h") |> drop_na()      # a team that withdrew has no second half
  note("home_advantage_common", mean(ef$common)); note("home_advantage_sd_between_teams", sd((ef$h1 + ef$h2) / 2)); note("home_advantage_correlation_between_halves", cor(ef$h1, ef$h2))

  # ---------- Reliability and skill of the zone probabilities
  L <- map_dfr(zn, function(q) tibble(zone = q, season = prod$season, J = prod$J, p = prod[[q]], y = as.numeric(prod[[paste0(q, "_actual")]]))) |> filter(!is.na(p))
  out$reliability <- L |> mutate(group = cut(p, c(-.01, .02, seq(.1, .9, .1), .98, 1))) |> group_by(zone, group) |>
    group_modify(function(x, key) { s <- x |> group_by(season) |> summarise(y = sum(y), n = n(), .groups = "drop"); set.seed(1)   # bootstrap over seasons
      bs <- replicate(2000, { k <- sample(nrow(s), replace = TRUE); sum(s$y[k]) / sum(s$n[k]) })
      tibble(n = nrow(x), forecast = mean(x$p), observed = mean(x$y), observed_low = quantile(bs, 0.025, names = FALSE), observed_high = quantile(bs, 0.975, names = FALSE)) }) |> ungroup()
  out$zone_skill <- L |> group_by(zone) |> mutate(b = mean(y)) |> group_by(zone, stage = stage5(J)) |> summarise(brier = mean((p - y)^2), reference = mean((b - y)^2), .groups = "drop") |> mutate(skill = 1 - brier / reference)

  # ---------- Dynamic model, same teams and blocks
  dy <- readRDS(work_file("dynamic")) |> filter(division == .env$division) |>
    inner_join(transmute(prod, season, b, team, model, l0 = p05, u0 = p95), by = c("season", "b", "team")); stopifnot(nrow(dy) == nrow(B))
  # Market with xi, xi_0 and eta chosen with the previous seasons only, like the parameters of the dynamic model (Section 6.3)
  dy <- left_join(dy, fo$res |> filter(arm == "rolling", variant == "none") |> transmute(season, b, team, rolling = model), by = c("season", "b", "team")); stopifnot(nrow(dy) == nrow(B), !anyNA(dy$rolling))
  E <- list(production = abs(dy$model - dy$final), dynamic = abs(dy$dynamic - dy$final), average = abs((dy$model + dy$dynamic) / 2 - dy$final))
  CB <- list(production = dy$final >= dy$l0 & dy$final <= dy$u0, dynamic = dy$final >= dy$p05 & dy$final <= dy$p95)
  IS <- list(production = interval_score(dy$l0, dy$u0, dy$final), dynamic = interval_score(dy$p05, dy$p95, dy$final))
  gr <- list("0" = stage(dy$J) == "0", "1-2" = stage(dy$J) == "1-2", "J 0-2" = dy$J < 3, "Total" = rep(TRUE, nrow(dy)))
  out$dynamic <- imap_dfr(gr, function(f, nm) map_dfr(names(E), ~ tibble(model = .x, stage = nm, error = mean(E[[.x]][f]), coverage = if (is.null(CB[[.x]])) NA else mean(CB[[.x]][f]), interval_score = if (is.null(IS[[.x]])) NA else mean(IS[[.x]][f]))))
  out$dynamic_differences <- imap_dfr(gr, function(f, nm) { bs <- function(x, model, measure) mutate(bootstrap_seasons(dy$season[f], x[f]), model = model, measure = measure, stage = nm)
    bind_rows(bs(E$dynamic - E$production, "dynamic", "points"), bs(E$dynamic - abs(dy$rolling - dy$final), "dynamic - rolling Market", "points"), bs(E$average - E$production, "average", "points"), bs(IS$dynamic - IS$production, "dynamic", "interval score")) })
  # Limit: expected points with the pre-match odds of every match, known only as the season advances
  note("error_with_all_odds", mean(unlist(map(EVAL, function(s) { m <- P[[s]]; m <- m[!is.na(m$s1), ]
    abs(as.numeric(rowsum(c(3 * m$s1 + m$sx, 3 * m$s2 + m$sx, numeric(n)), c(m$i, m$j, 1:n))) - points_won(m, n)) }))))

  out$dataset <- tibble(season = SEASONS, matches = map_int(P, nrow), with_odds = map_int(P, ~ sum(!is.na(.x$s1))), blocks = map_int(P, ~ n_distinct(.x$block)))
  out$text_figures <- bind_rows(txt)
  map(out, ~ mutate(ungroup(.x), division = division, .before = 1))
}

cl <- start_cluster(2)
clusterExport(cl, c("tables_of", "STAGES", "stage", "stage5", "rps"))
r <- parLapply(cl, names(DIVISIONS), function(d) tables_of(d)); stopCluster(cl)
for (nm in names(r[[1]])) write_csv(bind_rows(r[[1]][[nm]], r[[2]][[nm]]), file.path("results", paste0(nm, ".csv")))
write_csv(readRDS(work_file("weekly_coefficient")), "results/weekly_coefficient.csv")
# Versions of R and of the packages used
write_csv(tibble(package = c("R", "tidyverse", "dplyr", "tidyr", "purrr", "readr", "tibble", "stringr", "lubridate", "ggplot2", "ggtext", "rmarkdown")) |>
            mutate(version = map_chr(package, ~ if (.x == "R") as.character(getRversion()) else as.character(packageVersion(.x)))), "results/versions.csv")
message("Written: ", paste0("results/", names(r[[1]]), ".csv", collapse = ", "))
