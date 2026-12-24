# Tables behind the tables and figures of the paper (see README.md), from the files written by the previous scripts.
# Writes results/*.csv.   About one minute.
source("validation/common.R", encoding = "UTF-8")
STAGES <- c("0", "1-2", "3-4", "5-9", "10-19", "20-29", "30+")
stage <- function(J) as.character(cut(J, c(-Inf, 1, 3, 5, 10, 20, 30, Inf), right = FALSE, labels = STAGES))
stage5 <- function(J) as.character(cut(J, c(-Inf, 3, 10, 20, 30, Inf), right = FALSE, labels = c("J 0-2", "J 3-9", "J 10-19", "J 20-29", "J 30+")))
rps <- function(p1, px, o1, o12) ((p1 - o1)^2 + (p1 + px - o12)^2) / 2

tables_of <- function(division) {
  out <- list(); txt <- list(); note <- function(key, value) txt[[length(txt) + 1]] <<- tibble(key = key, value = as.numeric(value))
  z <- readRDS(work_file("matches", division)); g <- readRDS(work_file("grid", division)); e <- readRDS(work_file("elo", division))$pred
  fo <- readRDS(work_file("forecasts", division)); dr <- readRDS(work_file("drift", division)); div <- DIVISIONS[[division]]
  P <- z$matches; IX <- z$index; n <- z$n; NJ <- 2 * (n - 1)
  task <- function(md, s, x = NULL, e = NULL) which(g$tasks$model == md & g$tasks$season == s & (md == "goals" | (g$tasks$xi %in% x & g$tasks$eta %in% e)))
  w_elo <- function(J) ELO_W0 * exp(-ELO_KAPPA * J) * (J < ELO_J_MAX)

  # ---------- Probabilities of the matches after block b: M market, G goals, E own Elo, C ClubElo (three seasons), D ClubElo (previous)
  later <- map_dfr(EVAL, function(s) {
    m <- P[[s]]; ix <- IX[[s]]$later; M <- g$pred[[task("cross-entropy", s, XI, ETA)]]$later; G <- g$pred[[task("goals", s)]]$later
    ce <- function(k, col) if (is.null(e[[k]])) NA_real_ else e[[k]][[s]]$later[, col]
    tibble(s = s, b = ix$b, J = ix$J, i = m$i[ix$row], j = m$j[ix$row], res = m$res[ix$row], M1 = M[, 1], Mx = M[, 2], G1 = G[, 1], Gx = G[, 2],
           E1 = ce("own", 1), Ex = ce("own", 2), C1 = ce("clubelo_all", 1), Cx = ce("clubelo_all", 2), D1 = ce("clubelo_previous", 1), Dx = ce("clubelo_previous", 2))
  }) |> mutate(o1 = res == "1", o12 = res != "2")
  stopifnot(!anyNA(later$M1), !anyNA(later$E1))
  pool <- function(we, wg = 0, E1 = later$E1, Ex = later$Ex) {
    wg <- ifelse(is.na(later$G1), 0, wg)
    b1 <- wg * replace_na(later$G1, 0) + (1 - wg) * later$M1; bx <- wg * replace_na(later$Gx, 0) + (1 - wg) * later$Mx
    list(p1 = ifelse(we > 0, we * E1 + (1 - we) * b1, b1), px = ifelse(we > 0, we * Ex + (1 - we) * bx, bx))
  }
  w <- w_elo(later$J); lp <- function(a, c) exp((1 - w) * log(a) + w * log(c))
  u1 <- lp(later$M1, later$E1); ux <- lp(later$Mx, later$Ex); u2 <- lp(1 - later$M1 - later$Mx, 1 - later$E1 - later$Ex)
  third <- function(x) ifelse(is.na(x), 1/3, x)
  arms <- list(final = pool(w), with_goals = pool(w, pmin(0.10 * later$J / NJ, 1)), market = list(p1 = later$M1, px = later$Mx),
               elo = list(p1 = later$E1, px = later$Ex), goals = list(p1 = third(later$G1), px = third(later$Gx)),
               log_pool = list(p1 = u1 / (u1 + ux + u2), px = ux / (u1 + ux + u2)), uniform = list(p1 = rep(1/3, nrow(later)), px = rep(1/3, nrow(later))))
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
  # Points per match, shrunk towards the league mean mu: (points + k mu) / (played + k); mu and k from the previous seasons
  KS <- c(0, 1, 2, 4, 6, 8, 10, 12, 15, 20, 25, 30, 40, 60); ppm <- function(x, k, mu) x$current + (x$current + k * mu) / pmax(x$played + k, 1e-9) * (NJ - x$played)
  sel <- map_dfr(EVAL, function(s) { a <- base[base$s < s, ]; mu <- mean(a$final) / NJ; tibble(s = s, mu = mu, k = KS[which.min(map_dbl(KS, ~ mean(abs(ppm(a, .x, mu) - a$final))))]) })
  v <- sel[match(B$s, sel$s), ]; err$points_per_match <- abs(ppm(B, v$k, v$mu) - B$final)
  note("points_per_match_k_min", min(sel$k)); note("points_per_match_k_max", max(sel$k))
  note("error_half_season", mean(err$final[abs(NJ - B$J - NJ / 2) <= 1])); note("blocks", n_distinct(paste(B$s, B$b)))

  by_stage <- function(x, J, name) tibble(stage = c(stage(J), rep("Total", length(x))), x = c(x, x)) |> group_by(stage) |> summarise("{name}" := mean(x), .groups = "drop")
  # error_low, error_high: 95% bootstrap interval over seasons (only for all the forecasts together)
  out$accuracy_by_stage <- imap_dfr(err, ~ by_stage(.x, B$J, "error") |> mutate(forecast = .y) |>
      left_join(transmute(bootstrap_seasons(B$s, .x), stage = "Total", error_low = low, error_high = high), by = "stage")) |>
    left_join(imap_dfr(rps_arm, ~ mutate(by_stage(.x, later$J, "rps"), forecast = .y)), by = c("forecast", "stage")) |> relocate(forecast)
  out$error_curve <- imap_dfr(err, ~ tibble(forecast = .y, to_go = round(NJ - B$J), x = .x)) |> group_by(forecast, to_go) |> summarise(error = mean(x), .groups = "drop")
  pairs <- list("Final - market only (value of Elo)" = c("final", "market"), "Final + goals model - final (value of goals)" = c("with_goals", "final"),
                "Logarithmic - linear pooling" = c("log_pool", "final"), "Final - uniform (1/3)" = c("final", "uniform"), "Final - points per match" = c("final", "points_per_match"))
  out$ablation <- imap_dfr(pairs, function(p, nm) { d <- err[[p[1]]] - err[[p[2]]]
    bind_rows(map_dfr(c("0", "1-2", "3-4"), ~ mutate(bootstrap_seasons(B$s[st == .x], d[st == .x]), stage = .x)), mutate(bootstrap_seasons(B$s, d), stage = "Total")) |> mutate(comparison = nm, .before = 1) })

  # ---------- ClubElo and own Elo, J < 3 (only if 02_elo.R found data/clubelo.csv)
  if (!is.null(e$clubelo_all)) {
    ce <- function(f, a1, ax) { p <- pool(w, 0, a1, ax); mean(rps(p$p1, p$px, later$o1, later$o12)[f]) }
    out$clubelo <- map_dfr(list(c("2324", "2425", "2526"), c("2425", "2526")), function(ss) { f <- later$s %in% ss & later$J < 3
      tibble(seasons = paste(ss, collapse = " "), source = c("ClubElo", "ClubElo, previous seasons", "Own Elo", "No Elo"),
             rps = c(ce(f, later$C1, later$Cx), if (length(ss) == 2) ce(f, later$D1, later$Dx) else NA, mean(rps_arm$final[f]), mean(rps_arm$market[f]))) })
  }

  # ---------- Hyperparameters: RPS over all the seasons, and rolling selection of xi, eta, w0 and kappa, for the two criteria
  terms_of <- function(md) { cf <- g$tasks |> filter(model == md) |> distinct(xi, eta)
    list(cf = cf, d = map(set_names(SEASONS[-1]), function(s) {
      ix <- IX[[s]]$later; r <- P[[s]]$res[ix$row]; el <- e$own[[s]]$later; ini <- ix$J < ELO_J_MAX
      map(seq_len(nrow(cf)), function(c) {
        m <- g$pred[[task(md, s, cf$xi[c], cf$eta[c])]]$later; a <- m[, 1] - (r == "1"); b <- m[, 1] + m[, 2] - (r != "2"); sums <- function(x) rowsum(x[ini], ix$J[ini])[, 1]
        da <- el[, 1] - m[, 1]; db <- el[, 1] + el[, 2] - m[, 1] - m[, 2]
        list(n = length(a), late = sum(a[!ini]^2 + b[!ini]^2) / 2, J = sort(unique(ix$J[ini])), A = sums(a^2 + b^2), B = sums(a * da + b * db), C = sums(da^2 + db^2)) }) })) }
  best <- function(D, c, ss) {
    l <- map(ss, ~ D$d[[.x]][[c]]); get <- function(x) unlist(map(l, x)); J <- get("J"); A <- get("A"); Bq <- get("B"); C <- get("C"); nn <- sum(get("n")); late <- sum(get("late"))
    f <- function(q) { w <- q[1] * exp(-q[2] * J); (late + sum(A + 2 * w * Bq + w^2 * C) / 2) / nn }
    o <- map(list(c(.9, .5), c(.5, .05), c(.3, 3)), ~ optim(.x, f, method = "L-BFGS-B", lower = c(0, 0), upper = c(1, 5), control = list(factr = 1e3)))
    o <- o[[which.min(map_dbl(o, "value"))]]; c(o$par, o$value)
  }
  surface <- rolling <- selected <- list()
  for (md in c("cross-entropy", "squared error")) {
    D <- terms_of(md); nc <- nrow(D$cf)
    surface[[md]] <- D$cf |> mutate(criterion = md, rps = map_dbl(seq_len(nc), ~ best(D, .x, SEASONS[-1])[3]))
    el <- map_dfr(EVAL, function(s) { q <- map(seq_len(nc), ~ best(D, .x, SEASONS[SEASONS >= "0607" & SEASONS < s])); c <- which.min(map_dbl(q, 3))
      tibble(criterion = md, season = s, xi = D$cf$xi[c], eta = D$cf$eta[c], w0 = q[[c]][1], kappa = q[[c]][2]) })
    p <- map_dfr(EVAL, function(s) { r <- el[el$season == s, ]; m <- g$pred[[task(md, s, r$xi, r$eta)]]$later; f <- later[later$s == s, ]; w <- ifelse(f$J < ELO_J_MAX, r$w0 * exp(-r$kappa * f$J), 0)
      tibble(p1 = w * f$E1 + (1 - w) * m[, 1], px = w * f$Ex + (1 - w) * m[, 2]) })
    er <- error(p$p1, p$px); rr <- rps(p$p1, p$px, later$o1, later$o12); selected[[md]] <- el
    rolling[[md]] <- bind_rows(mutate(bootstrap_seasons(B$s, er - err$final), measure = "points", fixed = mean(err$final), rolling = mean(er)),
                               mutate(bootstrap_seasons(later$s, rr - rps_arm$final), measure = "rps", fixed = mean(rps_arm$final), rolling = mean(rr))) |> mutate(criterion = md, .before = 1)
  }
  out$hyperparameter_surface <- bind_rows(surface); out$rolling_selection <- bind_rows(rolling); out$selected_hyperparameters <- bind_rows(selected)

  # ---------- Other figures quoted in the text
  co <- later |> mutate(st = stage(J)) |> group_by(st) |> summarise(cor = cor(M1, E1), dg = mean(abs(M1 - G1), na.rm = TRUE))
  walk(match(STAGES, co$st), function(q) { note(paste0("cor_market_elo_", co$st[q]), co$cor[q]); note(paste0("diff_market_goals_", co$st[q]), co$dg[q]) })
  # Elo during more matchdays: w0 exp(-kappa J) without cut, and with a floor, chosen with the previous seasons
  dJ <- later |> transmute(s, J, a = M1 - o1, b = M1 + Mx - o12, da = E1 - M1, db = E1 + Ex - M1 - Mx) |> group_by(s, J) |>
    summarise(A = sum(a^2 + b^2), Bq = sum(a * da + b * db), C = sum(da^2 + db^2), .groups = "drop")
  walk(c("no_cut", "floor"), function(v) {
    fw <- function(q, J) if (v == "floor") q[3] + (q[1] - q[3]) * exp(-q[2] * J) else q[1] * exp(-q[2] * J)
    wv <- numeric(nrow(later))
    for (ss in EVAL[-(1:2)]) {
      a <- filter(dJ, s < ss); f <- function(q) { w <- fw(q, a$J); sum(a$A + 2 * w * a$Bq + w^2 * a$C) }
      o <- map(list(c(.9, .5, .02), c(.5, .05, .1), c(.3, 3, 0)), ~ optim(if (v == "floor") .x else .x[1:2], f, method = "L-BFGS-B", lower = 0, upper = if (v == "floor") c(1, 5, 1) else c(1, 5)))
      o <- o[[which.min(map_dbl(o, "value"))]]; k <- later$s == ss; wv[k] <- fw(o$par, later$J[k])
    }
    ok <- B$s %in% EVAL[-(1:2)]; p <- pool(wv); d <- bootstrap_seasons(B$s[ok], (error(p$p1, p$px) - err$final)[ok])
    note(paste0("elo_", v, "_dif"), d$dif); note(paste0("elo_", v, "_low"), d$low); note(paste0("elo_", v, "_high"), d$high) })
  # Pooling the published odds of block b with the model: weight v of the model, optimal and chosen with the previous seasons
  ob <- map_dfr(SEASONS[-1], function(s) {
    m <- P[[s]]; ix <- IX[[s]]$own; M <- g$pred[[task("cross-entropy", s, XI, ETA)]]$own; el <- e$own[[s]]$own; w <- w_elo(ix$J); r <- m$res[ix$row]; s1 <- m$s1[ix$row]; sx <- m$sx[ix$row]
    m1 <- ifelse(w > 0, w * el[, 1] + (1 - w) * M[, 1], M[, 1]); mx <- ifelse(w > 0, w * el[, 2] + (1 - w) * M[, 2], M[, 2])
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
  by_season <- ev |> group_by(calibration, stage, season) |> summarise(coverage = mean(inside), interval_score = mean(is), brier = mean(brier), .groups = "drop")
  ci <- function(x) { b <- bootstrap_seasons(seq_along(x), x); c(b$low, b$high) }
  out$intervals <- ev |> group_by(calibration, stage) |> summarise(coverage = mean(inside), interval_score = mean(is), brier = mean(brier), .groups = "drop") |>
    left_join(by_season |> group_by(calibration, stage) |> summarise(coverage_low = ci(coverage)[1], coverage_high = ci(coverage)[2],
                                                                     interval_score_low = ci(interval_score)[1], interval_score_high = ci(interval_score)[2], .groups = "drop"), by = c("calibration", "stage"))
  out$interval_differences <- expand_grid(calibration = c("production", "chosen with previous seasons"), measure = c("coverage", "interval_score", "brier"), stage = unique(by_season$stage)) |>
    pmap_dfr(function(calibration, measure, stage) { x <- by_season[by_season$stage == stage, ]; a <- x[x$calibration == calibration, ]; b <- x[x$calibration == "none", ]
      stopifnot(all(a$season == b$season)); mutate(bootstrap_seasons(a$season, a[[measure]] - b[[measure]]), calibration = calibration, measure = measure, stage = stage, .before = 1) })
  out$interval_rules <- distinct(chosen, season, rule)
  out$drift <- tibble(season = names(dr$drift), drift = unname(dr$drift), drift_all = dr$drift_all)
  out$drift_by_lag <- dr$pairs |> group_by(lag) |> summarise(variance = mean(v), n = n())
  note("drift_r2", summary(lm(variance ~ lag, out$drift_by_lag, weights = n))$r.squared)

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
  E <- list(production = abs(dy$model - dy$final), dynamic = abs(dy$dynamic - dy$final), average = abs((dy$model + dy$dynamic) / 2 - dy$final))
  CB <- list(production = dy$final >= dy$l0 & dy$final <= dy$u0, dynamic = dy$final >= dy$p05 & dy$final <= dy$p95)
  IS <- list(production = interval_score(dy$l0, dy$u0, dy$final), dynamic = interval_score(dy$p05, dy$p95, dy$final))
  gr <- list("0" = stage(dy$J) == "0", "1-2" = stage(dy$J) == "1-2", "J 0-2" = dy$J < 3, "Total" = rep(TRUE, nrow(dy)))
  out$dynamic <- imap_dfr(gr, function(f, nm) map_dfr(names(E), ~ tibble(model = .x, stage = nm, error = mean(E[[.x]][f]), coverage = if (is.null(CB[[.x]])) NA else mean(CB[[.x]][f]), interval_score = if (is.null(IS[[.x]])) NA else mean(IS[[.x]][f]))))
  out$dynamic_differences <- imap_dfr(gr, function(f, nm) { bs <- function(x, model, measure) mutate(bootstrap_seasons(dy$season[f], x[f]), model = model, measure = measure, stage = nm)
    bind_rows(bs(E$dynamic - E$production, "dynamic", "points"), bs(E$average - E$production, "average", "points"), bs(IS$dynamic - IS$production, "dynamic", "interval score")) })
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
message("Written: ", paste0("results/", names(r[[1]]), ".csv", collapse = ", "))
