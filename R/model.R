# Forecast of the final standings of a football league from betting odds and Elo ratings.
#
# Match model:   Poisson goals with the Dixon-Coles correction; attack a_i and defence d_i of each team (Section 4.1)
# Estimation:    strengths fitted to the bookmaker-implied probabilities by cross-entropy (Section 4.2)
# Elo prior:     strengths as a linear function of the Elo rating, used before matchday 3 only (Sections 4.3 and 4.4)
# Standings:     exact expected points; intervals, positions and zone probabilities by simulation (Section 4.5)
# Calibration:   random change of team strength in each simulated season (Section 4.6)
#
# Data frames of matches have the columns
#   date, home, away        date and teams
#   i, j                    index of the home and away team in `teams`
#   hg, ag, res             goals and result ("1" home win, "X" draw, "2" away win); played matches only
#   odds_1, odds_x, odds_2  decimal odds of home win, draw and away win (average of the bookmakers)
#   odds_over, odds_under   decimal odds of more and fewer than 2.5 goals (may be NA)

MAX_GOALS <- 10

# --- Production settings ----------------------------------------------------------------------------------------------

MODEL_VERSION <- "1.2"                      # 1.1 (24 December 2026): Elo weights of each division; no effect from matchday 3 on
                                            # 1.2 (24 December 2026): age of the played matches counted up to the next round
XI <- 0.04                                  # time decay per day of the odds of played matches
ETA <- 0.01                                 # penalty on the squared strengths
ELO_J_MAX <- 3                              # the Elo prior is used while J < 3 matchdays played (J_E in Eq. 5)
N_SIM <- 10000                              # simulated seasons

# Divisions: teams, zones (positions from-to, reserve teams skipped), relegated teams, reserve teams of 2026/27,
# Elo-to-strength coefficients (mu, h, rho before the tanh transform, beta_a, beta_d, delta_a, delta_d), weight of the
# Elo prior, omega * exp(-kappa * J) after J matchdays (Eq. 5), and calibration of the intervals
# (drift = sigma_d per matchday; early = sigma_0 up to matchday `full`, decreasing to 0 at matchday `zero`)
DIVISIONS <- list(
  first = list(name = "LaLiga 1ªD", n_teams = 20, zones = list(title = c(1, 1), top4 = c(1, 4)), n_relegated = 3,
               reserves = character(), elo_coef = c(0.08643, 0.2804, -0.3231, 0.2620, 0.1525, 0, 0),
               elo_weight = c(omega = 0.94, kappa = 0.54), drift = 0, early = NULL),
  second = list(name = "LaLiga 2ªD", n_teams = 22, zones = list(promotion = c(1, 2), playoff = c(3, 6)), n_relegated = 4,
                reserves = c("Celta B", "Sociedad B"),
                elo_coef = c(0.02162, 0.3026, -0.3563, 0.2506, 0.2010, 0.01413, -0.1335),
                elo_weight = c(omega = 0.63, kappa = 0.11), drift = 0.037, early = c(sd = 0.15, full = 10, zero = 20))
)

# --- Match model ------------------------------------------------------------------------------------------------------

# Dixon-Coles correction for low scores: x home goals, y away goals, lh and la expected goals
tau_dc <- function(x, y, lh, la, rho) {
  out <- rep(1, length(x))
  out[x == 0 & y == 0] <- (1 - lh * la * rho)[x == 0 & y == 0]
  out[x == 0 & y == 1] <- (1 + lh * rho)[x == 0 & y == 1]
  out[x == 1 & y == 0] <- (1 + la * rho)[x == 1 & y == 0]
  out[x == 1 & y == 1] <- 1 - rho
  out
}

# Parameter vector -> list: goal level mu, home advantage h, rho in (-0.2, 0.2), attack a and defence d of each team
unpack <- function(p, n) {
  list(mu = p[1], h = p[2], rho = 0.2 * tanh(p[3]), a = p[3 + 1:n], d = p[3 + n + 1:n], par = p)
}
start_values <- function(n) c(log(1.1), 0.2, 0, rep(0, 2 * n))

# Expected goals of the home (lh) and away (la) teams
goal_rates <- function(q, i, j) {
  list(lh = exp(q$mu + q$h + q$a[i] - q$d[j]), la = exp(q$mu + q$a[j] - q$d[i]))
}

# Probabilities of home win, draw, away win and fewer than 2.5 goals, one row per match
outcome_probs <- function(lh, la, rho) {
  g <- 0:MAX_GOALS
  PH <- outer(lh, g, function(l, x) dpois(x, l))
  PA <- outer(la, g, function(l, y) dpois(y, l))
  fewer_a <- cbind(0, t(apply(PA, 1, cumsum))[, -length(g), drop = FALSE])   # P(away goals < x)
  p1 <- rowSums(PH * fewer_a)
  px <- rowSums(PH * PA)
  p2 <- 1 - p1 - px
  under <- PH[, 1] * (PA[, 1] + PA[, 2] + PA[, 3]) + PH[, 2] * (PA[, 1] + PA[, 2]) + PH[, 3] * PA[, 1]
  # Dixon-Coles correction of 0-0, 0-1, 1-0 and 1-1 (the total mass does not change)
  c00 <- PH[, 1] * PA[, 1] * (-lh * la * rho); c01 <- PH[, 1] * PA[, 2] * (lh * rho)
  c10 <- PH[, 2] * PA[, 1] * (la * rho);       c11 <- PH[, 2] * PA[, 2] * (-rho)
  cbind(p1 = p1 + c10, px = px + c00 + c11, p2 = p2 + c01, under = under + c00 + c01 + c10 + c11)
}

predict_matches <- function(q, m) {
  l <- goal_rates(q, m$i, m$j)
  p <- outcome_probs(l$lh, l$la, q$rho)
  data.frame(p1 = p[, "p1"], px = p[, "px"], p2 = p[, "p2"], lh = l$lh, la = l$la)
}

# --- From odds to probabilities ---------------------------------------------------------------------------------------

remove_margin_prop <- function(o1, ox, o2) {
  m <- cbind(1 / o1, 1 / ox, 1 / o2)
  m / rowSums(m)
}

# Shin (1993): the margin is attributed to a proportion z of insiders, which corrects the favourite-longshot bias
remove_margin_shin <- function(o1, ox, o2) {
  m <- cbind(1 / o1, 1 / ox, 1 / o2)
  t(apply(m, 1, function(v) {
    if (any(is.na(v))) return(rep(NA_real_, 3))
    B <- sum(v)
    f <- function(z) sum((sqrt(z^2 + 4 * (1 - z) * v^2 / B) - z) / (2 * (1 - z))) - 1
    z <- if (f(0) <= 0) 0 else uniroot(f, c(0, 0.4))$root
    p <- (sqrt(z^2 + 4 * (1 - z) * v^2 / B) - z) / (2 * (1 - z))
    p / sum(p)
  }))
}

# --- Estimation -------------------------------------------------------------------------------------------------------

# Strengths that best reproduce the market probabilities of all the matches in `m` at once: played matches weighted by
# exp(-xi * days since the match) and upcoming matches with published odds, with weight 1. If `p0` (a previous solution)
# is used as the starting point, reset p0[3]: rho may be saturated, where its gradient vanishes.
fit_market <- function(m, ref_date, n, xi = XI, eta = ETA, p0 = NULL) {
  m <- m[!is.na(m$odds_1) & !is.na(m$odds_x) & !is.na(m$odds_2), ]
  w <- exp(-xi * pmax(0, as.numeric(ref_date - m$date)))
  p <- remove_margin_shin(m$odds_1, m$odds_x, m$odds_2)
  ou <- with(m, cbind(1 / odds_under, 1 / odds_over)); ou <- ou / rowSums(ou)
  has_ou <- !is.na(ou[, 1])
  loss <- function(par) {
    q <- unpack(par, n)
    l <- goal_rates(q, m$i, m$j)
    pr <- pmax(outcome_probs(l$lh, l$la, q$rho), 1e-12)
    e <- p[, 1] * log(pr[, "p1"]) + p[, 2] * log(pr[, "px"]) + p[, 3] * log(pr[, "p2"])
    e_ou <- ou[, 1] * log(pr[, "under"]) + ou[, 2] * log(pmax(1 - pr[, "under"], 1e-12))
    -sum(w * (e + ifelse(has_ou, e_ou, 0))) + eta * sum(q$a^2 + q$d^2)
  }
  fit <- optim(if (is.null(p0)) start_values(n) else p0, loss, method = "BFGS", control = list(maxit = 500))
  unpack(fit$par, n)
}

# Strengths given by the Elo ratings (`elo`: data frame team, elo), in the order of `teams`
elo_strengths <- function(elo, teams, reserves, coef) {
  x <- (elo$elo[match(teams, elo$team)] - mean(elo$elo)) / 100
  f <- as.numeric(teams %in% reserves)
  list(mu = coef[1], h = coef[2], rho = 0.2 * tanh(coef[3]), a = coef[4] * x + coef[6] * f, d = coef[5] * x + coef[7] * f)
}

# Weight of the Elo model after J matchdays (vector). weights: omega and kappa, the element elo_weight of DIVISIONS
elo_weight <- function(J, weights, has_elo = TRUE) if (has_elo) ifelse(J < ELO_J_MAX, weights[["omega"]] * exp(-weights[["kappa"]] * J), 0) else 0 * J

# Probabilities of the pending matches: linear pool of the market model and the Elo model (q_elo = NULL: market only)
combine <- function(pending, q_market, J, q_elo = NULL, weights = NULL) {
  w <- elo_weight(J, weights, !is.null(q_elo))
  p <- predict_matches(q_market, pending)[, c("p1", "px", "p2")]
  if (w > 0) p <- w * predict_matches(q_elo, pending)[, c("p1", "px", "p2")] + (1 - w) * p
  dplyr::bind_cols(dplyr::select(pending, home, away), p)
}

# --- Standings --------------------------------------------------------------------------------------------------------

result_of <- function(hg, ag) dplyr::case_when(hg > ag ~ "1", hg == ag ~ "X", TRUE ~ "2")

standings <- function(m) {
  dplyr::bind_rows(
    dplyr::transmute(m, team = home, gf = hg, ga = ag, pts = c(3, 1, 0)[match(res, c("1", "X", "2"))]),
    dplyr::transmute(m, team = away, gf = ag, ga = hg, pts = c(0, 1, 3)[match(res, c("1", "X", "2"))])
  ) |>
    dplyr::group_by(team) |>
    dplyr::summarise(played = dplyr::n(), pts = sum(pts), gf = sum(gf), ga = sum(ga), .groups = "drop")
}

# Double round-robin: all the home-away pairs not played yet
pending_matches <- function(m, teams) {
  tidyr::expand_grid(home = teams, away = teams) |>
    dplyr::filter(home != away) |>
    dplyr::anti_join(m, by = c("home", "away")) |>
    dplyr::mutate(i = match(home, teams), j = match(away, teams))
}

# Standard deviation sigma_0 of the uncertainty of the current strengths after J matchdays
early_season_sd <- function(J, par = NULL) {
  if (is.null(par)) return(0)
  par[["sd"]] * min(1, max(0, (par[["zero"]] - J) / (par[["zero"]] - par[["full"]])))
}

# Expected goals that reproduce the probabilities p1 and p2 of each match for a given rho (vectorised Newton steps from
# lh, la, limited to 0.5 on the log scale)
implied_rates <- function(p1, p2, rho, lh, la, iter = 30, h = 1e-5) {
  x <- cbind(log(lh), log(la))
  for (k in seq_len(iter)) {
    f0 <- outcome_probs(exp(x[, 1]), exp(x[, 2]), rho)
    r1 <- f0[, "p1"] - p1; r2 <- f0[, "p2"] - p2
    if (max(abs(c(r1, r2))) < 1e-8) break
    fa <- outcome_probs(exp(x[, 1] + h), exp(x[, 2]), rho); fb <- outcome_probs(exp(x[, 1]), exp(x[, 2] + h), rho)
    j11 <- (fa[, "p1"] - f0[, "p1"]) / h; j21 <- (fa[, "p2"] - f0[, "p2"]) / h
    j12 <- (fb[, "p1"] - f0[, "p1"]) / h; j22 <- (fb[, "p2"] - f0[, "p2"]) / h
    det <- j11 * j22 - j12 * j21
    x[, 1] <- x[, 1] - pmax(-0.5, pmin(0.5, (j22 * r1 - j12 * r2) / det))
    x[, 2] <- x[, 2] - pmax(-0.5, pmin(0.5, (j11 * r2 - j21 * r1) / det))
  }
  list(lh = exp(x[, 1]), la = exp(x[, 2]))
}

# Simulates the rest of the season n_sim times.
#   q         strengths (used for the scores, and for the probabilities of the matches not in `probs`)
#   pending   pending matches; probs: their probabilities (home, away, p1, px, p2)
#   table     output of standings(); teams; reserves (skipped when counting the zones)
#   played    played matches (i, j, hg, ag). If given, scores are drawn too, among those compatible with the drawn result, and
#             teams level on points are ordered by the rules of the league: head-to-head points, head-to-head goal
#             difference, overall goal difference and goals scored; then at random. With three or more teams level, the rules are
#             applied once to the whole group. If NULL, ties are broken at random
#   drift     sigma_d: each team receives a strength change delta ~ N(0, early_sd^2 + drift^2 (R+1)(2R+1)/(6R)), where R is
#             the number of its remaining matches, i.e. the variance of the mean of a random walk over them. With D = delta_home -
#             delta_away, the expected goals that reproduce the probabilities of a match are multiplied by exp(D/2) and
#             exp(-D/2)
#   fixed     matches (home, away) that are not perturbed: those with published odds, which are played within days
# The expected points are exact and are NOT perturbed: the calibration only affects the dispersion (p05-p95, positions and
# zone probabilities).
simulate_season <- function(q, pending, table, teams, reserves, n_sim = N_SIM, probs = NULL, played = NULL,
                            zones = DIVISIONS$second$zones, n_relegated = 4, drift = 0, fixed = NULL, early_sd = 0) {
  n <- length(teams)
  is_reserve <- teams %in% reserves
  pr <- if (nrow(pending)) predict_matches(q, pending)
  if (!is.null(probs) && nrow(probs)) {
    k <- match(paste(probs$home, probs$away), paste(pending$home, pending$away))
    pr[k, c("p1", "px", "p2")] <- as.data.frame(probs[, c("p1", "px", "p2")])
  }
  with_scores <- !is.null(played)
  n_pen <- nrow(pending)
  perturbed <- rep(FALSE, n_pen)
  if ((drift > 0 || early_sd > 0) && n_pen)
    perturbed <- !(paste(pending$home, pending$away) %in% paste(fixed$home, fixed$away))
  if (any(perturbed)) {
    R <- tabulate(c(pending$i[perturbed], pending$j[perturbed]), n)
    delta <- matrix(stats::rnorm(n * n_sim), n) *
      sqrt(early_sd^2 + drift^2 * (R + 1) * (2 * R + 1) / (6 * pmax(R, 1)))
    # Probabilities of each perturbed match on a grid of D (linear interpolation in the loop)
    grid <- seq(-1.5, 1.5, by = 0.02)
    cd <- which(perturbed)
    li <- implied_rates(pr$p1[cd], pr$p2[cd], q$rho, pr$lh[cd], pr$la[cd])
    pg <- outcome_probs(rep(li$lh, length(grid)) * exp(rep(grid, each = length(cd)) / 2),
                        rep(li$la, length(grid)) * exp(-rep(grid, each = length(cd)) / 2), q$rho)
    P1 <- matrix(pg[, "p1"], length(cd)); PX <- matrix(pg[, "px"], length(cd))
    zero <- which.min(abs(grid))   # correction (about 0) so that D = 0 gives exactly the input probability
    P1 <- pmin(pmax(P1 - P1[, zero] + pr$p1[cd], 0), 1); PX <- pmin(pmax(PX - PX[, zero] + pr$px[cd], 0), 1 - P1)
    row_cd <- integer(n_pen); row_cd[cd] <- seq_along(cd)
  }
  pts_sim <- matrix(table$pts[match(teams, table$team)], nrow = n, ncol = n_sim)
  if (with_scores) {
    gf_sim <- matrix(table$gf[match(teams, table$team)], nrow = n, ncol = n_sim)
    ga_sim <- matrix(table$ga[match(teams, table$team)], nrow = n, ncol = n_sim)
    GH <- GA <- matrix(0L, n_pen, n_sim)
    g <- 0:MAX_GOALS
    x <- rep(g, times = length(g)); y <- rep(g, each = length(g))
    category <- ifelse(x > y, 1L, ifelse(x == y, 2L, 3L))
  }
  for (k in seq_len(n_pen)) {
    r <- stats::runif(n_sim)
    i <- pending$i[k]; j <- pending$j[k]
    if (perturbed[k]) {
      u <- (pmin(pmax(delta[i, ] - delta[j, ], grid[1]), grid[length(grid)]) - grid[1]) / 0.02
      a <- pmin(floor(u), length(grid) - 2); w <- u - a; f <- row_cd[k]
      p1 <- P1[f, a + 1] * (1 - w) + P1[f, a + 2] * w; px <- PX[f, a + 1] * (1 - w) + PX[f, a + 2] * w
      res <- ifelse(r < p1, 1L, ifelse(r < p1 + px, 2L, 3L))
    } else {
      res <- ifelse(r < pr$p1[k], 1L, ifelse(r < pr$p1[k] + pr$px[k], 2L, 3L))
    }
    pts_sim[i, ] <- pts_sim[i, ] + c(3, 1, 0)[res]
    pts_sim[j, ] <- pts_sim[j, ] + c(0, 1, 3)[res]
    if (with_scores) {
      pm <- stats::dpois(x, pr$lh[k]) * stats::dpois(y, pr$la[k]) *
        tau_dc(x, y, rep(pr$lh[k], length(x)), rep(pr$la[k], length(x)), q$rho)
      for (cat in 1:3) {
        s <- which(res == cat)
        if (!length(s)) next
        cells <- which(category == cat)
        drawn <- cells[sample.int(length(cells), length(s), replace = TRUE, prob = pmax(pm[cells], 1e-12))]
        GH[k, s] <- x[drawn]; GA[k, s] <- y[drawn]
      }
      gf_sim[i, ] <- gf_sim[i, ] + GH[k, ]; ga_sim[i, ] <- ga_sim[i, ] + GA[k, ]
      gf_sim[j, ] <- gf_sim[j, ] + GA[k, ]; ga_sim[j, ] <- ga_sim[j, ] + GH[k, ]
    }
  }
  lot <- matrix(stats::runif(n * n_sim), n)
  pos <- matrix(NA_integer_, n, n_sim)
  if (with_scores) {
    row_pen <- matrix(NA_integer_, n, n); row_pen[cbind(pending$i, pending$j)] <- seq_len(n_pen)
    hg_pl <- matrix(NA_real_, n, n); hg_pl[cbind(played$i, played$j)] <- played$hg
    ag_pl <- matrix(NA_real_, n, n); ag_pl[cbind(played$i, played$j)] <- played$ag
    gd <- gf_sim - ga_sim
    for (s in seq_len(n_sim)) {
      p <- pts_sim[, s]
      h_pts <- h_gd <- numeric(n)
      for (v in unique(p[duplicated(p)])) {
        grp <- which(p == v)
        pairs <- expand.grid(i = grp, j = grp); pairs <- pairs[pairs$i != pairs$j, ]
        f <- row_pen[cbind(pairs$i, pairs$j)]
        a <- ifelse(is.na(f), hg_pl[cbind(pairs$i, pairs$j)], GH[cbind(f, s)])
        b <- ifelse(is.na(f), ag_pl[cbind(pairs$i, pairs$j)], GA[cbind(f, s)])
        ph <- ifelse(a > b, 3, ifelse(a == b, 1, 0)); pa <- ifelse(b > a, 3, ifelse(a == b, 1, 0))
        h_pts[grp] <- tapply(c(ph, pa), factor(c(pairs$i, pairs$j), levels = grp), sum)
        h_gd[grp] <- tapply(c(a - b, b - a), factor(c(pairs$i, pairs$j), levels = grp), sum)
      }
      pos[order(-p, -h_pts, -h_gd, -gd[, s], -gf_sim[, s], lot[, s]), s] <- seq_len(n)
    }
  } else {
    pos <- apply(-(pts_sim + lot / 10), 2, rank)
  }
  # Zones: order of the full table, skipping the reserve teams
  pos_zone <- matrix(NA, n, n_sim)
  pos_zone[!is_reserve, ] <- apply(pos[!is_reserve, , drop = FALSE], 2, rank)
  zone_probs <- lapply(zones, function(z) rowMeans(pos_zone >= z[1] & pos_zone <= z[2]))
  expected <- table$pts[match(teams, table$team)]
  if (n_pen) {
    e <- tapply(c(3 * pr$p1 + pr$px, 3 * pr$p2 + pr$px), factor(c(pending$i, pending$j), levels = seq_len(n)), sum)
    e[is.na(e)] <- 0
    expected <- expected + as.numeric(e)
  }
  dplyr::tibble(
    team = teams,
    played = table$played[match(teams, table$team)],
    points = table$pts[match(teams, table$team)],
    expected = expected,
    p05 = apply(pts_sim, 1, stats::quantile, 0.05),
    p95 = apply(pts_sim, 1, stats::quantile, 0.95),
    pos05 = apply(pos, 1, stats::quantile, 0.05, type = 1),
    pos95 = apply(pos, 1, stats::quantile, 0.95, type = 1),
    !!!zone_probs,
    relegation = rowMeans(pos > n - n_relegated)
  ) |>
    dplyr::arrange(dplyr::desc(expected))
}

# --- The whole forecast of a division ---------------------------------------------------------------------------------

# played: played matches with their pre-match odds; upcoming: matches with published odds (home, away, date and odds) or NULL;
# elo: data frame (team, elo) or NULL (needed only before the third matchday). `upcoming_probs` (home, away, p1, px, p2)
# replaces the probabilities obtained from the average odds of `upcoming`: the live system averages the
# Shin probabilities of the individual bookmakers.
forecast_division <- function(played, division, upcoming = NULL, elo = NULL, n_sim = N_SIM, upcoming_probs = NULL) {
  div <- DIVISIONS[[division]]
  teams <- sort(unique(c(played$home, played$away)))
  if (length(teams) != div$n_teams) stop("The first matchday must be complete: ", length(teams), " teams found")
  index <- function(m) dplyr::mutate(m, i = match(home, teams), j = match(away, teams))
  played <- index(played)
  pending <- pending_matches(played, teams)
  J <- nrow(played) / (div$n_teams / 2)
  if (NROW(upcoming)) {
    upcoming <- index(dplyr::semi_join(upcoming, pending, by = c("home", "away")))
    if (is.null(upcoming_probs)) {
      p <- remove_margin_shin(upcoming$odds_1, upcoming$odds_x, upcoming$odds_2)
      upcoming_probs <- dplyr::tibble(home = upcoming$home, away = upcoming$away, p1 = p[, 1], px = p[, 2], p2 = p[, 3])
    }
  }
  # The age of the played matches is counted up to the first day with upcoming odds, as in the validation
  ref_date <- if (NROW(upcoming)) max(played$date, min(upcoming$date)) else max(played$date)
  q <- fit_market(dplyr::bind_rows(played, upcoming), ref_date, length(teams))
  q_elo <- if (!is.null(elo) && J < ELO_J_MAX) elo_strengths(elo, teams, div$reserves, div$elo_coef)
  probs <- combine(pending, q, J, q_elo, div$elo_weight)
  if (NROW(upcoming_probs))
    probs <- dplyr::bind_rows(dplyr::anti_join(probs, upcoming_probs, by = c("home", "away")), upcoming_probs)
  sim <- simulate_season(q, pending, standings(played), teams, div$reserves, n_sim, probs, played, div$zones,
                         div$n_relegated, div$drift, upcoming_probs, early_season_sd(J, div$early))
  list(forecast = sim, J = J, strengths = dplyr::tibble(team = teams, attack = q$a, defence = q$d), q = q, probs = probs)
}
