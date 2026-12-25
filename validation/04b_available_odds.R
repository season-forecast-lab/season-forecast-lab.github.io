# How much the forecasts of the *Market* model depend on the odds available for the matches that have not been played (Section 6.5), once the first
# matchday has been played. Before each block b, three levels of information:
#   none          the odds of played matches only
#   next block    also those of block b, as in the rest of the validation
#   two blocks    also those of block b + 1. They were collected after block b was played, so they contain some future information: it is
#                 an optimistic limit and not a validation
# Writes work/available_odds_<division>.rds        About 4 minutes per division with 12 cores. N_SIM: simulated seasons per block (4000 by default).
source("validation/common.R", encoding = "UTF-8")
N_SIM_VAL <- as.integer(Sys.getenv("N_SIM", 4000)); LEVELS <- c("none" = -1, "next block" = 0, "two blocks" = 1)
COLS <- c("home", "away", "date", "s1", "sx", "s2", "su")

one_task <- function(tk) {
  m <- matches[[tk$s]]; final <- points_won(m, n); teams <- sort(unique(m$home)); p0 <- list()
  before <- matches[[SEASONS[match(tk$s, SEASONS) - 1]]][, COLS]; before <- before[!is.na(before$s1), ]
  all_teams <- c(teams, setdiff(sort(unique(c(before$home, before$away))), teams)); before$i <- match(before$home, all_teams); before$j <- match(before$away, all_teams); v <- c(COLS, "i", "j")
  do.call(rbind, lapply(sort(tk$blocks), function(b) {
    played <- m[m$block < b, ]; J <- nrow(played) / (n / 2); if (J < 1) return(NULL)
    pending <- m[m$block >= b, ]; ref <- min(pending$date); current <- points_won(played, n); early <- J < J_START
    do.call(rbind, lapply(names(LEVELS), function(info) {
      open <- LEVELS[[info]] >= 0 & pending$block <= b + LEVELS[[info]] & !is.na(pending$s1); o <- pending[open, ]; if (nrow(o)) o$su <- NA_real_
      key <- paste(info, early)
      q <- if (early) fit_fast(rbind(before[, v], played[, v], o[, v]), ref, XI_START, length(all_teams), ETA, p0[[key]]) else fit_fast(rbind(played, o), ref, XI, n, ETA, p0[[key]]); p0[[key]] <<- q$par
      l <- goal_rates(q, pending$i, pending$j); x <- probs_fast(l$lh, l$la, q$rho); p <- cbind(x$p1, x$px); p[open, ] <- cbind(pending$s1, pending$sx)[open, ]
      model <- current + as.numeric(rowsum(c(3 * p[, 1] + p[, 2], 3 * (1 - p[, 1] - p[, 2]) + p[, 2], numeric(n)), c(pending$i, pending$j, seq_len(n))))
      sds <- cbind(change_sd(tabulate(c(pending$i[!open], pending$j[!open]), n), div$drift, early_season_sd(J, div$early)))
      set.seed(1000 * (as.integer(tk$s) %% 1e6) + b)
      r <- simulate_fast(p[, 1], p[, 2], pending$i, pending$j, !open, q, current, sds, is_reserve_team(teams), div$zones, div$n_relegated, N_SIM_VAL)
      data.frame(season = tk$s, b = b, J = J, information = info, k = seq_len(n), final = final, model = model, p05 = r$p05, p95 = r$p95)
    }))
  }))
}

cl <- start_cluster(); clusterExport(cl, c("LEVELS", "COLS", "N_SIM_VAL"))
for (division in divisions_arg()) {
  div <- DIVISIONS[[division]]; z <- readRDS(work_file("matches", division)); matches <- z$matches; n <- z$n
  tasks <- list_flatten(map(rev(EVAL), function(s) { bl <- sort(unique(matches[[s]]$block)); map(1:3, ~ list(s = s, blocks = bl[ceiling(seq_along(bl) / length(bl) * 3) == .x])) }))
  clusterExport(cl, c("matches", "n", "div"))
  r <- as_tibble(do.call(rbind, parLapplyLB(cl, tasks, one_task, chunk.size = 1))) |> arrange(information, season, b, k)
  saveRDS(r, work_file("available_odds", division)); message(div$name, ": ready")
}
stopCluster(cl)
