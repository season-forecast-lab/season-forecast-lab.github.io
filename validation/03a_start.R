# *Market* model with the odds of the previous season (Section 4.3).   Writes work/start_<division>.rds        About 3 minutes with 12 cores.
#   start     first matchdays (J < J_START): matches of the season in progress and of the previous one in the same league, with a single
#             time decay xi_0, for every value of xi_0 and eta. NA from J_START on
#   long      the same with xi_0 = XI_START during the whole season (Table 2)
#   three     the same as `start` with the three previous seasons instead of one (Section 6.2)
source("validation/common.R", encoding = "UTF-8")
XI0S <- c(0.0019, 0.005, 0.01, 0.015, 0.02, 0.03, 0.04)

one_task <- function(k) {
  tk <- tasks[k, ]; m <- matches[[tk$season]]; ix <- index[[tk$season]]; s <- match(tk$season, SEASONS)
  before <- bind_rows(matches[SEASONS[max(1, s - tk$before):(s - 1)]]) |> filter(!is.na(s1)) |> mutate(block = 0)
  teams <- sort(unique(c(m$home, m$away))); all_teams <- c(teams, setdiff(sort(unique(c(before$home, before$away))), teams))
  a <- bind_rows(before, m) |> mutate(i = match(home, all_teams), j = match(away, all_teams)); n_all <- length(all_teams)
  later <- matrix(NA_real_, nrow(ix$later), 2); own <- matrix(NA_real_, nrow(ix$own), 2); fits <- list(); p0 <- NULL
  for (b in sort(unique(m$block))) {
    if (tk$arm != "long" && sum(m$block < b) / (n / 2) >= J_START) break
    now <- a$block == b; u <- a[a$block <= b, ]; u$su[u$block == b] <- NA            # the live odds of the next round include 1-X-2 only
    q <- fit_fast(u, min(a$date[now]), tk$xi, n_all, tk$eta, p0); p0 <- q$par
    pr <- function(r) { l <- goal_rates(q, m$i[r], m$j[r]); x <- probs_fast(l$lh, l$la, q$rho); cbind(x$p1, x$px) }
    kl <- which(ix$later$b == b); if (length(kl)) later[kl, ] <- pr(ix$later$row[kl])
    ko <- which(ix$own$b == b); own[ko, ] <- pr(ix$own$row[ko])
    fits[[as.character(b)]] <- list(mu = q$mu, h = q$h, rho = q$rho, a = q$a[seq_len(n)], d = q$d[seq_len(n)])
  }
  list(later = later, own = own, fits = if (tk$arm == "start") fits)
}

cl <- start_cluster()
for (division in divisions_arg()) {
  z <- readRDS(work_file("matches", division)); matches <- z$matches; index <- z$index; n <- z$n
  tasks <- bind_rows(tibble(arm = "long", season = EVAL, xi = XI_START, eta = ETA, before = 1), tibble(arm = "three", season = EVAL, xi = XI_START, eta = ETA, before = 3),
                     crossing(arm = "start", season = SEASONS[-1], xi = XI0S, eta = c(0.001, 0.01, 0.1, 1), before = 1))
  clusterExport(cl, c("tasks", "matches", "index", "n"))
  pred <- parLapplyLB(cl, seq_len(nrow(tasks)), one_task, chunk.size = 1)
  saveRDS(list(tasks = tasks, pred = pred), work_file("start", division)); message(DIVISIONS[[division]]$name, ": ", nrow(tasks), " tasks")
}
stopCluster(cl)
