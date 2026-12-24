# Forecasts of every block of the 21 seasons with each value of the hyperparameters: market model with cross-entropy and with
# squared error (xi x eta).   Writes work/grid_<division>.rds        About 15 minutes with 12 cores.
source("validation/common.R", encoding = "UTF-8")
XIS <- c(0, 0.02, 0.04, 0.06, 0.08, 0.12)
seasons <- if (nzchar(Sys.getenv("SEASONS"))) strsplit(Sys.getenv("SEASONS"), ",")[[1]] else SEASONS      # a subset, for testing

one_task <- function(k) {
  tk <- tasks[k, ]; m <- matches[[tk$season]]; p0 <- NULL
  r <- lapply(sort(unique(m$block)), function(b) {
    played <- m[m$block < b, ]; own <- m[m$block == b, ]; later <- m[m$block > b, ]; ref <- min(own$date)
    own$su <- NA_real_                                       # the live odds of the next round include 1-X-2 only
    q <- fit_fast(rbind(played, own), ref, tk$xi, n, tk$eta, p0, squared = tk$model == "squared error"); p0 <<- q$par
    pr <- function(d) if (nrow(d)) { l <- goal_rates(q, d$i, d$j); x <- probs_fast(l$lh, l$la, q$rho); cbind(x$p1, x$px) } else matrix(0, 0, 2)
    list(l = pr(later), o = pr(own))
  })
  list(later = do.call(rbind, lapply(r, `[[`, "l")), own = do.call(rbind, lapply(r, `[[`, "o")))
}

cl <- start_cluster()
for (division in divisions_arg()) {
  z <- readRDS(work_file("matches", division)); matches <- z$matches; n <- z$n; t0 <- Sys.time()
  tasks <- bind_rows(crossing(season = seasons, model = "cross-entropy", xi = XIS, eta = c(0.001, 0.01, 0.1, 1)),
                     crossing(season = seasons, model = "squared error", xi = XIS, eta = c(0.0002, 0.002, 0.02, 0.2)))
  clusterExport(cl, c("tasks", "matches", "n"))
  pred <- suppressWarnings(parLapplyLB(cl, seq_len(nrow(tasks)), one_task, chunk.size = 1))
  stopifnot(!anyNA(unlist(lapply(pred, `[[`, "later"))))
  saveRDS(list(tasks = tasks, pred = pred), work_file(if (identical(seasons, SEASONS)) "grid" else "grid_test", division))
  message(DIVISIONS[[division]]$name, ": ", nrow(tasks), " tasks, ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
}
stopCluster(cl)
