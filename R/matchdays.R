# Matchday of each played match, inferred from the dates (the data sources do not give it). Used by the charts only.

# First and last day of the round a date belongs to: Friday-Monday or Tuesday-Thursday
round_start <- function(date) date - c(2, 3, 0, 1, 2, 0, 1)[as.POSIXlt(date)$wday + 1]
round_end <- function(date) round_start(date) + ifelse(as.POSIXlt(round_start(date))$wday == 5, 3, 2)

# 1. A round with at least n_teams/4 matches is a matchday (the second match of a team in the same round is left out).
# 2. The other matches (postponed, brought forward, matchday just started) go to the closest matchday in which neither team has
#    played, earlier ones first. If there is none, the match that is in the way is moved to another free matchday if possible.
# 3. New matchdays: a match later than the last round belongs to the current matchday; an earlier one was brought forward from a
#    matchday not played yet. If there are more matchdays than matches played by any team, one of them was split, and the two
#    closest ones without teams in common are joined.
# 4. Matchdays are numbered in chronological order; attr(, "early") marks the matches brought forward.
# Checked with the 42 seasons 2005/06-2025/26: at the end of each season all the matchdays are complete.
assign_matchdays <- function(m, n_teams) {
  n <- nrow(m)
  if (!n) return(structure(integer(), early = logical()))
  f <- as.numeric(m$date)
  teams <- sort(unique(c(m$home, m$away)))
  i <- match(m$home, teams); j <- match(m$away, teams)
  o <- order(f)
  round <- as.numeric(round_start(m$date))
  first_in_round <- rep(TRUE, n)
  for (v in unique(round)) {
    seen <- integer()
    for (p in o[round[o] == v]) {
      if (i[p] %in% seen || j[p] %in% seen) first_in_round[p] <- FALSE else seen <- c(seen, i[p], j[p])
    }
  }
  n_v <- table(round[first_in_round])
  full <- sort(as.numeric(names(n_v)[n_v >= n_teams / 4]))
  day <- rep(NA_integer_, n)
  sel <- first_in_round & round %in% full
  day[sel] <- match(round[sel], full)
  n_full <- length(full)
  centre <- vapply(seq_len(n_full), function(r) stats::median(f[day %in% r]), numeric(1))
  last <- if (n_full) max(centre) else -Inf
  is_early <- rep(FALSE, n_full)
  busy <- matrix(FALSE, length(teams), n_full)
  busy[cbind(i[sel], day[sel])] <- TRUE
  busy[cbind(j[sel], day[sel])] <- TRUE
  for (p in o[is.na(day[o])]) {
    free <- which(!busy[i[p], ] & !busy[j[p], ])
    early_p <- f[p] <= last
    cand <- free[free <= n_full]
    if (!length(cand)) cand <- free[free > n_full & is_early[free] == early_p]
    if (!length(cand) && n_full && (early_p || length(centre) >= 2 * (n_teams - 1))) {
      for (r in order(abs(f[p] - centre[seq_len(n_full)]))) {
        q <- which(day %in% r & (i %in% c(i[p], j[p]) | j %in% c(i[p], j[p])))
        if (length(q) != 1) next
        free_q <- setdiff(which(!busy[i[q], seq_len(n_full)] & !busy[j[q], seq_len(n_full)]), r)
        if (!length(free_q)) next
        r2 <- free_q[which.min(abs(f[q] - centre[free_q]))]
        busy[c(i[q], j[q]), r] <- FALSE; busy[c(i[q], j[q]), r2] <- TRUE; day[q] <- r2
        cand <- r
        break
      }
    }
    if (length(cand)) {
      before <- cand[centre[cand] <= f[p]]
      if (length(before)) cand <- before
      r <- cand[which.min(abs(f[p] - centre[cand]))]
    } else {
      centre <- c(centre, f[p]); is_early <- c(is_early, early_p)
      busy <- cbind(busy, FALSE); r <- length(centre)
    }
    day[p] <- r; busy[i[p], r] <- TRUE; busy[j[p], r] <- TRUE
  }
  repeat {
    ks <- sort(unique(day))
    if (length(ks) <= max(tabulate(c(i, j)))) break
    in_day <- lapply(ks, function(k) c(i[day == k], j[day == k]))
    med <- vapply(ks, function(k) stats::median(f[day == k]), numeric(1))
    early_k <- ks > n_full & is_early[ks]     # matches brought forward are not joined with the others
    best <- NULL; dist <- Inf
    for (a in seq_along(ks)) for (b in seq_along(ks)) {
      if (a < b && early_k[a] == early_k[b] && !length(intersect(in_day[[a]], in_day[[b]])) &&
          abs(med[a] - med[b]) < dist) {
        best <- ks[c(a, b)]; dist <- abs(med[a] - med[b])
      }
    }
    if (is.null(best)) break
    day[day == best[2]] <- best[1]
  }
  ks <- sort(unique(day))
  med <- vapply(ks, function(k) stats::median(f[day == k]), numeric(1))
  early_k <- ks > n_full & is_early[ks]
  key <- ifelse(ks <= n_full, med, ifelse(early_k, 1e9 + ks, pmax(med, last + 0.5)))
  k <- match(day, ks)
  structure(rank(key, ties.method = "first")[k], early = early_k[k])
}
