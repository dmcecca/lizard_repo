# =============================================================================
# 07_temporal_slopes_brms.R
# How does each fish-coral relationship change through the disturbance-recovery cycle?
# For every fish species x coral genus pair in the fixed pair list (brt_pairs() in 00_setup.R: data/fish_coral_pairs_figure6.csv), and in each exposure zone,
# a Bayesian model (brms) estimates the fish-coral slope in three periods:
#   2011 (pre-disturbance), 2015/2017 (disturbance; the average of the two years' slopes), 2020 (post-disturbance).
# The three slopes are turned into a trajectory class, which gives the table used to draw Figure 6.
#
# Model (one per pair and exposure zone):   fish count ~ coral_sc * Year + offset(log(area_1000)) + (1 | SiteDepthTransect)
#   fish count   = raw counts per transect (density / 4 for the 5 m belt, / 20 for the 1 m belt), zero-inflated Poisson
#   area_1000    = surveyed area in units of 1000 m2 (0.25 or 0.05), so coefficients stay on the per-1000 m2 scale
#   (Set COUNT_MODEL <- FALSE to reproduce the original analysis on density values.)
#   coral_sc     = coral cover standardised within each model (mean 0, SD 1)
#   SiteDepthTransect = one ID per transect position (site, depth stratum and transect number)
#   Priors: intercept normal(-2.3, 1.5); coefficients normal(0, 1); random-effect SD student-t(3, 0, 1.5); zero-inflation beta(1, 1)
#
# Produces (outputs/temporal_slopes_counts/):
#   pairs_used.csv                             the fish x coral pairs that were modelled
#   fish_coral_relationship_change_table.csv   the table read by script 08 (same layout as the original table)
#   period_slopes_long.csv                     slope, 95% interval and symbol for each period of every model
#   comparison_with_original_table.csv         cell-by-cell comparison with an earlier Figure 6 table, if one is placed in data/ (optional)
#   threshold_sensitivity.csv                  cells retained at stricter minimum-data rules (for the Methods / reviewer reply)
#   unclassified_patterns.csv                  patterns not covered by the rules below (check by hand)
# Run time: many hours (88 pairs x 4 exposure zones). Each model's slopes are saved, so a stopped run can be restarted.
# Needs:    brms, emmeans
# =============================================================================

# Sets the working directory to the project folder (the folder holding R and data) if it isn't already.
# This works when the script is open in RStudio; otherwise run setwd("path to lizard_repo") first.
if (!file.exists("R/00_setup.R")) setwd(dirname(dirname(rstudioapi::getSourceEditorContext()$path)))
source("R/00_setup.R")
require_pkgs(c("brms", "emmeans", "readr"))
library(brms); library(emmeans); library(readr)

# ---- Settings ------------------------------------------------------------------
MIN_NONZERO_ZONE   <- 5                 # a model needs at least this many records of the species in the exposure zone (as in script 06)
MIN_NONZERO_PERIOD <- 1                 # ... and at least this many in each of the three periods
SPARSE_PERIOD      <- 3                 # cells with fewer records than this in any period are flagged as 'sparse' (see sensitivity file)
CHAINS <- 4; ITER <- 3000; WARMUP <- 1000
SEED   <- SEED_MASTER
EXPOSURES    <- c("Lagoon", "Sheltered", "Oblique", "Exposed")
TRAJECTORIES <- c("Stable", "Stronger", "Weaker", "Change", "Bounce back")

COUNT_MODEL <- TRUE   # TRUE: raw counts + area offset (revision); FALSE: density values (original submission)
res_dir   <- if (COUNT_MODEL) "temporal_slopes_counts" else "temporal_slopes"   # separate folders, so cached slopes are not mixed
cache_dir <- dirname(out_path(res_dir, "model_slopes", ".keep"))
set.seed(SEED)

# ---- 1. Data ------------------------------------------------------------------
pairs <- brt_pairs()          # the pair list set by PAIR_SOURCE in 00_setup.R
write.csv(pairs, out_path(res_dir, "pairs_used.csv"), row.names = FALSE)
lizard <- read_lizard()
lizard <- lizard |>
  mutate(Year = factor(Year), Exposure = as.character(Exposure),
         SiteDepthTransect = interaction(Site, Depth, Transect, sep = "-", drop = TRUE))
stopifnot(all(pairs$fish %in% names(lizard)), all(pairs$coral %in% names(lizard)))
# Belt multiplier per species, from the whole data set (4 = 5 m belt, 250 m2; 20 = 1 m belt, 50 m2)
belt_mult <- vapply(unique(pairs$fish), \(f) belt_multiplier(lizard[[f]]), numeric(1))

# ---- 2. Helpers ------------------------------------------------------------------
# 95% highest-density interval of a vector of posterior draws
hdi95 <- function(x, mass = 0.95) {
  x <- sort(x); n <- length(x); k <- floor(mass * n)
  i <- which.min(x[(k + 1):n] - x[1:(n - k)])
  c(lower = x[i], upper = x[i + k])
}
# "+" if the interval is above zero, "-" if below zero, "n" if it spans zero
symbol <- function(x) { h <- hdi95(x); if (h["lower"] > 0) "+" else if (h["upper"] < 0) "-" else "n" }

template_fit <- NULL
# Slopes of the three periods (matrix of posterior draws) for one pair in one exposure zone; NULL if it cannot be fitted
fit_slopes <- function(fish, coral, zone) {
  d <- lizard |> filter(Exposure == zone) |>
    transmute(Year, SiteDepthTransect,
              y = if (COUNT_MODEL) as.integer(round(.data[[fish]] / belt_mult[[fish]])) else as.integer(round(.data[[fish]])),
              area_1000 = if (COUNT_MODEL) 1 / belt_mult[[fish]] else 1,   # 0.25 (5 m belt, 250 m2) or 0.05 (1 m belt, 50 m2)
              coral = as.numeric(.data[[coral]])) |>
    filter(!is.na(y), !is.na(coral)) |> droplevels()
  period <- c("2011" = "2011", "2015" = "2015/2017", "2017" = "2015/2017", "2020" = "2020")[as.character(d$Year)]
  nz <- tapply(d$y > 0, period, sum)
  if (sum(d$y > 0) < MIN_NONZERO_ZONE || any(nz < MIN_NONZERO_PERIOD) || length(unique(d$coral)) < 3) return(NULL)
  d$coral_sc <- as.numeric(scale(d$coral))
  priors <- prior(normal(-2.3, 1.5), class = "Intercept") + prior(normal(0, 1), class = "b") +
            prior(student_t(3, 0, 1.5), class = "sd") + prior(beta(1, 1), class = "zi")
  fam <- zero_inflated_poisson()
  # The Stan model is compiled once (first fit) and reused for every later pair, which saves most of the run time
  fit <- tryCatch({
    if (is.null(template_fit)) {
      f1 <- brm(y ~ coral_sc * Year + offset(log(area_1000)) + (1 | SiteDepthTransect), data = d, family = fam, prior = priors,
                chains = CHAINS, iter = ITER, warmup = WARMUP, cores = min(CHAINS, parallel::detectCores()),
                control = list(adapt_delta = 0.95, max_treedepth = 15), seed = SEED, refresh = 0, silent = 2)
      template_fit <<- f1; f1
    } else {
      update(template_fit, newdata = d, chains = CHAINS, iter = ITER, warmup = WARMUP,
             cores = min(CHAINS, parallel::detectCores()), seed = SEED, refresh = 0, silent = 2)
    }},
    error = function(e) { message("  brms failed: ", conditionMessage(e)); NULL })
  if (is.null(fit)) return(NULL)
  # Convergence diagnostics for this model (saved with the draws and summarised in convergence_summary.csv)
  sm <- posterior::summarise_draws(posterior::as_draws_df(fit), "rhat", "ess_bulk", "ess_tail")
  sm <- sm[grepl("^(b_|sd_|zi|Intercept)", sm$variable), ]
  np <- brms::nuts_params(fit)
  diag <- c(max_rhat = max(sm$rhat, na.rm = TRUE), min_ess_bulk = min(sm$ess_bulk, na.rm = TRUE),
            min_ess_tail = min(sm$ess_tail, na.rm = TRUE),
            divergent = sum(np$Value[np$Parameter == "divergent__"]))
  em <- emtrends(fit, ~ Year, var = "coral_sc")                    # slope for each year, link scale
  draws <- as.matrix(coda::as.mcmc(em))
  colnames(draws) <- levels(d$Year)
  out <- cbind(`2011` = draws[, "2011"], `2015/2017` = rowMeans(draws[, c("2015", "2017")]), `2020` = draws[, "2020"])
  attr(out, "diag") <- diag
  out
}

# Trajectory class from the three symbols (+ positive, - negative, n neutral) and, for the same symbol throughout, the size of the slope
#   Stable       the same symbol in all three periods, with no clear change in the size of the slope
#   Stronger     the slope gets steeper: a neutral slope in 2011 that becomes + or - in 2020, or a + or - slope whose size
#                increases (|slope 2020| > |slope 2011|, 95% interval of the difference excludes zero)
#   Weaker       the slope gets flatter: a + or - slope in 2011 that becomes neutral in 2020, or a + or - slope whose size decreases
#   Change       the slope is + in 2011 and - in 2020, or the reverse ("+ to -", "- to +")
#   Bounce back  the same symbol in 2011 and 2020 but a different one in 2015/2017 (e.g. "+ - +", "n + n")
classify <- function(draws) {
  s <- apply(draws, 2, symbol); s1 <- s[1]; s2 <- s[2]; s3 <- s[3]
  if (s1 == s2 && s2 == s3) {
    if (s1 == "n") return(list(class = "Stable", text = "n", symbols = s))
    size_change <- hdi95(abs(draws[, 3]) - abs(draws[, 1]))
    cls <- if (size_change["lower"] > 0) "Stronger" else if (size_change["upper"] < 0) "Weaker" else "Stable"
    return(list(class = cls, text = s1, symbols = s))
  }
  if (s1 == s3) return(list(class = "Bounce back", text = paste(s1, s2, s3), symbols = s))
  if (s1 != "n" && s3 != "n") return(list(class = "Change", text = paste(s1, "to", s3), symbols = s))
  if (s1 == "n") return(list(class = "Stronger", text = s3, symbols = s))
  if (s3 == "n") return(list(class = "Weaker", text = s1, symbols = s))
  list(class = NA_character_, text = paste(s, collapse = " "), symbols = s)
}

# ---- 3. Fit every pair in every exposure zone -------------------------------------
jobs <- tidyr::crossing(pairs, zone = EXPOSURES) |> arrange(match(paste(coral, fish), paste(pairs$coral, pairs$fish)), match(zone, EXPOSURES))
results <- vector("list", nrow(jobs))
diags   <- vector("list", nrow(jobs))
for (k in seq_len(nrow(jobs))) {
  j <- jobs[k, ]
  f <- file.path(cache_dir, paste0(safe_file(paste(j$fish, j$coral, j$zone)), ".rds"))
  if (file.exists(f)) { draws <- readRDS(f) } else {
    message("Model ", k, " / ", nrow(jobs), ": ", j$fish, " ~ ", j$coral, " (", j$zone, ")")
    draws <- fit_slopes(j$fish, j$coral, j$zone)
    saveRDS(draws, f)                       # NULL is saved too, so pairs that cannot be fitted are not retried
  }
  if (is.null(draws)) next
  zd <- lizard[lizard$Exposure == j$zone, ]
  min_period_n <- min(tapply(zd[[j$fish]] > 0, c("2011" = "a", "2015" = "b", "2017" = "b", "2020" = "c")[as.character(zd$Year)], sum))
  cl <- classify(draws)
  h  <- apply(draws, 2, hdi95)
  results[[k]] <- tibble(coral = j$coral, fish = j$fish, zone = j$zone, period = colnames(draws),
                         slope = colMeans(draws), lower95 = h["lower", ], upper95 = h["upper", ],
                         symbol = cl$symbols, trajectory = cl$class, cell = cl$text,
                         zone_records = sum(zd[[j$fish]] > 0), min_period_records = min_period_n)
  dg <- attr(draws, "diag")
  if (!is.null(dg)) diags[[k]] <- tibble(coral = j$coral, fish = j$fish, zone = j$zone, !!!as.list(dg))
}
long <- bind_rows(results)
write.csv(long, out_path(res_dir, "period_slopes_long.csv"), row.names = FALSE)

# Convergence diagnostics: one row per model, plus a one-line overview
conv <- bind_rows(diags)
if (nrow(conv)) {
  write.csv(conv, out_path(res_dir, "convergence_summary.csv"), row.names = FALSE)
  message(nrow(conv), " models: max R-hat = ", round(max(conv$max_rhat), 3),
          "; min bulk ESS = ", round(min(conv$min_ess_bulk)), "; min tail ESS = ", round(min(conv$min_ess_tail)),
          "; models with divergent transitions = ", sum(conv$divergent > 0))
}
# Sensitivity to the minimum-data rule: how many cells remain, and how many are not 'Stable', at stricter thresholds
sens <- long |> distinct(coral, fish, zone, trajectory, zone_records, min_period_records) |>
  tidyr::crossing(min_records_per_period = c(1, 3, 5)) |> filter(min_period_records >= min_records_per_period) |>
  group_by(min_records_per_period) |> summarise(cells = n(), not_stable = sum(trajectory != "Stable", na.rm = TRUE),
                                               percent_not_stable = round(100 * not_stable / cells, 1))
write.csv(sens, out_path(res_dir, "threshold_sensitivity.csv"), row.names = FALSE)
write.csv(filter(distinct(long, coral, fish, zone, trajectory, cell), is.na(trajectory)),
          out_path(res_dir, "unclassified_patterns.csv"), row.names = FALSE)

# ---- 4. Table in the layout read by script 08 --------------------------------------
cells <- long |> distinct(coral, fish, zone, trajectory, cell) |> filter(!is.na(trajectory))
layout <- expand.grid(trajectory = TRAJECTORIES, zone = EXPOSURES, stringsAsFactors = FALSE)   # 20 columns
rows <- pairs |> rowwise() |> mutate(vals = list(vapply(seq_len(nrow(layout)), \(i) {
  m <- cells$cell[cells$coral == coral & cells$fish == fish & cells$zone == layout$zone[i] & cells$trajectory == layout$trajectory[i]]
  if (length(m)) m[1] else ""
}, character(1)))) |> ungroup()
pretty <- \(x) gsub("\\.", " ", x)
body <- do.call(rbind, lapply(seq_len(nrow(rows)), \(i) c(
  if (i == 1 || rows$coral[i] != rows$coral[i - 1]) pretty(rows$coral[i]) else "", pretty(rows$fish[i]), rows$vals[[i]])))
header1 <- c("", "", unlist(lapply(EXPOSURES, \(e) c(e, rep("", length(TRAJECTORIES) - 1)))))
header2 <- c("Coral genus", "Fish", rep(TRAJECTORIES, length(EXPOSURES)))
write.table(rbind(header1, header2, body), out_path(res_dir, "fish_coral_relationship_change_table.csv"),
            sep = ",", row.names = FALSE, col.names = FALSE, na = "", qmethod = "double")

# ---- 5. Comparison with the original table ------------------------------------------
read_table_long <- function(file) {
  raw <- read_csv(file, col_names = FALSE, show_col_types = FALSE, col_types = cols(.default = "c"))
  zone <- tidyr::fill(tibble(z = as.character(unlist(raw[1, 3:22]))) |> mutate(z = na_if(z, "")), z)$z
  traj <- as.character(unlist(raw[2, 3:22]))
  b <- raw[-c(1, 2), 1:22]; names(b) <- c("coral", "fish", paste(zone, traj, sep = "|"))
  b$coral <- tidyr::fill(tibble(coral = na_if(b$coral, "")), coral)$coral
  b |> filter(!is.na(fish)) |> tidyr::pivot_longer(-c(coral, fish), values_drop_na = TRUE) |>
    tidyr::separate(name, c("zone", "trajectory"), sep = "\\|") |>
    transmute(coral = gsub(" ", ".", coral), fish = gsub(" ", ".", fish), zone, trajectory, cell = str_squish(value))
}
if (!file.exists(CHANGE_TABLE_FILE)) {
  message("Original Figure 6 table not found (", CHANGE_TABLE_FILE, "); comparison with it skipped.")
} else {
original <- read_table_long(CHANGE_TABLE_FILE)
cmp <- full_join(rename(original, original_trajectory = trajectory, original_cell = cell),
                 rename(distinct(cells, coral, fish, zone, trajectory, cell), new_trajectory = trajectory, new_cell = cell),
                 by = c("coral", "fish", "zone")) |>
  mutate(same_class = original_trajectory == new_trajectory, same_cell = same_class & original_cell == new_cell)
write.csv(cmp, out_path(res_dir, "comparison_with_original_table.csv"), row.names = FALSE)
message("Cells in the original table: ", nrow(original), "; in the new table: ", nrow(cells),
        "; present in both: ", sum(!is.na(cmp$original_cell) & !is.na(cmp$new_cell)),
        "; same trajectory class: ", sum(cmp$same_class, na.rm = TRUE), "; identical cell: ", sum(cmp$same_cell, na.rm = TRUE))
}
# ---- 6. Counts + offset versus the original density models (needs the original run in outputs/temporal_slopes/) ----
orig_file <- out_path("temporal_slopes", "period_slopes_long.csv")
if (COUNT_MODEL && file.exists(orig_file)) {
  key <- c("coral", "fish", "zone")
  o <- read.csv(orig_file) |> distinct(coral, fish, zone, trajectory_orig = trajectory, cell_orig = cell)
  n <- long |> distinct(coral, fish, zone, trajectory_new = trajectory, cell_new = cell)
  sl <- inner_join(read.csv(orig_file) |> select(all_of(key), period, slope_orig = slope, lo_o = lower95, hi_o = upper95),
                   long |> select(all_of(key), period, slope_new = slope, lo_n = lower95, hi_n = upper95),
                   by = c(key, "period"))
  cmp <- full_join(o, n, by = key)
  write.csv(cmp, out_path(res_dir, "comparison_counts_vs_density_cells.csv"), row.names = FALSE)
  summ <- tibble(cells_original = sum(!is.na(cmp$trajectory_orig)), cells_new = sum(!is.na(cmp$trajectory_new)),
                 cells_in_both = sum(!is.na(cmp$trajectory_orig) & !is.na(cmp$trajectory_new)),
                 same_trajectory = sum(cmp$trajectory_orig == cmp$trajectory_new, na.rm = TRUE),
                 identical_cell = sum(cmp$trajectory_orig == cmp$trajectory_new & cmp$cell_orig == cmp$cell_new, na.rm = TRUE),
                 correlation_of_period_slopes = cor(sl$slope_orig, sl$slope_new),
                 median_interval_width_ratio_new_over_orig = median((sl$hi_n - sl$lo_n) / (sl$hi_o - sl$lo_o)))
  write.csv(summ, out_path(res_dir, "comparison_counts_vs_density_summary.csv"), row.names = FALSE)
  print(t(summ))
  print(table(original = cmp$trajectory_orig, new = cmp$trajectory_new, useNA = "ifany"))
}
message("Done: table written to ", file.path(OUT_DIR, res_dir))
