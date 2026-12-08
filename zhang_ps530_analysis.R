# Replication: Feigenbaum & Gross (2024), Table 4(A) + extension
# run from project root; data from https://doi.org/10.7910/DVN/SM89VW

# setup ----

library(data.table)
library(fixest)   # 0.11.2, same as authors
library(ggplot2)

set.seed(530)
n_perm <- 1000

data_file <- "replication-run/Data/Linked Data/Linked Women.csv"
out_dir <- "extension-output"
dir.create(out_dir, showWarnings = FALSE)

d <- fread(data_file)

# one row = one woman in 1920 or 1930, linked to t+10
# histid_tele = matched set (1 operator + controls)
# tele_city_year = city x start year

d[, start_year := substr(tele_city_year, 1, 4)]
d[, still_operator := as.numeric(tele_2)]
d[, working := as.numeric(has_occ_2)]
d[, op := as.numeric(operator)]
d[, cut := as.numeric(cutover_prev_decade)]
d[, op_x_cut := op * cut]

# checks: cutover constant within city-year,
# one city-year and one operator per set
stopifnot(d[, uniqueN(cut), by = tele_city_year][, all(V1 == 1)])
stopifnot(d[, uniqueN(tele_city_year), by = histid_tele][, all(V1 == 1)])
stopifnot(d[, sum(op), by = histid_tele][, all(V1 == 1)])

# describe sample (Q6) ----

wmean <- function(x, w) sum(x * w) / sum(w)

describe <- d[, .(
  women = .N,
  operator_sets = uniqueN(histid_tele),
  cities = uniqueN(tele_city),
  age = wmean(age_1, ipw),
  never_married = wmean(as.numeric(marst_1 == 6), ipw),
  still_operator = wmean(still_operator, ipw),
  working = wmean(working, ipw)
), by = .(group = fifelse(operator, "Operators", "Matched controls"),
          city = fifelse(cutover_prev_decade, "Cutover in next decade",
                         "No cutover in next decade"))]
setorder(describe, -group, city)
fwrite(describe, file.path(out_dir, "table_describe.csv"))
print(describe)

# weighted share still operator by group x cutover, SE clustered by city
cell_means <- rbindlist(lapply(c(TRUE, FALSE), function(o) {
  rbindlist(lapply(c(FALSE, TRUE), function(cc) {
    sub <- d[operator == o & cutover_prev_decade == cc]
    fit <- feols(still_operator ~ 1, data = sub, weights = ~ipw,
                 cluster = ~tele_city)
    data.table(operator = o, cutover = cc,
               share = coef(fit)[[1]], se = se(fit)[[1]])
  }))
}))
fwrite(cell_means, file.path(out_dir, "cell_means.csv"))

raw_did <- with(cell_means,
  (share[operator & cutover] - share[operator & !cutover]) -
  (share[!operator & cutover] - share[!operator & !cutover]))
cat("Raw weighted difference-in-differences:", round(raw_did, 4), "\n")

cell_means[, group := fifelse(operator, "Operators at start",
                              "Matched controls")]
cell_means[, x := fifelse(cutover, "Cutover in next decade",
                          "No cutover in next decade")]
cell_means[, x := factor(x, levels = c("No cutover in next decade",
                                       "Cutover in next decade"))]
fig_describe <- ggplot(cell_means,
                       aes(x = x, y = share, group = group,
                           colour = group)) +
  geom_line(linewidth = 0.7) +
  geom_pointrange(aes(ymin = share - 1.96 * se, ymax = share + 1.96 * se),
                  size = 0.4, linewidth = 0.6) +
  geom_text(data = cell_means[cutover == TRUE],
            aes(label = group), hjust = -0.15, size = 3.3,
            show.legend = FALSE) +
  scale_colour_manual(values = c("Operators at start" = "#2a78d6",
                                 "Matched controls" = "#eb6834")) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"),
                     limits = c(0, NA)) +
  scale_x_discrete(expand = expansion(add = c(0.4, 1))) +
  labs(x = NULL, y = "Working as a telephone operator ten years later") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none", panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())
ggsave(file.path(out_dir, "fig_describe.pdf"), fig_describe,
       width = 6, height = 3.8)

# Table 4(A) cols 1-2 (Q7) ----

# same spec as authors' Table 4, 5, 6.R
fe_controls <- "age_1 + bpl_1 + race + hispanic_1 + marst_1"
f_city <- as.formula(paste("still_operator ~ op + op_x_cut |",
                           fe_controls, "+ tele_city_year"))
f_pair <- as.formula(paste("still_operator ~ op + op_x_cut |",
                           fe_controls, "+ histid_tele"))
# cutover main effect is absorbed by the FEs

m_city <- feols(f_city, data = d, weights = ~ipw, cluster = ~tele_city)
m_pair <- feols(f_pair, data = d, weights = ~ipw, cluster = ~tele_city)

original <- data.table(
  column = c("(1) City-year FE", "(2) Operator-set FE"),
  original_est = c(-0.087, -0.081), original_se = c(0.013, 0.014),
  original_n = c(153752, 153752))
replicated <- data.table(
  column = original$column,
  replicated_est = c(coef(m_city)[["op_x_cut"]],
                     coef(m_pair)[["op_x_cut"]]),
  replicated_se = c(se(m_city)[["op_x_cut"]], se(m_pair)[["op_x_cut"]]),
  replicated_n = c(nobs(m_city), nobs(m_pair)))
compare <- merge(original, replicated, by = "column")
fwrite(compare, file.path(out_dir, "table_replication.csv"))
print(compare)
stopifnot(all(abs(round(compare$replicated_est, 3) -
                 compare$original_est) < 1e-9))

# change one choice at a time (Q8) ----

alt <- list(
  "Authors' choice" =
    m_pair,
  "No inverse-probability weights" =
    feols(f_pair, data = d, cluster = ~tele_city),
  "No individual FEs (age, birthplace, race, marital status)" =
    feols(still_operator ~ op + op_x_cut | histid_tele, data = d,
          weights = ~ipw, cluster = ~tele_city),
  "Cluster by operator set instead of city" =
    feols(f_pair, data = d, weights = ~ipw, cluster = ~histid_tele),
  "Heteroskedasticity-robust, no clustering" =
    feols(f_pair, data = d, weights = ~ipw, vcov = "hetero")
)
alt_table <- rbindlist(lapply(names(alt), function(nm) {
  m <- alt[[nm]]
  b <- coef(m)[["op_x_cut"]]; s <- se(m)[["op_x_cut"]]
  data.table(specification = nm, estimate = b, se = s,
             ci_low = b - 1.96 * s, ci_high = b + 1.96 * s)
}))
fwrite(alt_table, file.path(out_dir, "table_alternatives.csv"))
print(alt_table)

# effective sample size under IPW
ess <- function(w) sum(w)^2 / sum(w^2)
cat("Effective sample size with IPW:", round(ess(d$ipw)),
    "of", nrow(d), "\n")
cat("Weight quantiles:\n"); print(quantile(d$ipw, c(0, .5, .9, .99, 1)))

# extension (Q10) ----
# reassign cutovers across city-years: within year ("simple") or within
# year x size group ("stratified", size = linked operators, 20 groups/year)
# FWL: demean y and op once, then only the reassigned interaction

fe_vars <- c("age_1", "bpl_1", "race", "hispanic_1", "marst_1",
             "histid_tele")

# WLS on demeaned vars + CR1 cluster SE (matches fixest here)
wls2 <- function(y, D, op, w, clus) {
  G <- length(unique(clus))
  X <- cbind(D, op)
  XtWX <- crossprod(X * w, X)
  b <- solve(XtWX, crossprod(X * w, y))
  e <- as.vector(y - X %*% b)
  S <- rowsum(X * (w * e), clus)
  bread <- solve(XtWX)
  V <- bread %*% crossprod(S) %*% bread * G / (G - 1)
  c(b = b[1], se = sqrt(V[1, 1]))
}

fe_frame <- d[, ..fe_vars]
dm <- demean(cbind(y = d$still_operator, op = d$op, D = d$op_x_cut),
             fe_frame, weights = d$ipw)
G <- uniqueN(d$tele_city)
df_t <- G - 1

obs <- wls2(dm[, "y"], dm[, "D"], dm[, "op"], d$ipw, d$tele_city)
stopifnot(abs(obs[["b"]] - coef(m_pair)[["op_x_cut"]]) < 1e-8)
stopifnot(abs(obs[["se"]] - se(m_pair)[["op_x_cut"]]) < 1e-4)

# city-years and size strata
units <- d[, .(start_year = start_year[1], cut = cut[1],
               operators = sum(op)), by = tele_city_year]
units[, size_group := cut(frank(operators, ties.method = "first"), 20,
                          labels = FALSE), by = start_year]
units[, stratum := paste(start_year, size_group)]
row_unit <- match(d$tele_city_year, units$tele_city_year)
fwrite(units[, .(units = .N, cutover = sum(cut),
                 min_ops = min(operators), max_ops = max(operators)),
             by = .(start_year, size_group)][
         order(start_year, size_group)],
       file.path(out_dir, "table_strata.csv"))

# balance on log(operators): raw vs within strata
units[, log_ops := log(operators)]
balance_raw <- units[, .(raw = mean(log_ops[cut == 1]) -
                           mean(log_ops[cut == 0])), by = start_year]
balance_strat <- units[, .(diff = mean(log_ops[cut == 1]) -
                             mean(log_ops[cut == 0]), n_treat = sum(cut)),
                       by = .(start_year, stratum)][
  n_treat > 0 & is.finite(diff),
  .(stratified = weighted.mean(diff, n_treat)), by = start_year]
balance <- merge(balance_raw, balance_strat, by = "start_year")
balance[, sd_log_ops := units[, sd(log_ops), by = start_year]$V1]
fwrite(balance, file.path(out_dir, "table_balance.csv"))
print(balance)

n_cores <- parallel::detectCores()

# (a) randomization test + interval ----

one_reshuffle <- function(k, scheme) {
  set.seed(1e5 * (scheme == "stratified") + k)
  by_var <- if (scheme == "simple") "start_year" else "stratum"
  cut_k <- units[, .(tele_city_year, cut_k = sample(cut)), by = by_var]
  cut_k <- cut_k$cut_k[match(units$tele_city_year, cut_k$tele_city_year)]
  D_k_dm <- demean(d$op * cut_k[row_unit], fe_frame, weights = d$ipw)[, 1]
  real <- wls2(dm[, "y"], D_k_dm, dm[, "op"], d$ipw, d$tele_city)
  # for test inversion
  b_D <- wls2(dm[, "D"], D_k_dm, dm[, "op"], d$ipw, d$tele_city)[["b"]]
  data.table(scheme = scheme, k = k, b_perm = real[["b"]], b_D = b_D)
}

perm_file <- file.path(out_dir, "permutations.csv")
if (file.exists(perm_file)) {   # reuse saved run (same seeds)
  perm <- fread(perm_file)[, .(scheme, k, b_perm, b_D)]
} else {
  perm <- rbindlist(lapply(c("simple", "stratified"), function(s) {
    rbindlist(parallel::mclapply(seq_len(n_perm), one_reshuffle,
                                 scheme = s, mc.cores = n_cores))
  }))
  fwrite(perm, perm_file)
}

taus <- seq(-0.20, 0.05, by = 0.0005)
randomization_summary <- function(p) {
  # sharp null of no effect
  p_val <- (1 + sum(abs(p$b_perm) >= abs(obs[["b"]]))) / (1 + nrow(p))
  # invert tests of constant effect tau: stat becomes b_perm - tau * b_D
  p_tau <- sapply(taus, function(tau) {
    (1 + sum(abs(p$b_perm - tau * p$b_D) >= abs(obs[["b"]] - tau))) /
      (1 + nrow(p))
  })
  ci <- range(taus[p_tau > 0.05])
  data.table(p_value = p_val, mean_reassigned = mean(p$b_perm),
             sd_reassigned = sd(p$b_perm), ci_low = ci[1], ci_high = ci[2])
}
ci_clustered <- obs[["b"]] + c(-1, 1) * qt(0.975, df_t) * obs[["se"]]
rand <- perm[, randomization_summary(.SD), by = scheme]
rand <- rbind(data.table(scheme = "clustered",
  p_value = 2 * pt(-abs(obs[["b"]] / obs[["se"]]), df_t),
  mean_reassigned = NA, sd_reassigned = obs[["se"]],
  ci_low = ci_clustered[1], ci_high = ci_clustered[2]),
              rand)
fwrite(rand, file.path(out_dir, "table_randomization.csv"))
print(rand)

# (b) placebo cutovers in city-years without a cutover in the next decade ----
# true effect = 0; in top size groups use half the controls so draws vary
pl <- d[cut == 0]
pl_units <- units[cut == 0]
pl_row <- match(pl$tele_city_year, pl_units$tele_city_year)
pl_dm <- demean(cbind(y = pl$still_operator, op = pl$op),
                pl[, ..fe_vars], weights = pl$ipw)
n_by_year <- units[, .(n_treat = sum(cut)), by = start_year]
n_by_stratum <- units[, .(n_treat = sum(cut), n_ctrl = sum(cut == 0)),
                      by = stratum]
n_by_stratum[, n_pl := pmin(n_treat, floor(n_ctrl / 2))]
pl_units <- merge(pl_units, n_by_year, by = "start_year", sort = FALSE)
pl_units <- merge(pl_units, n_by_stratum[, .(stratum, n_pl)],
                  by = "stratum", sort = FALSE)
pl_row <- match(pl$tele_city_year, pl_units$tele_city_year)
df_pl <- uniqueN(pl$tele_city) - 1

one_placebo <- function(k, scheme) {
  set.seed(2e5 + 1e5 * (scheme == "stratified") + k)
  if (scheme == "simple") {
    pick <- pl_units[, .(tele_city_year, z = seq_len(.N) %in%
                           sample.int(.N, n_treat[1])), by = start_year]
  } else {
    pick <- pl_units[, .(tele_city_year, z = seq_len(.N) %in%
                           sample.int(.N, n_pl[1])), by = stratum]
  }
  z <- pick$z[match(pl_units$tele_city_year, pick$tele_city_year)]
  D_dm <- demean(pl$op * z[pl_row], pl[, ..fe_vars], weights = pl$ipw)[, 1]
  r <- wls2(pl_dm[, "y"], D_dm, pl_dm[, "op"], pl$ipw, pl$tele_city)
  data.table(scheme = scheme, k = k, b = r[["b"]], se = r[["se"]])
}

placebo_file <- file.path(out_dir, "placebos.csv")
if (file.exists(placebo_file)) {
  placebo <- fread(placebo_file)
} else {
  placebo <- rbindlist(lapply(c("simple", "stratified"), function(s) {
    rbindlist(parallel::mclapply(seq_len(n_perm), one_placebo,
                                 scheme = s, mc.cores = n_cores))
  }))
  fwrite(placebo, placebo_file)
}

size <- placebo[, {
  t <- b / se
  .(mean_estimate = mean(b), sd_estimates = sd(b),
    mean_clustered_se = mean(se),
    reject_at_10 = mean(abs(t) > qt(0.95, df_pl)),
    reject_at_05 = mean(abs(t) > qt(0.975, df_pl)),
    reject_at_01 = mean(abs(t) > qt(0.995, df_pl)))
}, by = scheme]
fwrite(size, file.path(out_dir, "table_size.csv"))
print(size)

# (c) operator-control gap allowed to differ by size stratum ----
d[, stratum := units$stratum[row_unit]]
d[, size_group := units$size_group[row_unit]]
d[, op_stratum := paste(op, stratum)]
m_size <- feols(still_operator ~ op_x_cut | age_1 + bpl_1 + race +
                  hispanic_1 + marst_1 + histid_tele + op_stratum,
                data = d, weights = ~ipw, cluster = ~tele_city)
print(summary(m_size))

# gap by size in never-converted cities
gap_by_size <- d[cut == 0, .(
  gap = wmean(still_operator[op == 1], ipw[op == 1]) -
        wmean(still_operator[op == 0], ipw[op == 0]),
  operators = sum(op)), by = .(start_year, size_group)]
fwrite(gap_by_size[order(start_year, size_group)],
       file.path(out_dir, "gap_by_size.csv"))

# stratified randomization test for this model
fe_frame2 <- d[, c(fe_vars, "op_stratum"), with = FALSE]
dm2 <- demean(cbind(y = d$still_operator, D = d$op_x_cut), fe_frame2,
              weights = d$ipw)
wls1 <- function(y, D, w, clus) {
  G <- length(unique(clus))
  b <- sum(w * D * y) / sum(w * D * D)
  e <- y - b * D
  s <- rowsum(w * D * e, clus)
  c(b = b, se = sqrt(sum(s^2) / sum(w * D * D)^2 * G / (G - 1)))
}
obs2 <- wls1(dm2[, "y"], dm2[, "D"], d$ipw, d$tele_city)
stopifnot(abs(obs2[["b"]] - coef(m_size)[["op_x_cut"]]) < 1e-8)

one_reshuffle2 <- function(k) {
  set.seed(3e5 + k)
  cut_k <- units[, .(tele_city_year, cut_k = sample(cut)), by = stratum]
  cut_k <- cut_k$cut_k[match(units$tele_city_year, cut_k$tele_city_year)]
  D_k <- demean(d$op * cut_k[row_unit], fe_frame2, weights = d$ipw)[, 1]
  data.table(k = k,
             b_perm = wls1(dm2[, "y"], D_k, d$ipw, d$tele_city)[["b"]],
             b_D = wls1(dm2[, "D"], D_k, d$ipw, d$tele_city)[["b"]])
}
perm2_file <- file.path(out_dir, "permutations_size_adjusted.csv")
if (file.exists(perm2_file)) {
  perm2 <- fread(perm2_file)
} else {
  perm2 <- rbindlist(parallel::mclapply(seq_len(n_perm), one_reshuffle2,
                                        mc.cores = n_cores))
  fwrite(perm2, perm2_file)
}
p2 <- (1 + sum(abs(perm2$b_perm) >= abs(obs2[["b"]]))) / (1 + nrow(perm2))
p_tau2 <- sapply(taus, function(tau) {
  (1 + sum(abs(perm2$b_perm - tau * perm2$b_D) >=
             abs(obs2[["b"]] - tau))) /
    (1 + nrow(perm2))
})
ci2 <- range(taus[p_tau2 > 0.05])
size_adjusted <- data.table(
  estimate = obs2[["b"]], clustered_se = obs2[["se"]],
  clustered_ci_low = obs2[["b"]] - qt(0.975, df_t) * obs2[["se"]],
  clustered_ci_high = obs2[["b"]] + qt(0.975, df_t) * obs2[["se"]],
  mean_reassigned = mean(perm2$b_perm), sd_reassigned = sd(perm2$b_perm),
  randomization_p = p2, randomization_ci_low = ci2[1],
  randomization_ci_high = ci2[2])
fwrite(size_adjusted, file.path(out_dir, "table_size_adjusted.csv"))
print(size_adjusted)

# figures ----

adj_lab <- "Size-specific operator gaps; reassign within year and size"
scheme_lab <- c(simple = "Reassign within census year",
                stratified = "Reassign within census year and city size")
scheme_col <- c("Reassign within census year" = "#eb6834",
                "Reassign within census year and city size" = "#2a78d6")
perm[, scheme_label := factor(scheme_lab[scheme], levels = scheme_lab)]
placebo[, scheme_label := factor(scheme_lab[scheme], levels = scheme_lab)]

perm_all <- rbind(
  perm[, .(panel = as.character(scheme_label), b_perm)],
  perm2[, .(panel = adj_lab, b_perm)])
perm_all[, panel := factor(panel, levels = c(scheme_lab, adj_lab))]
actual <- data.table(panel = factor(levels(perm_all$panel),
                                   levels = levels(perm_all$panel)),
                     b = c(obs[["b"]], obs[["b"]], obs2[["b"]]))
scheme_col[adj_lab] <- "#1baf7a"
fig_perm <- ggplot(perm_all, aes(x = b_perm, fill = panel)) +
  geom_histogram(bins = 45, colour = "#fcfcfb", linewidth = 0.2) +
  geom_vline(data = actual, aes(xintercept = b), colour = "#0b0b0b",
             linewidth = 0.6) +
  geom_text(data = actual,
            aes(x = b, y = Inf, label = sprintf("Actual\n%.3f", b)),
            inherit.aes = FALSE, vjust = 1.3, hjust = 1.1, size = 3) +
  facet_wrap(~panel, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = scheme_col, guide = "none") +
  labs(x = paste("Operator x cutover estimate when cutovers are",
                 "reassigned (no effect for anyone)"),
       y = "Number of reassignments") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(hjust = 0, size = 10),
        axis.title.x = element_text(size = 9.5))
ggsave(file.path(out_dir, "fig_permutation.pdf"), fig_perm,
       width = 6, height = 6)

fig_t <- ggplot(placebo, aes(x = b / se)) +
  geom_histogram(aes(y = after_stat(density), fill = scheme_label),
                 bins = 45, colour = "#fcfcfb", linewidth = 0.2) +
  stat_function(fun = dt, args = list(df = df_pl), colour = "#0b0b0b",
                linewidth = 0.6) +
  geom_vline(xintercept = c(-1, 1) * qt(0.975, df_pl),
             linetype = "dashed",
             colour = "#52514e", linewidth = 0.4) +
  facet_wrap(~scheme_label, ncol = 1) +
  scale_fill_manual(values = scheme_col, guide = "none") +
  labs(x = "Clustered t-statistic for a placebo cutover",
       y = "Density") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(hjust = 0, size = 10))
ggsave(file.path(out_dir, "fig_size.pdf"), fig_t, width = 6, height = 4.6)

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))
