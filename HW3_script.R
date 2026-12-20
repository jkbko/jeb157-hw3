# =============================================================================
# JEB157 Data Analysis in R - Homework 3 (Winter 2026/2027)
#
# How to run: set the working directory to the folder containing this script
# and source it in a clean R session. Everything is written to data/ and
# output/ (tables as CSV, figures as PNG, checks in output/audit_checks.csv).
# =============================================================================

# ---- 0. Setup ---------------------------------------------------------------

# Install once if the packages are not already installed:
# install.packages(c("wooldridge", "lmtest", "sandwich"))
library(lmtest)
library(sandwich)

seed <- 157          # reported in the PDF; one seed for the whole script
set.seed(seed)

dir.create("data", showWarnings = FALSE)
dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

save_table <- function(x, name) {
  write.csv(x, file.path("output/tables", paste0(name, ".csv")), row.names = FALSE)
}
open_png <- function(name, width = 1800, height = 1200) {
  png(file.path("output/figures", paste0(name, ".png")), width, height, res = 220)
}

# Every validity check is recorded here and saved as an audit file at the end.
audit <- data.frame(check = character(), value = character(), passed = logical())
add_check <- function(check, value, passed) {
  audit <<- rbind(audit, data.frame(check, value = as.character(value), passed))
}

results <- list(seed = seed)   # numbers used by the PDF report

# The attempts that went wrong are kept in the script and executed. Those that
# draw random numbers are run through this helper, which puts the random number
# stream back afterwards, so a kept attempt cannot change any reported result.
without_advancing_rng <- function(expr) {
  saved_stream <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", saved_stream, envir = globalenv()))
  expr
}

# =============================================================================
# 1. Diversification, correlation, and market exposure
# =============================================================================

# ---- 1.1 Simulating the data ------------------------------------------------

n_stocks <- 500
n_months <- 60
mu <- 1
sd_market <- 4
sd_firm <- 8

exposure <- seq(0.5, 1.5, length.out = n_stocks)            # b_i, fixed per stock
market_shock <- rnorm(n_months, mean = 0, sd = sd_market)   # C_t, one per month
# Rows are months, columns are stocks.
firm_shock <- matrix(rnorm(n_months * n_stocks, mean = 0, sd = sd_firm),
                     nrow = n_months, ncol = n_stocks)

# --- Attempt that went wrong (kept on purpose) ---
# Multiplying a months-by-stocks matrix of market shocks by the exposure vector
# looks right, but R recycles `exposure` DOWN THE COLUMNS (over months), not
# across stocks. No warning is given because 30,000 is a multiple of 500.
returns_wrong <- mu + matrix(market_shock, n_months, n_stocks) * exposure + firm_shock
# What went wrong: the exposure implied for one stock changes from month to month.
implied_exposure_wrong <- (returns_wrong - mu - firm_shock) / market_shock
wrong_range_stock1 <- range(implied_exposure_wrong[, 1])
# Resolution: outer() builds the months-by-stocks matrix of C_t * b_i explicitly.
returns <- mu + outer(market_shock, exposure) + firm_shock
implied_exposure <- (returns - mu - firm_shock) / market_shock
rm(returns_wrong, implied_exposure_wrong)

dimnames(returns) <- list(NULL, paste0("stock_", seq_len(n_stocks)))

# Long stock-month table. expand.grid() varies month fastest, which is the same
# order in which as.vector() unrolls a months-by-stocks matrix.
stock_month <- expand.grid(month = seq_len(n_months), stock = seq_len(n_stocks))
stock_month$market_shock <- market_shock[stock_month$month]
stock_month$exposure <- exposure[stock_month$stock]
stock_month$firm_shock <- as.vector(firm_shock)
stock_month$return <- as.vector(returns)
save_table(stock_month, "1_1_stock_month_returns")

# Checks
count_distinct <- function(x) length(unique(x))
add_check("1.1 long table has 30,000 rows (500 stocks x 60 months)",
          nrow(stock_month), nrow(stock_month) == n_stocks * n_months)
add_check("1.1 return matrix is 60 x 500",
          paste(dim(returns), collapse = " x "), all(dim(returns) == c(n_months, n_stocks)))
add_check("1.1 every stock-month pair appears exactly once",
          anyDuplicated(stock_month[, c("month", "stock")]),
          anyDuplicated(stock_month[, c("month", "stock")]) == 0)
market_shocks_per_month <- tapply(stock_month$market_shock, stock_month$month, count_distinct)
add_check("1.1 one market shock value within each month (max distinct values)",
          max(market_shocks_per_month), all(market_shocks_per_month == 1))
add_check("1.1 market shock differs across months (distinct values)",
          count_distinct(market_shock), count_distinct(market_shock) == n_months)
exposures_per_stock <- tapply(stock_month$exposure, stock_month$stock, count_distinct)
add_check("1.1 one exposure value per stock over time (max distinct values)",
          max(exposures_per_stock), all(exposures_per_stock == 1))
add_check("1.1 exposures differ across stocks (distinct values, range)",
          paste(count_distinct(exposure), "values,", min(exposure), "to", max(exposure)),
          count_distinct(exposure) == n_stocks && min(exposure) == 0.5 && max(exposure) == 1.5)
firm_shocks_per_month <- tapply(stock_month$firm_shock, stock_month$month, count_distinct)
add_check("1.1 firm shocks differ across stocks within a month (min distinct values)",
          min(firm_shocks_per_month), all(firm_shocks_per_month == n_stocks))
add_check("1.1 return = mu + exposure * market shock + firm shock in the long table",
          max(abs(stock_month$return - (mu + stock_month$exposure * stock_month$market_shock +
                                          stock_month$firm_shock))),
          isTRUE(all.equal(stock_month$return,
                           mu + stock_month$exposure * stock_month$market_shock +
                             stock_month$firm_shock)))
add_check("1.1 implied exposure constant within each stock (max deviation from b_i)",
          max(abs(sweep(implied_exposure, 2, exposure))),
          max(abs(sweep(implied_exposure, 2, exposure))) < 1e-10)
# The grouped checks on the long table hold by the way the table is built, so the
# shared market shock is also verified on the return matrix itself: dividing out
# each stock's exposure must leave the same number for all 500 stocks in a month.
implied_market_shock <- (returns - mu - firm_shock) / rep(exposure, each = n_months)
add_check("1.1 market shock implied by the return matrix is identical across stocks in a month (max deviation from C_t)",
          max(abs(implied_market_shock - market_shock)),
          max(abs(implied_market_shock - market_shock)) < 1e-10)
add_check("1.1 WRONG attempt: implied exposure of stock 1 varies over months (range)",
          paste(round(wrong_range_stock1, 3), collapse = " to "),
          diff(wrong_range_stock1) > 0)

summarise_shock <- function(x, name, true_sd) {
  data.frame(shock = name, n_draws = length(x), true_mean = 0, sample_mean = mean(x),
             se_of_mean = true_sd / sqrt(length(x)),
             true_sd = true_sd, sample_sd = sd(x), min = min(x), max = max(x))
}
shock_summary <- rbind(summarise_shock(market_shock, "market shock C_t", sd_market),
                       summarise_shock(as.vector(firm_shock), "firm shock e_it", sd_firm))
save_table(shock_summary, "1_1_shock_summary")
results$shock_summary <- shock_summary
results$wrong_range_stock1 <- wrong_range_stock1
results$cor_market_firm_mean <- cor(market_shock, rowMeans(firm_shock))

# ---- 1.2 Correlation between stock returns ----------------------------------

return_cor <- cor(returns)                    # 500 x 500, from 60 monthly observations
is_pair <- upper.tri(return_cor)              # each distinct pair once, no diagonal
pair_cor <- return_cor[is_pair]

# Vectorised version of cor.test(): t = r * sqrt((n - 2) / (1 - r^2)), df = n - 2.
cor_df <- n_months - 2
pair_t <- pair_cor * sqrt(cor_df / (1 - pair_cor^2))
pair_p <- 2 * pt(-abs(pair_t), df = cor_df)
pair_reject <- pair_p < 0.05
critical_r <- qt(0.975, cor_df) / sqrt(cor_df + qt(0.975, cor_df)^2)

pair_index <- which(is_pair, arr.ind = TRUE)
pair_tests <- data.frame(stock_a = pair_index[, 1], stock_b = pair_index[, 2],
                         correlation = pair_cor, t_stat = pair_t, p_value = pair_p,
                         reject_5pct = pair_reject)
save_table(pair_tests, "1_2_pairwise_correlation_tests")

# Check the vectorised p-values against cor.test() on 200 random pairs.
check_rows <- sample(nrow(pair_tests), 200)
p_from_cor_test <- sapply(check_rows, function(k) {
  cor.test(returns[, pair_tests$stock_a[k]], returns[, pair_tests$stock_b[k]])$p.value
})
add_check("1.2 number of distinct pairs", nrow(pair_tests), nrow(pair_tests) == 124750)
add_check("1.2 vectorised p-values equal cor.test() on 200 random pairs (max abs diff)",
          max(abs(p_from_cor_test - pair_p[check_rows])),
          isTRUE(all.equal(p_from_cor_test, pair_p[check_rows])))

# Population correlations implied by the data-generating process, for comparison.
true_sd_return <- sqrt(exposure^2 * sd_market^2 + sd_firm^2)
true_cor <- outer(exposure, exposure) * sd_market^2 / outer(true_sd_return, true_sd_return)
true_pair_cor <- true_cor[is_pair]

describe <- function(x) {
  c(mean = mean(x), sd = sd(x), min = min(x), quantile(x, c(0.25, 0.5, 0.75)), max = max(x))
}
cor_summary <- data.frame(statistic = c("mean", "sd", "min", "q25", "median", "q75", "max"),
                          estimated = describe(pair_cor),
                          population = describe(true_pair_cor))
save_table(cor_summary, "1_2_correlation_summary")

cor_tests_summary <- data.frame(
  n_pairs = length(pair_cor),
  critical_abs_r = critical_r,
  share_rejected = mean(pair_reject),
  share_rejected_positive = mean(pair_reject & pair_cor > 0),
  share_rejected_negative = mean(pair_reject & pair_cor < 0),
  share_negative_estimates = mean(pair_cor < 0),
  sd_of_estimation_error = sd(pair_cor - true_pair_cor)
)
save_table(cor_tests_summary, "1_2_correlation_tests_summary")

# --- Attempt that went wrong (kept on purpose) ---
# Testing every cell of the 500 x 500 matrix looks simpler than selecting the
# upper triangle, but it counts each pair twice and includes the diagonal, where
# a stock is "perfectly correlated" with itself (r = 1, p = 0).
all_cells_t <- return_cor * sqrt(cor_df / (1 - return_cor^2))
all_cells_p <- 2 * pt(-abs(all_cells_t), df = cor_df)
wrong_share_rejected <- mean(all_cells_p < 0.05)
wrong_mean_cor <- mean(return_cor)
# What went wrong: 250,000 "tests" instead of 124,750, and 500 guaranteed
# rejections, so the rejection share and the mean correlation are both too high.
# Resolution: upper.tri() above, which keeps each distinct pair once.
add_check("1.2 WRONG attempt: all 250,000 cells tested, share rejected / mean r too high",
          paste(round(wrong_share_rejected, 4), "/", round(wrong_mean_cor, 4)),
          length(all_cells_p) == n_stocks^2 && wrong_share_rejected > mean(pair_reject) &&
            wrong_mean_cor > mean(pair_cor))
rm(all_cells_t, all_cells_p)

shown_stocks <- c(1, 2, 250, 251, 499, 500)
cor_excerpt <- round(return_cor[shown_stocks, shown_stocks], 2)
write.csv(cor_excerpt, "output/tables/1_2_correlation_matrix_excerpt.csv")

# 25 lowest- and 25 highest-exposure stocks (exposure is sorted increasingly).
group_average <- function(stocks, label) {
  in_group <- upper.tri(return_cor[stocks, stocks])
  data.frame(group = label, n_stocks = length(stocks), n_pairs = sum(in_group),
             exposure_from = min(exposure[stocks]), exposure_to = max(exposure[stocks]),
             mean_estimated_cor = mean(return_cor[stocks, stocks][in_group]),
             mean_population_cor = mean(true_cor[stocks, stocks][in_group]),
             # same formula with the realised variance of the 60 market shocks
             mean_implied_cor = mean(implied_cor[stocks, stocks][in_group]),
             share_rejected = mean(abs(return_cor[stocks, stocks][in_group]) > critical_r))
}
implied_sd_return <- sqrt(exposure^2 * var(market_shock) + sd_firm^2)
implied_cor <- outer(exposure, exposure) * var(market_shock) / outer(implied_sd_return, implied_sd_return)
exposure_groups <- rbind(group_average(1:25, "25 lowest exposures"),
                         group_average((n_stocks - 24):n_stocks, "25 highest exposures"))
save_table(exposure_groups, "1_2_low_vs_high_exposure_groups")
add_check("1.2 each exposure group uses 300 distinct pairs",
          paste(exposure_groups$n_pairs, collapse = ", "), all(exposure_groups$n_pairs == 300))

results$cor_summary <- cor_summary
results$cor_tests_summary <- cor_tests_summary
results$cor_excerpt <- cor_excerpt
results$exposure_groups <- exposure_groups

# ---- 1.3 Diversification ----------------------------------------------------

portfolio_sizes <- c(1, 2, 5, 10, 20, 50, 100, 250, 500)
n_portfolios <- 100

# Draw portfolios until we have 100 DISTINCT ones (or all that exist: 1 for N = 500).
# Sampling stock sets independently can repeat a set, e.g. for N = 1 there are
# only 500 possible portfolios, so duplicates are rejected via a text key.
draw_distinct_portfolios <- function(size) {
  n_target <- min(n_portfolios, choose(n_stocks, size))
  portfolios <- list()
  while (length(portfolios) < n_target) {
    candidate <- sort(sample(n_stocks, size))      # without replacement within portfolio
    key <- paste(candidate, collapse = "-")
    if (is.null(portfolios[[key]])) portfolios[[key]] <- candidate
  }
  unname(portfolios)
}

# --- Attempt that went wrong (kept on purpose) ---
# The obvious way, 100 independent draws, does not give 100 DISTINCT portfolios.
naive_single_stock_draws <- without_advancing_rng(replicate(n_portfolios, sample(n_stocks, 1)))
naive_distinct_portfolios <- count_distinct(naive_single_stock_draws)
# What went wrong: with only 500 possible one-stock portfolios some stocks are
# drawn twice. For N = 500 the same call would return one portfolio 100 times.
# Resolution: draw_distinct_portfolios() above rejects repeated stock sets.
add_check("1.3 WRONG attempt: distinct portfolios among 100 naive draws for N = 1",
          naive_distinct_portfolios, naive_distinct_portfolios < n_portfolios)

portfolio_variances <- do.call(rbind, lapply(portfolio_sizes, function(size) {
  portfolios <- draw_distinct_portfolios(size)
  data.frame(
    n_stocks = size,
    portfolio = seq_along(portfolios),
    variance = sapply(portfolios, function(p) var(rowMeans(returns[, p, drop = FALSE]))),
    mean_exposure = sapply(portfolios, function(p) mean(exposure[p]))
  )
}))
save_table(portfolio_variances, "1_3_portfolio_variances")

market_variance <- var(market_shock)
by_size <- split(portfolio_variances, portfolio_variances$n_stocks)
diversification_summary <- do.call(rbind, lapply(by_size, function(d) {
  data.frame(n_stocks = d$n_stocks[1], n_portfolios = nrow(d),
             mean_variance = mean(d$variance),
             sd_of_variances = if (nrow(d) > 1) sd(d$variance) else NA,
             min_variance = min(d$variance), max_variance = max(d$variance),
             # variance implied by the model for each portfolio, averaged:
             # bbar^2 * (realised variance of C) + 64 / N
             mean_implied_variance = mean(d$mean_exposure^2 * market_variance + sd_firm^2 / d$n_stocks))
}))
save_table(diversification_summary, "1_3_diversification_summary")
add_check("1.3 portfolios per size (100 each, 1 for N = 500)",
          paste(diversification_summary$n_portfolios, collapse = ", "),
          all(diversification_summary$n_portfolios == c(rep(100, 8), 1)))

# Why the 500-stock portfolio differs from var(C): R_t = mu + bbar*C_t + ebar_t.
mean_firm_shock <- rowMeans(firm_shock)
all_stock_decomposition <- data.frame(
  variance_all_500 = var(rowMeans(returns)),
  market_part = mean(exposure)^2 * market_variance,
  firm_part = var(mean_firm_shock),
  covariance_part = 2 * mean(exposure) * cov(market_shock, mean_firm_shock),
  sample_variance_market_shock = market_variance
)
save_table(all_stock_decomposition, "1_3_all_stock_portfolio_decomposition")
add_check("1.3 variance of 500-stock portfolio = market + firm + covariance parts",
          all_stock_decomposition$variance_all_500,
          isTRUE(all.equal(all_stock_decomposition$variance_all_500,
                           with(all_stock_decomposition, market_part + firm_part + covariance_part))))

open_png("1_3_diversification")
par(mar = c(4.2, 4.2, 1, 1))
plot(jitter(log10(portfolio_variances$n_stocks), amount = 0.04), portfolio_variances$variance,
     pch = 16, cex = 0.5, col = rgb(0.2, 0.4, 0.7, 0.35), xaxt = "n",
     xlab = "Number of stocks in portfolio (log scale)",
     ylab = "Variance of 60 monthly portfolio returns")
axis(1, at = log10(portfolio_sizes), labels = portfolio_sizes)
lines(log10(diversification_summary$n_stocks), diversification_summary$mean_variance,
      type = "b", pch = 19, lwd = 2, col = "firebrick")
abline(h = market_variance, lty = 2, lwd = 1.5)
legend("topright", bty = "n",
       legend = c("Individual portfolios", "Average across portfolios",
                  "Sample variance of market shocks"),
       pch = c(16, 19, NA), lty = c(NA, 1, 2), lwd = c(NA, 2, 1.5),
       col = c(rgb(0.2, 0.4, 0.7, 0.6), "firebrick", "black"))
dev.off()

results$market_variance <- market_variance
results$diversification_summary <- diversification_summary
results$all_stock_decomposition <- all_stock_decomposition

# ---- 1.4 Market exposure over time and across stocks -------------------------

# (a) Time series: one regression per stock on the 60 months. lm() with a matrix
# response fits all 500 regressions at once (same regressor, different outcomes).
time_series_fit <- lm(returns ~ market_shock)
residual_sd <- sqrt(colSums(residuals(time_series_fit)^2) / (n_months - 2))
time_series_betas <- data.frame(
  stock = seq_len(n_stocks),
  exposure = exposure,
  alpha_hat = coef(time_series_fit)[1, ],
  beta_hat = coef(time_series_fit)[2, ],
  beta_se = residual_sd / sqrt(sum((market_shock - mean(market_shock))^2))
)
t_crit_ts <- qt(0.975, n_months - 2)
time_series_betas$ci_covers_exposure <-
  abs(time_series_betas$beta_hat - time_series_betas$exposure) <= t_crit_ts * time_series_betas$beta_se
save_table(time_series_betas, "1_4_time_series_betas")

single_fit <- summary(lm(returns[, 137] ~ market_shock))$coefficients
add_check("1.4 multi-response lm equals a separate lm for stock 137 (slope and SE diff)",
          max(abs(single_fit[2, 1:2] - unlist(time_series_betas[137, c("beta_hat", "beta_se")]))),
          isTRUE(all.equal(unname(single_fit[2, 1:2]),
                           unname(unlist(time_series_betas[137, c("beta_hat", "beta_se")])))))

beta_on_exposure <- lm(beta_hat ~ exposure, data = time_series_betas)
beta_summary <- data.frame(
  mean_beta_hat = mean(time_series_betas$beta_hat),
  sd_beta_hat = sd(time_series_betas$beta_hat),
  min_beta_hat = min(time_series_betas$beta_hat),
  max_beta_hat = max(time_series_betas$beta_hat),
  mean_alpha_hat = mean(time_series_betas$alpha_hat),
  sd_of_error = sd(time_series_betas$beta_hat - time_series_betas$exposure),
  mean_error = mean(time_series_betas$beta_hat - time_series_betas$exposure),
  mean_beta_se = mean(time_series_betas$beta_se),
  cor_with_exposure = cor(time_series_betas$beta_hat, time_series_betas$exposure),
  line_intercept = coef(beta_on_exposure)[1],
  line_slope = coef(beta_on_exposure)[2],
  share_ci_covering_exposure = mean(time_series_betas$ci_covers_exposure)
)
save_table(beta_summary, "1_4_time_series_beta_summary")

open_png("1_4_time_series_betas")
par(mar = c(4.2, 4.8, 1, 1))
plot(time_series_betas$exposure, time_series_betas$beta_hat, pch = 16, cex = 0.6,
     col = rgb(0.2, 0.4, 0.7, 0.5),
     xlab = expression("Simulated exposure " * b[i]),
     ylab = "Estimated time-series slope (beta-hat)")
abline(0, 1, lwd = 2)
abline(beta_on_exposure, lwd = 2, lty = 2, col = "firebrick")
legend("topleft", bty = "n", lwd = 2, lty = c(1, 2), col = c("black", "firebrick"),
       legend = c("45-degree line", "Fitted line through the estimates"))
dev.off()

# (b) Cross-section: one regression per month on the 500 stocks.
cross_section <- do.call(rbind, lapply(seq_len(n_months), function(t) {
  fit <- lm(returns[t, ] ~ exposure)
  est <- summary(fit)$coefficients
  ci <- confint(fit)["exposure", ]
  data.frame(month = t, market_shock = market_shock[t],
             intercept = est["(Intercept)", "Estimate"],
             intercept_se = est["(Intercept)", "Std. Error"],
             slope = est["exposure", "Estimate"], slope_se = est["exposure", "Std. Error"],
             slope_ci_low = ci[1], slope_ci_high = ci[2],
             p_value_slope_zero = est["exposure", "Pr(>|t|)"])
}))
rownames(cross_section) <- NULL
save_table(cross_section, "1_4_cross_section_by_month")

# --- Attempt that went wrong (kept on purpose) ---
# Reusing the time-series regressor in a single month: within a month the market
# shock is one number for all 500 stocks, so there is nothing to estimate from.
month_1 <- stock_month[stock_month$month == 1, ]
wrong_cross_section_slope <- unname(coef(lm(return ~ market_shock, data = month_1))["market_shock"])
# What went wrong: lm() returns NA for the slope (the regressor is collinear
# with the intercept). Resolution: the cross-section must use what varies
# across stocks, the exposure, as done above.
add_check("1.4 WRONG attempt: slope on the market shock within one month",
          wrong_cross_section_slope, is.na(wrong_cross_section_slope))

selected_months <- c("highest market shock" = which.max(market_shock),
                     "lowest market shock" = which.min(market_shock),
                     "market shock closest to zero" = which.min(abs(market_shock)))
cross_section_selected <- cbind(case = names(selected_months), cross_section[selected_months, ])
rownames(cross_section_selected) <- NULL
save_table(cross_section_selected, "1_4_cross_section_selected_months")

slope_on_shock <- lm(slope ~ market_shock, data = cross_section)
cross_section_summary <- data.frame(
  cor_slope_market_shock = cor(cross_section$slope, cross_section$market_shock),
  line_intercept = coef(slope_on_shock)[1],
  line_slope = coef(slope_on_shock)[2],
  sd_of_slope_error = sd(cross_section$slope - cross_section$market_shock),
  mean_slope_se = mean(cross_section$slope_se),
  mean_intercept = mean(cross_section$intercept),
  sd_intercept = sd(cross_section$intercept),
  mean_intercept_se = mean(cross_section$intercept_se),
  share_ci_covering_market_shock = mean(cross_section$slope_ci_low <= cross_section$market_shock &
                                          cross_section$market_shock <= cross_section$slope_ci_high),
  share_slopes_significant = mean(cross_section$p_value_slope_zero < 0.05)
)
save_table(cross_section_summary, "1_4_cross_section_summary")

open_png("1_4_cross_section_slopes")
par(mar = c(4.2, 4.8, 1, 1))
plot(cross_section$market_shock, cross_section$slope, pch = 16, col = rgb(0.2, 0.4, 0.7, 0.7),
     ylim = range(cross_section$slope_ci_low, cross_section$slope_ci_high),
     xlab = expression("Simulated market shock " * C[t]),
     ylab = "Estimated cross-sectional slope (g-hat)")
segments(cross_section$market_shock, cross_section$slope_ci_low,
         cross_section$market_shock, cross_section$slope_ci_high, col = rgb(0.2, 0.4, 0.7, 0.3))
abline(0, 1, lwd = 2)
points(cross_section$market_shock[selected_months], cross_section$slope[selected_months],
       pch = 21, cex = 1.6, lwd = 2, col = "firebrick")
legend("topleft", bty = "n", pch = c(16, 21, NA), lty = c(1, NA, 1), lwd = c(1, 2, 2),
       col = c(rgb(0.2, 0.4, 0.7, 0.7), "firebrick", "black"),
       legend = c("Monthly estimate with 95% CI", "Months reported in the table", "45-degree line"))
dev.off()

results$beta_summary <- beta_summary
results$cross_section_selected <- cross_section_selected
results$cross_section_summary <- cross_section_summary

# =============================================================================
# 2. Sampling distributions and confidence intervals
# =============================================================================

true_mean <- 4
n_replications <- 2000
sample_sizes <- c(10, 30, 100)

simulate_intervals <- function(n) {
  samples <- matrix(rexp(n_replications * n, rate = 1 / true_mean), nrow = n_replications)
  sample_mean <- rowMeans(samples)
  std_error <- apply(samples, 1, sd) / sqrt(n)
  half_width <- qt(0.975, df = n - 1) * std_error
  data.frame(n = n, replication = seq_len(n_replications), sample_mean, std_error,
             ci_low = sample_mean - half_width, ci_high = sample_mean + half_width)
}
interval_sims <- do.call(rbind, lapply(sample_sizes, simulate_intervals))
interval_sims$covers <- interval_sims$ci_low <= true_mean & true_mean <= interval_sims$ci_high
save_table(interval_sims, "2_interval_simulations")

# Check the hand-made interval against t.test() on one fresh sample.
check_sample <- rexp(30, rate = 1 / true_mean)
manual_ci <- mean(check_sample) + c(-1, 1) * qt(0.975, 29) * sd(check_sample) / sqrt(30)
add_check("2 manual t interval equals t.test() interval (max abs diff)",
          max(abs(manual_ci - t.test(check_sample)$conf.int)),
          isTRUE(all.equal(manual_ci, as.numeric(t.test(check_sample)$conf.int))))
add_check("2 replications per sample size",
          paste(table(interval_sims$n), collapse = ", "),
          all(table(interval_sims$n) == n_replications))

interval_summary <- do.call(rbind, lapply(split(interval_sims, interval_sims$n), function(d) {
  centred <- d$sample_mean - mean(d$sample_mean)
  data.frame(n = d$n[1],
             mean_of_sample_means = mean(d$sample_mean),
             sd_of_sample_means = sd(d$sample_mean),
             mean_estimated_se = mean(d$std_error),
             theoretical_se = true_mean / sqrt(d$n[1]),
             skewness_of_sample_means = mean(centred^3) / mean(centred^2)^1.5,
             mean_ci_width = mean(d$ci_high - d$ci_low),
             coverage = mean(d$covers),
             share_ci_entirely_below = mean(d$ci_high < true_mean),
             share_ci_entirely_above = mean(d$ci_low > true_mean))
}))
interval_summary$coverage_mc_se <- sqrt(0.95 * 0.05 / n_replications)
save_table(interval_summary, "2_interval_summary")

# --- Attempt that went wrong (kept on purpose) ---
# Using the normal critical value 1.96 instead of the t quantile. It ignores
# that the standard deviation is itself estimated from n observations.
covers_with_normal <- abs(interval_sims$sample_mean - true_mean) <=
  qnorm(0.975) * interval_sims$std_error
normal_coverage <- tapply(covers_with_normal, interval_sims$n, mean)
# What went wrong: the intervals are too short and coverage drops further below
# 95%, most for n = 10. Resolution: qt(0.975, df = n - 1) in simulate_intervals().
add_check("2 WRONG attempt: coverage with 1.96 instead of the t quantile (n = 10, 30, 100)",
          paste(normal_coverage, collapse = ", "),
          all(normal_coverage < interval_summary$coverage))
results$interval_summary <- interval_summary

# First 100 intervals per sample size: width and coverage made visible.
open_png("2_example_intervals", width = 2200, height = 950)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.5, 0.5))
example_intervals <- interval_sims[interval_sims$replication <= 100, ]
for (n in sample_sizes) {
  d <- example_intervals[example_intervals$n == n, ]
  s_n <- interval_summary[interval_summary$n == n, ]
  plot(NA, xlim = range(example_intervals$ci_low, example_intervals$ci_high), ylim = c(1, 100),
       main = sprintf("n = %d: coverage %.1f%%, mean width %.2f", n, 100 * s_n$coverage, s_n$mean_ci_width),
       xlab = "95% confidence interval", ylab = "Replication (first 100)")
  segments(d$ci_low, d$replication, d$ci_high, d$replication, lwd = 1.3,
           col = ifelse(d$covers, "grey55", "firebrick"))
  abline(v = true_mean, lty = 2, lwd = 1.5)
}
legend("topright", bty = "n", lwd = 1.3, col = c("grey55", "firebrick"),
       legend = c("Contains 4", "Misses 4"))
dev.off()

open_png("2_sampling_distributions", width = 2200, height = 950)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.5, 0.5))
mean_range <- range(interval_sims$sample_mean)
for (n in sample_sizes) {
  means <- interval_sims$sample_mean[interval_sims$n == n]
  hist(means, breaks = seq(0, ceiling(mean_range[2]), by = 0.25), freq = FALSE,
       xlim = mean_range, ylim = c(0, 1.05), col = "grey85", border = "white",
       main = paste0("n = ", n), xlab = "Sample mean", ylab = "Density")
  curve(dnorm(x, true_mean, true_mean / sqrt(n)), add = TRUE, lwd = 2, col = "steelblue")
  abline(v = true_mean, lwd = 2, lty = 2, col = "firebrick")
}
legend("topright", bty = "n", lwd = 2, lty = c(1, 2), col = c("steelblue", "firebrick"),
       legend = c("Normal approx.", "True mean 4"))
dev.off()

# =============================================================================
# 3. Comparing wages in real data
# =============================================================================

data("wage1", package = "wooldridge")
write.csv(wage1, "data/wage1_raw.csv", row.names = FALSE)   # raw data as used

wage_variables <- c("wage", "female", "educ", "exper")
wage_data <- wage1[complete.cases(wage1[, wage_variables]), wage_variables]
save_table(wage_data, "3_wage_complete_cases")

wage_sample <- data.frame(raw_observations = nrow(wage1), retained = nrow(wage_data),
                          dropped = nrow(wage1) - nrow(wage_data),
                          women = sum(wage_data$female == 1), men = sum(wage_data$female == 0))
save_table(wage_sample, "3_wage_sample_audit")
add_check("3 female takes only the values 0 and 1",
          paste(sort(unique(wage_data$female)), collapse = ", "),
          all(wage_data$female %in% c(0, 1)))
add_check("3 complete cases retained out of raw rows",
          paste(nrow(wage_data), "of", nrow(wage1)), nrow(wage_data) <= nrow(wage1))
add_check("3 wages are positive", min(wage_data$wage), all(wage_data$wage > 0))

wage_data$group <- factor(wage_data$female, levels = c(0, 1), labels = c("Men", "Women"))
wage_descriptives <- do.call(rbind, lapply(split(wage_data, wage_data$group), function(d) {
  data.frame(group = d$group[1], n = nrow(d), mean = mean(d$wage), sd = sd(d$wage),
             min = min(d$wage), q25 = quantile(d$wage, 0.25), median = median(d$wage),
             q75 = quantile(d$wage, 0.75), max = max(d$wage),
             mean_educ = mean(d$educ), mean_exper = mean(d$exper))
}))
save_table(wage_descriptives, "3_wage_descriptives")

wage_women <- wage_data$wage[wage_data$female == 1]
wage_men <- wage_data$wage[wage_data$female == 0]
welch <- t.test(wage_women, wage_men, alternative = "two.sided", var.equal = FALSE,
                conf.level = 0.95)                       # difference = women - men
welch_result <- data.frame(mean_women = mean(wage_women), mean_men = mean(wage_men),
                           difference_women_minus_men = mean(wage_women) - mean(wage_men),
                           std_error = welch$stderr, t_stat = welch$statistic,
                           df = welch$parameter, p_value = welch$p.value,
                           ci_low = welch$conf.int[1], ci_high = welch$conf.int[2])
save_table(welch_result, "3_welch_test")

# --- Attempt that went wrong (kept on purpose) ---
# The formula interface is the usual way to call the test, but it orders the
# groups by the value of female (0 first), so it reports men minus women.
welch_formula <- t.test(wage ~ female, data = wage_data)
wrong_sign_difference <- unname(welch_formula$estimate[1] - welch_formula$estimate[2])
# What went wrong: the estimate and the whole confidence interval have the
# opposite sign of the requested "women minus men". Resolution: pass the two
# wage vectors explicitly in the order women, men (above).
add_check("3 WRONG attempt: t.test(wage ~ female) reports men minus women",
          wrong_sign_difference,
          isTRUE(all.equal(wrong_sign_difference, -welch_result$difference_women_minus_men)))

open_png("3_wages_by_gender", width = 2200, height = 1000)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 1, 1))
boxplot(wage ~ group, data = wage_data, col = c("lightsteelblue", "mistyrose"),
        xlab = "", ylab = "Hourly wage (1976 USD)")
points(1:2, wage_descriptives$mean, pch = 18, cex = 1.8, col = "firebrick")
legend("topright", bty = "n", pch = 18, col = "firebrick", legend = "Group mean")
density_men <- density(wage_men, from = 0)
density_women <- density(wage_women, from = 0)
plot(density_women, lwd = 2, col = "firebrick", main = "", xlab = "Hourly wage (1976 USD)",
     xlim = range(wage_data$wage), ylim = range(density_men$y, density_women$y))
lines(density_men, lwd = 2, col = "steelblue")
legend("topright", bty = "n", lwd = 2, col = c("steelblue", "firebrick"), legend = c("Men", "Women"))
dev.off()

results$wage_sample <- wage_sample
results$wage_descriptives <- wage_descriptives
results$welch_result <- welch_result

# =============================================================================
# 4. Omitted variables in a simulation
# =============================================================================

true_educ_effect <- 1.5

simulate_wages <- function(n = 200) {
  ability <- rnorm(n, mean = 0, sd = 1)
  educ <- 12 + 2 * ability + rnorm(n, mean = 0, sd = 2)
  wage <- 10 + true_educ_effect * educ + 3 * ability + rnorm(n, mean = 0, sd = 5)
  data.frame(ability, educ, wage)
}
# Returns the education coefficient from the short (no ability) and long model.
estimate_educ_coefficients <- function(d) {
  c(short = unname(coef(lm(wage ~ educ, data = d))["educ"]),
    long = unname(coef(lm(wage ~ educ + ability, data = d))["educ"]))
}

sim_wages <- simulate_wages()
save_table(sim_wages, "4_simulated_wages_one_sample")
short_model <- lm(wage ~ educ, data = sim_wages)
long_model <- lm(wage ~ educ + ability, data = sim_wages)
educ_on_ability <- lm(educ ~ ability, data = sim_wages)

tidy_model <- function(model, label) {
  est <- summary(model)$coefficients
  ci <- confint(model)
  data.frame(model = label, term = rownames(est), estimate = est[, 1], std_error = est[, 2],
             ci_low = ci[, 1], ci_high = ci[, 2], p_value = est[, 4], row.names = NULL)
}
omitted_one_sample <- rbind(tidy_model(short_model, "wage ~ educ"),
                            tidy_model(long_model, "wage ~ educ + ability"))
save_table(omitted_one_sample, "4_one_sample_regressions")

# What the short regression converges to: 1.5 + 3 * cov(S, A) / var(S) = 1.5 + 3 * 2 / 8.
short_population_slope <- true_educ_effect + 3 * 2 / (2^2 * 1 + 2^2)
educ_ability_relation <- data.frame(
  correlation = cor(sim_wages$educ, sim_wages$ability),
  population_correlation = 2 / sqrt(8),
  slope_educ_on_ability = coef(educ_on_ability)["ability"],
  slope_ability_on_educ = coef(lm(ability ~ educ, data = sim_wages))["educ"],
  short_population_slope = short_population_slope
)
save_table(educ_ability_relation, "4_education_ability_relation")
# Omitted-variable identity holds exactly in any sample:
# short slope = long slope + (ability coefficient) * (slope of ability on educ).
add_check("4 short slope = long slope + ability coef * slope of ability on educ",
          coef(short_model)["educ"],
          isTRUE(all.equal(unname(coef(short_model)["educ"]),
                           unname(coef(long_model)["educ"] + coef(long_model)["ability"] *
                                    educ_ability_relation$slope_ability_on_educ))))

n_sim_repeats <- 500
repeated_coefficients <- as.data.frame(t(replicate(
  n_sim_repeats, estimate_educ_coefficients(simulate_wages()))))
save_table(repeated_coefficients, "4_repeated_education_coefficients")
omitted_repeated_summary <- do.call(rbind, lapply(names(repeated_coefficients), function(m) {
  x <- repeated_coefficients[[m]]
  data.frame(model = m, mean = mean(x), sd = sd(x), q2.5 = quantile(x, 0.025),
             median = median(x), q97.5 = quantile(x, 0.975),
             share_above_true_1.5 = mean(x > true_educ_effect), row.names = NULL)
}))
save_table(omitted_repeated_summary, "4_repeated_summary")

# --- Attempt that went wrong (kept on purpose) ---
# Setting the seed inside the simulation function, "to make it reproducible".
simulate_wages_seed_inside <- function(n = 200) {
  set.seed(seed)
  simulate_wages(n)
}
seed_inside_coefficients <- without_advancing_rng(
  replicate(5, estimate_educ_coefficients(simulate_wages_seed_inside())))
seed_inside_sd <- sd(seed_inside_coefficients["long", ])
# What went wrong: every repetition restarts the same random numbers, so all
# samples are identical and the "sampling distribution" has zero spread.
# Resolution: set the seed once at the top of the script, never inside a function.
add_check("4 WRONG attempt: seed inside the function, SD of 5 repeated estimates",
          seed_inside_sd, seed_inside_sd == 0)

open_png("4_omitted_variable", width = 2200, height = 1000)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 1, 1))
plot(sim_wages$ability, sim_wages$educ, pch = 16, col = rgb(0.2, 0.4, 0.7, 0.5),
     xlab = "Ability index", ylab = "Years of education")
abline(educ_on_ability, lwd = 2, col = "firebrick")
density_short <- density(repeated_coefficients$short)
density_long <- density(repeated_coefficients$long)
plot(density_short, lwd = 2, col = "firebrick", main = "",
     xlab = "Estimated education coefficient (500 simulations)",
     xlim = range(density_short$x, density_long$x), ylim = range(density_short$y, density_long$y))
lines(density_long, lwd = 2, col = "steelblue")
abline(v = true_educ_effect, lty = 2, lwd = 2)
abline(v = short_population_slope, lty = 3, lwd = 2)
legend("topleft", bty = "n", lwd = 2, lty = c(1, 1, 2, 3), cex = 0.7,
       col = c("steelblue", "firebrick", "black", "black"),
       legend = c("With ability", "Education only", "True 1.5", "1.5 + bias = 2.25"))
dev.off()

results$educ_ability_relation <- educ_ability_relation
results$omitted_one_sample <- omitted_one_sample
results$omitted_repeated_summary <- omitted_repeated_summary

# =============================================================================
# 5. Regression analysis of wages (same complete-case data as Exercise 3)
# =============================================================================

wage_gap_model <- lm(wage ~ female, data = wage_data)
wage_adjusted_model <- lm(wage ~ female + educ + exper, data = wage_data)

add_check("5 coefficient on female equals the difference in means from Exercise 3",
          coef(wage_gap_model)["female"],
          isTRUE(all.equal(unname(coef(wage_gap_model)["female"]),
                           welch_result$difference_women_minus_men)))

wage_models <- rbind(tidy_model(wage_gap_model, "wage ~ female"),
                     tidy_model(wage_adjusted_model, "wage ~ female + educ + exper"))
save_table(wage_models, "5_wage_models")
wage_model_fit <- data.frame(
  model = c("wage ~ female", "wage ~ female + educ + exper"),
  n = c(nobs(wage_gap_model), nobs(wage_adjusted_model)),
  r_squared = c(summary(wage_gap_model)$r.squared, summary(wage_adjusted_model)$r.squared),
  residual_sd = c(sigma(wage_gap_model), sigma(wage_adjusted_model)))
save_table(wage_model_fit, "5_wage_model_fit")

breusch_pagan <- bptest(wage_adjusted_model)     # H0: homoscedastic errors
breusch_pagan_result <- data.frame(statistic = breusch_pagan$statistic,
                                   df = breusch_pagan$parameter,
                                   p_value = breusch_pagan$p.value, row.names = NULL)
save_table(breusch_pagan_result, "5_breusch_pagan")

# HC1 = White's estimator with the n / (n - k) small-sample correction.
robust_test <- coeftest(wage_adjusted_model, vcov. = vcovHC(wage_adjusted_model, type = "HC1"))
conventional <- summary(wage_adjusted_model)$coefficients
standard_error_comparison <- data.frame(
  term = rownames(conventional),
  estimate = conventional[, "Estimate"],
  estimate_in_robust_table = robust_test[, "Estimate"],
  conventional_se = conventional[, "Std. Error"],
  robust_se_hc1 = robust_test[, "Std. Error"],
  ratio_robust_to_conventional = robust_test[, "Std. Error"] / conventional[, "Std. Error"],
  conventional_p = conventional[, "Pr(>|t|)"],
  robust_p = robust_test[, "Pr(>|t|)"],
  row.names = NULL)
save_table(standard_error_comparison, "5_standard_error_comparison")
add_check("5 robust standard errors leave the coefficient estimates unchanged",
          max(abs(standard_error_comparison$estimate -
                    standard_error_comparison$estimate_in_robust_table)),
          isTRUE(all.equal(standard_error_comparison$estimate,
                           standard_error_comparison$estimate_in_robust_table)))

# The simple model's robust SE should be close to the Welch SE from Exercise 3.
gap_standard_errors <- data.frame(
  welch_se = welch_result$std_error,
  ols_conventional_se = summary(wage_gap_model)$coefficients["female", "Std. Error"],
  ols_robust_se_hc1 = sqrt(vcovHC(wage_gap_model, type = "HC1")["female", "female"]))
save_table(gap_standard_errors, "5_gap_standard_errors")

open_png("5_residuals_vs_fitted")
par(mar = c(4.2, 4.2, 1, 1))
plot(fitted(wage_adjusted_model), residuals(wage_adjusted_model), pch = 16,
     col = rgb(0.2, 0.4, 0.7, 0.5), xlab = "Fitted hourly wage", ylab = "Residual")
abline(h = 0, lty = 2)
lines(lowess(fitted(wage_adjusted_model), residuals(wage_adjusted_model)), lwd = 2, col = "firebrick")
dev.off()

results$wage_models <- wage_models
results$wage_model_fit <- wage_model_fit
results$breusch_pagan_result <- breusch_pagan_result
results$standard_error_comparison <- standard_error_comparison
results$gap_standard_errors <- gap_standard_errors
results$share_negative_fitted <- mean(fitted(wage_adjusted_model) < 0)

# =============================================================================
# Audit files
# =============================================================================

results$n_checks <- nrow(audit)
results$wrong_attempts <- list(
  share_rejected_all_cells = wrong_share_rejected, mean_cor_all_cells = wrong_mean_cor,
  naive_distinct_portfolios = naive_distinct_portfolios,
  normal_coverage = normal_coverage, wrong_sign_difference = wrong_sign_difference,
  seed_inside_sd = seed_inside_sd)

write.csv(audit, "output/audit_checks.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "output/session_info.txt")
saveRDS(results, "output/results.rds")

print(audit)
stopifnot(all(audit$passed))
cat("\nAll", nrow(audit), "checks passed. Seed:", seed, "\n")
