# ---- 0. Packages and folders --------------------------------------------------

library(dplyr)     # data manipulation
library(readr)     # read csv files
library(ggplot2)   # figures
library(knitr)     # tables
library(fixest)    # fixed-effects regressions with clustered standard errors

# Run Rscript 03_data_analysis.R from the folder containing data/ and tax2003_raw/.
proj_dir = "."
data_dir = file.path(proj_dir, "data", "clean")
raw_dir  = file.path(proj_dir, "tax2003_raw", "data", "raw")


# ---- 1. Data and samples --------------------------------------------------------

firms = read_csv(file.path(data_dir, "firms.csv"), show_col_types = FALSE) %>%   # one row per stock
  mutate(me_bn   = me / 1000,                                  # market value, USD billions
         utility = siccd >= 4900 & siccd <= 4949,              # utilities and energy (SIC 4900-4949)
         finance = siccd >= 6000 & siccd <= 6799)              # financial firms
news_days = read_csv(file.path(data_dir, "news_days.csv"), show_col_types = FALSE)
flow      = read_csv(file.path(data_dir, "sample_flow.csv"), show_col_types = FALSE)
rates     = read_csv(file.path(raw_dir, "frb_rates_daily.csv"), show_col_types = FALSE) %>%
  filter(!is.na(dgs10)) %>%
  arrange(date) %>%
  mutate(d10 = 100 * (dgs10 - lag(dgs10)))                     # change in 10-year yield, bp
panel = read_csv(file.path(data_dir, "panel.csv"), show_col_types = FALSE) %>%   # stock x day
  left_join(select(firms, permno, beta_mkt, payer, siccd, utility), by = "permno") %>%
  left_join(select(rates, date, d10), by = "date") %>%
  mutate(bxm = beta_mkt * vwretd_pct)                          # beta x market return

# main sample: Dec 2, 2002 - Jun 30, 2003; placebo: the same 145 trading days 52 weeks
# earlier, where the fake news days play the role of news days
event   = filter(panel, date >= as.Date("2002-12-02"), date <= as.Date("2003-06-30"))
placebo = filter(panel, date >= as.Date("2001-12-03"), date <= as.Date("2002-07-01")) %>%
  mutate(news = fake_news, window = fake_window)
ev  = filter(event, payer)     # dividend payers only (analysis sample)
pl  = filter(placebo, payer)
pay = filter(firms, payer)


# ---- 2. Model and helpers ------------------------------------------------------

# preferred DiD model; standard errors clustered by stock and by day
f0  = ret_pct ~ high:news + bxm | permno + date
reg = function(f, d, cl = ~permno + date) feols(f, d, cluster = cl)

stars = function(p) ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.1, "*", "")))
cell  = function(m, v = "high:news") {                         # "estimate*** (se)"
  sprintf("%.3f%s (%.3f)", coef(m)[[v]], stars(pvalue(m)[[v]]), se(m)[[v]])
}
blue  = "#2a78d6"   # treated / real news days
orng  = "#eb6834"   # control / placebo days
lab_r = "Real news days"
lab_p = "Placebo: same firms, one year earlier"

# coefficient plot with 95% confidence intervals, real vs. placebo
ci_plot = function(d, title, sub) {
  d$sample = factor(d$sample, c(lab_r, lab_p))
  ggplot(d, aes(x, b, colour = sample)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_pointrange(aes(ymin = b - 1.96 * se, ymax = b + 1.96 * se),
                    position = position_dodge(0.5)) +
    scale_colour_manual(values = setNames(c(blue, orng), c(lab_r, lab_p)), name = NULL) +
    labs(x = NULL, y = "Extra return per news day (pct. points)", title = title, subtitle = sub) +
    theme_minimal() +
    theme(legend.position = "bottom")
}


# ---- 3. Data section: Tables 2-4, Figures 1-2 ----------------------------------

# Table 2. Sample construction
print(kable(rbind(flow, data.frame(step = "Dividend payers = analysis sample",
                                   stocks = sum(firms$payer))),
            col.names = c("Step", "Stocks"), caption = "Table 2. Sample construction"))

# Table 3. Summary statistics, stock-day level, main sample
vars = c("Daily stock return (%)"  = "ret_pct",
         "Daily market return (%)" = "vwretd_pct",
         "High-yield stock (= 1)"  = "high",
         "Tax news day (= 1)"      = "news")
stat = function(f) sapply(vars, function(v) f(ev[[v]]))
print(kable(data.frame(Variable = names(vars), N = nrow(ev), Mean = stat(mean), SD = stat(sd),
                       Min = stat(min), Max = stat(max), row.names = NULL),
            digits = 3, caption = "Table 3. Summary statistics, stock-days (dividend payers)"))

# Table 4. Treated vs. control payers on Nov 29, 2002, with t-statistics
vars = c("Dividend yield (%)"             = "yield_pct",
         "Share price (USD)"              = "price",
         "Market value (USD billions)"    = "me_bn",
         "Market beta"                    = "beta_mkt",
         "Return, prior 12 months (%)"    = "ret_12m",
         "Utility, SIC 4900-4949 (share)" = "utility",
         "Financial firm (share)"         = "finance")
x1 = function(v) as.numeric(pay[[v]][pay$high == 1])   # treated values
x0 = function(v) as.numeric(pay[[v]][pay$high == 0])   # control values
print(kable(data.frame(Variable = names(vars),
                       Treated  = sapply(vars, function(v) mean(x1(v), na.rm = TRUE)),
                       Control  = sapply(vars, function(v) mean(x0(v), na.rm = TRUE)),
                       t        = sapply(vars, function(v) t.test(x1(v), x0(v))$statistic),
                       row.names = NULL),
            digits = 2, caption = "Table 4. Treated vs. control payers, means on Nov 29, 2002"))

# Figure 1. Dividend yields of payers and the treatment cutoff (median of payers)
print(
  ggplot(pay, aes(yield_pct, fill = factor(high))) +
    geom_histogram(binwidth = 0.25, boundary = 0, colour = "white") +
    geom_vline(xintercept = median(pay$yield_pct), linetype = "dashed") +
    scale_fill_manual(values = c("0" = orng, "1" = blue), name = NULL,
                      labels = c("Low-yield (control)", "High-yield (treated)")) +
    coord_cartesian(xlim = c(0, 8)) +
    labs(x = "Dividend yield on Nov 29, 2002 (%)", y = "Number of stocks",
         title = "Figure 1. Dividend yields and the treatment cutoff") +
    theme_minimal() +
    theme(legend.position = "bottom"))

# Figure 2. Cumulative daily return gap (high- minus low-yield payers), news windows shaded
gap = ev %>%
  group_by(date) %>%
  summarise(gap = mean(ret_pct[high == 1]) - mean(ret_pct[high == 0]), news = max(news)) %>%
  mutate(cum = cumsum(gap))
win = news_days %>%
  filter(type == "news") %>%
  group_by(window) %>%
  summarise(start = min(date), end = max(date) + 1)
print(
  ggplot(gap, aes(date, cum)) +
    geom_rect(data = win, aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = blue, alpha = 0.2) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_line() +
    labs(x = NULL, y = "Cumulative gap (pct. points)",
         title = "Figure 2. Cumulative return gap, high- minus low-yield payers",
         subtitle = "Shaded bars = tax news windows") +
    theme_minimal())


# ---- 4. Main results: Tables 5-6 -------------------------------------------------

# Table 5. Mean daily return in the four DiD cells (rows: high 0/1, columns: news 0/1)
m = with(ev, tapply(ret_pct, list(high, news), mean))
print(kable(data.frame(Group = c("High-yield payers", "Low-yield payers", "Difference"),
                       Ordinary = c(m[2, 1], m[1, 1], m[2, 1] - m[1, 1]),
                       News     = c(m[2, 2], m[1, 2], m[2, 2] - m[1, 2])),
            digits = 3, caption = "Table 5. Mean daily return (%), dividend payers"))
cat("Raw DiD:", round((m[2, 2] - m[1, 2]) - (m[2, 1] - m[1, 1]), 3), "\n")

# Table 6. (1)-(2) all stocks, (3)-(4) dividend payers; without and with the beta control
fit4 = function(d) list(
  reg(ret_pct ~ high:news | permno + date, d),
  reg(f0, d),
  reg(ret_pct ~ high:news | permno + date, filter(d, payer)),
  reg(f0, filter(d, payer)))
mA = fit4(event)     # Panel A: real tax news
mB = fit4(placebo)   # Panel B: placebo, one year earlier
print(kable(rbind(c("A. Real tax news", sapply(mA, cell)),
                  c("B. Placebo, one year earlier", sapply(mB, cell)),
                  c("Control group", rep(c("Low-yield + non-payers", "Low-yield payers"), each = 2)),
                  c("Beta x market control", rep(c("No", "Yes"), 2)),
                  c("Observations (A)", sapply(mA, nobs))),
            col.names = c("", "(1)", "(2)", "(3)", "(4)"),
            caption = "Table 6. DiD estimates (pct. points per day); SEs clustered by stock and day"))

# preferred estimate (column 4): 95% CI and sum over the 40 news days
pref = mA[[4]]
print(confint(pref)["high:news", ])
cat("Sum over 40 news days:", round(40 * coef(pref)[["high:news"]], 2), "points\n")


# ---- 5. Heterogeneity: Figures 3-4 and leave-one-window-out ---------------------

# Figure 3. Extra news-day return by yield group, relative to low-yield payers
dose = function(d, s) {
  d  = mutate(d, bin = case_when(group == "none" ~ "Non-payers",
                                 group == "low"  ~ "Low-yield payers",
                                 yield_pct <= 3  ~ "Median-3%",
                                 yield_pct <= 4  ~ "3-4%",
                                 TRUE            ~ "Above 4%"))
  ct = coeftable(reg(ret_pct ~ i(bin, news, ref = "Low-yield payers") + bxm | permno + date, d))
  ct = ct[grepl("^bin", rownames(ct)), ]                   # keep the group x news terms
  data.frame(x = gsub("bin::|:news", "", rownames(ct)), b = ct[, 1], se = ct[, 2], sample = s)
}
d3 = rbind(dose(event, lab_r), dose(placebo, lab_p))
d3$x = factor(d3$x, levels = c("Non-payers", "Median-3%", "3-4%", "Above 4%"))
print(ci_plot(d3, "Figure 3. Extra news-day return by dividend yield",
              "Relative to low-yield payers. Lines are 95% confidence intervals."))

# Figure 4. Separate effect for each news window (dividend payers)
wins = function(d, s) {
  d  = mutate(d, win = ifelse(news == 1, window, 0))      # 0 = ordinary day
  ct = coeftable(reg(ret_pct ~ i(win, high, ref = 0) + bxm | permno + date, d))
  ct = ct[grepl("^win", rownames(ct)), ]                   # keep the window x high terms
  data.frame(x = factor(1:8), b = ct[, 1], se = ct[, 2], sample = s)
}
w_names = c("Dec 23\nNYT report",    "Jan 3\nBush proposal", "Feb 27\nHouse hearing",
            "Mar 25\nThomas plan",   "Apr 28\n5%/15% plan",  "May 6\nHouse passes",
            "May 13\nSenate passes", "May 21\nFinal passage")
print(ci_plot(rbind(wins(ev, lab_r), wins(pl, lab_p)),
              "Figure 4. Extra return of high-yield payers in each news window",
              "Dates are the start of each 2002-03 window. Lines are 95% confidence intervals.") +
        scale_x_discrete(labels = w_names))

# leave one window out: re-estimate the preferred model without each window's dates
loo = t(sapply(1:8, function(w) {
  m = reg(f0, filter(ev, news == 0 | window != w))
  c(window_dropped = w, b = coef(m)[["high:news"]], p = pvalue(m)[["high:news"]])
}))
print(round(loo, 3))


# ---- 6. Robustness: Table 7 -------------------------------------------------------

# each check is run on real news days and on placebo days (dividend payers)
both = function(f, sub = identity, cl = ~permno + date) {
  list(reg(f, sub(ev), cl), reg(f, sub(pl), cl))
}
f_rate = ret_pct ~ high:news + bxm + high:d10 | permno + date   # adds high x change in 10-year yield
full_r = filter(panel, payer)                                   # all days, Dec 2001 - Dec 2003
full_p = filter(panel, payer, news == 0) %>% mutate(news = fake_news)
rob = list(
  "Preferred (Table 6, column 4)"       = both(f0),
  "Full sample, Dec 2001 to Dec 2003"   = list(reg(f0, full_r), reg(f0, full_p)),
  "Drop 8 stocks with yields above 10%" = both(f0, function(d) filter(d, yield_pct <= 10)),
  "Exclude firms with SIC 4900-4949"    = both(f0, function(d) filter(d, !utility)),
  "Control for 10-year yield changes"   = both(f_rate),
  "SEs clustered by stock only"         = both(f0, cl = ~permno))
print(kable(data.frame(Check   = names(rob),
                       Real    = sapply(rob, function(r) cell(r[[1]])),
                       Placebo = sapply(rob, function(r) cell(r[[2]])),
                       row.names = NULL),
            caption = "Table 7. Robustness, dividend payers: estimate (standard error)"))
