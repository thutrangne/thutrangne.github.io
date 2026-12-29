# Trang Nguyen | housing | Standalone R analysis
# Run: Rscript housing.R [input-directory] [output-directory]
# Input file: Real estate valuation data set.xlsx (default directory: current working directory)
# Packages: ggplot2, readxl, leaps, ranger, car. Results are written to assets/ by default.

# Taiwan home sales, STA 5207.
# Source: https://archive.ics.uci.edu/dataset/477/real+estate+valuation+data+set
# Shared helpers for the portfolio analyses.
args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args)) args[[1]] else Sys.getenv("PORTFOLIO_DATA_DIR", ".")
output_dir <- if (length(args) >= 2L) args[[2]] else "assets"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

input <- function(name) {
  path <- file.path(path.expand(data_dir), name)
  if (!file.exists(path)) stop("Missing input: ", path)
  path
}
need <- function(pkgs) {
  for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install R package: ", pkg)
  }
}
need("ggplot2")
library(ggplot2)
ink <- "#25483a"
sage <- "#829d87"
paper <- "#f8f5ed"
muted <- "#69736b"
rust <- "#a16d50"
base_theme <- theme_minimal(base_size = 13) +
  theme(plot.background = element_rect(fill = paper, colour = NA),
        panel.background = element_rect(fill = paper, colour = NA),
        plot.title = element_text(face = "bold", colour = ink, size = 17),
        plot.subtitle = element_text(colour = muted, size = 11),
        axis.title = element_text(colour = ink), axis.text = element_text(colour = ink),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#dedfd3"),
        legend.position = "bottom", plot.margin = margin(14, 18, 14, 18))
saveplot <- function(name, p, w = 8, h = 4.8) {
  ggsave(file.path(output_dir, name), plot = p, width = w, height = h, dpi = 160, bg = paper)
}
savecsv <- function(name, d) write.csv(d, file.path(output_dir, name), row.names = FALSE)

need(c("readxl", "leaps", "ranger", "car"))

raw <- readxl::read_excel(input("Real estate valuation data set.xlsx"))
stopifnot(ncol(raw) == 8, nrow(raw) == 414)
# The first column is a transaction ID. Price is NT$10,000 per ping.
d <- as.data.frame(raw[, -1])
names(d) <- c("date", "age", "mrt", "stores", "latitude", "longitude", "price")
stopifnot(all(vapply(d, is.numeric, logical(1))), !anyNA(d))

full_formula <- price ~ date + age + mrt + stores + latitude + longitude
reduced_formula <- update(full_formula, . ~ . - longitude)
select_bic <- function(data) {
  candidates <- leaps::regsubsets(full_formula, data = data, nvmax = 6,
                                  method = "exhaustive")
  best <- which.min(summary(candidates)$bic)
  predictors <- names(coef(candidates, id = best))[-1]
  lm(reformulate(predictors, response = "price"), data = data)
}

# Keep the original row order, seed and holdout for comparability with the project.
set.seed(123)
test_idx <- sample.int(nrow(d), 50)
train <- d[-test_idx, ]
test <- d[test_idx, ]
full <- lm(full_formula, train)
reduced <- lm(reduced_formula, train)
selected <- select_bic(train)
print(car::vif(full))
print(anova(reduced, full))
print(BIC(full, reduced, selected))
print(formula(selected))

# Choose the BIC subset afresh in each fold. Only training rows enter this loop.
set.seed(123)
fold <- sample(rep(1:5, length.out = nrow(train)))
cv <- do.call(rbind, lapply(1:5, function(i) {
  tr <- train[fold != i, ]
  va <- train[fold == i, ]
  models <- list(full = lm(full_formula, tr),
                 reduced = lm(reduced_formula, tr),
                 BIC = select_bic(tr))
  score <- function(m) sqrt(mean((va$price - predict(m, va))^2))
  data.frame(fold = i, model = names(models), rmse = vapply(models, score, numeric(1)))
}))
print(aggregate(rmse ~ model, cv, mean))

# Compare two complete prediction procedures on exactly the same test sales.
# The linear interval targets the price of a new individual sale.
pred <- predict(selected, test, interval = "prediction", level = 0.95)
err <- test$price - pred[, "fit"]
metrics <- data.frame(RMSE = sqrt(mean(err^2)), MAE = mean(abs(err)),
                      R2 = 1 - sum(err^2) / sum((test$price - mean(test$price))^2))
forest_bounds <- function(training, holdout) {
  # Keep both R and forest seeds fixed for every fit, varying the sales split.
  set.seed(123)
  forest <- ranger::ranger(full_formula, data = training, quantreg = TRUE,
                           num.trees = 500, seed = 123, num.threads = 1)
  predict(forest, data = holdout, type = "quantiles", num.threads = 1,
          quantiles = c(0.025, 0.975))$predictions
}
fpi <- forest_bounds(train, test)

# The same rank identifies the same sale in both chart panels.
intervals <- function(lo, hi) {
  stopifnot(all(lo <= hi))
  data.frame(rank = rank(test$price, ties.method = "first"), actual = test$price,
             lower = lo, upper = hi, width = hi - lo,
             covered = test$price >= lo & test$price <= hi)
}
reg <- intervals(pred[, "lwr"], pred[, "upr"])
qrf <- intervals(fpi[, 1], fpi[, 2])
summarize <- function(v, name) {
  data.frame(covered = sum(v$covered), width = mean(v$width), model = name,
             coverage = 100 * mean(v$covered), n = nrow(v))
}
comp <- rbind(summarize(reg, "Linear regression"), summarize(qrf, "Quantile random forest"))
print(metrics)
print(comp)
print(c(percent_narrower_on_average = 100 * (1 - mean(qrf$width) / mean(reg$width)),
        sales_with_narrower_forest_interval = sum(qrf$width < reg$width),
        negative_regression_lower_bounds = sum(reg$lower < 0)))
savecsv("housing-metrics.csv", metrics)
savecsv("housing-intervals.csv", comp)
savecsv("housing-cv.csv", cv)

labels <- sprintf("%s   %d / %d", comp$model, comp$covered, comp$n)
reg$method <- labels[1]
qrf$method <- labels[2]
both <- rbind(reg, qrf)
both$method <- factor(both$method, levels = labels)

# Retain all endpoints, including negative lower limits and the long upper tail.
p <- ggplot(both, aes(rank, actual)) +
  geom_hline(yintercept = 0, colour = muted, linewidth = 0.35) +
  geom_linerange(aes(ymin = lower, ymax = upper), colour = sage, linewidth = .9) +
  geom_point(data = subset(both, covered), colour = ink, size = 1.65) +
  geom_point(data = subset(both, !covered), shape = 23, fill = "#ae4b25",
             colour = paper, stroke = .65, size = 3.45) +
  facet_wrap(~method, nrow = 1) +
  scale_x_continuous(breaks = c(1, 10, 20, 30, 40, 50)) +
  scale_y_continuous(breaks = seq(0, 120, by = 30)) +
  labs(title = "Which prices fell inside the 95% intervals?",
       subtitle = "Dots show covered prices. Orange diamonds mark the two misses.",
       x = "Same 50 sales, ordered by observed price",
       y = "Price (NT$10,000 per ping)") +
  base_theme +
  theme(plot.title.position = "plot", panel.grid.major.x = element_blank(),
        strip.text = element_text(size = 12.5, colour = ink, face = "bold"),
        panel.spacing = grid::unit(1.2, "lines"),
        axis.title.x = element_text(margin = margin(t = 8)))
saveplot("housing-intervals.png", p, 8.6, 4.8)

# Point prediction checks are separate from interval coverage.
p <- ggplot(data.frame(actual = test$price, predicted = pred[, "fit"]),
            aes(actual, predicted)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = rust) +
  geom_point(colour = ink, alpha = .8, size = 2.4) +
  coord_equal(xlim = c(0, 60), ylim = c(0, 60)) +
  labs(title = "Observed and predicted prices",
       subtitle = "The dashed line marks an exact prediction.",
       x = "Observed price (NT$10,000 per ping)",
       y = "Predicted price (NT$10,000 per ping)") +
  base_theme + theme(plot.title.position = "plot")
saveplot("housing-prediction.png", p, 6.8, 5.3)

# Portfolio follow-up. Refit the two procedures on 100 other matched splits.
# Draw all holdouts before the first model fit so forest RNG cannot affect them.
set.seed(2027)
holdouts <- replicate(100L, sample.int(nrow(d), 50L), simplify = FALSE)
split_keys <- vapply(c(list(test_idx), holdouts), function(rows) {
  paste(sort(rows), collapse = ",")
}, character(1))
stopifnot(!anyDuplicated(split_keys))

# A central 95% interval has a penalty of 2/0.05 per unit outside its bounds.
# The mean score is on the same price scale as width. Lower is better.
measure <- function(y, lower, upper) {
  stopifnot(length(y) == 50L, all(is.finite(c(y, lower, upper))),
            all(lower <= upper))
  miss <- pmax(lower - y, y - upper, 0)
  width <- upper - lower
  c(covered = sum(miss == 0), width = mean(width),
    score = mean(width + 40 * miss))
}
compare_split <- function(i) {
  rows <- holdouts[[i]]
  tr <- d[-rows, ]
  te <- d[rows, ]
  fit <- select_bic(tr)
  linear <- predict(fit, te, interval = "prediction", level = 0.95)
  forest <- forest_bounds(tr, te)
  a <- measure(te$price, linear[, "lwr"], linear[, "upr"])
  b <- measure(te$price, forest[, 1], forest[, 2])
  data.frame(split = i, linear_n = a["covered"], forest_n = b["covered"],
             linear_width = a["width"], forest_width = b["width"],
             linear_score = a["score"], forest_score = b["score"],
             reduction_pct = 100 * (1 - b["width"] / a["width"]),
             linear_rmse = sqrt(mean((te$price - linear[, "fit"])^2)),
             row.names = NULL)
}
repeats <- do.call(rbind, lapply(seq_along(holdouts), compare_split))
stopifnot(nrow(repeats) == 100L, !anyNA(repeats))
savecsv("housing-resplits.csv", repeats)
print(sapply(repeats[, -1], function(x) {
  c(mean = mean(x), quantile(x, probs = c(0, .1, .5, .9, 1)))
}))
print(with(repeats, c(forest_narrower = sum(forest_width < linear_width),
                      forest_fewer_covered = sum(forest_n < linear_n),
                      forest_lower_score = sum(forest_score < linear_score),
                      linear_perfect = sum(linear_n == 50),
                      linear_rmse_below_original = sum(linear_rmse < metrics$RMSE))))
print(with(repeats, table(linear_n)))
print(with(repeats, table(forest_n)))

# Separately, describe associations in all 414 transactions.
# This fit plays no part in model selection or predictive evaluation.
print(summary(lm(full_formula, d)))
