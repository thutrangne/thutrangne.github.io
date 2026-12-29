# A Monte Carlo study of Gaussian outcomes on regular networks.
# Run independently with Rscript network.R [output-directory] or from
# the Quarto root with Rscript analysis/network.R [output-directory].
# Packages: igraph and ggplot2. All data are generated in this script.
if (!requireNamespace("igraph", quietly = TRUE) ||
    !requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Install igraph and ggplot2 to run this study.")
}
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "assets"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

truth <- c(beta = 1, gamma = 0.5, delta = 0.15)
sizes <- c(100L, 300L, 500L)
replications <- 300L

# With a common conditional variance, maximizing the Gaussian
# pseudolikelihood is a least-squares problem with one bounded coefficient.
fit_mple <- function(y, x, a, b, limits) {
  design <- cbind(x, a, b)
  raw <- as.numeric(lm.fit(design, y)$coefficients)
  if (any(!is.finite(raw))) stop("Rank-deficient design.")
  delta <- max(limits[1], min(raw[3], limits[2]))
  constrained <- delta != raw[3]
  # Profiling out beta and gamma gives a convex quadratic in delta.
  # If the unconstrained solution is infeasible, fix delta at the
  # nearest bound and re-estimate the two remaining coefficients.
  if (constrained) {
    other <- lm.fit(design[, 1:2], y - delta * b)$coefficients
    raw <- c(unname(other), delta)
  }
  c(beta = raw[1], gamma = raw[2], delta = raw[3],
    constrained = as.numeric(constrained))
}

# A second question: what is the expected treated-minus-untreated gap?
# Write E(Y | x) = W x, where W = (I - delta Z)^(-1) (beta I + gamma Z).
# Under complete randomization with exactly 40% treated, conditioning on
# node i being treated lowers each other node's treatment probability by
# 1/(n-1). Node i's mean contrast is therefore its diagonal weight minus
# its average off-diagonal weight. Average over all nodes for the target.
gap_target <- function(lambda, degree, theta) {
  n <- length(lambda)
  weights <- function(t) (theta[["beta"]] + theta[["gamma"]] * t) /
    (1 - theta[["delta"]] * t)
  trace_w <- sum(weights(lambda))
  row_sum_w <- weights(degree)  # constant because Z is regular
  (trace_w - row_sum_w) / (n - 1)
}

simulate_size <- function(n) {
  graph <- igraph::sample_k_regular(n, k = 4, directed = FALSE, multiple = FALSE)
  z <- as.matrix(igraph::as_adjacency_matrix(graph, sparse = FALSE))
  stopifnot(isSymmetric(z), all(diag(z) == 0), all(rowSums(z) == 4),
            all(z %in% c(0, 1)))
  lambda <- eigen(z, symmetric = TRUE, only.values = TRUE)$values
  limits <- c(1 / min(lambda) + 1e-6, 1 / max(lambda) - 1e-6)
  stopifnot(truth[3] > limits[1], truth[3] < limits[2])
  # This graph is held fixed through all 300 replications at its size.
  upper <- chol(diag(n) - truth[3] * z)
  lower <- t(upper)
  target <- gap_target(lambda, 4, truth)
  # Verify the spectral formula against an explicit calculation on the
  # smallest graph, and check the special case with no neighbor terms.
  if (n == min(sizes)) {
    w <- solve(diag(n) - truth[3] * z, truth[1] * diag(n) + truth[2] * z)
    direct <- mean(diag(w) - (rowSums(w) - diag(w)) / (n - 1))
    stopifnot(abs(target - direct) < 1e-10)
  }
  stopifnot(abs(gap_target(lambda, 4, c(beta = 1, gamma = 0, delta = 0)) - 1) < 1e-10)
  estimates <- replicate(replications, {
    x <- numeric(n)
    x[sample.int(n, 0.4 * n)] <- 1
    a <- drop(z %*% x)
    h <- truth[1] * x + truth[2] * a
    mu <- backsolve(upper, forwardsolve(lower, h))
    # The conditional variance is 1. Solve triangular systems to draw
    # a vector of errors with covariance (I - delta Z)^{-1}.
    y <- drop(mu + backsolve(upper, rnorm(n)))
    # Paired comparison: both summaries use precisely the same x and y.
    # The slope in a regression on an intercept and x equals this gap.
    gap <- mean(y[x == 1]) - mean(y[x == 0])
    c(fit_mple(y, x, a, drop(z %*% y), limits), gap = gap)
  })
  list(graph = graph, estimates = data.frame(
    n = n, replication = seq_len(replications), target = target, t(estimates)
  ))
}

set.seed(2026)
runs <- lapply(sizes, simulate_size)
draws <- do.call(rbind, lapply(runs, function(run) run$estimates))
stopifnot(nrow(draws) == length(sizes) * replications, !anyNA(draws))
summary_table <- do.call(rbind, lapply(sizes, function(size) {
  x <- subset(draws, n == size)
  do.call(rbind, lapply(names(truth), function(term) {
    error <- x[[term]] - truth[[term]]
    data.frame(n = size, term = term, truth = truth[[term]],
               mean = mean(x[[term]]), bias = mean(error), sd = sd(x[[term]]),
               rmse = sqrt(mean(error^2)), constrained = sum(x$constrained))
  }))
}))
print(summary_table, digits = 5)
# Standardize display precision across BLAS implementations. All fits and
# summaries above use full precision.
export <- summary_table
for (column in c("mean", "bias", "sd", "rmse")) {
  export[[column]] <- round(export[[column]], 10)
}
write.csv(export, file.path(out, "network-summary.csv"), row.names = FALSE)

# The known conditional coefficient and the average group difference
# are different quantities. Compare each estimator with its own target.
# The Monte Carlo standard errors quantify the precision of the averages
# across simulations, conditional on this particular graph at each size.
comparison <- do.call(rbind, lapply(sizes, function(size) {
  d <- subset(draws, n == size)
  stopifnot(length(unique(d$target)) == 1, nrow(d) == replications)
  data.frame(n = size, runs = nrow(d),
             conditional_target = truth[["beta"]],
             conditional_mean = mean(d$beta), conditional_mcse = sd(d$beta) / sqrt(nrow(d)),
             gap_target = unique(d$target), gap_mean = mean(d$gap),
             gap_mcse = sd(d$gap) / sqrt(nrow(d)))
}))
print(comparison, digits = 5)
write.csv(round(comparison, 10), file.path(out, "network-comparison.csv"), row.names = FALSE)

# Illustrate the actual 100-node simulated graph. The highlight shows
# one arbitrarily chosen node and its four neighbors, not assignments.
g <- runs[[1]]$graph
set.seed(203)
xy <- igraph::layout_with_fr(g, niter = 1200)
xy <- scale(xy, center = TRUE, scale = FALSE)
xy[, 1] <- xy[, 1] * 1.38
focus <- which.min(rowSums(xy^2))
nearby <- as.integer(igraph::neighbors(g, focus))
ed <- igraph::as_edgelist(g, names = FALSE)
links <- data.frame(x = xy[ed[, 1], 1], y = xy[ed[, 1], 2],
                    x2 = xy[ed[, 2], 1], y2 = xy[ed[, 2], 2],
                    local = ed[, 1] == focus | ed[, 2] == focus)
nodes <- data.frame(x = xy[, 1], y = xy[, 2], id = seq_len(nrow(xy)))
plot_graph <- ggplot() +
  geom_segment(data = links, aes(x, y, xend = x2, yend = y2),
               colour = "#91ab99", alpha = .73, linewidth = .45) +
  geom_segment(data = subset(links, local), aes(x, y, xend = x2, yend = y2),
               colour = "#ad552d", linewidth = 1.1) +
  geom_point(data = nodes, aes(x, y), shape = 21, colour = "#f8f5ed",
             fill = "#2b5748", stroke = .65, size = 3) +
  geom_point(data = subset(nodes, id %in% nearby), aes(x, y),
             colour = "#f8f5ed", shape = 21, stroke = 1, size = 4.6, fill = "#b7552d") +
  geom_point(data = nodes[focus, ], aes(x, y), shape = 21, size = 6,
             stroke = 1, fill = "#153a2e", colour = "#f8f5ed") +
  theme_void() + theme(plot.margin = margin(5, 5, 5, 5))
ggsave(file.path(out, "network-graph.png"), plot_graph,
       width = 7.8, height = 4.8, dpi = 190, bg = "#f8f5ed")

# Each panel uses the same horizontal scale across all three network sizes.
long <- do.call(rbind, lapply(names(truth), function(term) {
  data.frame(n = draws$n, term = term, value = draws[[term]] - truth[[term]])
}))
long$term <- factor(long$term, levels = names(truth),
                    labels = c("Own treatment", "Treated neighbors", "Outcome dependence"))
long$size <- factor(long$n, levels = rev(sizes), labels = paste(rev(sizes), "nodes"))
fig <- ggplot(long, aes(value, size, fill = size)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#926044") +
  geom_boxplot(width = .54, outlier.alpha = .36, outlier.size = .9,
               colour = "#25483a", linewidth = .5) +
  facet_wrap(~ term, scales = "free_x", nrow = 3) +
  scale_fill_manual(values = c("#8eb098", "#bfd0b9", "#e1e6d5")) +
  labs(x = "Estimate minus true coefficient", y = NULL) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#e2e1d7"),
        strip.text = element_text(hjust = 0, colour = "#25483a", face = "bold"),
        axis.text = element_text(colour = "#25483a"), legend.position = "none",
        panel.spacing = grid::unit(13, "pt"), plot.margin = margin(16, 20, 14, 16))
ggsave(file.path(out, "network-errors.png"), fig,
       width = 7.4, height = 6.8, dpi = 170, bg = "#f8f5ed")
