setwd("C:/Fixed Income Securities")

pkgs <- c("ggplot2", "officer", "flextable")
new <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
library(ggplot2)
library(officer)
library(flextable)
invisible(Sys.setlocale("LC_TIME", "C"))
if (!l10n_info()$`UTF-8`) invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")))

pick <- function(a, b) if (file.exists(a)) a else b
yields <- read.csv(pick("jp_yields_monthly_1.csv", "jp_yields_monthly.csv"), check.names = FALSE)
riskfree <- read.csv(pick("jp_rf_1.csv", "jp_rf.csv"))
data <- merge(yields, riskfree, by = "date")
first <- as.Date(paste0(data$date, "/01"), "%Y/%m/%d")
data <- data[order(first), ]
first <- sort(first)
month_end <- as.Date(vapply(first, function(d) as.numeric(seq(d, by = "month", length.out = 2)[2] - 1), numeric(1)), origin = "1970-01-01")
days <- as.numeric(format(month_end, "%d"))

mats <- 1:10
labs <- paste0(mats, "Y")
nodes <- c(1, 2, 3, 5, 7, 10)
held <- c(4, 6, 8, 9)
Y <- as.matrix(data[, labs]) / 100
rf <- data$rf / 100
n_obs <- nrow(data)
h <- 1 / 12

natural <- function(y, m) spline(nodes, y[nodes], xout = m, method = "natural")$y
notaknot <- function(y, m) {
  x <- nodes
  v <- y[nodes]
  k <- length(x) - 1
  A <- matrix(0, 4 * k, 4 * k)
  b <- numeric(4 * k)
  r <- 0
  add <- function(seg, row, value) {
    r <<- r + 1
    for (i in seq_along(seg)) A[r, 4 * (seg[i] - 1) + 1:4] <<- row[[i]]
    b[r] <<- value
  }
  f0 <- function(t) c(1, t, t^2, t^3)
  f1 <- function(t) c(0, 1, 2 * t, 3 * t^2)
  f2 <- function(t) c(0, 0, 2, 6 * t)
  f3 <- c(0, 0, 0, 6)
  for (s in 1:k) {
    add(s, list(f0(x[s])), v[s])
    add(s, list(f0(x[s + 1])), v[s + 1])
  }
  for (s in 1:(k - 1)) {
    add(c(s, s + 1), list(f1(x[s + 1]), -f1(x[s + 1])), 0)
    add(c(s, s + 1), list(f2(x[s + 1]), -f2(x[s + 1])), 0)
  }
  add(c(1, 2), list(f3, -f3), 0)
  add(c(k - 1, k), list(f3, -f3), 0)
  co <- solve(A, b)
  vapply(m, function(t) {
    s <- max(1, min(k, findInterval(t, x)))
    sum(co[4 * (s - 1) + 1:4] * f0(t))
  }, numeric(1))
}
price <- function(y, m) (1 + y / 2)^(-2 * m)

build <- function(mof = FALSE) {
  X <- t(sapply(2:n_obs, function(t) {
    y0 <- Y[t - 1, ]
    y1 <- Y[t, ]
    buy <- if (mof) y0 else natural(y0, mats)
    short <- rf[t] + (y1[1] - rf[t]) * (1 - h)
    sell <- if (mof) approx(mats, y1, xout = 2:10 - h)$y else natural(y1, 2:10 - h)
    price(c(short, sell), mats - h) / price(buy, mats) - 1 - rf[t] * days[t] / 365
  }))
  colnames(X) <- labs
  X
}
R <- build()
ret_date <- month_end[-1]
rf_leg <- rf[-1] * days[-1] / 365
ref <- as.matrix(read.csv("JGB_zero_excess_returns_2000_2026.csv", check.names = FALSE)[, -1])

month_key <- format(ret_date, "%Y-%m")
periods4 <- list(
  "Pre-YCC\n(Feb 2000 - Sep 2016)" = month_key <= "2016-09",
  "Strict YCC\n(Oct 2016 - Nov 2022)" = month_key >= "2016-10" & month_key <= "2022-11",
  "YCC loosening\n(Dec 2022 - Mar 2024)" = month_key >= "2022-12" & month_key <= "2024-03",
  "Post-exit\n(Apr 2024 - Oct 2026)" = month_key >= "2024-04"
)
periods3 <- list(
  "Pre-YCC" = month_key <= "2016-09",
  "Strict YCC" = periods4[[2]],
  "Loosening & post-exit" = month_key >= "2022-12"
)

f2 <- function(x, d = 2) {
  x <- round(x, d)
  x[x == 0] <- 0
  sprintf(paste0("%.", d, "f"), x)
}
table_of <- function(...) data.frame(..., check.names = FALSE, stringsAsFactors = FALSE)
moments <- function(X) list(mean = 1200 * colMeans(X), vol = 100 * sqrt(12) * apply(X, 2, sd))

pca_fit <- function(X, ref_load = NULL) {
  S <- 12 * cov(X) * 1e4
  e <- eigen(S, symmetric = TRUE)
  Q <- e$vectors
  dimnames(Q) <- list(labs, paste0("F", 1:10))
  lambda <- pmax(e$values, 0)
  if (is.null(ref_load)) {
    if (sum(Q[, 1]) < 0) Q[, 1] <- -Q[, 1]
    if (Q[10, 2] > 0) Q[, 2] <- -Q[, 2]
    if (Q[10, 3] < 0) Q[, 3] <- -Q[, 3]
    anchor <- c(10, 1, 1, 1, 10, 5, 8)
    direction <- c(1, 1, -1, 1, 1, 1, 1)
    for (j in 4:10) if (Q[anchor[j - 3], j] * direction[j - 3] < 0) Q[, j] <- -Q[, j]
  } else {
    for (j in 1:10) if (sum(Q[, j] * ref_load[, j]) < 0) Q[, j] <- -Q[, j]
  }
  mu <- 1200 * colMeans(X)
  fm <- as.vector(crossprod(Q, mu))
  list(S = S, Q = Q, lambda = lambda, share = 100 * lambda / sum(lambda), vol = sqrt(lambda),
       mean = fm, sharpe = fm / sqrt(lambda), mu = mu)
}

full <- pca_fit(R)
sub <- lapply(periods3, function(s) pca_fit(R[s, ], full$Q))
mof <- pca_fit(build(TRUE), full$Q)

pca_table <- function(p) {
  m <- rbind(f2(p$lambda), f2(p$share), f2(p$vol), f2(p$mean), f2(p$sharpe), matrix(f2(p$Q), 10))
  out <- table_of(Item = c("Factor \u03bb", "% of total", "Factor vol. (%)", "Factor mean (%)", "Factor Sharpe ratio", paste(labs, "q")), m)
  names(out) <- c(" ", paste0("F", 1:10))
  out
}
via_values <- function(p) {
  via <- sweep(p$Q[, 1:3], 2, p$mean[1:3], "*")
  expl <- t(apply(sweep(p$Q[, 1:3]^2, 2, p$lambda[1:3], "*"), 1, cumsum)) / diag(p$S) * 100
  table_of(Actual = f2(p$mu), `Via F1` = f2(via[, 1]), `Via F2` = f2(via[, 2]), `Via F3` = f2(via[, 3]),
           `Sum F1-F3` = f2(rowSums(via)), F1 = f2(expl[, 1]), `F1-F2` = f2(expl[, 2]), `F1-F3` = f2(expl[, 3]))
}
matrix_table <- function(M) {
  out <- table_of(labs, matrix(f2(M), 10))
  names(out) <- c(" ", labs)
  out
}

full_m <- moments(R)
sharpe <- full_m$mean / full_m$vol
T1 <- table_of(Maturity = labs, `Mean raw return (% p.a.)` = f2(1200 * colMeans(R + rf_leg)),
               `Mean excess return (% p.a.)` = f2(full_m$mean), `Excess volatility (% p.a.)` = f2(full_m$vol),
               `Sharpe ratio` = f2(sharpe), `Excess variance (%² p.a.)` = f2(full_m$vol^2))
pm <- lapply(periods3, function(s) moments(R[s, ]))
T2 <- table_of(Maturity = labs,
  `Mean Pre` = f2(pm[[1]]$mean), `Mean Strict` = f2(pm[[2]]$mean), `Mean L&P` = f2(pm[[3]]$mean),
  `Vol Pre` = f2(pm[[1]]$vol), `Vol Strict` = f2(pm[[2]]$vol), `Vol L&P` = f2(pm[[3]]$vol),
  `SR Pre` = f2(pm[[1]]$mean / pm[[1]]$vol), `SR Strict` = f2(pm[[2]]$mean / pm[[2]]$vol), `SR L&P` = f2(pm[[3]]$mean / pm[[3]]$vol))
T3 <- matrix_table(cor(R))
T4 <- matrix_table(full$S)
T5 <- pca_table(full)
T6 <- table_of(Maturity = labs, via_values(full))

T7 <- pca_table(full)[, 1, drop = FALSE]
for (j in 1:3) for (k in 1:3) T7[[paste0("F", j, " ", c("Pre", "Strict", "L&P")[k])]] <- pca_table(sub[[k]])[, j + 1]

T8 <- do.call(rbind, lapply(1:3, function(k) {
  v <- via_values(sub[[k]])[c(1, 5, 10), ]
  table_of(Period = c(names(periods3)[k], "", ""), Zero = c("1Y", "5Y", "10Y"), v)
}))

Q <- full$Q
pnl_row <- function(instr) {
  x <- 100 * Q["10Y", 1] / Q[instr, 1]
  b2 <- x * Q[instr, 2] - 100 * Q["10Y", 2]
  table_of(a = paste(instr, "zero"), b = paste0("\u00a5", format(round(x, 1), big.mark = ",", nsmall = 1)),
           c = paste0("\u00a5", f2(b2, 1)), d = paste0("\u00a5", f2(b2 * full$vol[2] / 100 * full$sharpe[2])),
           e = paste0("\u00a5", f2(abs(b2) * full$vol[2] / 100)))
}
T9 <- rbind(pnl_row("1Y"), pnl_row("5Y"))
names(T9) <- c("Hedge instrument", "Long position needed", "Residual F2 beta", "Expected P&L (\u00a5 p.a.)", "P&L volatility from F2 (\u00a5 p.a.)")

hedge <- function(load, instr, k) {
  w <- setNames(numeric(10), labs)
  w["5Y"] <- -100
  if (k > 0) w[instr] <- solve(t(load[instr, 1:k, drop = FALSE]), 100 * load["5Y", 1:k])
  w
}
spec <- list("Unhedged" = list(character(0), 0), "Level only" = list("10Y", 1),
             "Level + slope (1Y & 10Y)" = list(c("1Y", "10Y"), 2), "Level + slope (4Y & 6Y)" = list(c("4Y", "6Y"), 2))
pnl_vol <- function(w, s) sd(as.vector(R[s, ] %*% w)) * sqrt(12)
T10 <- do.call(rbind, lapply(names(spec), function(n) {
  instr <- spec[[n]][[1]]
  w <- hedge(Q, instr, spec[[n]][[2]])
  beta <- as.vector(crossprod(Q[, 1:3], w))
  w_pre <- hedge(sub[[1]]$Q, instr, spec[[n]][[2]])
  pos <- if (length(instr)) paste(paste0(instr, " \u00a5", f2(w[instr], 1)), collapse = ", ") else "-"
  table_of(Hedge = n, `Long positions` = pos, `F1 beta` = paste0("\u00a5", f2(beta[1], 1)),
           `F2 beta` = paste0("¥", f2(beta[2], 1)), `F3 beta` = paste0("\u00a5", f2(beta[3], 1)),
           `P&L vol., full sample` = paste0("\u00a5", f2(pnl_vol(w, TRUE))),
           `P&L vol., out of period` = paste0("\u00a5", f2(pnl_vol(w_pre, periods3[[3]]))))
}))

T11 <- pca_table(sub[[1]])
T12 <- pca_table(sub[[2]])
T13 <- pca_table(sub[[3]])
T14 <- table_of(Maturity = labs, via_values(sub[[1]]))
T15 <- table_of(Maturity = labs, via_values(sub[[2]]))
T16 <- table_of(Maturity = labs, via_values(sub[[3]]))
T17 <- table_of(Maturity = labs, `F1 Spline` = f2(Q[, 1]), `F1 MoF` = f2(mof$Q[, 1]), `F2 Spline` = f2(Q[, 2]),
                `F2 MoF` = f2(mof$Q[, 2]), `F3 Spline` = f2(Q[, 3]), `F3 MoF` = f2(mof$Q[, 3]))

bootstrap_gap <- function(y) {
  t2 <- seq(0.5, 10, 0.5)
  par <- natural(y, t2)
  D <- numeric(length(t2))
  for (i in seq_along(t2)) D[i] <- (1 - par[i] / 2 * sum(D[seq_len(i - 1)])) / (1 + par[i] / 2)
  zero <- 2 * (D^(-1 / (2 * t2)) - 1)
  setNames(1e4 * (zero - par), t2)
}
cat("Bootstrapped zero minus MoF yield, October 2026 (bp):\n")
print(round(bootstrap_gap(Y[n_obs, ])[c("5", "10")], 1))
cat("MoF-yield PCA, variance explained by F1-F3 (%):", round(mof$share[1:3], 2), "\n")
cat("Largest absolute factor Sharpe ratio, 16-month loosening sample:", round(max(abs(pca_fit(R[periods4[[3]], ], full$Q)$sharpe)), 1), "\n")

rmse <- function(fun) {
  err <- t(apply(Y, 1, function(y) 1e4 * (fun(y, held) - y[held])))
  c(sqrt(colMeans(err^2)), max(abs(err)))
}
P1 <- table_of(c("Natural (used)", "Not-a-knot (scipy default)"), rbind(f2(rmse(natural)), f2(rmse(notaknot))))
P1[[6]] <- f2(as.numeric(P1[[6]]), 1)
names(P1) <- c("End condition", "RMSE 4Y", "RMSE 6Y", "RMSE 8Y", "RMSE 9Y", "Largest error")

ymon <- format(month_end, "%b %Y")
stat_row <- function(name, x, d = 3) table_of(Series = name, `Oct 2026` = f2(x[n_obs], d), Mean = f2(mean(x), d),
  `Std dev` = f2(sd(x), d), `Min (month)` = paste0(f2(min(x), d), " (", ymon[which.min(x)], ")"),
  `Max (month)` = paste0(f2(max(x), d), " (", ymon[which.max(x)], ")"))
P2 <- rbind(
  do.call(rbind, lapply(paste0(nodes, "Y"), function(n) stat_row(paste(n, "yield (%)"), 100 * Y[, n]))),
  stat_row("10Y - 1Y spread (bp)", 1e4 * (Y[, 10] - Y[, 1]), 1),
  stat_row("O/N call rate (%)", 100 * rf))

last <- Y[n_obs, ]
spl <- natural(last, mats)
gap <- 1e4 * (spl - last)
P3 <- table_of(`Maturity (years)` = mats, Source = ifelse(mats %in% nodes, "Benchmark", "Interpolated"),
  `Spline yield (%)` = f2(100 * spl, 3), `MoF published yield (%)` = f2(100 * last, 3),
  `Spline - MoF (bp)` = f2(gap, 1), `Zero price P(n)` = f2(price(spl, mats), 5))
P4 <- table_of(Maturity = labs, `Mean excess (% p.a.)` = f2(full_m$mean), `Volatility (% p.a.)` = f2(full_m$vol), `Sharpe ratio` = f2(sharpe))
P5 <- do.call(rbind, lapply(names(periods4), function(n) {
  m <- moments(R[periods4[[n]], c(1, 5, 10)])
  table_of(Period = c(n, "", ""), Months = c(sum(periods4[[n]]), "", ""), Maturity = c("1Y", "5Y", "10Y"),
           `Mean excess (% p.a.)` = f2(m$mean), `Volatility (% p.a.)` = f2(m$vol), `Sharpe ratio` = f2(m$mean / m$vol))
}))
level_rows <- periods4
level_rows <- lapply(level_rows, function(s) which(s) + 1)
level_rows[[1]] <- c(1, level_rows[[1]])
P6 <- do.call(rbind, lapply(names(level_rows), function(n) {
  i <- level_rows[[n]]
  y1 <- mean(Y[i, 1])
  y10 <- mean(Y[i, 10])
  r <- mean(rf[i])
  table_of(Period = sub("Feb 2000", "Jan 2000", n), Months = length(i), `1Y yield (%)` = f2(100 * y1, 3),
    `10Y yield (%)` = f2(100 * y10, 3), `Call rate (%)` = f2(100 * r, 3),
    `10Y - 1Y (bp)` = f2(1e4 * (y10 - y1), 1), `1Y - call (bp)` = f2(1e4 * (y1 - r), 1))
}))

matrix_out <- data.frame(`Month-end` = format(ret_date), round(100 * R, 4), check.names = FALSE)
names(matrix_out)[-1] <- labs
write.csv(matrix_out, "JGB_zero_excess_returns_2000_2026.csv", row.names = FALSE, quote = FALSE)

theme_set(theme_bw(base_size = 10))
grid <- seq(1, 10, 0.05)
F1 <- ggplot() +
  geom_line(aes(grid, 100 * natural(last, grid), colour = "Natural cubic spline"), linewidth = 0.8) +
  geom_point(aes(nodes, 100 * last[nodes], colour = "Benchmark nodes (1,2,3,5,7,10Y)"), size = 2.5) +
  geom_point(aes(held, 100 * last[held], colour = "MoF published 4/6/8/9Y (not used in fit)"), shape = 4, size = 2.5, stroke = 1) +
  scale_colour_manual(values = c("Natural cubic spline" = "#1f77b4", "Benchmark nodes (1,2,3,5,7,10Y)" = "#1f77b4", "MoF published 4/6/8/9Y (not used in fit)" = "black")) +
  scale_x_continuous(breaks = mats) +
  labs(title = "JGB yield curve, October 2026 (month-end)", x = "Maturity (years)", y = "Yield (%, semiannual compounding)", colour = NULL) +
  theme(legend.position = "bottom", legend.text = element_text(size = 7))

long <- data.frame(day = rep(ret_date, 3), zero = factor(rep(c("1Y zero", "5Y zero", "10Y zero"), each = nrow(R)), c("1Y zero", "5Y zero", "10Y zero")),
                   ret = 100 * c(R[, 1], R[, 5], R[, 10]))
events <- as.Date(c("2016-01-31", "2016-09-30", "2022-12-31", "2024-03-31"))
F2 <- ggplot(long, aes(day, ret, colour = zero)) +
  geom_vline(xintercept = events, linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = 0) + geom_line(linewidth = 0.35) +
  scale_colour_manual(values = c("#1f77b4", "#ff7f0e", "#2ca02c")) +
  labs(title = "JGB constant-maturity zero excess returns over O/N call rate, 2000-2026", x = NULL, y = "Monthly excess return (%)", colour = NULL) +
  theme(legend.position = "bottom")

load_data <- function(p, name) data.frame(maturity = rep(mats, 3), factor = rep(paste0("F", 1:3), each = 10), q = as.vector(p$Q[, 1:3]), period = name)
load_plot <- function(d) ggplot(d, aes(maturity, q, colour = factor)) + geom_hline(yintercept = 0, colour = "grey50") +
  geom_line(linewidth = 0.8) + geom_point(size = 1.5) + scale_x_continuous(breaks = mats) +
  labs(x = "Maturity (years)", y = "Loading", colour = NULL) + theme(legend.position = "bottom")
L1 <- load_plot(load_data(full, "Full sample"))
d3 <- do.call(rbind, lapply(1:3, function(k) load_data(sub[[k]], names(periods3)[k])))
d3$period <- factor(d3$period, names(periods3))
L2 <- load_plot(d3) + facet_wrap(~period)

fig_size <- list(F1 = c(6, 4), F2 = c(6.3, 4), L1 = c(6, 3.2), L2 = c(6.3, 3))
for (n in names(fig_size)) ggsave(paste0(n, ".png"), get(n), width = fig_size[[n]][1], height = fig_size[[n]][2], dpi = 200, bg = "white")

rich <- function(s, size = 11) {
  tokens <- regmatches(s, gregexpr("\\*\\*|//(?![a-z0-9]+\\.)|\\^\\{[^}]*\\}|_\\{[^}]*\\}|(?:(?!\\*\\*|(?<!:)//|\\^\\{|_\\{).)+", s, perl = TRUE))[[1]]
  bold <- italic <- FALSE
  out <- list()
  for (t in tokens) {
    if (t == "**") { bold <- !bold; next }
    if (t == "//") { italic <- !italic; next }
    align <- "baseline"
    if (grepl("^\\^\\{", t)) align <- "superscript"
    if (grepl("^_\\{", t)) align <- "subscript"
    if (align != "baseline") t <- substr(t, 3, nchar(t) - 1)
    out <- c(out, list(ftext(t, fp_text(font.size = size, bold = bold, italic = italic, vertical.align = align, font.family = "Times New Roman"))))
  }
  do.call(fpar, c(out, list(fp_p = fp_par(text.align = "left", padding.bottom = 6))))
}

make_table <- function(x, id) {
  ft <- flextable(x)
  if (id %in% c("T2", "T7", "T17")) {
    parts <- strsplit(names(x)[-1], " ")
    low <- c(names(x)[1], vapply(parts, `[`, "", 2))
    top <- c(names(x)[1], vapply(parts, `[`, "", 1))
    top <- sub("^Mean$", "Mean excess (% p.a.)", sub("^Vol$", "Volatility (% p.a.)", sub("^SR$", "Sharpe ratio", top)))
    ft <- set_header_labels(ft, values = setNames(as.list(low), names(x)))
    ft <- add_header_row(ft, values = top, top = TRUE)
    ft <- merge_h(ft, part = "header")
  }
  ft <- font(ft, fontname = "Times New Roman", part = "all")
  ft <- fontsize(ft, size = if (ncol(x) > 8) 7.5 else 9, part = "all")
  ft <- padding(ft, padding.left = 2, padding.right = 2, padding.top = 1, padding.bottom = 1, part = "all")
  ft <- align(ft, align = "center", part = "all")
  ft <- bold(ft, part = "header")
  ft <- set_table_properties(ft, layout = "autofit", width = 1)
  ft
}

write_report <- function(content, part, title, subtitle, dates, members, file) {
  centre <- function(d, s, size, bold = FALSE, italic = FALSE) body_add_fpar(d, fpar(ftext(s, fp_text(font.size = size, bold = bold, italic = italic, font.family = "Times New Roman")), fp_p = fp_par(text.align = "center", padding.bottom = 8)))
  d <- read_docx()
  styles <- file.path(d$package_dir, "word", "styles.xml")
  xml <- paste(readLines(styles, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  writeLines(gsub("(?s)<w:numPr>.*?</w:numPr>", "", xml, perl = TRUE), styles, useBytes = TRUE)
  d <- centre(d, "NATIONAL TAIWAN UNIVERSITY", 16, TRUE)
  d <- centre(d, "School of Political Science and Economics | Master of Science in Finance", 11)
  d <- centre(d, paste("FIXED INCOME SECURITIES \u2014 GROUP PROJECT PART", part), 14, TRUE)
  for (s in title) d <- centre(d, s, 18, TRUE)
  d <- centre(d, subtitle, 12, FALSE, TRUE)
  d <- centre(d, dates, 12, FALSE, TRUE)
  d <- centre(d, "Group Members:", 12, TRUE)
  for (s in members) d <- centre(d, s, 12)
  d <- body_add_break(d)
  figures <- if (part == 2) list("L1", "L2") else list()
  k <- 0
  for (line in strsplit(content, "\n")[[1]]) {
    if (!nzchar(trimws(line))) next
    if (grepl("^H[12] ", line)) {
      d <- body_add_par(d, substring(line, 4), style = if (startsWith(line, "H1")) "heading 1" else "heading 2")
    } else if (line == "@FIG") {
      k <- k + 1
      n <- figures[[k]]
      d <- body_add_img(d, paste0(n, ".png"), width = fig_size[[n]][1], height = fig_size[[n]][2])
    } else if (line %in% c("@F1", "@F2")) {
      n <- substring(line, 2)
      d <- body_add_img(d, paste0(n, ".png"), width = fig_size[[n]][1], height = fig_size[[n]][2])
    } else if (startsWith(line, "@")) {
      id <- substring(line, 2)
      d <- body_add_flextable(d, make_table(get(id), id))
      d <- body_add_par(d, "")
    } else if (startsWith(line, "- ")) {
      d <- body_add_fpar(d, rich(paste("\u2022", substring(line, 3))))
    } else {
      d <- body_add_fpar(d, rich(line))
    }
  }
  head_fp <- fp_text(font.size = 9, italic = TRUE, font.family = "Times New Roman")
  d <- body_set_default_section(d, prop_section(
    page_size = page_size(width = 8.27, height = 11.69),
    page_margins = page_mar(left = 0.9, right = 0.9, top = 0.9, bottom = 0.9),
    header_default = block_list(fpar(ftext(paste("Japan Yield Curve Analysis  |  Fixed Income Securities \u2014 Group Project Part", part), head_fp), fp_p = fp_par(text.align = "right"))),
    footer_default = block_list(fpar(run_word_field("PAGE"), fp_p = fp_par(text.align = "center")))))
  print(d, target = file)
}

content1 <- r"---[
H1 1 Data
H2 1.1 Sources and Sample
- **JGB yields:** interest rates on a constant maturity basis for fixed-coupon JGBs, published daily by the Ministry of Finance (MoF; Ministry of Finance, Japan, n.d.-b). Yields are semiannual compound rates computed from secondary-market prices at the 3 p.m. close (Ministry of Finance, Japan, n.d.-c).
- **Risk-free rate:** Call Rate, Uncollateralized Overnight/Average (monthly average, % p.a.), Bank of Japan (BOJ; Bank of Japan, n.d.). This overnight call rate has been the BOJ’s policy rate since March 2024 (Bank of Japan, 2024b).
- **Sample:** month-end (last trading day) yields, January 2000 – October 2026: 322 yield curves and 321 monthly excess returns.
- **Key maturities (spline nodes):** 1, 2, 3, 5, 7, and 10 years.
H2 1.2 How the MoF Series Is Built
The MoF yields are not raw bond yields: they are themselves the output of a cubic spline. MoF sets grid points at every year from 1 to 40 years, selects fixed-coupon JGBs for each grid (2-year JGBs for the 1–2Y grids, 5-year JGBs for 3–5Y, 10-year JGBs for 6–10Y), fits a cubic spline through their market yields, and reads the constant-maturity rate off that curve (Ministry of Finance, Japan, n.d.-a). Within our sample, MoF’s price source changed in August 2002 from JSDA “Standard Quotation” prices to JSDA reference prices for OTC bond transactions (Ministry of Finance, Japan, n.d.-c).
Because MoF already publishes every maturity from 1 to 10 years, we use only six of them (1, 2, 3, 5, 7, 10Y) as nodes for our own natural cubic spline (Virtanen et al., 2020) and hold out the published 4, 6, 8, and 9Y yields as checkpoints. Across all 322 months, the natural spline reproduces these checkpoints with a root-mean-square error of 1.4–2.4 bp (Table 1); the scipy default (“not-a-knot”) end condition fits the 8Y and 9Y checkpoints less well, so we use the natural spline.
**Table 1. **//Spline Fit Against MoF Published Yields at the Held-Out Maturities (All 322 Months, bp)//
@P1
H2 1.3 Zero Prices and Excess Returns
Each month, the spline yield y(n) is treated as the n-year zero yield and converted with semiannual compounding, P(n) = (1 + y(n)/2)^{−2n}. Following the constant-maturity approach in the course’s Week 7 slides, an n-year zero bought at the end of month t − 1 is sold at the end of month t as an (n − 1/12)-year zero, so its return includes roll-down along the curve:
R_{t}^{(n)} = P_{t}(n − 1/12) / P_{t−1}(n) − 1,   rx_{t}^{(n)} = R_{t}^{(n)} − r_{t}^{ON} · days_{t} / 365,
where r_{t}^{ON} is the average call rate in month t. The 11-month yield needed for the 1Y return lies below the shortest node, so it is interpolated linearly between the call rate and the 1Y yield rather than extrapolated from the cubic. Statistics are annualized as mean ×12 and standard deviation ×√12.
**Assumptions.** (i) MoF yields come from coupon bonds, so treating them as zero yields is an approximation; bootstrapping the October 2026 curve would raise the 10Y zero yield by about 6.4 bp (5Y: 1.2 bp). (ii) The ACT/365 day count for the call rate is our convention.
H1 2 Historical Context
H2 2.1 Yield Curve Control (YCC)
YCC was introduced at the BOJ’s September 20–21, 2016 meeting as part of “QQE with Yield Curve Control,” aimed at the 2% price stability target (Bank of Japan, 2017); it steered short-term rates and targeted the 10-year JGB yield at around 0%. The BOJ ended YCC and negative rates on March 19, 2024 (Bank of Japan, 2024a), and raised the overnight call rate target to around 0.25% on July 31, 2024 (Bank of Japan, 2024b). Formally YCC ran until March 2024, but the cap was progressively loosened from December 2022, so we split the sample into four sub-periods:
- **Pre-YCC:** Feb 2000 – Sep 2016.
- **Strict YCC:** Oct 2016 – Nov 2022. The 10Y yield was held within a narrow band around 0%, made explicit as ±0.25% in March 2021 (Bank of Japan, 2021).
- **YCC loosening:** Dec 2022 – Mar 2024. The band was widened to ±0.5% on December 20, 2022 (Bank of Japan, 2022); the fixed-rate purchase level was raised to 1% in July 2023 (Bank of Japan, 2023a); and the 1% upper bound became a reference in October 2023 (Bank of Japan, 2023b).
- **Post-exit:** Apr 2024 – Oct 2026, after YCC and negative rates ended on March 19, 2024 (Bank of Japan, 2024a).
H2 2.2 Negative Interest Rate Policy (NIRP)
Decided at the BOJ’s January 29, 2016 meeting, NIRP applied a rate of −0.1% to part of financial institutions’ current accounts at the BOJ from February 16, 2016 (Bank of Japan, 2017; Otsuka, 2016). It ended on March 19, 2024, when the BOJ set a 0–0.1% range for the overnight call rate (Bank of Japan, 2024a).
H1 3 Results
Figure 1 and Tables 2–3 cover the October 2026 curve and zero prices; Figure 2 and Tables 4–6 cover excess returns.
**Table 2. **//Summary Statistics of JGB Benchmark Yields and O/N Call Rate (January 2000 – October 2026)//
@P2
@F1
**Figure 1. **//JGB Yield Curve and Natural Cubic Spline Interpolation (October 2026, Month-End). Crosses are MoF published yields at the held-out maturities.//
**Table 3. **//Benchmark Yields, Interpolated Yields, and Zero-Coupon Discount Factors P(n) (October 2026)//
@P3
**Table 4. **//Annualized Excess Return Performance Across All Maturities (Full Sample, 2000–2026)//
@P4
@F2
**Figure 2. **//Monthly Constant-Maturity Zero Excess Returns Over the O/N Call Rate (1Y, 5Y, and 10Y, 2000–2026). Dashed lines: NIRP decision (Jan 2016), YCC (Sep 2016), YCC band widening (Dec 2022), and NIRP/YCC exit (Mar 2024).//
**Table 5. **//Annualized Excess Returns for 1Y, 5Y, and 10Y Zeros by BOJ Monetary Policy Sub-Period//
@P5
**Table 6. **//Average Yield Levels and Term Spreads by BOJ Monetary Policy Sub-Period (Month-End Yields; Call Rate = Monthly Average)//
@P6
H1 4 Analysis
H2 4.1 Shape of the October 2026 Yield Curve
The October 2026 curve slopes upward throughout, from 1.659% at 1 year to 2.817% at 10 years (Figure 1). The 10Y–1Y spread of 115.8 bp is well above its 2000–2026 mean of 78.3 bp and far above the 20.4 bp average under Strict YCC (Tables 2 and 6). The discount factors fall smoothly from 0.98361 to 0.75598, consistent with positive forward rates at every horizon, and the spline stays within −3.1 to +1.5 bp of MoF’s published yields at the held-out maturities (Table 3).
**Market preferences and expectations.** The front end points to expected policy tightening: the 1Y yield sits about 43 bp above October’s average call rate of 1.227%, itself the highest in our sample. Under the expectations hypothesis, this means the market expects the overnight rate to average above its current level over the next year. Further out, the upward slope is consistent with both a higher expected rate path and a term premium that investors demand for holding longer-duration bonds, in line with liquidity preference. Our data cannot separate these two components without a term structure model, so we read the slope as evidence of both rather than of either alone.
H2 4.2 Historical Patterns in Excess Returns
**Pre-YCC.** From 2000 to September 2016, excess returns were positive at every maturity (0.14%, 1.40%, and 3.33% p.a. for 1Y, 5Y, and 10Y) with Sharpe ratios of 0.89–0.94 (Table 5), as long yields trended down. The sharpest losses in this period came in the 2003 “VaR shock,” when 10-year JGB yields rose sharply from late June to early July and again from late August to early September (Nakayama et al., 2004; Packer & Wooldridge, 2003): August and June 2003 are the worst and second-worst months for the 10Y zero in our sample (−4.59% and −2.66%).
**Volatility compression under Strict YCC.** Between the September 2016 YCC introduction and the December 2022 band widening, return dispersion is visibly compressed (Figure 2). Annualized 10Y volatility halved from 3.52% to 1.70%, and 5Y volatility fell from 1.52% to 0.77%. With the 10Y yield held near 0% and the 10Y–1Y spread averaging only 20.4 bp, there was little term premium left to earn: mean excess returns were −0.25% (1Y), −0.28% (5Y), and 0.00% (10Y). The negative 1Y return has a direct source in Table 6: the 1Y yield averaged 11.1 bp below the call rate, so holding the 1Y zero earned less than rolling overnight money.
**Loosening and post-exit.** Once the band was widened and YCC ended, volatility returned (10Y: 4.02% and 4.06%) and the cross-maturity pattern reversed: losses grew with maturity, from −0.14% to −2.05% (1Y to 10Y) during loosening and from −0.16% to −5.37% after the exit. Rising yields impose capital losses roughly in proportion to duration, so longer zeros bore most of the adjustment. The loosening period covers only 16 months, so its averages are imprecise.
H2 4.3 Long- vs. Short-Term Maturities
Over the full sample, mean excess returns rise with maturity from 0.01% to 1.45% p.a., while volatility rises about twenty-fold, from 0.16% to 3.37% (Table 4), since a zero’s price sensitivity is roughly proportional to its maturity. Sharpe ratios rise from 0.06 at 1Y and then stay within 0.36–0.43 from 4Y onward. This differs from the US evidence in the course slides, where Sharpe ratios decline with maturity from 0.66 to 0.35. A plausible reason is that Japan’s 1Y yield was held near the policy rate for most of the sample, leaving almost no premium at the short end.
The three series also move together: monthly excess return correlations are 0.89 between 5Y and 10Y, 0.64 between 1Y and 5Y, and 0.45 between 1Y and 10Y (US: 0.93, 0.84, 0.71). High correlation between adjacent maturities suggests a dominant common level factor, while the weaker link to the 1Y zero leaves room for a slope factor, which motivates the principal component analysis in Part 2.
H1 5 Conclusion
A natural cubic spline through six MoF benchmark yields reproduces the held-out 4, 6, 8, and 9Y yields within a few basis points and gives a steep, upward-sloping October 2026 curve (10Y–1Y spread of 115.8 bp against a 78.3 bp historical mean). JGB excess returns are strongly regime-dependent: positive across maturities before YCC, compressed in volatility and close to zero under Strict YCC, and increasingly negative with maturity as yields rose during loosening and after the 2024 exit. Over the full sample, risk and return both increase with maturity, Sharpe ratios level off at 0.36–0.43, and the high correlation across maturities points to a dominant level factor.
H1 References
Bank of Japan. (n.d.). Call rate, uncollateralized overnight/average [Data set]. BOJ Time-Series Data Search. Retrieved November 29, 2026, from https://www.stat-search.boj.or.jp/ssi/mtshtml/fm02_m_1_en.html
Bank of Japan. (2017, July 14). Market operations in fiscal 2016. https://www.boj.or.jp/en/research/brp/ron_2017/ron170714a.htm
Bank of Japan. (2021, March 19). Further effective and sustainable monetary easing. https://www.boj.or.jp/en/mopo/mpmdeci/state_2021/k210319a.htm
Bank of Japan. (2022, December 20). Statement on monetary policy. https://www.boj.or.jp/en/mopo/mpmdeci/state_2022/k221220a.htm
Bank of Japan. (2023a, July 28). Statement on monetary policy. https://www.boj.or.jp/en/mopo/mpmdeci/state_2023/k230728a.htm
Bank of Japan. (2023b, October 31). Statement on monetary policy. https://www.boj.or.jp/en/mopo/mpmdeci/state_2023/k231031a.htm
Bank of Japan. (2024a, March 19). Changes in the monetary policy framework. https://www.boj.or.jp/en/mopo/mpmdeci/state_2024/k240319a.htm
Bank of Japan. (2024b, July 31). Change in the guideline for money market operations and decision on the plan for the reduction of the purchase amount of Japanese government bonds. https://www.boj.or.jp/en/mopo/mpmdeci/state_2024/k240731a.htm
Ministry of Finance, Japan. (n.d.-a). Calculation method of interest rate (outline). https://www.mof.go.jp/english/jgbs/reference/interest_rate/outline-e.pdf
Ministry of Finance, Japan. (n.d.-b). Interest rate [Data set]. Retrieved November 29, 2026, from https://www.mof.go.jp/english/policy/jgbs/reference/interest_rate/index.htm
Ministry of Finance, Japan. (n.d.-c). What kind of interest rate is released by the Ministry of Finance? https://www.mof.go.jp/english/jgbs/reference/interest_rate/qa.htm
Nakayama, T., Baba, N., & Kurihara, T. (2004). Price developments of Japanese government bonds in 2003 (Bank of Japan Review Series, Market Review E-2). Bank of Japan. https://www.boj.or.jp/en/research/wps_rev/mkr/kmr04e02.htm
Otsuka, S. (2016, March 10). The Bank of Japan and Abenomics: The struggle has just begun. Brookings Institution. https://www.brookings.edu/articles/the-bank-of-japan-and-abenomics-the-struggle-has-just-begun/
Packer, F., & Wooldridge, P. D. (2003, September). Overview: A sell-off in global bond markets. BIS Quarterly Review, 1–12. https://www.bis.org/publ/qtrpdf/r_qt0309a.pdf
Virtanen, P., Gommers, R., Oliphant, T. E., Haberland, M., Reddy, T., Cournapeau, D., Burovski, E., Peterson, P., Weckesser, W., Bright, J., van der Walt, S. J., Brett, M., Wilson, J., Millman, K. J., Mayorov, N., Nelson, A. R. J., Jones, E., Kern, R., Larson, E., . . . SciPy 1.0 Contributors. (2020). SciPy 1.0: Fundamental algorithms for scientific computing in Python. Nature Methods, 17(3), 261–272. https://doi.org/10.1038/s41592-019-0686-2
]---"

content2 <- r"---[
H1 1 Data and Method
H2 1.1 Data and sample
This report extends Part 1 of the project. It uses the monthly excess returns on constant-maturity zero-coupon Japanese Government Bonds (JGBs) with maturities of 1 to 10 years constructed there.
- **Yields:** interest rates on a constant maturity basis for fixed-coupon JGBs, published by the Ministry of Finance (MoF; Ministry of Finance, Japan). MoF builds these series itself by fitting a cubic spline through the yields of selected JGBs (Ministry of Finance, Japan).
- **Risk-free rate:** uncollateralized overnight call rate, monthly average (Bank of Japan).
- **Sample:** 321 monthly excess returns, February 2000 – October 2026, for maturities 1Y–10Y. The full 321 × 10 excess return matrix is submitted with this report as a CSV file (Appendix D).
H2 1.2 Excess returns
Each month, a natural cubic spline is fitted through the 1, 2, 3, 5, 7 and 10-year yields, and spline yields are converted to zero prices with semiannual compounding, //P//(//n//) = (1 + //y//(//n//)/2)^{−2n}. Following the constant-maturity approach in the lecture, an //n//-year zero bought at the end of month //t// − 1 is sold at the end of month //t// as an (//n// − 1/12)-year zero:
//rx//_{t}^{(n)} = //P//_{t}(//n// − 1/12) / //P//_{t−1}(//n//) − 1 − //rf//_{t}
where //rf//_{t} is the average call rate in month //t// multiplied by days/365. All statistics in this report are annualised: means × 12, standard deviations × √12, variances × 12, all in percent.
H2 1.3 Policy sub-periods
We split the sample at changes in Bank of Japan (BOJ) policy:
- **Pre-YCC:** Feb 2000 – Sep 2016 (200 months). Yield Curve Control (YCC) was introduced in September 2016 (Bank of Japan, 2017).
- **Strict YCC:** Oct 2016 – Nov 2022 (74 months). The 10-year yield was held within a narrow band around 0%, made explicit as ±0.25% in March 2021 (Bank of Japan, 2021).
- **Loosening & post-exit:** Dec 2022 – Oct 2026 (47 months). The band was widened to ±0.5% in December 2022 (Bank of Japan, 2022), and YCC and negative interest rates ended on March 19, 2024 (Bank of Japan, 2024).
Part 1 treated YCC loosening (Dec 2022 – Mar 2024) and post-exit (Apr 2024 – Oct 2026) separately. For the PCA we merge them, for two reasons. First, the loosening period has only 16 monthly observations; a 10 × 10 covariance matrix estimated from 16 observations is very noisy, and in that sub-sample the higher factors produced Sharpe ratios as large as 46, which are numerical artefacts rather than risk premia. Second, both periods share the feature that matters here: the 10-year yield was no longer held at a fixed level, so long bond prices again moved with market expectations. Merging gives 47 observations. The cost is that the PCA cannot distinguish the loosening phase from the post-exit phase.
H2 1.4 Principal component analysis
PCA is an eigen decomposition of the covariance matrix of excess returns, Σ = //Q//Λ//Q//′ (Tuckman & Serrat, 2022). The columns of //Q// are the factor loadings (betas) //q//_{j}, the diagonal of Λ holds the factor variances λ_{j}, and the factor returns are //F//_{t} = //Q//′//R//_{t}. Factor means are //q//_{j}′μ, and factor Sharpe ratios are computed manually as factor mean / √λ_{j}. Eigenvector signs are arbitrary: we set all F1 loadings positive, the 10Y loading on F2 negative and the 10Y loading on F3 positive, and align each sub-period factor in sign with the full-sample factor.
H1 2 Summary of Zero Excess Returns
**Table 1. **//Summary statistics of zero excess returns, full sample (Feb 2000 – Oct 2026)//
@T1
Raw return = excess return + risk-free return. Layout follows slide 8 of the lecture.
**Table 2. **//Mean excess return, volatility and Sharpe ratio by policy period//
@T2
Pre = Pre-YCC (T = 200); Strict = Strict YCC (T = 74); L&P = Loosening & post-exit (T = 47).
**(a) Do longer zeros have higher expected returns? **Yes, over the full sample. Mean excess return rises at every maturity, from 0.01% at 1Y to 1.45% at 10Y (Table 1). The ranking also holds before YCC (0.14% to 3.33%) but reverses after 2022, when longer zeros lost more (−0.15% at 1Y to −4.24% at 10Y; Table 2).
**(b) Do mean returns and volatility increase proportionately with maturity? **Neither does. Per year of maturity, the mean excess return rises from 0.01% (1Y) to 0.12% (5Y) and 0.15% (10Y), so the mean grows faster than maturity. Volatility per year of maturity rises from 0.16% (1Y) to a peak of 0.36% (8Y) and eases to 0.34% (10Y): from 1Y to 10Y, volatility rises 21-fold while maturity rises 10-fold.
**(c) Are Sharpe ratios increasing or decreasing with maturity? **Increasing: 0.06 at 1Y, 0.29 at 2Y, then 0.36–0.43 from 4Y onwards, highest at 10Y. This is the opposite of the US pattern in the lecture, where Sharpe ratios fall from 0.66 at 1Y to 0.35 at 10Y. Section 5.5 explains the difference using the PCA output.
By period, Pre-YCC Sharpe ratios are nearly flat across maturities (0.83–0.94). Under strict YCC, mean excess returns are negative or zero at every maturity and volatility roughly halves (10Y: 3.52% to 1.70%). After 2022, volatility rises above its Pre-YCC level (10Y: 4.03%) and losses grow with maturity.
H1 3 Covariance and Correlation of Excess Returns
**Table 3. **//Correlation matrix of monthly zero excess returns, full sample//
@T3
**Table 4. **//Covariance matrix of zero excess returns, full sample (annualised, %²)//
@T4
Monthly covariances × 12. This is the matrix the PCA decomposes: its diagonal equals the excess variances in Table 1, and its trace (43.57) equals the sum of the eigenvalues in Table 5.
**(a) Is there a high degree of correlation across the board? **Yes. All 45 pairwise correlations are positive, and every pair among the 3Y–10Y zeros have a correlation of at least 0.74 (Table 3). The lowest is 0.45 between 1Y and 10Y, against 0.71 for the same pair in the US. The ten series therefore contain only a few independent sources of risk.
**(b) Which zeros are most highly correlated? **Neighbouring maturities. Every adjacent pair from 3Y–4Y to 9Y–10Y has a correlation of 0.98–0.99, and correlation falls as the gap between maturities widens. The 1Y zero is the least correlated with the rest (0.88 with 2Y, 0.45 with 10Y).
The covariance matrix adds information that correlations hide: the size of each zero’s risk. Variances run from 0.03%² at 1Y to 11.34%² at 10Y, about 420 times larger. The 8Y–10Y zeros account for 68% of total variance and the 1Y–3Y zeros for 1.6%. Because the PCA ranks factors by the variance they explain, this concentration shapes the loadings in Section 5.
H1 4 PCA Results
**Table 5. **//PCA of zero excess returns, full sample, all 10 factors//
@T5
λ in %² p.a.; factor volatility and mean in % p.a.; factor Sharpe ratio = factor mean / factor volatility. Layout follows slide 20 of the lecture. Sharpe ratios of F4–F10 are not meaningful: their volatilities are 0.25% p.a. or less, so small means produce large ratios.
@FIG
**Figure 1. **//Loadings of the ten zeros on factors 1–3, full sample//
H1 5 Interpretation of the PCA
H2 5.1 How many factors are needed?
Three factors are enough, and two capture almost all of the risk. F1 explains 96.43% of total variance, F1–F2 98.87% and F1–F3 99.79% (Table 5). The exception is the short end: F1–F3 explain 65.76% of the 1Y zero’s variance and 89.73% of the 2Y’s, against at least 96.90% for 3Y–10Y (Table 6). The 1Y zero carries only 0.07% of total variance, so this does not change the number of factors. The unexplained 1Y variance most likely comes from how the short end was built: the overnight call rate enters both the 11-month interpolation and the risk-free leg.
H2 5.2 Factor 1: level
As a portfolio, F1 is long every zero, with loadings rising from 0.01 at 1Y to 0.51 at 10Y (Figure 1). A positive F1 shock raises all ten zero prices, longer maturities by more, so yields fall at every maturity: a downward shift of the yield curve. The shift is not parallel. Because a zero’s price sensitivity to its own yield is approximately its maturity, the implied yield change is about the loading divided by maturity: 0.013 at 1Y, 0.043 at 5Y and 0.051 at 10Y per unit shock. Long yields therefore move about four times as much as the 1-year yield, consistent with a short end held near the policy rate for most of the sample. F1 earns a Sharpe ratio of 0.40, the same as the US level factor .
H2 5.3 Factor 2: slope
F2 is long the 1Y–7Y zeros (largest at 4Y–5Y, 0.43), close to zero at 8Y, and short the 9Y–10Y zeros (−0.50 at 10Y). A positive shock raises 1Y–7Y prices and lowers 9Y–10Y prices: short and medium yields fall while long yields rise, so the curve steepens around 8 years; a negative shock flattens it. F2 explains 2.44% of variance and has a Sharpe ratio of −0.09, against +0.30 for the US slope factor.
H2 5.4 Factor 3: curvature
F3 is long the 1Y–5Y zeros and the 10Y zero, and short the 6Y–9Y zeros. A positive shock lowers 6Y–9Y prices relative to both ends, so yields in the 6–9-year segment rise relative to short and 10-year yields: the curve becomes more humped. F3 explains 0.92% of variance (Sharpe ratio 0.24). Its loading jumps from −0.08 at 9Y to 0.57 at 10Y, and F2 also has its largest loading at 10Y. Re-running the PCA on returns built directly from MoF’s published 1–10Y yields, with no spline of our own, gives the same jump (Appendix C), so it is a feature of the data rather than of our interpolation. One possible explanation, which we have not tested, is that MoF anchors the 10-year point to the on-the-run 10-year JGB (Ministry of Finance, Japan, n.d.-a), whose yield can move partly independently of nearby maturities.
H2 5.5 How the PCA explains the patterns in Section 2
Each zero’s mean excess return equals the sum of its loadings times the factor means, //E//(//R//_{i}) = Σ_{j} //q//_{ij} //E//(//F//_{j}). Table 6 splits each mean and variance by factor.
**Table 6. **//Mean excess return of each zero split by factor, and variance explained, full sample//
@T6
Via Fj = loading × factor mean (% p.a.). Variance explained = Σ q²λ ÷ Var(R_{i}).
**Higher means at longer maturities. **F1 accounts for almost all of each zero’s mean (10Y: 1.33 of 1.45% p.a.). Longer zeros have larger F1 loadings, so they earn more of the F1 premium.
**Volatility. **For the 5Y–10Y zeros, F1 explains 89–99% of variance, so volatility rises with the F1 loading. The loadings grow faster than maturity at the short end, and so does volatility.
**Sharpe ratios. **In the US, the slope factor earns a positive premium, and long zeros are short it, which lowers their Sharpe ratios. In Japan the slope premium is close to zero (F2 mean −0.09% p.a.), so being short F2 costs long zeros almost nothing: F2 contributes −0.01% to the 1Y mean and +0.04% to the 10Y. Meanwhile F1, the only clearly priced factor, explains just 25% of the 1Y zero’s variance against 96% of the 10Y’s. If only F1 were priced, a zero’s Sharpe ratio would be about 0.40 × √(F1 share of its variance): 0.20 at 1Y, 0.38 at 5Y and 0.39 at 10Y. The actual values (0.06, 0.39 and 0.43) follow the same pattern. This is why Japan’s Sharpe ratios rise with maturity instead of falling.
H1 6 Stability Across Policy Periods
**Table 7. **//PCA by policy period, factors 1–3 (grouped by factor)//
@T7
Pre = Pre-YCC (T = 200); Strict = Strict YCC (T = 74); L&P = Loosening & post-exit (T = 47). Full ten-factor tables are in Appendix A.
@FIG
**Figure 2. **//Loadings on factors 1–3 by policy period//
The factor structure is stable across policy periods; what changes is the size and direction of the shocks.
**Structure. **F1 explains 96.0–97.4% of variance in every period, and its loadings are almost identical (10Y: 0.49–0.52; Figure 2). F2 and F3 keep their shapes. The main difference is under strict YCC, when F2 is more concentrated on the 10Y zero (−0.69, against −0.51 and −0.46 in the other periods).
**Size and direction. **F1 volatility halves under strict YCC (6.80% to 3.41% p.a.) and rises above its earlier level after 2022 (7.70%). Its mean moves from +6.14% before YCC to −0.56% under strict YCC and −7.52% after 2022, with Sharpe ratios of 0.90, −0.16 and −0.98. F1 alone accounts for most of each period’s mean for the 5Y and 10Y zeros (Table 8; for example, 10Y after 2022: −3.90 of −4.24% p.a.).
**Slope and curvature premia. **F2 and F3 premia change sign across periods (F2 Sharpe ratios: 0.05, −0.98 and 0.12), and the later sub-samples are short (74 and 47 months). We conclude only that these premia are unstable, not that they have a particular sign.
Policy changed the size and direction of rate moves, not the way the curve moves. This is also why hedge ratios estimated in one period still work in another (Section 7).
**Table 8. **//Mean excess return and variance explained by period, 1Y, 5Y and 10Y zeros//
@T8
Full ten-maturity tables by period are in Appendix B.
H1 7 Hedging with the Factors
Following the lecture, a position with present values //v//_{i} in the zeros has a yen beta on factor //j// equal to Σ_{i} //v//_{i}//q//_{ij}; a hedge sets the betas of the factors to be hedged to zero . All loadings below are full-sample values from Table 5.
H2 7.1 Hedging level risk on a 10-year position
**Table 9. **//Level (F1) hedge of a short ¥100 position in the 10Y zero//
@T9
Expected P&L = F2 beta × F2 volatility (1.03%) × F2 Sharpe ratio (−0.09); volatility = |F2 beta| × F2 volatility.
Hedging level risk with the 1Y zero, as in the lecture’s example, requires ¥4,025 of the 1Y zero: about 40 times the position, against 9.4 times (¥940) for the US. The 1Y loading on F1 is only 0.013, so the 1Y zero is an impractical level hedge in Japan. Using the 5Y zero needs ¥239. Either hedge leaves slope exposure, which is small in expected P&L because the slope premium is close to zero, but not in risk.
H2 7.2 Two-factor hedges
We apply the lecture’s take-home exercise (slide 29) to Japan: hedge a short ¥100 position in the 5Y zero. Table 10 reports the residual factor betas and the realised volatility of the hedged P&L, in the full sample and out of period. For the out-of-period test, hedge ratios are estimated from Pre-YCC loadings only and applied to returns from December 2022 to October 2026.
**Table 10. **//Hedges of a short ¥100 position in the 5Y zero//
@T10
Positions and betas use full-sample loadings. Out-of-period volatility uses positions computed from Pre-YCC loadings, applied to Dec 2022 – Oct 2026 returns.
Three results stand out. First, a level-only hedge with ¥42 of the 10Y zero cuts volatility from ¥1.46 to ¥0.67 per year. Second, adding a slope hedge with the lecture’s instruments (1Y and 10Y) makes things worse, at ¥0.81: it needs ¥683 of the 1Y zero, which brings in curvature exposure (F3 beta ¥63) and the 1Y zero’s unexplained variance. Third, hedging level and slope with the neighbouring 4Y and 6Y zeros leaves almost no risk (¥0.11), because their curvature exposure nearly matches the 5Y’s (residual F3 beta −¥2). The ranking is the same out of period, and the 4Y/6Y hedge works as well after 2022 (¥0.11, against ¥1.79 unhedged), consistent with the stable loadings in Section 6. For JGBs, the choice of hedging instruments matters as much as the number of factors hedged.
H1 8 Conclusion
Three factors summarise JGB zero excess returns from 2000 to 2026: level (96.4% of variance), slope (2.4%) and curvature (0.9%). The level factor carries a premium (Sharpe ratio 0.40) and explains why longer zeros earned more and were more volatile. Unlike in the US, Japan’s slope factor earned almost nothing and the short end is largely unpriced noise, so Sharpe ratios rise with maturity instead of falling. The factor structure is stable across BOJ policy periods: YCC changed the size and direction of rate shocks, not the shape of curve movements. For hedging, this stability makes factor hedge ratios reliable out of period, but only when the hedging instruments are close in maturity to the position being hedged.
H1 References
Bank of Japan. //Call rate, uncollateralized overnight/average// [Data set]. BOJ Time-Series Data Search. Retrieved November 29, 2026, from https://www.stat-search.boj.or.jp/ssi/mtshtml/fm02_m_1_en.html
Bank of Japan. (2017, July 14). //Market operations in fiscal 2016//. https://www.boj.or.jp/en/research/brp/ron_2017/ron170714a.htm
Bank of Japan. (2021, March 19). //Further effective and sustainable monetary easing//. https://www.boj.or.jp/en/mopo/mpmdeci/state_2021/k210319a.htm
Bank of Japan. (2022, December 20). //Statement on monetary policy//. https://www.boj.or.jp/en/mopo/mpmdeci/state_2022/k221220a.htm
Bank of Japan. (2024, March 19). //Changes in the monetary policy framework//. https://www.boj.or.jp/en/mopo/mpmdeci/state_2024/k240319a.htm
Ministry of Finance, Japan. //Calculation method of interest rate (outline)//. https://www.mof.go.jp/english/jgbs/reference/interest_rate/outline-e.pdf
Ministry of Finance, Japan. //Interest rate// [Data set]. Retrieved November 29, 2026, from https://www.mof.go.jp/english/policy/jgbs/reference/interest_rate/index.htm
Tuckman, B., & Serrat, A. (2022). //Fixed income securities: Tools for today’s markets// (4th ed.). Wiley.
H1 Appendix A: PCA by Policy Period, All 10 Factors
**Table A1. **//PCA of zero excess returns: Pre-YCC (T = 200, Feb 2000 – Sep 2016)//
@T11
**Table A2. **//PCA of zero excess returns: Strict YCC (T = 74, Oct 2016 – Nov 2022)//
@T12
**Table A3. **//PCA of zero excess returns: Loosening & post-exit (T = 47, Dec 2022 – Oct 2026)//
@T13
Sub-period factors are aligned in sign with the full-sample factors. Sharpe ratios of F4–F10 are not meaningful (factor volatilities close to zero).
H1 Appendix B: Mean Excess Return by Factor and Variance Explained, by Period
**Table B1. **//Pre-YCC (Feb 2000 – Sep 2016)//
@T14
**Table B2. **//Strict YCC (Oct 2016 – Nov 2022)//
@T15
**Table B3. **//Loosening & post-exit (Dec 2022 – Oct 2026)//
@T16
H1 Appendix C: Robustness Check Using MoF Published Yields
To test whether the factor loadings depend on our spline, excess returns were rebuilt from MoF’s published 1–10Y yields directly, with the (//n// − 1/12)-year yield interpolated linearly between the published //n// − 1 and //n//-year yields (and between the call rate and the 1Y yield for //n// = 1). The first three factors explain 96.28%, 2.45% and 0.88% of variance, against 96.43%, 2.44% and 0.92% in Table 5, and the loadings are nearly identical, including the jump at 10Y.
**Table C1. **//Loadings on factors 1–3: spline-based returns (Table 5) vs MoF published yields//
@T17
H1 Appendix D: Excess Return Matrix
The full matrix of monthly zero excess returns (321 months × 10 maturities, in percent, February 2000 – October 2026) is submitted alongside this report as //JGB_zero_excess_returns_2000_2026.csv//. Each row is labelled by the month-end at which the one-month holding period ends.
]---"

team <- c("Nguyen Huynh Minh Quan \u2013 R14C42030", "Pham Minh Tam \u2013 R14C42023")
write_report(content1, 1, c("Japan Government Bond Yield Curve", "and Excess Return Analysis"),
  "Cubic Spline Term Structure Interpolation, Zero-Coupon Discount Factors, and Monetary Regime Dynamics",
  "(January 2000 \u2013 October 2026)", c(team, "Nguyen Minh Ngoc \u2013 R14C42033"), "JGB_Report_Part1.docx")
write_report(content2, 2, c("Factor Analysis of Japanese Government", "Bond Zero Excess Returns"),
  "Principal Component Analysis, Factor Risk Premia, and Factor Hedging",
  "(February 2000 \u2013 October 2026)", c(team, "Nguyen Minh Ngoc \u2013 R15C42033"), "JGB_Report_Part2.docx")
