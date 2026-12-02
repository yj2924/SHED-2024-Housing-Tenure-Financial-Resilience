# ============================================================
# Housing Tenure and Financial Resilience: complete analysis
# STAT GR5291 Advanced Data Analysis, Group 4, Columbia University
# Data: 2024 Survey of Household Economics and Decisionmaking (SHED),
#       public-use file public2024.csv (12,295 rows, 751 fields,
#       MD5 d8788b7df7d47acf769f14993750915c)
#
# Usage:
#   Rscript SHED_Group4_Complete_Analysis.R /path/to/public2024.csv /path/to/results
# Requires R with the survey, dplyr, tidyr, ggplot2 and scales packages (splines is base R).
# Optional on macOS/Linux: set SHED_WORKERS to a small number of parallel workers.
# The full run includes 2,000 state bootstrap refits for M5, 2,000 adult-level and
# 2,000 state-level bootstrap refits for M0, 200 replicate-weight bootstrap refits
# in the EDA, 20 five-fold partitions and 51 leave-one-state-out refits. All output files contain aggregate results only.
#
# Contents
#   Part 0. Data preparation, covariates, survey design, shared functions
#   Part 1A. Exploratory data analysis from Data Source+EDA.Rmd (all tables and figures)
#   Part 1B. Descriptive statistics and figure inputs used in the report
#   Part 2. Q1 additional confounders, Q2 state dependence, Q3 age interaction
#   Part 3. Q2 supplement: adult-level versus cluster bootstrap for M0
#   Part 4. Q3 supplement: reliability of the age-by-tenure cells
#   Part 5. Sensitivity analyses of the reference model
#   Part 6. Figures
# ============================================================

# ============================================================
# PART 0. DATA PREPARATION AND SHARED FUNCTIONS
# ============================================================
if (!requireNamespace("survey", quietly = TRUE)) {
  stop("Please install the R package 'survey' before running this script.")
}
suppressPackageStartupMessages(library(survey))
library(splines)
options(width = 200, digits = 5)
args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_folder <- if (length(script_arg)) dirname(sub("^--file=", "", script_arg[1])) else getwd()
data_path <- if (length(args) >= 1L) args[1] else file.path(script_folder, "public2024.csv")
if (!file.exists(data_path)) stop("Cannot find public2024.csv. Pass its path as the first argument.")
output_dir <- if (length(args) >= 2L) args[2] else file.path(getwd(), "SHED_Q1_Q2_Q3_results")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
if (!dir.exists(output_dir)) stop("Cannot create the results directory.")
a <- read.csv(data_path, na.strings = "", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")

N <- nrow(a)
a$id <- seq_len(N)
a$domain <- a$GH1 != "Neither own nor pay rent"

a$ten2 <- factor(
  ifelse(
    a$domain,
    ifelse(a$GH1 == "Pay rent", "Renter", "Owner"),
    NA
  ),
  levels = c("Owner", "Renter")
)

a$renter <- as.integer(a$ten2 == "Renter")
a$y <- as.integer(a$pay_casheqv == "Yes")

income <- unique(a$I40)
income_start <- sub(" .*", "", income)
income_start[grepl("^Less", income)] <- "0"
income_lower <- as.numeric(gsub("[$,]", "", income_start))

a$inc15 <- factor(
  a$I40,
  levels = income[order(income_lower)]
)

a$age <- a$ppage
a$educ <- factor(a$educ_4cat)
a$emp <- factor(a$ppemploy)

age_ref <- a$age[a$domain]

age_basis <- ns(
  a$age,
  knots = quantile(age_ref, c(.25, .50, .75)),
  Boundary.knots = range(age_ref)
)

a[paste0("age_s", 1:4)] <- as.data.frame(age_basis)


# ============================================================
# 1. Additional covariates
# ============================================================

as_level <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x == ""] <- "Missing"
  factor(x)
}

a$adults <- factor(pmin(a$ppt18ov, 4))
a$kids <- factor(pmin(a$ppkid017, 3))

variable_map <- c(
  marital = "ppmarit5",
  race = "race_5cat",
  gender = "ppgender",
  division = "ppreg9",
  metro = "ppmsacat",
  state = "ppstaten",
  health = "pph10001",
  citizen = "ppp20197"
)

for (v in names(variable_map)) {
  a[[v]] <- as_level(a[[variable_map[v]]])
}

parent_ed <- as.character(a$CH2A)
parent_ed[
  parent_ed %in% "Refused" | grepl("^Don", parent_ed)
] <- "Don't know"

a$parent_ed <- as_level(parent_ed)

disability_items <- a[paste0("pph1200", 3:7)]

disability_yes <- rowSums(
  sapply(disability_items, function(x) trimws(x) %in% "Yes")
)

a$disab <- factor(
  ifelse(
    rowSums(is.na(disability_items)) == 5,
    "Missing",
    ifelse(disability_yes > 0, "Yes", "No")
  )
)

for (v in c(paste0("K21_", letters[1:6]), "I0_b")) {
  a[[paste0("w_", v)]] <- as_level(a[[v]])
}

a$savings_amount <- factor(a$ppfs0596)

d <- a[a$domain, ]

des_all <- svydesign(
  ids = ~1,
  weights = ~weight,
  data = a
)

des <- subset(des_all, domain)

state_all <- factor(a$ppstaten)
G <- nlevels(state_all)

stopifnot(!anyNA(state_all))

base_terms <- c(
  "ten2", "inc15", paste0("age_s", 1:4), "educ", "emp"
)

HH <- c("adults", "kids", "marital")
DEM <- c("race", "gender")
GEO <- c("division", "metro")
BACK <- c("parent_ed", "health", "disab", "citizen")

PRE <- c(HH, DEM, GEO, BACK)

WEALTH <- paste0(
  "w_",
  c("K21_a", "K21_b", "K21_c", "K21_e", "K21_f", "I0_b")
)

make_formula <- function(extra = character()) {
  reformulate(c(base_terms, extra), response = "y")
}

show_table <- function(title, x) {
  cat("\n\n========== ", title, " ==========\n", sep = "")
  print(x, row.names = FALSE)
}


# ============================================================
# 2. Sample details
# ============================================================

show_table(
  "Sample size",
  data.frame(
    full_sample = N,
    excluded = sum(!a$domain),
    analysis_sample = nrow(d),
    state_clusters = G
  )
)

cat("\nHousing tenure:\n")
print(table(d$ten2))

cat("\nOutcome by tenure:\n")
print(table(Tenure = d$ten2, Outcome = d$y))

cat("\nAge spline knots:\n")
print(quantile(age_ref, c(.25, .50, .75)))

cat("\nHousehold composition:\n")
print(table(Adults = d$adults, Children = d$kids))

cat("\nSurvey weights:\n")
print(summary(d$weight))

cat("\nAdditional covariate distributions:\n")

for (v in c(PRE, WEALTH, "w_K21_d")) {
  cat("\n", v, "\n")
  print(table(d[[v]], useNA = "ifany"))
}


# ============================================================
# 3. Shared model calculations
# ============================================================

tenure_matrix <- function(fit, z, tenure) {
  z$ten2 <- factor(
    rep(tenure, nrow(z)),
    levels = c("Owner", "Renter")
  )
  
  model.matrix(
    delete.response(terms(fit)),
    data = z,
    contrasts.arg = fit$contrasts,
    xlev = fit$xlevels
  )
}

joint_se <- function(x) {
  sqrt(N / (N - 1) * sum((x - mean(x))^2))
}

# Standardized probabilities over a target contained in the fit sample.
# I0/I1 include variation from both fitted coefficients and the empirical target.
# Entries outside the estimation domain have zero influence in the full sample.
joint_tenure_margins <- function(fit, target, matrix_fun = tenure_matrix) {
  z <- fit$survey.design$variables
  train_w <- z$weight / sum(z$weight)
  target_w <- target$weight / sum(target$weight)
  X <- model.matrix(fit)
  fitted_p <- as.numeric(fitted(fit))
  H <- crossprod(X, X * as.numeric(train_w * fitted_p * (1 - fitted_p)))
  prediction <- function(tenure) {
    Xt <- matrix_fun(fit, target, tenure)
    pt <- plogis(drop(Xt %*% coef(fit)))
    mu <- sum(target_w * pt)
    gradient <- colSums(Xt * as.numeric(target_w * pt * (1 - pt)))
    influence <- numeric(N)
    influence[z$id] <- train_w * (z$y - fitted_p) * drop(X %*% solve(H, gradient))
    influence[target$id] <- influence[target$id] + target_w * (pt - mu)
    list(mean = mu, influence = influence)
  }
  owner <- prediction("Owner")
  renter <- prediction("Renter")
  list(owner = owner$mean, renter = renter$mean, I0 = owner$influence, I1 = renter$influence)
}

state_joint_se <- function(influence) {
  state_total <- as.numeric(rowsum(influence, state_all, reorder = FALSE))
  sqrt(G / (G - 1) * sum((state_total - mean(state_total))^2))
}

fit_result <- function(label, extra = character(), design = des) {
  
  fit <- svyglm(
    make_formula(extra),
    design = design,
    family = quasibinomial(),
    na.action = na.fail
  )
  
  z <- fit$survey.design$variables
  margins <- joint_tenure_margins(fit, z)
  mu0 <- margins$owner
  mu1 <- margins$renter
  gap <- mu1 - mu0
  I0 <- margins$I0
  I1 <- margins$I1

  gap_influence <- I1 - I0
  gap_se <- joint_se(gap_influence)
  
  beta <- coef(fit)["ten2Renter"]
  beta_se <- sqrt(vcov(fit)["ten2Renter", "ten2Renter"])
  
  log_rr <- log(mu1 / mu0)
  log_rr_se <- joint_se(I1 / mu1 - I0 / mu0)
  
  # Question 1 reproduces the original linearization intervals.
  original <- data.frame(
    model = label,
    n = nrow(z),
    parameters = fit$rank,
    OR = unname(exp(beta)),
    OR_lower = unname(exp(beta - 1.96 * beta_se)),
    OR_upper = unname(exp(beta + 1.96 * beta_se)),
    owner_pct = 100 * mu0,
    renter_pct = 100 * mu1,
    gap_pp = 100 * gap,
    gap_lower_pp = 100 * (gap - 1.96 * gap_se),
    gap_upper_pp = 100 * (gap + 1.96 * gap_se)
  )
  
  # Question 2 aggregates influence contributions within states.
  cluster_se <- state_joint_se(gap_influence)

  critical <- qt(.975, df = G - 1)
  
  state <- data.frame(
    model = label,
    n = nrow(z),
    state_clusters = G,
    gap_pp = 100 * gap,
    state_se_pp = 100 * cluster_se,
    state_lower_pp = 100 * (gap - critical * cluster_se),
    state_upper_pp = 100 * (gap + critical * cluster_se),
    CI_excludes_zero = abs(gap) > critical * cluster_se
  )
  
  list(
    original = original,
    state = state,
    log_rr = log_rr,
    log_rr_se = log_rr_se,
    fit = fit
  )
}

run_models <- function(labels, blocks, design = des) {
  Map(
    function(label, block) fit_result(label, block, design),
    labels,
    blocks
  )
}

extract_table <- function(results, component) {
  do.call(rbind, lapply(results, function(x) x[[component]]))
}




# ============================================================
# PART 1A. EXPLORATORY DATA ANALYSIS (from "Data Source+EDA.Rmd", Yuxuan Ji)
# ============================================================
# The R Markdown chunks are kept in their original order and wording. Tables
# that were printed with kable() are written to results/eda_tables and figures
# to results/figures/eda. The chunks use their own copy of the data (named d,
# as in the Rmd), so nothing here changes the objects used by later parts.
local({
  suppressPackageStartupMessages({
    library(dplyr); library(tidyr); library(ggplot2); library(scales)
  })
  options(survey.lonely.psu = "adjust", dplyr.summarise.inform = FALSE)
  eda_table_dir <- file.path(output_dir, "eda_tables")
  eda_fig_dir <- file.path(output_dir, "figures", "eda")
  for (p in c(eda_table_dir, eda_fig_dir)) if (!dir.exists(p)) dir.create(p, recursive = TRUE)
  table_counter <- 0
  kable <- function(x, ..., caption = NULL) {
    table_counter <<- table_counter + 1
    name <- if (is.null(caption)) "table" else gsub("[^A-Za-z0-9]+", "_", substr(caption, 1, 60))
    name <- sprintf("%02d_%s", table_counter, tolower(gsub("^_|_$", "", name)))
    cat("\n==========", if (is.null(caption)) "" else caption, "==========\n")
    print(as.data.frame(x), row.names = FALSE)
    write.csv(as.data.frame(x), file.path(eda_table_dir, paste0(name, ".csv")), row.names = FALSE)
    invisible(x)
  }
  save_fig <- function(plot, label, height) {
    ggsave(file.path(eda_fig_dir, paste0(label, ".pdf")), plot, width = 7.5, height = height)
  }
  withAutoprint({

    # ---- chunk: load
    d <- read.csv(data_path, na.strings = "", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
    dim(d)

    # ---- chunk: recode
    inc_lower <- function(x) suppressWarnings(ifelse(grepl("^Less", x), 0, as.numeric(gsub("[$,]", "", sub(" .*", "", x)))))
    inc_levels <- unique(d$I40)[order(inc_lower(unique(d$I40)))]
    inc_levels
    d <- d %>% mutate(
      y = as.integer(pay_casheqv == "Yes"),
      tenure4 = factor(GH1, levels = c("Own your home with a mortgage or loan",
                                       "Own your home free and clear (without a mortgage or loan)",
                                       "Pay rent", "Neither own nor pay rent"),
                       labels = c("Owner, mortgage", "Owner, free and clear", "Renter", "Neither")),
      ten2 = factor(ifelse(tenure4 == "Neither", NA, ifelse(tenure4 == "Renter", "Renter", "Owner")),
                    levels = c("Owner", "Renter")),
      ten3 = factor(ifelse(tenure4 == "Neither", NA, as.character(tenure4)),
                    levels = c("Owner, mortgage", "Owner, free and clear", "Renter")),
      renter = as.integer(ten2 == "Renter"),
      inc15 = factor(I40, levels = inc_levels),
      inc_score = as.integer(inc15),
      inc4 = cut(inc_score, breaks = c(0, 5, 9, 12, 15),
                 labels = c("< $25k", "$25k-49k", "$50k-99k", "$100k+")),
      age = ppage,
      age_grp = cut(ppage, breaks = c(17, 29, 44, 59, 74, 120),
                    labels = c("18-29", "30-44", "45-59", "60-74", "75+")),
      educ = factor(educ_4cat,
                    levels = unique(educ_4cat)[order(match(substr(unique(educ_4cat), 1, 4), c("Less", "High", "Some", "Bach")))],
                    labels = c("< High school", "High school", "Some college", "Bachelor's+")),
      emp = factor(ppemploy, levels = c("Working full-time", "Working part-time", "Not working"),
                   labels = c("Full-time", "Part-time", "Not working"))
    )
    d %>% count(inc_score, I40, inc4) %>% select(-n)

    # ---- chunk: inc-check
    table(d$inc4, d$inc_4cat_50k)

    # ---- chunk: flow
    flow <- data.frame(
      Step = c("All SHED 2024 respondents", "Exclude: neither own nor pay rent",
               "Analytic sample (owners + renters)", "  of which owners with mortgage",
               "  of which owners free and clear", "  of which renters"),
      n = c(nrow(d), sum(d$tenure4 == "Neither"), sum(!is.na(d$ten2)),
            sum(d$ten3 == "Owner, mortgage", na.rm = TRUE),
            sum(d$ten3 == "Owner, free and clear", na.rm = TRUE), sum(d$ten3 == "Renter", na.rm = TRUE)))
    kable(flow, booktabs = TRUE, caption = "Construction of the analytic sample")

    # ---- chunk: missing-key
    key <- c("pay_casheqv", "GH1", "I40", "ppage", "educ_4cat", "ppemploy", "weight")
    sapply(d[key], function(x) sum(is.na(x) | x %in% c("Refused", "Don\u2019t know", "Don't know")))
    c(GH1_imputed = sum(d$GH1_iflag), I40_imputed = sum(d$I40_iflag),
      any_EF3_item_imputed = sum(rowSums(d[grep("^EF3_.*_iflag$", names(d))]) > 0))

    # ---- chunk: design
    des_all <- svydesign(ids = ~1, weights = ~weight, data = d)
    des <- subset(des_all, !is.na(ten2))

    # ---- chunk: neither
    nei <- svyby(~ y + age, ~ tenure4, des_all, svymean)
    kable(data.frame(Group = nei$tenure4, Weighted_share_of_adults = percent(as.numeric(prop.table(svytable(~tenure4, des_all))), 0.1),
                     Mean_age = sprintf("%.1f", nei$age), Pays_400_cash = percent(nei$y, 0.1)),
          booktabs = TRUE, col.names = c("Housing tenure", "Weighted % of adults", "Mean age", "Covers $400 with cash"),
          caption = "All four tenure groups, including the excluded group")

    # ---- chunk: unit
    c(rows = nrow(d), unique_ids = length(unique(d$shedid)))

    # ---- chunk: weights
    w <- weights(des)
    kish_deff <- 1 + var(w) * (length(w) - 1) / length(w) / mean(w)^2
    n_eff <- sum(w)^2 / sum(w^2)
    c(n = length(w), min_w = min(w), max_w = max(w), kish_design_effect = kish_deff, effective_n = n_eff)

    # ---- chunk: weight-plot (figure)
    fig <- {
    ggplot(d %>% filter(!is.na(ten2)), aes(weight, fill = ten2)) +
      geom_histogram(bins = 60, colour = "white", linewidth = 0.15, position = "identity", alpha = 0.75) +
      scale_fill_manual(values = c(Owner = "#2a78d6", Renter = "#eb6834")) +
      labs(x = "weight (scaled to mean 1)", y = "Respondents", fill = NULL) +
      theme_minimal(base_size = 10) + theme(legend.position = "top")
    }
    save_fig(fig, "weight-plot", 2.8)

    # ---- chunk: weight-by-tenure
    svyby(~weight, ~ten2, des, svymean)[, 1:2]
    aggregate(weight ~ ten2, d, mean)

    # ---- chunk: panel
    c(first_took_SHED_before_2024 = sum(substr(d$shedid, 1, 4) != "2024"),
      also_answered_2023 = sum(!is.na(d$panel_weight)))

    # ---- chunk: icc
    icc_anova <- function(y, g) {
      g <- factor(g); k <- nlevels(g); N <- length(y); n_i <- as.numeric(table(g))
      fit <- anova(lm(y ~ g))
      msb <- fit$`Mean Sq`[1]; msw <- fit$`Mean Sq`[2]
      n0 <- (N - sum(n_i^2) / N) / (k - 1)
      (msb - msw) / (msb + (n0 - 1) * msw)
    }
    da <- d %>% filter(!is.na(ten2))
    m_bar <- nrow(da) / length(unique(da$ppstaten))
    icc_tab <- data.frame(Variable = c("Outcome: covers $400 with cash", "Exposure: renter"),
                          ICC = c(icc_anova(da$y, da$ppstaten), icc_anova(da$renter, da$ppstaten))) %>%
      mutate(Deff_state = 1 + (m_bar - 1) * ICC)
    kable(icc_tab %>% mutate(ICC = sprintf("%.4f", ICC), Deff_state = sprintf("%.2f", Deff_state)),
          booktabs = TRUE, col.names = c("Variable", "ICC by state", "Implied design effect if clustered by state"),
          caption = paste0("Within-state correlation (51 states incl. DC; mean ", round(m_bar), " respondents per state)"))

    # ---- chunk: verify
    eqv <- with(d, (EF3_a == "Yes" | EF3_c == "Yes") & EF3_b == "No" & EF3_d == "No" &
                  EF3_e == "No" & EF3_f == "No" & EF3_g == "No" & EF3_h == "No")
    table(reconstructed = eqv, pay_casheqv = d$pay_casheqv)

    # ---- chunk: ef3-tenure
    ef3_lab <- c(EF3_c = "Cash / checking / savings", EF3_a = "Credit card, paid in full",
                 EF3_b = "Credit card, paid over time", EF3_e = "Borrow from friends or family",
                 EF3_d = "Bank loan or line of credit", EF3_f = "Payday loan / advance / overdraft",
                 EF3_g = "Sell something", EF3_h = "Could not pay right now")
    ef3_df <- bind_rows(lapply(names(ef3_lab), function(v) {
      dd <- d %>% filter(!is.na(ten3)) %>% mutate(z = as.integer(.data[[v]] == "Yes"))
      r <- svyby(~z, ~ten3, svydesign(ids = ~1, weights = ~weight, data = dd), svymean)
      data.frame(Method = ef3_lab[[v]], Tenure = r$ten3, Share = r$z, SE = r$se)
    }))
    ef3_df$Method <- factor(ef3_df$Method, levels = rev(ef3_lab))
    ef3_df$Tenure <- factor(ef3_df$Tenure, levels = levels(d$ten3))

    # ---- chunk: ef3-plot (figure)
    fig <- {
    ggplot(ef3_df, aes(x = Share, y = Method, colour = Tenure)) +
      geom_errorbarh(aes(xmin = Share - 1.96 * SE, xmax = Share + 1.96 * SE), height = 0.25,
                     position = position_dodge(width = 0.6)) +
      geom_point(size = 2, position = position_dodge(width = 0.6)) +
      scale_colour_manual(values = c("#2a78d6", "#1baf7a", "#eb6834")) +
      scale_x_continuous(labels = percent) +
      labs(x = "Weighted share", y = NULL, colour = NULL) +
      theme_minimal(base_size = 10) + theme(legend.position = "top")
    }
    save_fig(fig, "ef3-plot", 4.2)

    # ---- chunk: outcome-prev
    svymean(~y, des)
    c(events = sum(da$y), non_events = sum(1 - da$y))

    # ---- chunk: exposure
    ex <- svymean(~ten3, des)
    kable(data.frame(Tenure = levels(d$ten3), n = as.numeric(table(d$ten3)),
                     Weighted = percent(as.numeric(coef(ex)), 0.1), SE = sprintf("%.2f", 100 * as.numeric(SE(ex)))),
          booktabs = TRUE, col.names = c("Tenure", "n (raw)", "Weighted %", "SE (pp)"),
          caption = "Distribution of housing tenure in the analytic sample")

    # ---- chunk: unadj
    p2 <- svyby(~y, ~ten2, des, svyciprop, vartype = "ci", method = "logit")
    p3 <- svyby(~y, ~ten3, des, svyciprop, vartype = "ci", method = "logit")
    unadj <- rbind(data.frame(Group = p2$ten2, Est = p2$y, L = p2$ci_l, U = p2$ci_u),
                   data.frame(Group = p3$ten3, Est = p3$y, L = p3$ci_l, U = p3$ci_u)) %>%
      distinct(Group, .keep_all = TRUE)
    kable(unadj %>% mutate(across(c(Est, L, U), ~ percent(.x, 0.1))), booktabs = TRUE, row.names = FALSE,
          col.names = c("Group", "Weighted % covering $400 with cash", "95% CI lower", "95% CI upper"),
          caption = "Unadjusted share able to cover $400 with cash or equivalent (logit-transformed CIs)")

    # ---- chunk: unadj-contrast
    m2 <- svyby(~y, ~ten2, des, svymean, covmat = TRUE)
    rd <- svycontrast(m2, c(Owner = -1, Renter = 1))
    rr <- svycontrast(m2, quote(log(Renter / Owner)))
    or <- svycontrast(m2, quote(log((Renter / (1 - Renter)) / (Owner / (1 - Owner)))))
    ci <- function(est, se, f = identity) sprintf("%.3f [%.3f, %.3f]", f(est), f(est - 1.96 * se), f(est + 1.96 * se))
    kable(data.frame(Measure = c("Risk difference (Renter - Owner)", "Risk ratio (Renter / Owner)", "Odds ratio (Renter vs Owner)"),
                     Estimate_95CI = c(ci(coef(rd), SE(rd)), ci(coef(rr), SE(rr), exp), ci(coef(or), SE(or), exp))),
          booktabs = TRUE, col.names = c("Measure", "Estimate [95% CI]"),
          caption = "Unadjusted renter-owner contrast (design-based, linearization SEs)")
    svychisq(~ y + ten2, des, statistic = "F")
    svychisq(~ y + ten3, des, statistic = "F")

    # ---- chunk: unadj-plot (figure)
    fig <- {
    up <- unadj %>% filter(Group != "Owner") %>% mutate(Group = factor(Group, levels = rev(levels(d$ten3))))
    ggplot(up, aes(Est, Group)) +
      geom_errorbarh(aes(xmin = L, xmax = U), height = 0.2) +
      geom_point(size = 3, colour = "#2a78d6") +
      geom_text(aes(label = percent(Est, 0.1)), vjust = -1, size = 3.2) +
      scale_x_continuous(labels = percent, limits = c(0.3, 0.9)) +
      labs(x = "Weighted share", y = NULL) +
      theme_minimal(base_size = 10)
    }
    save_fig(fig, "unadj-plot", 2.8)

    # ---- chunk: table1
    cat_vars <- c(inc4 = "Income", age_grp = "Age", educ = "Education", emp = "Employment")
    t1 <- bind_rows(lapply(names(cat_vars), function(v) {
      tab <- prop.table(svytable(as.formula(paste0("~", v, "+ten3")), des), 2)
      data.frame(Covariate = cat_vars[[v]], Level = rownames(tab), unclass(tab), check.names = FALSE)
    }))
    ages <- svyby(~age, ~ten3, des, svymean)
    t1 <- rbind(t1, data.frame(Covariate = "Age", Level = "Mean age (years)",
                               `Owner, mortgage` = ages$age[1], `Owner, free and clear` = ages$age[2],
                               Renter = ages$age[3], check.names = FALSE))
    t1_fmt <- t1
    for (k in 3:5) t1_fmt[[k]] <- ifelse(t1$Level == "Mean age (years)", sprintf("%.1f", t1[[k]]), sprintf("%.1f%%", 100 * t1[[k]]))
    kable(t1_fmt, booktabs = TRUE, row.names = FALSE, longtable = TRUE,
          caption = "Weighted distribution of covariates within each tenure group (column %)")

    # ---- chunk: smd
    smd_one <- function(x, g, w) {
      m <- tapply(x * w, g, sum) / tapply(w, g, sum)
      v <- sapply(levels(g), function(l) { i <- g == l; sum(w[i] * (x[i] - m[l])^2) / sum(w[i]) })
      (m["Renter"] - m["Owner"]) / sqrt(mean(v))
    }
    smd <- bind_rows(lapply(names(cat_vars), function(v) bind_rows(lapply(levels(da[[v]]), function(l)
      data.frame(Covariate = cat_vars[[v]], Level = l, SMD = smd_one(as.numeric(da[[v]] == l), da$ten2, da$weight))))))
    smd <- rbind(smd, data.frame(Covariate = "Age", Level = "Age (continuous)", SMD = smd_one(da$age, da$ten2, da$weight)))

    # ---- chunk: smd-plot (figure)
    fig <- {
    ggplot(smd, aes(SMD, reorder(paste(Covariate, Level, sep = ": "), SMD))) +
      geom_vline(xintercept = c(-0.1, 0.1), linetype = 2, colour = "grey50") +
      geom_vline(xintercept = 0, colour = "grey30") +
      geom_point(size = 2.4, colour = ifelse(smd$SMD > 0, "#eb6834", "#2a78d6")) +
      labs(x = "SMD (renters - owners)", y = NULL) +
      theme_minimal(base_size = 10)
    }
    save_fig(fig, "smd-plot", 4.6)

    # ---- chunk: emp-logit-income (figure)
    fig <- {
    el_inc <- svyby(~y, ~inc15 + ten3, des, svymean) %>%
      mutate(logit = qlogis(pmin(pmax(y, 0.01), 0.99)), score = as.integer(inc15))
    ggplot(el_inc, aes(score, logit, colour = ten3)) +
      geom_line(linewidth = 0.8) + geom_point(size = 1.8) +
      scale_colour_manual(values = c("#2a78d6", "#1baf7a", "#eb6834")) +
      scale_x_continuous(breaks = 1:15, labels = function(b) ifelse(b %in% c(1, 5, 10, 15), sub(" to.*| or more", "", levels(d$inc15)[b]), "")) +
      labs(x = "Income bracket (I40), lowest to highest", y = "Empirical logit", colour = NULL) +
      theme_minimal(base_size = 10) + theme(legend.position = "top")
    }
    save_fig(fig, "emp-logit-income", 3.6)

    # ---- chunk: emp-logit-age (figure)
    fig <- {
    da$age5 <- cut(da$age, breaks = seq(15, 100, 5))
    des <- update(des, age5 = cut(age, breaks = seq(15, 100, 5)))
    el_age <- svyby(~y, ~age5 + ten3, des, svymean) %>%
      mutate(logit = qlogis(pmin(pmax(y, 0.01), 0.99)), mid = as.numeric(sub("\\((\\d+),.*", "\\1", age5)) + 2.5) %>%
      left_join(as.data.frame(table(age5 = da$age5, ten3 = da$ten3)), by = c("age5", "ten3")) %>% filter(Freq >= 30)
    ggplot(el_age, aes(mid, logit, colour = ten3)) +
      geom_line(linewidth = 0.8) + geom_point(size = 1.8) +
      scale_colour_manual(values = c("#2a78d6", "#1baf7a", "#eb6834")) +
      labs(x = "Age (midpoint of 5-year band; cells with n < 30 dropped)", y = "Empirical logit", colour = NULL) +
      theme_minimal(base_size = 10) + theme(legend.position = "top")
    }
    save_fig(fig, "emp-logit-age", 3.6)

    # ---- chunk: emp-logit-cat
    el_cat <- bind_rows(lapply(c("educ", "emp"), function(v) {
      r <- svyby(~y, as.formula(paste0("~", v, "+ten2")), des, svymean)
      data.frame(Covariate = cat_vars[[v]], Level = r[[v]], Tenure = r$ten2, Share = r$y)
    })) %>% pivot_wider(names_from = Tenure, values_from = Share) %>%
      mutate(Gap_pp = 100 * (Renter - Owner), Owner = percent(Owner, 0.1), Renter = percent(Renter, 0.1), Gap_pp = sprintf("%.1f", Gap_pp))
    kable(el_cat, booktabs = TRUE, caption = "Share covering $400 with cash, by education and employment within tenure")

    # ---- chunk: strat
    strat <- bind_rows(lapply(names(cat_vars), function(v) {
      bind_rows(lapply(levels(da[[v]]), function(l) {
        dsub <- subset(des, des$variables[[v]] == l)
        m <- svyby(~y, ~ten2, dsub, svymean, covmat = TRUE)
        if (nrow(m) < 2) return(NULL)
        c1 <- svycontrast(m, c(-1, 1))
        data.frame(Covariate = cat_vars[[v]], Level = l, RD = as.numeric(coef(c1)), SE = as.numeric(SE(c1)),
                   n_owner = sum(da[[v]] == l & da$ten2 == "Owner"), n_renter = sum(da[[v]] == l & da$ten2 == "Renter"))
      }))
    }))
    strat$Level <- factor(strat$Level, levels = rev(unique(strat$Level)))

    # ---- chunk: strat-plot (figure)
    fig <- {
    ggplot(strat, aes(RD, Level)) +
      geom_vline(xintercept = 0, colour = "grey30") +
      geom_vline(xintercept = coef(rd), linetype = 2, colour = "#eb6834") +
      geom_errorbarh(aes(xmin = RD - 1.96 * SE, xmax = RD + 1.96 * SE), height = 0.25) +
      geom_point(size = 2.2, colour = "#2a78d6") +
      facet_grid(Covariate ~ ., scales = "free_y", space = "free_y") +
      scale_x_continuous(labels = function(x) paste0(round(100 * x), " pp")) +
      labs(x = "Renter - owner difference (percentage points)", y = NULL) +
      theme_minimal(base_size = 10) + theme(strip.text.y = element_text(angle = 0))
    }
    save_fig(fig, "strat-plot", 5.2)

    # ---- chunk: strat-table
    kable(strat %>% arrange(Covariate, desc(Level)) %>%
            mutate(RD = sprintf("%.1f", 100 * RD), SE = sprintf("%.1f", 100 * SE)),
          booktabs = TRUE, row.names = FALSE, longtable = TRUE,
          col.names = c("Covariate", "Stratum", "Renter - owner (pp)", "SE (pp)", "n owners", "n renters"),
          caption = "Within-stratum renter - owner differences")

    # ---- chunk: positivity
    pos <- as.data.frame(table(inc4 = da$inc4, age_grp = da$age_grp, ten2 = da$ten2)) %>%
      pivot_wider(names_from = ten2, values_from = Freq) %>%
      mutate(cell = paste0(Owner, " / ", Renter)) %>% select(inc4, age_grp, cell) %>%
      pivot_wider(names_from = age_grp, values_from = cell)
    kable(pos, booktabs = TRUE, caption = "Raw counts (owners / renters) by income and age group")
    min_cell <- as.data.frame(table(da$inc4, da$age_grp, da$educ, da$ten2)) %>% filter(Freq < 10)
    nrow(min_cell)

    # ---- chunk: cramer
    cramer_v <- function(a, b) {
      t <- table(a, b); chi <- suppressWarnings(chisq.test(t, correct = FALSE)$statistic)
      as.numeric(sqrt(chi / (sum(t) * (min(dim(t)) - 1))))
    }
    cv_vars <- c(Tenure = "ten2", Income = "inc4", Age = "age_grp", Education = "educ", Employment = "emp")
    cvm <- outer(cv_vars, cv_vars, Vectorize(function(a, b) cramer_v(da[[a]], da[[b]])))
    dimnames(cvm) <- list(names(cv_vars), names(cv_vars))
    kable(round(cvm, 2), booktabs = TRUE, caption = "Cramer's V between exposure and covariates (unweighted)")

    # ---- chunk: emp-check
    table(profile_ppemploy = d$emp, SHED_worked_last_month = d$D1A)
    agree <- mean((d$emp != "Not working") == (d$D1A == "Yes"))
    c(agreement = agree)

    # ---- chunk: seq-models
    library(splines)
    forms <- list(
      "Unadjusted" = y ~ ten2,
      "+ income" = y ~ ten2 + inc15,
      "+ age" = y ~ ten2 + inc15 + ns(age, 4),
      "+ education" = y ~ ten2 + inc15 + ns(age, 4) + educ,
      "+ employment (full model)" = y ~ ten2 + inc15 + ns(age, 4) + educ + emp)
    seq_tab <- bind_rows(lapply(names(forms), function(k) {
      m <- svyglm(forms[[k]], design = des, family = quasibinomial())
      b <- coef(m)["ten2Renter"]; s <- SE(m)["ten2Renter"]
      data.frame(Model = k, OR = exp(b), L = exp(b - 1.96 * s), U = exp(b + 1.96 * s))
    }))
    kable(seq_tab %>% mutate(across(c(OR, L, U), ~ sprintf("%.2f", .x))), booktabs = TRUE, row.names = FALSE,
          col.names = c("Covariates added", "Renter vs owner OR", "95% CI lower", "95% CI upper"),
          caption = "Renter-owner odds ratio as confounders are added one at a time (survey-weighted logistic regression)")

    # ---- chunk: full-models
    m_full <- svyglm(y ~ ten2 + inc15 + ns(age, 4) + educ + emp, design = des, family = quasibinomial())
    m_ten3 <- svyglm(y ~ relevel(ten3, "Owner, mortgage") + inc15 + ns(age, 4) + educ + emp, design = des, family = quasibinomial())
    co3 <- summary(m_ten3)$coefficients[2:3, ]
    kable(data.frame(Contrast = c("Owner free and clear vs owner with mortgage", "Renter vs owner with mortgage"),
                     OR = sprintf("%.2f", exp(co3[, 1])),
                     CI = sprintf("[%.2f, %.2f]", exp(co3[, 1] - 1.96 * co3[, 2]), exp(co3[, 1] + 1.96 * co3[, 2])),
                     p = format.pval(co3[, 4], digits = 2, eps = 1e-10)),
          booktabs = TRUE, row.names = FALSE, col.names = c("Contrast", "Adjusted OR", "95% CI", "p"),
          caption = "Supplementary three-level tenure model (same covariates)")

    # ---- chunk: ame
    ame_fun <- function(w, data) {
      fit <- suppressWarnings(glm(y ~ ten2 + inc15 + ns(age, 4) + educ + emp, data = data, weights = w, family = quasibinomial()))
      d1 <- data; d1$ten2 <- factor("Renter", levels = levels(data$ten2))
      d0 <- data; d0$ten2 <- factor("Owner", levels = levels(data$ten2))
      sum(w * (predict(fit, d1, type = "response") - predict(fit, d0, type = "response"))) / sum(w)
    }
    set.seed(5291)
    rdes <- subset(as.svrepdesign(des_all, type = "bootstrap", replicates = 200), !is.na(ten2))
    ame <- withReplicates(rdes, ame_fun)
    ame_est <- as.numeric(coef(ame)); ame_se <- as.numeric(SE(ame))
    c(AME_pp = 100 * ame_est, SE_pp = 100 * ame_se, lower = 100 * (ame_est - 1.96 * ame_se), upper = 100 * (ame_est + 1.96 * ame_se))

    # ---- chunk: se-design
    m_naive <- glm(y ~ ten2 + inc15 + ns(age, 4) + educ + emp, data = da, family = binomial())
    des_state <- svydesign(ids = ~ppstaten, weights = ~weight, data = d)
    des_state <- subset(des_state, !is.na(ten2))
    m_state <- svyglm(y ~ ten2 + inc15 + ns(age, 4) + educ + emp, design = des_state, family = quasibinomial())
    m_region <- svyglm(y ~ ten2 + inc15 + ns(age, 4) + educ + emp + ppreg4 + ppmsacat, design = des, family = quasibinomial())
    rows <- list(
      "Naive: unweighted, independent" = c(coef(m_naive)["ten2Renter"], sqrt(vcov(m_naive)["ten2Renter", "ten2Renter"])),
      "Design-based (main specification)" = c(coef(m_full)["ten2Renter"], SE(m_full)["ten2Renter"]),
      "Design-based, SEs clustered by state" = c(coef(m_state)["ten2Renter"], SE(m_state)["ten2Renter"]),
      "Design-based, + region and metro" = c(coef(m_region)["ten2Renter"], SE(m_region)["ten2Renter"]))
    se_cmp <- data.frame(Specification = names(rows), b = sapply(rows, `[`, 1), se = sapply(rows, `[`, 2)) %>%
      mutate(OR = exp(b), L = exp(b - 1.96 * se), U = exp(b + 1.96 * se), SE_ratio = se / se[2])
    kable(se_cmp %>% transmute(Specification, OR = sprintf("%.2f", OR), CI = sprintf("[%.2f, %.2f]", L, U),
                               `SE of log OR` = sprintf("%.4f", se), `SE / main SE` = sprintf("%.2f", SE_ratio)),
          booktabs = TRUE, row.names = FALSE, caption = "Renter coefficient under different treatments of weights and dependence")

    # ---- chunk: interaction
    m_int <- svyglm(y ~ ten2 * inc4 + inc15 + ns(age, 4) + educ + emp, design = des, family = quasibinomial())
    regTermTest(m_int, ~ ten2:inc4, method = "Wald")

    # ---- chunk: int-or
    int_or <- bind_rows(lapply(levels(d$inc4), function(l) {
      cf <- c(ten2Renter = 1)
      if (l != levels(d$inc4)[1]) cf[paste0("ten2Renter:inc4", l)] <- 1
      sc <- svycontrast(m_int, cf)
      b <- as.numeric(coef(sc)); se <- as.numeric(SE(sc))
      data.frame(Income = l, OR = exp(b), L = exp(b - 1.96 * se), U = exp(b + 1.96 * se))
    }))
    kable(int_or %>% transmute(Income, `Adjusted renter vs owner OR [95% CI]` = sprintf("%.2f [%.2f, %.2f]", OR, L, U)),
          booktabs = TRUE, row.names = FALSE, caption = "Adjusted renter-owner odds ratio within each income group")

    # ---- chunk: alt-outcomes
    d <- d %>% mutate(alt_cash_any = as.integer(EF3_a == "Yes" | EF3_c == "Yes"),
                      alt_cannot = as.integer(EF3_h == "Yes"),
                      alt_ef7_500 = as.integer(EF7 %in% c("$500 to $999", "$1,000 to $1,999", "$2,000 or more")),
                      alt_rainy = as.integer(EF1 == "Yes"))
    des_alt <- subset(svydesign(ids = ~1, weights = ~weight, data = d), !is.na(ten2))
    alt_lab <- c(y = "Main: only cash or equivalent (pay_casheqv)",
                 alt_cash_any = "Would use cash or equivalent at least in part",
                 alt_cannot = "Could not pay $400 right now",
                 alt_ef7_500 = "Could cover at least $500 from savings (EF7)",
                 alt_rainy = "Has 3-month emergency fund (EF1)")
    alt <- bind_rows(lapply(names(alt_lab), function(v) {
      r <- svyby(as.formula(paste0("~", v)), ~ten2, des_alt, svymean)
      m <- svyglm(as.formula(paste0(v, " ~ ten2 + inc15 + ns(age, 4) + educ + emp")), design = des_alt, family = quasibinomial())
      data.frame(Outcome = alt_lab[[v]], Owner = r[[v]][1], Renter = r[[v]][2],
                 aOR = exp(coef(m)["ten2Renter"]), L = exp(coef(m)["ten2Renter"] - 1.96 * SE(m)["ten2Renter"]),
                 U = exp(coef(m)["ten2Renter"] + 1.96 * SE(m)["ten2Renter"]))
    }))
    kable(alt %>% transmute(Outcome, Owner = percent(Owner, 0.1), Renter = percent(Renter, 0.1),
                            `Adjusted OR [95% CI]` = sprintf("%.2f [%.2f, %.2f]", aOR, L, U)),
          booktabs = TRUE, row.names = FALSE, caption = "Tenure gap under alternative resilience outcomes (same covariates)")

  })
})


# ============================================================
# PART 1B. DESCRIPTIVE STATISTICS AND FIGURE INPUTS USED IN THE REPORT
# ============================================================
# Variables used only for description. The model variables are defined in Part 0.
a$tenure4 <- factor(a$GH1,
  levels = c("Own your home with a mortgage or loan",
             "Own your home free and clear (without a mortgage or loan)",
             "Pay rent", "Neither own nor pay rent"),
  labels = c("Owner, mortgage", "Owner, outright", "Renter", "Neither"))
stopifnot(!anyNA(a$tenure4))
a$ten3 <- factor(ifelse(a$domain, as.character(a$tenure4), NA),
                 levels = c("Owner, mortgage", "Owner, outright", "Renter"))
a$inc4 <- cut(as.integer(a$inc15), breaks = c(0, 5, 9, 12, 15),
              labels = c("<$25k", "$25k-49k", "$50k-99k", "$100k+"))
a$age_grp <- cut(a$age, breaks = c(-Inf, 29, 44, 59, 74, Inf),
                 labels = c("18-29", "30-44", "45-59", "60-74", "75+"))
eda <- a[a$domain, ]
eda_des_all <- svydesign(ids = ~1, weights = ~weight, data = a)
eda_des <- subset(eda_des_all, domain)

local({
  # 1.1 All four tenure groups, including the excluded group
  groups <- do.call(rbind, lapply(levels(a$tenure4), function(g) {
    z <- a[a$tenure4 == g, ]
    data.frame(tenure = g, n = nrow(z),
               weighted_share_pct = 100 * sum(z$weight) / sum(a$weight),
               mean_age = weighted.mean(z$age, z$weight),
               positive_pct = 100 * weighted.mean(z$y, z$weight))
  }))
  write.csv(groups, file.path(output_dir, "eda_tenure_groups.csv"), row.names = FALSE)

  # 1.2 Outcome reconstruction from the eight EF3 items
  methods <- paste0("EF3_", letters[1:8])
  rebuilt <- (a$EF3_a == "Yes" | a$EF3_c == "Yes") &
    rowSums(a[setdiff(methods, c("EF3_a", "EF3_c"))] == "Yes") == 0
  stopifnot(all(rebuilt == (a$pay_casheqv == "Yes")))

  # 1.3 Unadjusted shares with logit-transformed intervals and design-based tests
  two <- svyby(~y, ~ten2, eda_des, svyciprop, vartype = "ci", method = "logit")
  three <- svyby(~y, ~ten3, eda_des, svyciprop, vartype = "ci", method = "logit")
  unadjusted <- rbind(
    data.frame(group = as.character(two$ten2), pct = 100 * two$y, lo = 100 * two$ci_l, hi = 100 * two$ci_u),
    data.frame(group = as.character(three$ten3), pct = 100 * three$y, lo = 100 * three$ci_l, hi = 100 * three$ci_u))
  write.csv(unadjusted, file.path(output_dir, "eda_unadjusted_shares.csv"), row.names = FALSE)
  means <- svyby(~y, ~ten2, eda_des, svymean, covmat = TRUE)
  rd <- svycontrast(means, c(Owner = -1, Renter = 1))
  rr <- svycontrast(means, quote(log(Renter / Owner)))
  or <- svycontrast(means, quote(log((Renter / (1 - Renter)) / (Owner / (1 - Owner)))))
  ci <- function(x, f = identity) f(c(coef(x), coef(x) - 1.96 * SE(x), coef(x) + 1.96 * SE(x)))
  contrasts <- data.frame(measure = c("Risk difference (pp)", "Risk ratio", "Odds ratio"),
                          rbind(100 * ci(rd), ci(rr, exp), ci(or, exp)))
  names(contrasts)[2:4] <- c("estimate", "lower", "upper")
  write.csv(contrasts, file.path(output_dir, "eda_unadjusted_contrasts.csv"), row.names = FALSE)
  rs2 <- svychisq(~y + ten2, eda_des, statistic = "F")
  rs3 <- svychisq(~y + ten3, eda_des, statistic = "F")
  rao_scott <- data.frame(comparison = c("Owner vs renter", "Mortgage vs outright vs renter"),
                          F = c(rs2$statistic, rs3$statistic),
                          ndf = c(rs2$parameter[1], rs3$parameter[1]),
                          ddf = c(rs2$parameter[2], rs3$parameter[2]),
                          p_value = c(rs2$p.value, rs3$p.value))
  write.csv(rao_scott, file.path(output_dir, "eda_rao_scott.csv"), row.names = FALSE)

  # 1.4 Weights and dependence
  w <- eda$weight
  icc_anova <- function(y, g) {
    g <- factor(g); k <- nlevels(g); n_all <- length(y); n_i <- as.numeric(table(g))
    tab <- anova(lm(y ~ g))
    msb <- tab$`Mean Sq`[1]; msw <- tab$`Mean Sq`[2]
    n0 <- (n_all - sum(n_i^2) / n_all) / (k - 1)
    (msb - msw) / (msb + (n0 - 1) * msw)
  }
  design_summary <- data.frame(
    n = length(w), min_weight = min(w), max_weight = max(w),
    kish_design_effect = 1 + var(w) * (length(w) - 1) / length(w) / mean(w)^2,
    effective_n = sum(w)^2 / sum(w^2),
    states = length(unique(eda$ppstaten)),
    mean_adults_per_state = nrow(eda) / length(unique(eda$ppstaten)),
    icc_outcome = icc_anova(eda$y, eda$ppstaten),
    icc_renter = icc_anova(eda$renter, eda$ppstaten),
    unique_ids = length(unique(a$shedid)), records = nrow(a))
  write.csv(design_summary, file.path(output_dir, "eda_design.csv"), row.names = FALSE)

  # 1.5 Covariate imbalance: standardized mean differences, renters minus owners
  smd_one <- function(x, g, w) {
    m <- tapply(x * w, g, sum) / tapply(w, g, sum)
    v <- sapply(levels(g), function(l) { i <- g == l; sum(w[i] * (x[i] - m[l])^2) / sum(w[i]) })
    unname((m["Renter"] - m["Owner"]) / sqrt(mean(v)))
  }
  cat_vars <- c(inc4 = "Income", age_grp = "Age", educ = "Education", emp = "Employment")
  smd <- do.call(rbind, lapply(names(cat_vars), function(v) {
    do.call(rbind, lapply(levels(eda[[v]]), function(l) {
      data.frame(covariate = cat_vars[[v]], level = l,
                 smd = smd_one(as.numeric(eda[[v]] == l), eda$ten2, eda$weight))
    }))
  }))
  smd <- rbind(smd, data.frame(covariate = "Age", level = "continuous (years)",
                               smd = smd_one(eda$age, eda$ten2, eda$weight)))
  write.csv(smd, file.path(output_dir, "eda_smd.csv"), row.names = FALSE)

  # 1.6 Renter-minus-owner difference within strata of each covariate
  strat <- do.call(rbind, lapply(names(cat_vars), function(v) {
    do.call(rbind, lapply(levels(eda[[v]]), function(l) {
      sub <- subset(eda_des, eda_des$variables[[v]] == l)
      m <- svyby(~y, ~ten2, sub, svymean, covmat = TRUE)
      c1 <- svycontrast(m, c(Owner = -1, Renter = 1))
      est <- unname(coef(c1)); se <- unname(SE(c1))
      data.frame(covariate = cat_vars[[v]], level = l, gap_pp = 100 * est,
                 lower = 100 * (est - 1.96 * se), upper = 100 * (est + 1.96 * se))
    }))
  }))
  write.csv(strat, file.path(output_dir, "eda_stratified_gaps.csv"), row.names = FALSE)

  # 1.7 Overlap and association among covariates
  cell <- table(eda$inc4, eda$age_grp, eda$ten2)
  cramer_v <- function(x, y) {
    tab <- table(x, y)
    chi <- suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)
    unname(sqrt(chi / (sum(tab) * (min(dim(tab)) - 1))))
  }
  cv_vars <- c(Tenure = "ten2", Income = "inc4", Age = "age_grp", Education = "educ", Employment = "emp")
  cv <- outer(cv_vars, cv_vars, Vectorize(function(x, y) cramer_v(eda[[x]], eda[[y]])))
  dimnames(cv) <- list(names(cv_vars), names(cv_vars))
  write.csv(data.frame(smallest_income_age_tenure_cell = min(cell)),
            file.path(output_dir, "eda_overlap.csv"), row.names = FALSE)
  write.csv(round(cv, 3), file.path(output_dir, "eda_cramer_v.csv"))

  # 1.8 Weighted empirical logits for the figures
  emp_logit <- function(group) {
    out <- aggregate(cbind(yw = eda$y * eda$weight, w = eda$weight) ~ eda$ten3 + group, FUN = sum)
    names(out)[1:2] <- c("tenure", "group")
    out$n <- as.vector(table(eda$ten3, group)[cbind(match(out$tenure, levels(eda$ten3)),
                                                   match(out$group, levels(group)))])
    out$share <- out$yw / out$w
    out$logit <- qlogis(pmin(pmax(out$share, 0.01), 0.99))
    out
  }
  inc_logit <- emp_logit(eda$inc15)
  inc_logit$score <- match(inc_logit$group, levels(eda$inc15))
  age5 <- cut(eda$age, breaks = seq(15, 100, 5))
  age_logit <- emp_logit(age5)
  age_logit$mid <- as.numeric(sub("\\((\\d+),.*", "\\1", age_logit$group)) + 2.5
  write.csv(inc_logit, file.path(output_dir, "eda_empirical_logit_income.csv"), row.names = FALSE)
  write.csv(age_logit[age_logit$n >= 30, ], file.path(output_dir, "eda_empirical_logit_age.csv"), row.names = FALSE)

  # 1.9 Income composition within tenure for Figure 1
  inc_share <- prop.table(xtabs(weight ~ ten2 + inc4, data = eda), 1)
  write.csv(as.data.frame(inc_share, responseName = "share"),
            file.path(output_dir, "eda_income_by_tenure.csv"), row.names = FALSE)

  show_table("EDA: tenure groups", groups)
  show_table("EDA: unadjusted shares", unadjusted)
  show_table("EDA: unadjusted contrasts", contrasts)
  show_table("EDA: Rao-Scott tests", rao_scott)
  show_table("EDA: weights and dependence", design_summary)
  show_table("EDA: stratified gaps", strat)
  cat("\nEDA: Cramer's V\n"); print(round(cv, 2))
})
# ============================================================
# PART 2. QUESTION 1 (additional confounders), QUESTION 2 (state dependence),
# QUESTION 3 (age interaction) and the report supplement
# ============================================================

# ------------------------------------------------------------
# 4. Sequential models
# ------------------------------------------------------------

sequential_labels <- c(
  "M0 reference: income, age, education, employment",
  "M1 + household size and composition",
  "M2 + race/ethnicity, gender",
  "M3 + census division, metro",
  "M4 + parent education, health, disability, citizenship",
  "M5 + wealth proxies",
  "M6 + savings account"
)

sequential_blocks <- list(
  character(),
  HH,
  c(HH, DEM),
  c(HH, DEM, GEO),
  PRE,
  c(PRE, WEALTH),
  c(PRE, WEALTH, "w_K21_d")
)

sequential_results <- run_models(
  sequential_labels,
  sequential_blocks
)

sequential <- extract_table(sequential_results, "original")

show_table("Q1: Sequential models", sequential)

gap_changes <- data.frame(
  comparison = c(
    "M0 to M1: increase in absolute gap",
    "M4 to M5: decrease in absolute gap",
    "M0 to M5: decrease in absolute gap",
    "M0 to M5: percentage reduction"
  ),
  value = c(
    abs(sequential$gap_pp[2]) - abs(sequential$gap_pp[1]),
    abs(sequential$gap_pp[5]) - abs(sequential$gap_pp[6]),
    abs(sequential$gap_pp[1]) - abs(sequential$gap_pp[6]),
    100 * (
      1 - abs(sequential$gap_pp[6]) / abs(sequential$gap_pp[1])
    )
  ),
  unit = c(
    "percentage points",
    "percentage points",
    "percentage points",
    "percent"
  )
)

show_table("Q1: Changes in the gap", gap_changes)


# ------------------------------------------------------------
# 5. One covariate block at a time
# ------------------------------------------------------------

single_results <- run_models(
  c(
    "Reference + household size and composition",
    "Reference + race/ethnicity, gender",
    "Reference + census division, metro",
    "Reference + parent education, health, disability, citizenship",
    "Reference + wealth proxies",
    "Reference + state fixed effects"
  ),
  list(HH, DEM, GEO, BACK, WEALTH, "state")
)

single_block <- extract_table(single_results, "original")

show_table("Q1: One block at a time", single_block)


# ------------------------------------------------------------
# 6. Savings subsample
# ------------------------------------------------------------

des_savings <- subset(des, !is.na(savings_amount))

savings_results <- run_models(
  c(
    "S0 reference specification",
    "S1 + PRE and wealth proxies",
    "S2 + savings and investments amount"
  ),
  list(
    character(),
    c(PRE, WEALTH),
    c(PRE, WEALTH, "savings_amount")
  ),
  design = des_savings
)

savings_subsample <- extract_table(savings_results, "original")

show_table("Q1: Savings subsample", savings_subsample)

in_savings <- !is.na(d$savings_amount)

savings_profile <- do.call(
  rbind,
  lapply(c(TRUE, FALSE), function(k) {
    z <- d[in_savings == k, ]
    
    data.frame(
      group = if (k) "Savings subsample" else "Rest of domain",
      n = nrow(z),
      mean_age = weighted.mean(z$age, z$weight),
      renter_share = weighted.mean(z$renter, z$weight)
    )
  })
)

show_table("Q1: Savings sample profile", savings_profile)

cat("\nSavings amount categories:\n")
print(table(d$savings_amount, useNA = "ifany"))


# ------------------------------------------------------------
# 7. AIPW: reproduce the supplied calculation
# ------------------------------------------------------------

aipw_result <- function(label, extra = character()) {
  
  fit_y <- svyglm(
    make_formula(extra),
    design = des,
    family = quasibinomial()
  )
  
  m0 <- plogis(
    drop(tenure_matrix(fit_y, d, "Owner") %*% coef(fit_y))
  )
  
  m1 <- plogis(
    drop(tenure_matrix(fit_y, d, "Renter") %*% coef(fit_y))
  )
  
  fit_ps <- svyglm(
    reformulate(
      setdiff(c(base_terms, extra), "ten2"),
      response = "renter"
    ),
    design = des,
    family = quasibinomial()
  )
  
  e <- as.numeric(fitted(fit_ps))
  w <- d$weight / sum(d$weight)
  
  phi1 <- m1 + d$renter * (d$y - m1) / e
  phi0 <- m0 + (1 - d$renter) * (d$y - m0) / (1 - e)
  
  gap <- sum(w * (phi1 - phi0))
  
  se <- sqrt(
    nrow(d) / (nrow(d) - 1) *
      sum((w * (phi1 - phi0 - gap))^2)
  )
  
  data.frame(
    model = label,
    owner_pct = 100 * sum(w * phi0),
    renter_pct = 100 * sum(w * phi1),
    gap_pp = 100 * gap,
    gap_lower_pp = 100 * (gap - 1.96 * se),
    gap_upper_pp = 100 * (gap + 1.96 * se),
    propensity_min = min(e),
    propensity_max = max(e)
  )
}

aipw <- do.call(
  rbind,
  Map(
    aipw_result,
    c(
      "Reference covariates",
      "PRE covariates",
      "PRE + wealth proxies"
    ),
    list(character(), PRE, c(PRE, WEALTH))
  )
)

show_table("Q1: AIPW using original SE calculation", aipw)


# ------------------------------------------------------------
# 8. E-values
# ------------------------------------------------------------

e_value <- function(rr) {
  rr <- ifelse(rr < 1, 1 / rr, rr)
  rr + sqrt(rr * (rr - 1))
}

evalues <- do.call(
  rbind,
  lapply(c(1, 5, 6), function(i) {
    x <- sequential_results[[i]]
    
    rr <- exp(x$log_rr)
    bound <- exp(x$log_rr + 1.96 * x$log_rr_se)
    
    data.frame(
      model = sequential$model[i],
      RR = rr,
      RR_ci_bound = bound,
      E_value_point = e_value(rr),
      E_value_ci = ifelse(bound < 1, e_value(bound), 1)
    )
  })
)

show_table("Q1: E-values using original intervals", evalues)


# ------------------------------------------------------------
# 9. Benchmark sensitivity: supplied formulas
# ------------------------------------------------------------

partial_r2 <- function(response, full_terms, reduced_terms) {
  
  full_r2 <- summary(
    lm(
      reformulate(full_terms, response),
      data = d,
      weights = weight
    )
  )$r.squared
  
  reduced_r2 <- summary(
    lm(
      reformulate(reduced_terms, response),
      data = d,
      weights = weight
    )
  )$r.squared
  
  (full_r2 - reduced_r2) / (1 - reduced_r2)
}

benchmark_bounds <- function(label, benchmark) {
  
  model_terms <- c(base_terms, PRE, WEALTH)
  
  fit <- lm(
    reformulate(model_terms, "y"),
    data = d,
    weights = weight
  )
  
  estimate <- unname(coef(fit)["ten2Renter"])
  se <- summary(fit)$coefficients["ten2Renter", 2]
  dof <- fit$df.residual
  
  f2 <- (estimate / se)^2 / dof
  rv <- .5 * (sqrt(f2^2 + 4 * f2) - f2)
  
  r2d <- partial_r2(
    "renter",
    setdiff(model_terms, "ten2"),
    setdiff(model_terms, c("ten2", benchmark))
  )
  
  r2y <- partial_r2(
    "y",
    model_terms,
    setdiff(model_terms, benchmark)
  )
  
  do.call(
    rbind,
    lapply(1:3, function(k) {
      
      r2dz <- k * r2d / (1 - r2d)
      
      r2zx <- k * r2d^2 /
        ((1 - k * r2d) * (1 - r2d))
      
      r2yz <- min(
        1,
        ((sqrt(k) + sqrt(r2zx)) / sqrt(1 - r2zx))^2 *
          r2y / (1 - r2y)
      )
      
      bias <- sqrt(r2yz * r2dz / (1 - r2dz)) *
        se * sqrt(dof)
      
      adjusted <- if (estimate < 0) {
        estimate + bias
      } else {
        estimate - bias
      }
      
      adjusted_se <- sqrt((1 - r2yz) / (1 - r2dz)) *
        se * sqrt(dof / (dof - 1))
      
      data.frame(
        benchmark = label,
        k = k,
        lpm_estimate_pp = 100 * estimate,
        robustness_value = rv,
        benchmark_r2_with_tenure = r2d,
        benchmark_r2_with_outcome = r2y,
        adjusted_pp = 100 * adjusted,
        adjusted_lower_pp = 100 * (adjusted - 1.96 * adjusted_se),
        adjusted_upper_pp = 100 * (adjusted + 1.96 * adjusted_se)
      )
    })
  )
}

bounds <- rbind(
  benchmark_bounds("Wealth-proxy block", WEALTH),
  benchmark_bounds("Income (15 brackets)", "inc15")
)

show_table("Q1: Benchmark sensitivity using original formulas", bounds)


# ============================================================
# QUESTION 2
# State-clustered inference and state-level bootstrap
# ============================================================

# ------------------------------------------------------------
# 10. State-clustered intervals for M0-M6
# ------------------------------------------------------------

state_results <- extract_table(sequential_results, "state")

show_table("Q2: State-clustered intervals for M0-M6", state_results)

comparison <- data.frame(
  model = sequential$model,
  gap_pp = sequential$gap_pp,
  original_lower_pp = sequential$gap_lower_pp,
  original_upper_pp = sequential$gap_upper_pp,
  state_lower_pp = state_results$state_lower_pp,
  state_upper_pp = state_results$state_upper_pp
)

show_table("Q2: Original versus state-clustered intervals", comparison)


# ------------------------------------------------------------
# 11. State-level bootstrap for M5
# ------------------------------------------------------------

fit_m5 <- sequential_results[[6]]$fit
z <- fit_m5$survey.design$variables

X <- model.matrix(fit_m5)
X0 <- tenure_matrix(fit_m5, z, "Owner")
X1 <- tenure_matrix(fit_m5, z, "Renter")

y_boot <- z$y
original_weights <- z$weight

state_id <- match(
  as.character(z$ppstaten),
  levels(state_all)
)

one_state_bootstrap <- function(sampled_states) {
  
  # Sample states. All respondents in a state move together.
  counts <- tabulate(sampled_states, nbins = G)
  
  bootstrap_weights <- original_weights * counts[state_id]
  keep <- bootstrap_weights > 0
  
  X_sample <- X[keep, , drop = FALSE]
  y_sample <- y_boot[keep]
  
  w_sample <- bootstrap_weights[keep]
  w_sample <- w_sample / mean(w_sample)
  
  # Remove columns redundant within this state resample.
  weighted_X <- X_sample * sqrt(w_sample / sum(w_sample))
  qr_sample <- qr(weighted_X, tol = 1e-9)
  
  columns <- sort(
    qr_sample$pivot[seq_len(qr_sample$rank)]
  )
  
  X_fit <- X_sample[, columns, drop = FALSE]
  
  fit <- glm.fit(
    x = X_fit,
    y = y_sample,
    weights = w_sample,
    family = quasibinomial(),
    control = glm.control(epsilon = 1e-10, maxit = 100)
  )
  
  if (!fit$converged) {
    fit <- glm.fit(
      x = X_fit,
      y = y_sample,
      weights = w_sample,
      family = quasibinomial(),
      control = glm.control(epsilon = 1e-10, maxit = 300)
    )
  }
  
  if (!fit$converged || any(!is.finite(fit$coefficients))) {
    stop("Invalid bootstrap fit.")
  }
  
  p0 <- plogis(
    drop(X0[keep, columns, drop = FALSE] %*% fit$coefficients)
  )
  
  p1 <- plogis(
    drop(X1[keep, columns, drop = FALSE] %*% fit$coefficients)
  )
  
  100 * weighted.mean(p1 - p0, w_sample)
}

set.seed(123)

B <- 2000
# Generate the original seed-123 draws in serial order for reproducible
# results at any worker count. glm.fit and the rank check have no random draws.
state_draws <- replicate(B, sample.int(G, G, replace = TRUE), simplify = FALSE)
workers <- as.integer(Sys.getenv("SHED_WORKERS", "1"))
if (is.na(workers) || workers < 1L) stop("SHED_WORKERS must be a positive integer.")
if (.Platform$OS.type == "windows") workers <- 1L
safe_refit <- function(draw) {
  tryCatch(one_state_bootstrap(draw), error = function(e) NA_real_)
}
cat("\nRunning 2,000 state-level bootstrap replicates.\n")
bootstrap_gaps <- rep(NA_real_, B)
for (first in seq.int(1L, B, by = 100L)) {
  batch <- first:min(first + 99L, B)
  estimates <- if (workers == 1L) lapply(state_draws[batch], safe_refit) else
    parallel::mclapply(state_draws[batch], safe_refit, mc.cores = workers, mc.set.seed = FALSE)
  bootstrap_gaps[batch] <- unlist(estimates, use.names = FALSE)
  cat("Completed:", max(batch), "/", B, "\n")
  flush.console()
}


valid <- is.finite(bootstrap_gaps)

show_table(
  "Q2: Bootstrap status",
  data.frame(
    requested = B,
    successful = sum(valid),
    failed = sum(!valid)
  )
)

if (any(!valid)) {
  print(which(!valid))
  stop("Resolve failed replicates before interpreting the bootstrap interval.")
}

bootstrap_ci <- quantile(
  bootstrap_gaps,
  c(.025, .975),
  names = FALSE
)

bootstrap_summary <- data.frame(
  model = "M5 + wealth proxies",
  gap_pp = sequential$gap_pp[6],
  replicates = B,
  bootstrap_se_pp = sd(bootstrap_gaps),
  percentile_lower_pp = bootstrap_ci[1],
  percentile_upper_pp = bootstrap_ci[2],
  CI_excludes_zero = bootstrap_ci[1] > 0 | bootstrap_ci[2] < 0
)

show_table("Q2: M5 state-level bootstrap", bootstrap_summary)


# ------------------------------------------------------------
# 12. Final state-based comparison for M5
# ------------------------------------------------------------

m5_final <- data.frame(
  method = c(
    "State-clustered joint linearization",
    "State-level bootstrap percentile"
  ),
  gap_pp = rep(sequential$gap_pp[6], 2),
  se_pp = c(
    state_results$state_se_pp[6],
    sd(bootstrap_gaps)
  ),
  lower_pp = c(
    state_results$state_lower_pp[6],
    bootstrap_ci[1]
  ),
  upper_pp = c(
    state_results$state_upper_pp[6],
    bootstrap_ci[2]
  )
)

show_table("Q2: Final M5 state-based results", m5_final)


# Retain the Q1 and Q2 results used by the group report in machine-readable form.
q12_tables <- list(q1_sequential = sequential, q1_gap_changes = gap_changes,
                   q1_single_block = single_block, q1_savings = savings_subsample,
                   q1_savings_profile = savings_profile, q1_aipw = aipw,
                   q1_evalues = evalues, q1_bounds = bounds, q2_state = state_results,
                   q2_interval_comparison = comparison, q2_bootstrap = bootstrap_summary,
                   q2_m5_final = m5_final)
for (name in names(q12_tables)) {
  write.csv(q12_tables[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
}


# ============================================================
# QUESTION 3. Does the renter-owner association vary with age?
# ============================================================
# Fit age as a continuous spline; use these age bands only for presentation
# and for defining the target distributions of the standardized estimates.
d$age_group <- cut(d$age, breaks = c(-Inf, 29, 44, 59, 74, Inf),
                   labels = c("18-29", "30-44", "45-59", "60-74", "75+"))
q3_age_terms <- paste0("ten2:age_s", 1:4)
q3_age_formula <- make_formula(q3_age_terms)
q3_write <- function(table, name) {
  write.csv(table, file.path(output_dir, name), row.names = FALSE)
}

local({
  bands <- split(d, d$age_group)
  targets <- c(list("All ages" = d), bands)
  counts <- do.call(rbind, lapply(names(bands), function(age) {
    do.call(rbind, lapply(split(bands[[age]], bands[[age]]$ten2), function(z) {
      data.frame(age_group = age, tenure = as.character(z$ten2[1]), n = nrow(z),
                 positive = sum(z$y), negative = sum(1-z$y),
                 weighted_positive_pct = 100 * weighted.mean(z$y, z$weight),
                 kish_weight_only_n = sum(z$weight)^2 / sum(z$weight^2))
    }))
  }))
  q3_write(counts, "age_tenure_counts.csv")

  fit_model <- function(design, formula) {
    fit <- svyglm(formula, design = design, family = quasibinomial(), na.action = na.fail)
    stopifnot(isTRUE(fit$converged), fit$rank == length(coef(fit)), all(is.finite(coef(fit))))
    fit
  }
  # M0 was fitted in Question 1. Reuse it without another fit.
  models <- list(reference = sequential_results[[1]]$fit,
                 age_interaction = fit_model(des, q3_age_formula))
  test_interaction <- function(fit, label, denominator_df = NULL) {
    test <- regTermTest(fit, reformulate(q3_age_terms),
                        df = denominator_df, method = "Wald")
    data.frame(fit_sample = label, n_fit = nrow(model.matrix(fit)),
               F = unname(test$Ftest), numerator_df = test$df,
               denominator_df = test$ddf, p_value = test$p)
  }

  # Reuse Q1's two marginal probabilities and their full-file influences.
  # The two gradients for the log marginal OR follow from logit(renter) -
  # logit(owner). This differs from the model's conditional OR at a given age.
  summarize_margin <- function(fit, z, label, target_name) {
    m <- joint_tenure_margins(fit, z)
    po <- m$owner; pr <- m$renter
    gap <- pr - po; log_or <- qlogis(pr) - qlogis(po)
    gap_if <- m$I1 - m$I0
    log_or_if <- m$I1 / (pr*(1-pr)) - m$I0 / (po*(1-po))
    critical <- qnorm(.975)
    bounds <- function(point, influence) point + c(-1, 1)*critical*joint_se(influence)
    go <- bounds(po, m$I0); gr <- bounds(pr, m$I1)
    gd <- bounds(gap, gap_if); odds <- exp(bounds(log_or, log_or_if))
    row <- data.frame(model = label, target = target_name,
                      n_fit = nrow(model.matrix(fit)), n_target = nrow(z),
                      target_weight = sum(z$weight),
                      owner_pct = 100*po, owner_lo = 100*go[1], owner_hi = 100*go[2],
                      renter_pct = 100*pr, renter_lo = 100*gr[1], renter_hi = 100*gr[2],
                      gap_pp = 100*gap, gap_se_pp = 100*joint_se(gap_if),
                      gap_lo = 100*gd[1], gap_hi = 100*gd[2],
                      marginal_OR = exp(log_or), marginal_OR_lo = odds[1],
                      marginal_OR_hi = odds[2], row.names = NULL)
    list(row = row, gap_IF_pp = 100*gap_if)
  }
  get_margins <- function(fit, label, groups) {
    setNames(lapply(names(groups), function(g) {
      summarize_margin(fit, groups[[g]], label, g)
    }), names(groups))
  }
  margin_rows <- function(x) do.call(rbind, lapply(x, "[[", "row"))
  margins <- setNames(lapply(names(models), function(label) {
    get_margins(models[[label]], label, targets)
  }), names(models))
  band_table <- do.call(rbind, lapply(margins, function(x) margin_rows(x[names(bands)])))
  q3_write(band_table, "model_standardized_by_age.csv")
  # Overall contrast must equal the weighted mean of the five age-band contrasts.
  for (label in names(models)) {
    band_rows <- subset(band_table, model == label)
    stopifnot(abs(weighted.mean(band_rows$gap_pp, band_rows$target_weight) -
                    margins[[label]][["All ages"]]$row$gap_pp) < 1e-8)
  }

  # Compare the two within-band gaps using the paired influence difference;
  # both bands' estimates depend on the same fitted regression coefficients.
  older <- margins$age_interaction[["60-74"]]
  younger <- margins$age_interaction[["45-59"]]
  diff_est <- older$row$gap_pp - younger$row$gap_pp
  diff_if <- older$gap_IF_pp - younger$gap_IF_pp
  diff_se <- joint_se(diff_if)
  diff_row <- data.frame(
    contrast = "Gap 60-74 minus gap 45-59", difference_pp = diff_est, se_pp = diff_se,
    pointwise_ci_low_pp = diff_est - qnorm(.975)*diff_se,
    pointwise_ci_high_pp = diff_est + qnorm(.975)*diff_se)
  q3_write(diff_row, "age_gap_contrast_60_74_vs_45_59.csv")

  # Report a conditional OR at the weighted median observed age in each band.
  # Common covariates cancel in the two design rows. The original basis is
  # reused at that age and Q1's tenure_matrix recomputes its formula interactions.
  conditional_rows <- list()
  for (group_name in names(bands)) {
    z <- bands[[group_name]]
    idx <- order(z$age)
    chosen <- idx[which(cumsum(z$weight[idx]) >= sum(z$weight)/2)[1L]]
    representative <- z[chosen, , drop = FALSE]
    for (label in names(models)) {
      fit <- models[[label]]
      contrast <- drop(tenure_matrix(fit, representative, "Renter") -
                         tenure_matrix(fit, representative, "Owner"))
      estimate <- sum(contrast*coef(fit))
      se <- sqrt(drop(crossprod(contrast, vcov(fit) %*% contrast)))
      limits <- exp(estimate + c(-1, 1)*qnorm(.975)*se)
      conditional_rows[[paste(group_name, label)]] <- data.frame(
        model = label, group = group_name, representative_age = representative$age,
        conditional_OR = exp(estimate), conditional_OR_lo = limits[1], conditional_OR_hi = limits[2])
    }
  }
  q3_write(do.call(rbind, conditional_rows), "conditional_OR_at_group_weighted_median_ages.csv")

  # Retain 60-74 in all main fits. For the secondary deletion, keep the same
  # age basis and compare both fits on the exact same retained target population.
  retained <- d[d$age_group != "60-74", ]
  retained_design <- subset(des, age < 60 | age >= 75)
  refits <- list(reference = fit_model(retained_design, make_formula()),
                 age_interaction = fit_model(retained_design, q3_age_formula))
  retained_targets <- c(list("All retained ages" = retained), bands[names(bands) != "60-74"])
  deletion <- list(); refit_change <- list()
  for (label in names(models)) {
    deletion[[paste(label, "all")]] <- cbind(fit_sample = "all", margins[[label]][["All ages"]]$row)
    full_fit <- get_margins(models[[label]], label, retained_targets)
    reduced_fit <- get_margins(refits[[label]], label, retained_targets)
    deletion[[paste(label, "full fit")]] <- cbind(fit_sample = "all", margin_rows(full_fit))
    deletion[[paste(label, "reduced fit")]] <- cbind(fit_sample = "exclude 60-74", margin_rows(reduced_fit))
    for (g in names(retained_targets)) {
      delta <- reduced_fit[[g]]$row$gap_pp - full_fit[[g]]$row$gap_pp
      se <- joint_se(reduced_fit[[g]]$gap_IF_pp - full_fit[[g]]$gap_IF_pp)
      refit_change[[paste(label,g)]] <- data.frame(
        model = label, target = g, refit_minus_full_gap_pp = delta, se_pp = se,
        ci_lo = delta - qnorm(.975)*se, ci_hi = delta + qnorm(.975)*se)
    }
  }
  q3_write(do.call(rbind, deletion), "exclusion_sensitivity_margins.csv")
  q3_write(do.call(rbind, refit_change), "exclusion_sensitivity_common_target_change.csv")
  wald <- rbind(test_interaction(models$age_interaction, "all"),
                test_interaction(refits$age_interaction, "exclude_60_74"))
  q3_write(wald, "four_term_interaction_wald.csv")

  # Extend M4 and M5 from Q1, retaining the same 11,390 people and the same
  # covariate blocks. Use Q1 fitted models for the additive comparison.
  expanded_rows <- list()
  for (j in c(1L, 5L, 6L)) {
    control <- paste0("M",j-1L)
    base_fit <- sequential_results[[j]]$fit
    extended_fit <- if (j == 1L) models$age_interaction else
      fit_model(des, make_formula(c(sequential_blocks[[j]], q3_age_terms)))
    test <- test_interaction(extended_fit, "all")
    for (g in names(targets)) {
      z <- targets[[g]]
      gap_only <- function(fit) {
        predictions <- function(tenure) plogis(drop(tenure_matrix(fit, z, tenure) %*% coef(fit)))
        100*weighted.mean(predictions("Renter")-predictions("Owner"), z$weight)
      }
      expanded_rows[[paste(control,g)]] <- data.frame(
        controls = control, target = if (g == "All ages") "All" else g,
        n_target = nrow(z), reference_gap_pp = gap_only(base_fit),
        interaction_gap_pp = gap_only(extended_fit),
        joint_F = test$F, p_interaction = test$p_value)
    }
  }
  q3_write(do.call(rbind, expanded_rows), "updated_controls_age_sensitivity.csv")

  # Aggregate the full joint influence by state by the Q2 method. States are a
  # working sensitivity grouping; the public file omits the original sampling IDs.
  state_row <- function(label, value, influence, n_target) {
    se <- state_joint_se(influence); half_width <- qt(.975,G-1L)*se
    data.frame(target = label, n_target = n_target, estimate_pp = value, cluster_se_pp = se,
               ci_lo_pp = value-half_width, ci_hi_pp = value+half_width, clusters = G,
               denominator_df = G-1L)
  }
  state_gaps <- do.call(rbind, lapply(names(targets), function(g) {
    m <- margins$age_interaction[[g]]
    state_row(g, m$row$gap_pp, m$gap_IF_pp, m$row$n_target)
  }))
  state_gaps <- rbind(state_gaps, state_row(diff_row$contrast, diff_est, diff_if, NA_integer_))
  state_des <- subset(svydesign(ids = ~ppstaten, weights = ~weight, data = a), domain)
  clustered_fit <- fit_model(state_des, q3_age_formula)
  stopifnot(max(abs(coef(clustered_fit)-coef(models$age_interaction))) < 1e-6,
            degf(state_des) == G-1L)
  cluster_wald <- test_interaction(clustered_fit, "all", G-1L)
  q3_write(state_gaps, "state_cluster_age_interaction_gaps.csv")
  q3_write(cluster_wald, "state_cluster_age_interaction_wald.csv")
  show_table("Q3: Age-by-tenure counts", counts)
  show_table("Q3: Age-specific adjusted gaps and marginal odds ratios",
             band_table[,c("model","target","gap_pp","gap_lo","gap_hi",
                           "marginal_OR","marginal_OR_lo","marginal_OR_hi")])
  show_table("Q3: Four-term age interaction tests", wald)
})


# Q3. Held-out predictions by age group and tenure
# Reproduce the original presentation split, then repeat on the same adults
# with 19 additional split assignments. Both models use the same folds.
run_q3_cv <- function(data, reference_formula, interaction_formula, output_dir) {
  folds <- 5L
  seeds <- c(20261102L, 20261127L + seq_len(19L))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  age_terms <- paste0("age_s", seq_len(4L))
  formulas <- list(reference = reference_formula, age_interaction = interaction_formula)
  used_columns <- unique(c(unlist(lapply(formulas, all.vars)), "weight", "age", "age_group"))
  data <- data[, used_columns, drop = FALSE]
  strata <- split(seq_len(nrow(data)), interaction(data$y, data$ten2, drop = TRUE))
  groups <- expand.grid(tenure = c("Owner", "Renter", "Both"),
                        age_group = levels(data$age_group), stringsAsFactors = FALSE)
  groups <- rbind(groups, data.frame(tenure = "Both", age_group = "All"))
  members <- lapply(seq_len(nrow(groups)), function(i) {
    (groups$tenure[i] == "Both" | data$ten2 == groups$tenure[i]) &
      (groups$age_group[i] == "All" | data$age_group == groups$age_group[i])
  })
  evaluate <- function(predictions, eligible = rep(TRUE, nrow(data))) {
    do.call(rbind, lapply(seq_len(nrow(groups)), function(i) {
      index <- members[[i]] & eligible
      w <- data$weight[index]
      observed <- data$y[index]
      reference <- predictions[index, "reference"]
      extended <- predictions[index, "age_interaction"]
      avg <- function(x) weighted.mean(x, w)
      err_ref <- 100 * avg(observed - reference)
      err_int <- 100 * avg(observed - extended)
      brier_ref <- avg((observed - reference)^2)
      brier_int <- avg((observed - extended)^2)
      data.frame(age_group = groups$age_group[i], tenure = groups$tenure[i], n = sum(index),
                 observed_pct = 100 * avg(observed), ref_prediction_pct = 100 * avg(reference),
                 interaction_prediction_pct = 100 * avg(extended), ref_residual_pp = err_ref,
                 interaction_residual_pp = err_int, absolute_residual_change_pp = abs(err_int) - abs(err_ref),
                 ref_brier = brier_ref, interaction_brier = brier_int, brier_change = brier_int - brier_ref)
    }))
  }
  calibration_metrics <- function(probability) {
    weight <- data$weight
    result <- data$y
    ordered <- order(probability)
    cumulative_weight <- cumsum(weight[ordered]) / sum(weight)
    cutpoints <- unique(vapply(seq(0.1, 0.9, by = 0.1), function(proportion) {
      probability[ordered[which(cumulative_weight >= proportion)[1L]]]
    }, numeric(1)))
    bins <- split(seq_along(result), cut(probability, c(-Inf, cutpoints, Inf)))
    error <- vapply(bins, function(i) sum(weight[i] * (result[i] - probability[i])), numeric(1))
    log_odds <- qlogis(probability)
    slope <- glm(result ~ log_odds, weights = weight, family = quasibinomial())
    data.frame(brier = weighted.mean((result - probability)^2, weight),
               calibration_slope = unname(coef(slope)[2]),
               weighted_binned_absolute_error_pp = 100 * sum(abs(error)) / sum(weight))
  }

  scores <- vector("list", length(seeds))
  for (j in seq_along(seeds)) {
    set.seed(seeds[j])
    fold <- integer(nrow(data))
    for (index in strata) fold[index] <- sample(rep(seq_len(folds), length.out = length(index)))
    predictions <- matrix(NA_real_, nrow(data), length(formulas),
                          dimnames = list(NULL, names(formulas)))
    for (k in seq_len(folds)) {
      held_out <- fold == k
      training <- data[!held_out, , drop = FALSE]
      testing <- data[held_out, , drop = FALSE]
      # Infer spline knots on the training fold, then use that basis for testing.
      basis <- ns(training$age, df = 4)
      training[age_terms] <- as.data.frame(basis)
      testing[age_terms] <- as.data.frame(predict(basis, newx = testing$age))
      for (model in names(formulas)) {
        fit <- glm(formulas[[model]], data = training, weights = weight,
                   family = quasibinomial(), na.action = na.fail,
                   control = glm.control(epsilon = 1e-10, maxit = 50))
        stopifnot(fit$converged, fit$rank == length(coef(fit)))
        predictions[held_out, model] <- predict(fit, newdata = testing, type = "response")
      }
    }
    stopifnot(all(is.finite(predictions)), all(predictions > 0), all(predictions < 1))
    pooled <- evaluate(predictions)
    scores[[j]] <- cbind(seed = seeds[j], pooled)
    if (j == 1L) {
      groups_by_fold <- do.call(rbind, lapply(seq_len(folds), function(k) {
        cbind(fold = k, evaluate(predictions, fold == k))
      }))
      calibration <- do.call(rbind, lapply(names(formulas), function(model) {
        data.frame(model = model, calibration_metrics(predictions[, model]))
      }))
      write.csv(pooled, file.path(output_dir, "cv_age_tenure.csv"), row.names = FALSE)
      write.csv(groups_by_fold, file.path(output_dir, "cv_fold_breakdown.csv"), row.names = FALSE)
      write.csv(calibration, file.path(output_dir, "cv_global_calibration.csv"), row.names = FALSE)
      show_table("Q3: Five-fold prediction by age and tenure", pooled)
      show_table("Q3: Overall five-fold calibration", calibration)
    }
  }
  # Repeated partitions describe split sensitivity in this sample.
  repeated <- do.call(rbind, scores)
  stability <- do.call(rbind, lapply(seq_len(nrow(groups)), function(i) {
    row <- groups[i, ]
    cell <- repeated[repeated$age_group == row$age_group & repeated$tenure == row$tenure, ]
    data.frame(row, splits = nrow(cell),
               absolute_residual_better_splits = sum(cell$absolute_residual_change_pp < 0),
               absolute_residual_change_pp_min = min(cell$absolute_residual_change_pp),
               absolute_residual_change_pp_max = max(cell$absolute_residual_change_pp),
               brier_better_splits = sum(cell$brier_change < 0),
               brier_change_min = min(cell$brier_change), brier_change_max = max(cell$brier_change))
  }))
  write.csv(repeated, file.path(output_dir, "cv_repeated_splits.csv"), row.names = FALSE)
  write.csv(stability, file.path(output_dir, "cv_split_stability.csv"), row.names = FALSE)
}

run_q3_cv(d, make_formula(), q3_age_formula, output_dir)

# Report supplement. Uses the cohort, covariates, modeling functions and weights
# defined in the integrated Q1-Q3 analysis above.
local({
  methods <- paste0("EF3_",letters[1:8])
  cash <- a$EF3_a == "Yes" | a$EF3_c == "Yes"
  other <- rowSums(a[setdiff(methods, c("EF3_a", "EF3_c"))] == "Yes") > 0
  selected <- rowSums(a[methods]=="Yes")
  unusual <- selected==0 | (a$EF3_h=="Yes" & selected>1)
  # Identify the 'unable to pay' item from the verified project codebook.
  stopifnot(all((cash & !other)==as.logical(a$y)), length(unique(a$shedid))==N)
  flag_names <- c("GH1_iflag","I40_iflag","ED0_iflag",paste0(methods,"_iflag"))
  flagged <- rowSums(a[flag_names]==1)>0
  # The ordered income factor has nine brackets strictly below $50,000.
  bracket_low <- function(x) {
    first <- sub(" .*", "", as.character(x))
    first[grepl("^Less", as.character(x))] <- "0"
    as.numeric(gsub("[$,]", "", first))
  }
  income_low <- bracket_low(d$inc15) < 50000
  stopifnot(!anyNA(income_low), sum(bracket_low(levels(d$inc15)) < 50000) == 9L)
  table_profile <- do.call(rbind,lapply(levels(d$ten2),function(group) {
    z <- d$ten2==group
    data.frame(tenure=group, n=sum(z),positive=sum(d$y[z]),weighted_response=100*weighted.mean(d$y[z],d$weight[z]),
      mean_age=weighted.mean(d$age[z],d$weight[z]),income_below_50000=100*weighted.mean(income_low[z],d$weight[z]))
  }))
  write.csv(table_profile,file.path(output_dir,"report_cohort_profile.csv"),row.names=FALSE)
  centered_share <- function(group) {
    ix <- which(a$domain & a$ten2==group)
    weights <- a$weight[ix]/sum(a$weight[ix])
    mean <- sum(a$y[ix]*weights)
    influence <- numeric(N);influence[ix] <- weights*(a$y[ix]-mean)
    list(mean=mean,influence=influence)
  }
  owner <- centered_share("Owner");renter <- centered_share("Renter")
  raw <- 100*(renter$mean-owner$mean); se <- joint_se(100*(renter$influence-owner$influence))
  audit <- data.frame(full_n=N,domain_n=nrow(d),all_positive_pct=100*weighted.mean(a$y,a$weight),
      loose_rule_mismatch=sum(cash!=as.logical(a$y)),no_method=sum(selected==0),unusual_full=sum(unusual),
      unusual_domain=sum(unusual&a$domain),flagged_domain=sum(flagged&a$domain),raw_gap_pp=raw,
      raw_lo=raw-1.96*se,raw_hi=raw+1.96*se)
  stopifnot(audit$unusual_domain==324, audit$flagged_domain==233)
  write.csv(audit,file.path(output_dir,"report_measurement_audit.csv"),row.names=FALSE)
  # Domain indicators refer to original row IDs so the same full survey design
  # is retained when subsetting.
  unusual_ids <- a$id[unusual]; flagged_ids <- a$id[flagged]
  response_checks <- rbind(
    fit_result("Exclude unusual EF3 combinations",design=subset(des, !(id %in% unusual_ids)))$original,
    fit_result("Exclude selected imputation flags",design=subset(des, !(id %in% flagged_ids)))$original)
  write.csv(response_checks,file.path(output_dir,"report_response_sensitivity.csv"),row.names=FALSE)
  three_design <- update(des, tenure3=factor(GH1,levels=c("Own your home with a mortgage or loan","Own your home free and clear (without a mortgage or loan)","Pay rent"),labels=c("Mortgage","Outright","Renter")))
  mortgage_fit <- svyglm(reformulate(c("tenure3",setdiff(base_terms,"ten2")),response="y"),
                         design=three_design,family=quasibinomial(),na.action=na.fail)
  term <- "tenure3Outright"
  b <- coef(mortgage_fit)[term]; se <- sqrt(vcov(mortgage_fit)[term,term])
  write.csv(data.frame(n=nrow(d),OR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se)),
            file.path(output_dir,"report_mortgage.csv"),row.names=FALSE)
})


# ============================================================
# PART 3. Q2 SUPPLEMENT: DEPENDENCE AND THE BOOTSTRAP FOR M0
# ============================================================
# Compares, for the reference model M0 (the -11.1 pp gap), an adult-level
# bootstrap that assumes independent adults with a state-level cluster
# bootstrap that resamples whole states. Both use the same refitting code,
# the same 2,000 replicates and the same seed; only the resampling unit differs.
local({

m0 <- sequential_results[[1]]
fit_m0 <- m0$fit
z <- fit_m0$survey.design$variables

# ------------------------------------------------------------
# 1. Household structure: can two rows come from the same household?
# ------------------------------------------------------------
household <- data.frame(
  records = N,
  unique_respondent_ids = length(unique(a$shedid)),
  household_id_in_public_file = any(grepl("hhid|household_id", names(a), ignore.case = TRUE)),
  domain_adults = nrow(d),
  share_living_with_other_adults_pct = 100 * weighted.mean(d$ppt18ov > 1, d$weight)
)
write.csv(household, file.path(output_dir, "q2_household_structure.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 2. Field dates: is a survey-week cluster bootstrap possible?
# ------------------------------------------------------------
field_date <- as.Date(paste(2024, a$field_month, a$field_day), "%Y %m %d")
if (all(is.na(field_date))) field_date <- as.Date(paste(2024, a$field_month, a$field_day), "%Y %B %d")
field_week <- ifelse(field_date <= as.Date("2024-10-24"), "Oct 18-24", "Oct 25-31")
weeks <- as.data.frame(table(week = field_week[a$domain]), responseName = "domain_adults")
write.csv(weeks, file.path(output_dir, "q2_field_weeks.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 3. Analytic variances: adult-level versus state-clustered
# ------------------------------------------------------------
margins <- joint_tenure_margins(fit_m0, z)
gap_if <- margins$I1 - margins$I0
adult_se <- 100 * joint_se(gap_if)
state_se <- 100 * state_joint_se(gap_if)
gap <- m0$original$gap_pp
state_n <- tabulate(match(as.character(z$ppstaten), levels(state_all)), nbins = G)
mean_cluster <- mean(state_n)
deff <- (state_se / adult_se)^2
analytic <- data.frame(
  method = c("Joint linearization, independent adults", "Joint linearization, state clusters"),
  gap_pp = gap, se_pp = c(adult_se, state_se),
  lower_pp = c(gap - qnorm(.975) * adult_se, gap - qt(.975, G - 1) * state_se),
  upper_pp = c(gap + qnorm(.975) * adult_se, gap + qt(.975, G - 1) * state_se)
)
cluster_summary <- data.frame(
  states = G, mean_adults_per_state = mean_cluster,
  min_adults = min(state_n), max_adults = max(state_n),
  variance_ratio_state_to_adult = deff,
  implied_within_state_correlation = (deff - 1) / (mean_cluster - 1)
)

# ------------------------------------------------------------
# 4. Bootstrap: adult-level versus state-level, same machinery
# ------------------------------------------------------------
X <- model.matrix(fit_m0)
X0 <- tenure_matrix(fit_m0, z, "Owner")
X1 <- tenure_matrix(fit_m0, z, "Renter")
y_boot <- z$y
w0 <- z$weight
state_id <- match(as.character(z$ppstaten), levels(state_all))
n_adults <- nrow(z)

refit_gap <- function(multiplier) {
  w <- w0 * multiplier
  keep <- w > 0
  ws <- w[keep] / mean(w[keep])
  Xs <- X[keep, , drop = FALSE]
  qr_s <- qr(Xs * sqrt(ws / sum(ws)), tol = 1e-9)
  cols <- sort(qr_s$pivot[seq_len(qr_s$rank)])
  fit <- glm.fit(x = Xs[, cols, drop = FALSE], y = y_boot[keep], weights = ws,
                 family = quasibinomial(),
                 control = glm.control(epsilon = 1e-10, maxit = 300))
  if (!fit$converged || any(!is.finite(fit$coefficients))) return(NA_real_)
  p0 <- plogis(drop(X0[keep, cols, drop = FALSE] %*% fit$coefficients))
  p1 <- plogis(drop(X1[keep, cols, drop = FALSE] %*% fit$coefficients))
  100 * weighted.mean(p1 - p0, ws)
}

B <- 2000
set.seed(123)
adult_draws <- replicate(B, sample.int(n_adults, n_adults, replace = TRUE), simplify = FALSE)
state_draws <- replicate(B, sample.int(G, G, replace = TRUE), simplify = FALSE)
workers <- as.integer(Sys.getenv("SHED_WORKERS", "1"))
apply_fun <- function(x, f) {
  if (workers > 1L && .Platform$OS.type != "windows") {
    unlist(parallel::mclapply(x, f, mc.cores = workers, mc.set.seed = FALSE))
  } else unlist(lapply(x, f))
}
adult_gaps <- apply_fun(adult_draws, function(draw) refit_gap(tabulate(draw, nbins = n_adults)))
state_gaps <- apply_fun(state_draws, function(draw) refit_gap(tabulate(draw, nbins = G)[state_id]))
stopifnot(all(is.finite(adult_gaps)), all(is.finite(state_gaps)))

boot_row <- function(label, g) {
  ci <- quantile(g, c(.025, .975), names = FALSE)
  data.frame(method = label, gap_pp = gap, se_pp = sd(g), lower_pp = ci[1], upper_pp = ci[2])
}
comparison <- rbind(
  analytic,
  boot_row("Bootstrap, resampling adults (assumes independence)", adult_gaps),
  boot_row("Cluster bootstrap, resampling whole states", state_gaps)
)
comparison$ci_width_pp <- comparison$upper_pp - comparison$lower_pp
comparison$excludes_zero <- comparison$upper_pp < 0

write.csv(comparison, file.path(output_dir, "q2_bootstrap_comparison.csv"), row.names = FALSE)
write.csv(data.frame(adult = adult_gaps, state = state_gaps), file.path(output_dir, "q2_bootstrap_replicates.csv"), row.names = FALSE)
write.csv(cluster_summary, file.path(output_dir, "q2_cluster_summary.csv"), row.names = FALSE)
show_table("Q2 supplement: household structure", household)
show_table("Q2 supplement: field weeks in the owner-renter domain", weeks)
show_table("Q2 supplement: variance comparison for the M0 gap", comparison)
show_table("Q2 supplement: state clusters", cluster_summary)
})


# ============================================================
# PART 4. Q3 SUPPLEMENT: RELIABILITY OF THE AGE-BY-TENURE CELLS
# ============================================================
# Checks, for each age band and tenure group: sample size, effective sample
# size, provider-imputed and unusual responses; then refits the interaction
# model without questionable records, without the most influential adults,
# and without one state at a time.
local({

band_breaks <- c(-Inf, 29, 44, 59, 74, Inf)
band_labels <- c("18-29", "30-44", "45-59", "60-74", "75+")
a$age_group <- cut(a$age, breaks = band_breaks, labels = band_labels)
d$age_group <- cut(d$age, breaks = band_breaks, labels = band_labels)

# Record-quality indicators, defined as in the report supplement.
methods <- paste0("EF3_", letters[1:8])
selected <- rowSums(a[methods] == "Yes")
a$unusual <- selected == 0 | (a$EF3_h == "Yes" & selected > 1)
flag_names <- c("GH1_iflag", "I40_iflag", "ED0_iflag", paste0(methods, "_iflag"))
a$flagged <- rowSums(a[flag_names] == 1) > 0
d$unusual <- a$unusual[d$id]
d$flagged <- a$flagged[d$id]

age_terms <- paste0("ten2:age_s", 1:4)
age_formula <- make_formula(age_terms)
fit_model <- function(design, formula) {
  fit <- svyglm(formula, design = design, family = quasibinomial(), na.action = na.fail)
  stopifnot(isTRUE(fit$converged), all(is.finite(coef(fit))))
  fit
}
reference_fit <- fit_model(des, make_formula())
interaction_fit <- fit_model(des, age_formula)

margin_row <- function(fit, target, label, group) {
  m <- joint_tenure_margins(fit, target)
  gap <- m$renter - m$owner
  gap_if <- m$I1 - m$I0
  log_or <- qlogis(m$renter) - qlogis(m$owner)
  log_or_if <- m$I1 / (m$renter * (1 - m$renter)) - m$I0 / (m$owner * (1 - m$owner))
  se <- joint_se(gap_if); se_or <- joint_se(log_or_if)
  list(row = data.frame(model = label, group = group, n_target = nrow(target),
                        owner_pct = 100 * m$owner, renter_pct = 100 * m$renter,
                        gap_pp = 100 * gap, gap_lo = 100 * (gap - 1.96 * se),
                        gap_hi = 100 * (gap + 1.96 * se),
                        marginal_OR = exp(log_or), OR_lo = exp(log_or - 1.96 * se_or),
                        OR_hi = exp(log_or + 1.96 * se_or)),
       gap_if = 100 * gap_if)
}

# ------------------------------------------------------------
# 1. Cell-level data quality
# ------------------------------------------------------------
cells <- do.call(rbind, lapply(band_labels, function(b) {
  do.call(rbind, lapply(levels(d$ten2), function(t) {
    z <- d[d$age_group == b & d$ten2 == t, ]
    data.frame(age_group = b, tenure = t, n = nrow(z),
               effective_n = sum(z$weight)^2 / sum(z$weight^2),
               largest_weight_share_pct = 100 * max(z$weight) / sum(z$weight),
               imputed_n = sum(z$flagged), imputed_pct = 100 * mean(z$flagged),
               unusual_n = sum(z$unusual), unusual_pct = 100 * mean(z$unusual),
               either_n = sum(z$flagged | z$unusual),
               observed_positive_pct = 100 * weighted.mean(z$y, z$weight))
  }))
}))
write.csv(cells, file.path(output_dir, "q3_cell_quality.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 2. Refit without imputed or unusual records
# ------------------------------------------------------------
drop_ids <- d$id[d$flagged | d$unusual]
clean_design <- subset(des, !(id %in% drop_ids))
clean_fit <- fit_model(clean_design, age_formula)
clean_d <- d[!(d$id %in% drop_ids), ]
exclusion <- do.call(rbind, lapply(band_labels, function(b) {
  target <- clean_d[clean_d$age_group == b, ]
  full <- margin_row(interaction_fit, target, "Full fit", b)
  reduced <- margin_row(clean_fit, target, "Refit without imputed/unusual", b)
  change <- reduced$row$gap_pp - full$row$gap_pp
  change_se <- joint_se(reduced$gap_if - full$gap_if)
  cbind(reduced$row, full_fit_gap_pp = full$row$gap_pp, change_pp = change,
        change_lo = change - 1.96 * change_se, change_hi = change + 1.96 * change_se)
}))
clean_test <- regTermTest(clean_fit, reformulate(age_terms), method = "Wald")
write.csv(exclusion, file.path(output_dir, "q3_exclude_questionable_records.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 3. Influence: drop the adults that move the 60-74 gap most
# ------------------------------------------------------------
band_6074 <- d[d$age_group == "60-74", ]
full_6074 <- margin_row(interaction_fit, band_6074, "Full fit", "60-74")
influence_rows <- list(full_6074$row)
for (k in c(10L, 25L)) {
  top_ids <- order(abs(full_6074$gap_if), decreasing = TRUE)[seq_len(k)]
  reduced_fit <- fit_model(subset(des, !(id %in% top_ids)), age_formula)
  target <- band_6074[!(band_6074$id %in% top_ids), ]
  influence_rows[[length(influence_rows) + 1L]] <- cbind(
    margin_row(reduced_fit, target, paste("Drop top", k, "influential adults"), "60-74")$row)
}
influence_table <- do.call(rbind, influence_rows)
write.csv(influence_table, file.path(output_dir, "q3_influence_60_74.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 4. Leave one state out
# ------------------------------------------------------------
loso <- do.call(rbind, lapply(levels(state_all), function(s) {
  fit_s <- fit_model(subset(des, ppstaten != s), age_formula)
  rows <- lapply(c("45-59", "60-74", "75+"), function(b) {
    target <- d[d$age_group == b & d$ppstaten != s, ]
    m <- joint_tenure_margins(fit_s, target)
    data.frame(state_left_out = s, group = b, gap_pp = 100 * (m$renter - m$owner))
  })
  do.call(rbind, rows)
}))
loso_summary <- do.call(rbind, lapply(split(loso, loso$group), function(x) {
  data.frame(group = x$group[1], min_gap_pp = min(x$gap_pp), max_gap_pp = max(x$gap_pp),
             state_at_min = x$state_left_out[which.min(x$gap_pp)],
             state_at_max = x$state_left_out[which.max(x$gap_pp)])
}))
write.csv(loso_summary, file.path(output_dir, "q3_leave_one_state_out.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 5. Reference versus interaction model by age band, with marginal ORs
# ------------------------------------------------------------
bands <- do.call(rbind, lapply(band_labels, function(b) {
  target <- d[d$age_group == b, ]
  rbind(margin_row(reference_fit, target, "Reference (common OR)", b)$row,
        margin_row(interaction_fit, target, "Tenure-by-age interaction", b)$row)
}))
write.csv(bands, file.path(output_dir, "q3_band_estimates.csv"), row.names = FALSE)

show_table("Q3 supplement: cell quality", cells)
show_table("Q3 supplement: refit without imputed or unusual records", exclusion)
cat("\nInteraction test without imputed/unusual records: F =", clean_test$Ftest,
    "df =", clean_test$df, clean_test$ddf, "p =", clean_test$p, "\n")
show_table("Q3 supplement: influence on the 60-74 gap", influence_table)
show_table("Q3 supplement: leave one state out", loso_summary)
show_table("Q3 supplement: band estimates", bands)
writeLines(sprintf("F=%.4f df1=%d df2=%d p=%.3g", clean_test$Ftest, clean_test$df, clean_test$ddf, clean_test$p),
           file.path(output_dir, "q3_clean_interaction_test.txt"))

# ------------------------------------------------------------
# 6. Conditional renter-owner OR at ages 30, 50 and 70 (interaction model)
# ------------------------------------------------------------
# Covariates other than age cancel in the renter-minus-owner contrast, so any
# row can serve as the profile once its age spline terms are set.
or_rows <- do.call(rbind, lapply(c(30, 50, 66, 70), function(age_value) {
  profile <- d[1, , drop = FALSE]
  profile$age <- age_value
  profile[paste0("age_s", 1:4)] <- as.data.frame(predict(age_basis, newx = age_value))
  contrast <- drop(tenure_matrix(interaction_fit, profile, "Renter") - tenure_matrix(interaction_fit, profile, "Owner"))
  estimate <- sum(contrast * coef(interaction_fit))
  se <- sqrt(drop(crossprod(contrast, vcov(interaction_fit) %*% contrast)))
  data.frame(age = age_value, conditional_OR = exp(estimate),
             OR_lo = exp(estimate - 1.96 * se), OR_hi = exp(estimate + 1.96 * se))
}))
write.csv(or_rows, file.path(output_dir, "q3_conditional_OR_by_age.csv"), row.names = FALSE)
show_table("Q3 supplement: conditional OR at selected ages", or_rows)
})


# ============================================================
# PART 5. SENSITIVITY ANALYSES OF THE REFERENCE MODEL
# ============================================================
# Each check changes one feature of M0. Columns used only here are added to a
# copy of the data, and a fresh working design is declared on that copy.
local({
  s <- a
  s$d1a <- factor(s$D1A)
  s$region <- factor(s$ppreg4)
  s$metro4 <- factor(s$ppmsacat)
  s$age_c <- s$age - 50
  s$age_c2 <- s$age_c^2
  domain_age <- s$age[s$domain]
  for (k in c(3, 5)) {
    basis <- ns(domain_age, df = k, Boundary.knots = range(domain_age))
    full <- predict(basis, newx = s$age)
    for (j in seq_len(k)) s[[paste0("ns", k, "_", j)]] <- full[, j]
  }
  s$alt_cash_any <- as.integer(s$EF3_a == "Yes" | s$EF3_c == "Yes")
  s$alt_cannot <- as.integer(s$EF3_h == "Yes")
  s$alt_ef7_500 <- as.integer(s$EF7 %in% c("$500 to $999", "$1,000 to $1,999", "$2,000 or more"))
  s$alt_rainy <- as.integer(s$EF1 == "Yes")
  for (j in 2:4) s[[paste0("r_inc", j)]] <- s$renter * as.integer(s$inc4 == levels(s$inc4)[j])
  s_des <- subset(svydesign(ids = ~1, weights = ~weight, data = s), domain)
  s_d <- s[s$domain, ]

  base <- c("ten2", "inc15", paste0("age_s", 1:4), "educ", "emp")
  swap <- function(old, new) c(setdiff(base, old), new)
  fit_svy <- function(terms, design = s_des, response = "y") {
    svyglm(reformulate(terms, response = response), design = design,
           family = quasibinomial(), na.action = na.fail)
  }
  row_for <- function(fit, label, target = fit$survey.design$variables) {
    m <- joint_tenure_margins(fit, target)
    gap <- m$renter - m$owner
    se <- joint_se(m$I1 - m$I0)
    b <- coef(fit)["ten2Renter"]; sb <- sqrt(vcov(fit)["ten2Renter", "ten2Renter"])
    data.frame(specification = label, n = nrow(fit$survey.design$variables),
               OR = exp(b), OR_lo = exp(b - 1.96 * sb), OR_hi = exp(b + 1.96 * sb),
               owner_pct = 100 * m$owner, renter_pct = 100 * m$renter,
               gap_pp = 100 * gap, gap_lo = 100 * (gap - 1.96 * se), gap_hi = 100 * (gap + 1.96 * se),
               row.names = NULL)
  }

  reference <- fit_svy(base)
  rows <- list(row_for(reference, "Reference model (M0)"))
  rows[[length(rows) + 1]] <- row_for(fit_svy(swap("emp", "d1a")), "Employment from SHED item D1A")
  rows[[length(rows) + 1]] <- row_for(fit_svy(swap(paste0("age_s", 1:4), "age")), "Age: linear term")
  rows[[length(rows) + 1]] <- row_for(fit_svy(swap(paste0("age_s", 1:4), c("age_c", "age_c2"))), "Age: quadratic")
  rows[[length(rows) + 1]] <- row_for(fit_svy(swap(paste0("age_s", 1:4), paste0("ns3_", 1:3))), "Age: natural spline, 3 df")
  rows[[length(rows) + 1]] <- row_for(fit_svy(swap(paste0("age_s", 1:4), paste0("ns5_", 1:5))), "Age: natural spline, 5 df")
  rows[[length(rows) + 1]] <- row_for(fit_svy(c(base, "region", "metro4")), "Add census region and metropolitan status")

  # Unweighted logistic model; the probability contrast still averages over the
  # weighted domain so that it is comparable with the other rows.
  unweighted <- glm(reformulate(base, response = "y"), data = s_d, family = binomial())
  pred <- function(tenure) plogis(drop(tenure_matrix(unweighted, s_d, tenure) %*% coef(unweighted)))
  bu <- coef(unweighted)["ten2Renter"]; su <- sqrt(vcov(unweighted)["ten2Renter", "ten2Renter"])
  rows[[length(rows) + 1]] <- data.frame(
    specification = "Unweighted logistic model", n = nrow(s_d),
    OR = exp(bu), OR_lo = exp(bu - 1.96 * su), OR_hi = exp(bu + 1.96 * su),
    owner_pct = 100 * weighted.mean(pred("Owner"), s_d$weight),
    renter_pct = 100 * weighted.mean(pred("Renter"), s_d$weight),
    gap_pp = 100 * weighted.mean(pred("Renter") - pred("Owner"), s_d$weight),
    gap_lo = NA_real_, gap_hi = NA_real_)

  # Omit the ten adults with the largest influence on the standardized gap.
  m_ref <- joint_tenure_margins(reference, reference$survey.design$variables)
  top10 <- order(abs(m_ref$I1 - m_ref$I0), decreasing = TRUE)[1:10]
  rows[[length(rows) + 1]] <- row_for(fit_svy(base, subset(s_des, !(id %in% top10))),
                                      "Omit 10 most influential adults")
  sensitivity <- do.call(rbind, rows)
  write.csv(sensitivity, file.path(output_dir, "sensitivity_reference_model.csv"), row.names = FALSE)

  # Alternative outcome definitions (inability to pay is adverse coding).
  outcomes <- c(y = "Exclusive cash or equivalent (primary)", alt_cash_any = "Any cash or equivalent",
                alt_ef7_500 = "At least $500 from savings", alt_rainy = "Three-month emergency fund",
                alt_cannot = "Could not pay $400 now (adverse)")
  alt <- do.call(rbind, lapply(names(outcomes), function(o) {
    s2 <- s; s2$y <- s2[[o]]
    stopifnot(!anyNA(s2$y[s2$domain]))
    des2 <- subset(svydesign(ids = ~1, weights = ~weight, data = s2), domain)
    row_for(fit_svy(base, des2), outcomes[[o]])
  }))
  write.csv(alt, file.path(output_dir, "sensitivity_alternative_outcomes.csv"), row.names = FALSE)

  # Tenure-by-broad-income interaction: full-rank products, joint test and
  # income-specific standardized gaps over each income group's own covariates.
  income_fit <- fit_svy(c(base, "r_inc2", "r_inc3", "r_inc4"))
  income_test <- regTermTest(income_fit, ~r_inc2 + r_inc3 + r_inc4, method = "Wald")
  z <- income_fit$survey.design$variables
  # Counterfactual tenure must also switch the renter-by-income product columns.
  income_matrix <- function(fit, target, tenure) {
    target$ten2 <- factor(rep(tenure, nrow(target)), levels = c("Owner", "Renter"))
    for (j in 2:4) target[[paste0("r_inc", j)]] <-
      as.integer(tenure == "Renter") * as.integer(target$inc4 == levels(target$inc4)[j])
    model.matrix(delete.response(terms(fit)), data = target,
                 contrasts.arg = fit$contrasts, xlev = fit$xlevels)
  }
  overall <- joint_tenure_margins(income_fit, z, income_matrix)
  income_gaps <- do.call(rbind, lapply(levels(z$inc4), function(l) {
    target <- z[z$inc4 == l, ]
    m <- joint_tenure_margins(income_fit, target, income_matrix)
    gap <- m$renter - m$owner; se <- joint_se(m$I1 - m$I0)
    data.frame(income = l, n = nrow(target), gap_pp = 100 * gap,
               gap_lo = 100 * (gap - 1.96 * se), gap_hi = 100 * (gap + 1.96 * se))
  }))
  income_gaps$overall_gap_pp <- 100 * (overall$renter - overall$owner)
  income_gaps$F <- as.numeric(income_test$Ftest); income_gaps$df1 <- as.numeric(income_test$df)
  income_gaps$df2 <- as.numeric(income_test$ddf); income_gaps$p_value <- as.numeric(income_test$p)
  write.csv(income_gaps, file.path(output_dir, "sensitivity_income_interaction.csv"), row.names = FALSE)


  # Both interaction families together (income products and tenure-by-age).
  combined_fit <- fit_svy(c(base, "r_inc2", "r_inc3", "r_inc4", paste0("ten2:age_s", 1:4)))
  combined_income_test <- regTermTest(combined_fit, ~r_inc2 + r_inc3 + r_inc4, method = "Wald")
  combined_age_test <- regTermTest(combined_fit, reformulate(paste0("ten2:age_s", 1:4)), method = "Wald")
  cm <- joint_tenure_margins(combined_fit, combined_fit$survey.design$variables, income_matrix)
  cgap <- cm$renter - cm$owner; cse <- joint_se(cm$I1 - cm$I0)
  combined <- data.frame(model = "Income and age interactions together", parameters = combined_fit$rank,
                         gap_pp = 100 * cgap, gap_lo = 100 * (cgap - 1.96 * cse), gap_hi = 100 * (cgap + 1.96 * cse),
                         income_F = as.numeric(combined_income_test$Ftest), income_p = as.numeric(combined_income_test$p),
                         age_F = as.numeric(combined_age_test$Ftest), age_p = as.numeric(combined_age_test$p))
  write.csv(combined, file.path(output_dir, "sensitivity_combined_interactions.csv"), row.names = FALSE)

  # Exclusion of records with any EF3 or GH1 imputation flag only.
  ef_gh_flags <- c("GH1_iflag", paste0("EF3_", letters[1:8], "_iflag"))
  ef_gh_ids <- s_d$id[rowSums(s_d[ef_gh_flags] == 1) > 0]
  ef_gh <- row_for(fit_svy(base, subset(s_des, !(id %in% ef_gh_ids))), "Exclude EF3/GH1 imputation flags")
  write.csv(ef_gh, file.path(output_dir, "sensitivity_exclude_ef3_gh1_imputed.csv"), row.names = FALSE)
  show_table("Both interaction families", combined)
  show_table("Exclude EF3/GH1 imputations", ef_gh)
  show_table("Sensitivity of the reference model", sensitivity)
  show_table("Alternative outcomes", alt)
  show_table("Tenure-by-income interaction", income_gaps)
})


# ============================================================
# PART 6. FIGURES
# ============================================================
# All figures are drawn from the aggregate result files written above.
fig_dir <- file.path(output_dir, "figures")
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)
col_owner <- "#424B55"; col_outright <- "#8E979E"; col_renter <- "#117168"; col_grid <- "#E2E5E7"
read_result <- function(name) read.csv(file.path(output_dir, name), stringsAsFactors = FALSE)
open_pdf <- function(name, width, height) {
  pdf(file.path(fig_dir, name), width = width, height = height, family = "Helvetica", useDingbats = FALSE)
  par(mgp = c(1.85, 0.45, 0), tcl = -0.22, cex.axis = .80, cex.lab = .85, las = 1)
}
forest <- function(labels, est, lo, hi, xlim, xlab, cols = col_owner, pch = 16, ref = 0) {
  k <- length(labels); y <- rev(seq_len(k))
  plot.new(); plot.window(xlim, c(.5, k + .5), xaxs = "i", yaxs = "i")
  abline(v = pretty(xlim), col = col_grid, lwd = .6); abline(v = ref, col = "#949CA1", lwd = .9)
  ok <- is.finite(lo) & is.finite(hi)
  segments(lo[ok], y[ok], hi[ok], y[ok], col = rep(cols, length.out = k)[ok], lwd = 1.35)
  points(est, y, pch = pch, col = cols, cex = .85)
  axis(1, at = pretty(xlim), lwd = 0, lwd.ticks = .6)
  axis(2, at = y, labels = labels, tick = FALSE, cex.axis = .76)
  title(xlab = xlab)
  invisible(y)
}

# Figure 1. Observed and model-standardized rates, and income composition
local({
  shares <- read_result("eda_unadjusted_shares.csv")
  m <- joint_tenure_margins(sequential_results[[1]]$fit, sequential_results[[1]]$fit$survey.design$variables)
  se0 <- 100 * joint_se(m$I0); se1 <- 100 * joint_se(m$I1)
  obs <- shares[match(c("Owner", "Renter"), shares$group), ]
  std <- data.frame(pct = 100 * c(m$owner, m$renter), lo = 100 * c(m$owner, m$renter) - 1.96 * c(se0, se1),
                    hi = 100 * c(m$owner, m$renter) + 1.96 * c(se0, se1))
  inc <- read_result("eda_income_by_tenure.csv")
  open_pdf("fig1_observed_standardized.pdf", 7.2, 2.8)
  layout(matrix(1:2, 1), widths = c(1, 1.15))
  par(mar = c(3.0, 3.4, 1.8, 0.6))
  plot.new(); plot.window(c(.5, 2.5), c(30, 85), xaxs = "i", yaxs = "i")
  abline(h = seq(30, 80, 10), col = col_grid, lwd = .6)
  x <- c(1, 2)
  for (i in 1:2) {
    segments(x[i] - .12, obs$lo[i], x[i] - .12, obs$hi[i], col = c(col_owner, col_renter)[i], lwd = 1.3)
    points(x[i] - .12, obs$pct[i], pch = 21, bg = "white", col = c(col_owner, col_renter)[i], cex = 1)
    segments(x[i] + .12, std$lo[i], x[i] + .12, std$hi[i], col = c(col_owner, col_renter)[i], lwd = 1.3)
    points(x[i] + .12, std$pct[i], pch = 16, col = c(col_owner, col_renter)[i], cex = 1)
  }
  axis(1, at = x, labels = c("Owners", "Renters"), lwd = 0); axis(2, at = seq(30, 80, 10), lwd = 0, lwd.ticks = .6)
  title(ylab = "Cash-equivalent response (%)")
  mtext("A   Observed (open) and standardized (filled)", 3, line = .5, adj = 0, cex = .85, font = 2)
  par(mar = c(3.0, 3.4, 1.8, 0.6))
  mat <- rbind(inc$share[inc$ten2 == "Owner"], inc$share[inc$ten2 == "Renter"]) * 100
  colnames(mat) <- inc$inc4[inc$ten2 == "Owner"]
  barplot(mat, beside = TRUE, col = c(col_owner, col_renter), border = NA, ylim = c(0, 10 * ceiling(max(mat) / 10) + 5),
          ylab = "Share within tenure (%)", cex.names = .78, axes = FALSE)
  axis(2, at = seq(0, 10 * ceiling(max(mat) / 10), 10), lwd = 0, lwd.ticks = .6)
  legend("topleft", c("Owners", "Renters"), fill = c(col_owner, col_renter), border = NA, bty = "n", cex = .78)
  mtext("B   Combined income within tenure", 3, line = .5, adj = 0, cex = .85, font = 2)
  invisible(dev.off())
})

# Figure 2. Q1: standardized gap under cumulative adjustment and in the savings subsample
local({
  q1 <- read_result("q1_sequential.csv"); st <- read_result("q2_state.csv")
  sv <- read_result("q1_savings.csv")
  labels <- c("M0 Reference controls", "M1 + Household composition", "M2 + Race/ethnicity, gender",
              "M3 + Geography", "M4 + Background and health", "M5 + Wealth proxies",
              "M6 + Savings account", "S0 Savings subsample: reference", "S1 + M4 controls and wealth",
              "S2 + Savings amount")
  est <- c(q1$gap_pp, sv$gap_pp); lo <- c(q1$gap_lower_pp, sv$gap_lower_pp); hi <- c(q1$gap_upper_pp, sv$gap_upper_pp)
  open_pdf("fig2_q1_adjustment.pdf", 7.2, 3.3)
  par(mar = c(3.0, 13.2, 0.8, 0.8))
  y <- forest(labels, est, lo, hi, c(-16, 8), "Renter minus owner gap (pp)",
              cols = c(rep(col_owner, 7), rep(col_renter, 3)))
  segments(st$state_lower_pp, y[1:7] - .22, st$state_upper_pp, y[1:7] - .22, col = col_outright, lwd = 1, lty = 1)
  abline(h = 3.5, col = "#949CA1", lwd = .6, lty = 2)
  legend("topright", c("Adult-level 95% CI", "State-clustered 95% CI", "Savings subsample (n = 2,168)"),
         col = c(col_owner, col_outright, col_renter), lwd = c(1.35, 1, 1.35), bty = "n", cex = .72)
  invisible(dev.off())
})

# Figure 3. Q2: adult-level versus state-level bootstrap distributions for the M0 gap
local({
  reps <- read_result("q2_bootstrap_replicates.csv"); cmp <- read_result("q2_bootstrap_comparison.csv")
  open_pdf("fig3_q2_bootstrap.pdf", 7.2, 2.7)
  par(mar = c(3.0, 3.4, 0.8, 0.8))
  da <- density(reps$adult); ds <- density(reps$state)
  plot(da, main = "", xlab = "Bootstrap standardized gap (pp)", ylab = "Density", col = col_owner, lwd = 1.6,
       xlim = c(-16, -6), ylim = c(0, max(da$y, ds$y) * 1.45), axes = FALSE, frame.plot = FALSE)
  lines(ds, col = col_renter, lwd = 1.6)
  abline(v = cmp$gap_pp[1], col = "#949CA1", lwd = .9)
  axis(1, lwd = 0, lwd.ticks = .6); axis(2, lwd = 0, lwd.ticks = .6)
  ia <- grep("resampling adults", cmp$method); is <- grep("whole states", cmp$method)
  legend("topleft", c(sprintf("Resampling adults: s.d %.2f, 95%% CI [%.1f, %.1f]", cmp$se_pp[ia], cmp$lower_pp[ia], cmp$upper_pp[ia]),
                      sprintf("Resampling states: s.d %.2f, 95%% CI [%.1f, %.1f]", cmp$se_pp[is], cmp$lower_pp[is], cmp$upper_pp[is])),
         col = c(col_owner, col_renter), lwd = 1.6, bty = "n", cex = .74)
  invisible(dev.off())
})

# Figure 4. Q3: age-specific gaps and held-out errors (two models)
local({
  margins <- read_result("model_standardized_by_age.csv")
  cv <- subset(read_result("cv_age_tenure.csv"), tenure == "Renter")
  bands <- c("18-29", "30-44", "45-59", "60-74", "75+")
  models <- c("reference", "age_interaction"); colors <- c(col_owner, col_renter); symbols <- c(1, 16)
  axis_y <- rev(seq_along(bands))
  open_pdf("fig4_q3_age.pdf", 7.2, 2.9)
  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(8.5, 1.1))
  par(mar = c(2.95, 3.6, 1.75, 0.7))
  panel <- function(xlim, ticks, xlab, title) {
    plot.new(); plot.window(xlim, c(.5, 5.5), xaxs = "i", yaxs = "i")
    abline(v = ticks, col = col_grid, lwd = .6); abline(v = 0, col = "#949CA1", lwd = .9)
    axis(1, at = ticks, lwd = 0, lwd.ticks = .6); axis(2, at = axis_y, labels = bands, tick = FALSE)
    title(xlab = xlab); mtext(title, 3, line = .5, adj = 0, cex = .9, font = 2)
  }
  panel(c(-31, 3), c(-30, -20, -10, 0), "Renter minus owner (pp)", "A   Adjusted probability gap")
  for (i in seq_along(models)) {
    rows <- margins[margins$model == models[i], ]; rows <- rows[match(bands, rows$target), ]
    y <- axis_y + c(.15, -.15)[i]
    segments(rows$gap_lo, y, rows$gap_hi, y, col = colors[i], lwd = 1.35)
    points(rows$gap_pp, y, pch = symbols[i], col = colors[i], cex = .8, lwd = 1.15)
  }
  panel(c(-13.2, 6), c(-12, -8, -4, 0, 4), "Observed minus predicted (pp)", "B   Held-out error for renters")
  cv <- cv[match(bands, cv$age_group), ]
  segments(cv$ref_residual_pp, axis_y, cv$interaction_residual_pp, axis_y, col = "#9FA9AB", lwd = 1.1)
  points(cv$ref_residual_pp, axis_y, pch = 21, bg = "white", col = colors[1], cex = .83, lwd = 1.15)
  points(cv$interaction_residual_pp, axis_y, pch = 16, col = colors[2], cex = .70)
  par(mar = rep(0, 4)); plot.new()
  legend("center", c("Reference model", "Tenure-by-age interaction"), pch = symbols, col = colors,
         horiz = TRUE, bty = "n", cex = .84)
  invisible(dev.off())
})

# Figure 5. Sensitivity of the reference gap
local({
  sens <- read_result("sensitivity_reference_model.csv")
  resp <- read_result("report_response_sensitivity.csv")
  rows <- rbind(
    sens[1, c("specification", "gap_pp", "gap_lo", "gap_hi")],
    data.frame(specification = c("Exclude unusual payment answers", "Exclude imputed records"),
               gap_pp = resp$gap_pp, gap_lo = resp$gap_lower_pp, gap_hi = resp$gap_upper_pp),
    sens[-1, c("specification", "gap_pp", "gap_lo", "gap_hi")])
  open_pdf("fig5_sensitivity.pdf", 7.2, 3.2)
  par(mar = c(3.0, 15.0, 0.8, 0.8))
  forest(rows$specification, rows$gap_pp, rows$gap_lo, rows$gap_hi, c(-16, 0), "Renter minus owner gap (pp)",
         cols = c(col_renter, rep(col_owner, nrow(rows) - 1)))
  abline(v = rows$gap_pp[1], col = col_renter, lwd = .7, lty = 2)
  invisible(dev.off())
})

# Figure A1. Empirical logits by tenure group
local({
  inc <- read_result("eda_empirical_logit_income.csv"); age <- read_result("eda_empirical_logit_age.csv")
  groups <- c("Owner, mortgage", "Owner, outright", "Renter"); cols <- c(col_owner, col_outright, col_renter)
  open_pdf("figA1_empirical_logits.pdf", 7.2, 2.9)
  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(8.5, 1.1))
  par(mar = c(3.0, 3.4, 1.8, 0.6))
  plot(NA, xlim = c(1, 15), ylim = c(-3, 4), xlab = "Income bracket (lowest to highest)", ylab = "Empirical logit", axes = FALSE)
  abline(h = -3:4, col = col_grid, lwd = .6)
  for (g in seq_along(groups)) { z <- inc[inc$tenure == groups[g], ]; z <- z[order(z$score), ]
    lines(z$score, z$logit, col = cols[g], lwd = 1.3); points(z$score, z$logit, col = cols[g], pch = 16, cex = .55) }
  axis(1, at = c(1, 5, 10, 15), lwd = 0, lwd.ticks = .6); axis(2, at = -3:4, lwd = 0, lwd.ticks = .6)
  mtext("A   By income", 3, line = .5, adj = 0, cex = .85, font = 2)
  plot(NA, xlim = c(18, 92), ylim = c(-3, 4), xlab = "Age (5-year bands with n >= 30)", ylab = "Empirical logit", axes = FALSE)
  abline(h = -3:4, col = col_grid, lwd = .6)
  for (g in seq_along(groups)) { z <- age[age$tenure == groups[g], ]; z <- z[order(z$mid), ]
    lines(z$mid, z$logit, col = cols[g], lwd = 1.3); points(z$mid, z$logit, col = cols[g], pch = 16, cex = .55) }
  axis(1, lwd = 0, lwd.ticks = .6); axis(2, at = -3:4, lwd = 0, lwd.ticks = .6)
  mtext("B   By age", 3, line = .5, adj = 0, cex = .85, font = 2)
  par(mar = rep(0, 4)); plot.new()
  legend("center", groups, col = cols, lwd = 1.3, pch = 16, horiz = TRUE, bty = "n", cex = .82)
  invisible(dev.off())
})

# Figure A2. Standardized mean differences, renters minus owners
local({
  smd <- read_result("eda_smd.csv"); smd <- smd[order(smd$smd), ]
  open_pdf("figA2_smd.pdf", 7.2, 3.6)
  par(mar = c(3.0, 11.5, 0.8, 0.8))
  k <- nrow(smd); y <- seq_len(k)
  plot.new(); plot.window(c(-1.2, 1.2), c(.5, k + .5), yaxs = "i")
  abline(v = c(-.1, .1), lty = 2, col = "#949CA1", lwd = .7); abline(v = 0, col = "#949CA1", lwd = .9)
  points(smd$smd, y, pch = 16, col = ifelse(smd$smd > 0, col_renter, col_owner), cex = .8)
  axis(1, lwd = 0, lwd.ticks = .6); axis(2, at = y, labels = paste(smd$covariate, smd$level, sep = ": "), tick = FALSE, cex.axis = .66)
  title(xlab = "Standardized mean difference (renters minus owners)")
  invisible(dev.off())
})
cat("\nFigures written to", fig_dir, "\n")
