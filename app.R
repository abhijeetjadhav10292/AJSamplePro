# MedStat Pro - Medical Sample Size Calculator
# DRAFT v0.1 - NOT YET VALIDATED. Methods must pass the validation register
# (R vs Python vs published examples) and reviewer approval before release.
# Run:  install.packages("shiny"); shiny::runApp("medstat_pro")

library(shiny)
APP_VERSION <- "0.1.0-draft"
# ---- EDIT THESE before release: used in the citation printed on every report ----
APP_AUTHOR <- "[Abhijeet Jadhav - set APP_AUTHOR in app.R]"
APP_YEAR   <- format(Sys.Date(), "%Y")
APP_URL    <- "[App URL or DOI - set APP_URL in app.R]"
REFS <- list(cohen1988 = "Cohen J. Statistical Power Analysis for the Behavioral Sciences. 2nd ed. Hillsdale, NJ: Lawrence Erlbaum Associates; 1988.")
app_citation <- function() sprintf("%s. MedStat Pro: Medical Sample Size Calculator [Web application]. Version %s. %s. Available from: %s [accessed %s].",
  APP_AUTHOR, APP_VERSION, APP_YEAR, APP_URL, format(Sys.Date(), "%d %B %Y"))

# ---------------- input validation ----------------
chk  <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
num  <- function(x, nm) { chk(length(x) == 1 && !is.na(x), paste0("Missing input: ", nm)); as.numeric(x) }
prob <- function(x, nm) { x <- num(x, nm); chk(x > 0 && x < 1, paste0(nm, " must be strictly between 0 and 1 (enter as a decimal, e.g. 0.30).")); x }
pos  <- function(x, nm) { x <- num(x, nm); chk(x > 0, paste0(nm, " must be greater than 0.")); x }

# ---------------- calculation engine ----------------
zc <- function(conf) qnorm(1 - (1 - conf) / 2)

# smallest integer n >= 2 with f(n) TRUE (f monotone increasing in n)
find_n <- function(f) {
  hi <- 4
  while (!f(hi)) { hi <- hi * 2; chk(hi <= 1e7, "No feasible sample size below 10,000,000. Effect size is too small.") }
  lo <- 2
  if (f(lo)) return(lo)
  while (hi - lo > 1) { mid <- (lo + hi) %/% 2; if (f(mid)) hi <- mid else lo <- mid }
  hi
}
pw_t <- function(n1, n2, delta, sd, alpha, sides) {
  df <- n1 + n2 - 2; ncp <- abs(delta) / (sd * sqrt(1 / n1 + 1 / n2)); tc <- qt(1 - alpha / sides, df)
  1 - pt(tc, df, ncp) + if (sides == 2) pt(-tc, df, ncp) else 0
}

run_method <- function(m, i) {
  alpha <- as.numeric(i$alpha); pw <- as.numeric(i$power); sides <- as.numeric(i$sides)
  if (m %in% c("ni_mean", "ni_prop")) sides <- 1
  zA <- qnorm(1 - alpha / sides); zB <- qnorm(pw); warn <- character()

  switch(m,
  est_prop = {
    p <- prob(i$p, "Expected prevalence"); d <- pos(i$d, "Precision"); cl <- as.numeric(i$conf); z <- zc(cl)
    if (isTRUE(i$rel)) d <- d * p
    chk(d < 1, "Precision must be below 1.")
    if (p - d <= 0 || p + d >= 1) warn <- "CI would extend beyond 0 or 1: Wald formula is unreliable; consider a smaller precision or exact methods."
    if (p < 0.1 || p > 0.9) warn <- c(warn, "Prevalence <10% or >90%: normal approximation may under-cover.")
    list(n0 = c(Participants = ceiling(z^2 * p * (1 - p) / d^2)), est = TRUE, fpc = TRUE, warn = warn,
      name = "Single proportion (prevalence) - estimation",
      formula = "n = Z^2 * P(1-P) / d^2   (Z = Z(1-alpha/2); d = absolute precision, or relative precision x P)",
      steps = sprintf("Z = %.4f; P = %g; d = %g -> n = %.4f^2 x %g x %g / %g^2 = %.2f -> rounded up", z, p, d, z, p, 1 - p, d, z^2 * p * (1 - p) / d^2),
      assume = "Simple random sampling; normal (Wald) approximation; large n; P not near 0 or 1.",
      code = sprintf("z <- qnorm(1-(1-%g)/2); ceiling(z^2*%g*(1-%g)/%g^2)", cl, p, p, d),
      para = sprintf("Sample size was calculated to estimate a prevalence of %g with an absolute precision of %g at a %g%% confidence level, using n = Z^2 P(1-P)/d^2 (simple random sampling).", p, d, cl * 100))
  },
  est_mean = {
    s <- pos(i$sd, "Standard deviation"); d <- pos(i$d, "Precision"); cl <- as.numeric(i$conf); z <- zc(cl)
    list(n0 = c(Participants = ceiling((z * s / d)^2)), est = TRUE, fpc = TRUE, warn = warn,
      name = "Single mean - estimation",
      formula = "n = (Z * SD / d)^2",
      steps = sprintf("Z = %.4f; SD = %g; d = %g -> n = (%.4f x %g / %g)^2 = %.2f -> rounded up", z, s, d, z, s, d, (z * s / d)^2),
      assume = "Simple random sampling; approximately normal mean; SD taken as known (from literature/pilot). Z-based formula ignores uncertainty in SD.",
      code = sprintf("z <- qnorm(1-(1-%g)/2); ceiling((z*%g/%g)^2)", cl, s, d),
      para = sprintf("Sample size was calculated to estimate a mean with a precision of %g at a %g%% confidence level assuming SD = %g, using n = (Z x SD / d)^2.", d, cl * 100, s))
  },
  diag_acc = {
    se <- prob(i$se, "Expected sensitivity"); sp <- prob(i$sp, "Expected specificity"); pv <- prob(i$prev, "Disease prevalence in study sample")
    d <- pos(i$d, "Precision"); cl <- as.numeric(i$conf); z <- zc(cl)
    nc <- ceiling(z^2 * se * (1 - se) / d^2); nn <- ceiling(z^2 * sp * (1 - sp) / d^2)
    tot <- ceiling(max(nc / pv, nn / (1 - pv)))
    list(n0 = c(`Total participants` = tot), est = TRUE, fpc = FALSE, warn = warn,
      name = "Diagnostic accuracy - sensitivity and specificity estimation",
      formula = "Cases: n_Se = Z^2 Se(1-Se)/d^2; Non-cases: n_Sp = Z^2 Sp(1-Sp)/d^2; Total = max(n_Se/Prev, n_Sp/(1-Prev))",
      steps = sprintf("Cases needed = %d; non-cases needed = %d; prevalence = %g -> total = max(%.1f, %.1f) = %d", nc, nn, pv, nc / pv, nn / (1 - pv), tot),
      assume = "Reference standard is error-free; prevalence in the sample equals the stated value; Wald approximation. This estimates accuracy - it does NOT compare two tests.",
      code = sprintf("z <- qnorm(1-(1-%g)/2); nc <- z^2*%g*(1-%g)/%g^2; nn <- z^2*%g*(1-%g)/%g^2; ceiling(max(nc/%g, nn/(1-%g)))", cl, se, se, d, sp, sp, d, pv, pv),
      para = sprintf("Assuming sensitivity %g, specificity %g and disease prevalence %g, a precision of %g and %g%% confidence, %d cases and %d non-cases are required, i.e. %d participants in total.", se, sp, pv, d, cl * 100, nc, nn, tot))
  },
  cmp_prop = {
    p1 <- prob(i$p1, "Proportion group 1"); p2 <- prob(i$p2, "Proportion group 2"); k <- pos(i$k, "Allocation ratio")
    chk(p1 != p2, "The two proportions must differ.")
    pb <- (p1 + k * p2) / (1 + k)
    n1 <- ceiling((zA * sqrt((1 + 1 / k) * pb * (1 - pb)) + zB * sqrt(p1 * (1 - p1) + p2 * (1 - p2) / k))^2 / (p1 - p2)^2)
    list(n0 = c(`Group 1` = n1, `Group 2` = ceiling(k * n1)), est = FALSE, fpc = FALSE, warn = warn,
      name = "Comparison of two independent proportions",
      formula = "n1 = [Z_a*sqrt((1+1/k) Pbar(1-Pbar)) + Z_b*sqrt(P1(1-P1) + P2(1-P2)/k)]^2 / (P1-P2)^2;  n2 = k*n1;  Pbar = (P1 + k P2)/(1+k)",
      steps = sprintf("Z_a = %.4f; Z_b = %.4f; Pbar = %.4f -> n1 = %d, n2 = %d", zA, zB, pb, n1, ceiling(k * n1)),
      assume = "Independent groups; normal approximation, pooled variance under H0, unpooled under H1; no continuity correction.",
      code = sprintf("p1<-%g;p2<-%g;k<-%g;pb<-(p1+k*p2)/(1+k);ceiling((%.6f*sqrt((1+1/k)*pb*(1-pb))+%.6f*sqrt(p1*(1-p1)+p2*(1-p2)/k))^2/(p1-p2)^2)  # k=1 check: power.prop.test(p1=%g,p2=%g,sig.level=%g,power=%g)", p1, p2, k, zA, zB, p1, p2, alpha, pw),
      para = sprintf("To detect a difference between proportions of %g and %g with %g%% power at a %s significance level of %g and allocation ratio 1:%g, %d and %d participants are required in the two groups.", p1, p2, pw * 100, if (sides == 2) "two-sided" else "one-sided", alpha, k, n1, ceiling(k * n1)))
  },
  cmp_mean = {
    usd <- identical(i$es, "d"); dl <- if (usd) pos(abs(num(i$cd, "Cohen's d")), "Cohen's d") else pos(abs(num(i$delta, "Mean difference")), "Mean difference"); s <- if (usd) 1 else pos(i$sd, "Standard deviation"); k <- pos(i$k, "Allocation ratio")
    n1 <- find_n(function(n) pw_t(n, ceiling(k * n), dl, s, alpha, sides) >= pw)
    list(n0 = c(`Group 1` = n1, `Group 2` = ceiling(k * n1)), est = FALSE, fpc = FALSE, warn = warn,
      name = "Comparison of two independent means (t-test)", refs = if (usd) "cohen1988", es = "d",
      formula = "Normal approx.: n1 = SD^2 (1+1/k)(Z_a+Z_b)^2 / Delta^2; reported n1 is the smallest n with noncentral-t power >= target",
      steps = sprintf("Delta = %g; SD = %g; k = %g; normal approx. n1 = %.1f; exact t-based n1 = %d", dl, s, k, s^2 * (1 + 1 / k) * (zA + zB)^2 / dl^2, n1),
      assume = "Independent groups; normally distributed outcome; common SD.",
      code = sprintf("power.t.test(delta=%g, sd=%g, sig.level=%g, power=%g, alternative='%s')  # valid when k = 1", dl, s, alpha, pw, if (sides == 2) "two.sided" else "one.sided"),
      para = sprintf("To detect a mean difference of %g (SD = %g) with %g%% power at a %s alpha of %g and allocation 1:%g, %d and %d participants are required per group (independent-samples t-test).", dl, s, pw * 100, if (sides == 2) "two-sided" else "one-sided", alpha, k, n1, ceiling(k * n1)))
  },
  paired = {
    usd <- identical(i$es, "d"); dl <- if (usd) pos(abs(num(i$cd, "Cohen's d_z")), "Cohen's d_z") else pos(abs(num(i$delta, "Mean difference")), "Mean difference"); s <- if (usd) 1 else pos(i$sd, "SD of the paired differences")
    n <- find_n(function(n) { df <- n - 1; ncp <- dl / s * sqrt(n); tc <- qt(1 - alpha / sides, df); 1 - pt(tc, df, ncp) + if (sides == 2) pt(-tc, df, ncp) else 0 } >= pw)
    list(n0 = c(`Pairs` = n), est = FALSE, fpc = FALSE, warn = warn,
      name = "Paired t-test (hypothesis test)", refs = if (usd) "cohen1988", es = "d_z",
      formula = "Normal approx.: n = SD_d^2 (Z_a+Z_b)^2 / Delta^2; reported n uses noncentral t",
      steps = sprintf("Delta = %g; SD_d = %g; normal approx. n = %.1f; t-based n = %d", dl, s, s^2 * (zA + zB)^2 / dl^2, n),
      assume = "Differences approximately normal; SD_d is the SD of within-pair differences (not of the raw measurements).",
      code = sprintf("power.t.test(delta=%g, sd=%g, sig.level=%g, power=%g, type='paired', alternative='%s')", dl, s, alpha, pw, if (sides == 2) "two.sided" else "one.sided"),
      para = sprintf("To detect a mean paired difference of %g (SD of differences = %g) with %g%% power at a %s alpha of %g, %d pairs are required.", dl, s, pw * 100, if (sides == 2) "two-sided" else "one-sided", alpha, n))
  },
  corr = {
    r <- num(i$rho, "Expected correlation"); chk(r > -1 && r < 1 && r != 0, "Correlation must be between -1 and 1 and not 0.")
    C <- 0.5 * log((1 + abs(r)) / (1 - abs(r))); n <- ceiling(((zA + zB) / C)^2 + 3)
    list(n0 = c(Participants = n), est = FALSE, fpc = FALSE, warn = warn,
      name = "Correlation (Pearson, Fisher z) - hypothesis test of H0: rho = 0",
      formula = "n = [(Z_a + Z_b) / C]^2 + 3,  C = 0.5 ln[(1+r)/(1-r)]",
      steps = sprintf("r = %g; C = %.4f; Z_a = %.4f; Z_b = %.4f -> n = %d", r, C, zA, zB, n),
      assume = "Bivariate normality. Spearman correlation: result is an approximation only (not implemented separately in this draft).",
      code = sprintf("C <- 0.5*log((1+%g)/(1-%g)); ceiling(((%.6f+%.6f)/C)^2+3)", abs(r), abs(r), zA, zB),
      para = sprintf("To detect a correlation of %g with %g%% power at a %s alpha of %g, %d participants are required (Fisher z transformation).", r, pw * 100, if (sides == 2) "two-sided" else "one-sided", alpha, n))
  },
  anova = {
    if (identical(i$fmode, "means")) {
      mu <- suppressWarnings(as.numeric(strsplit(trimws(i$means), "[, ]+")[[1]])); chk(length(mu) >= 2 && !anyNA(mu), "Enter at least two numeric group means, separated by commas.")
      g <- length(mu); f <- pos(sqrt(mean((mu - mean(mu))^2)) / pos(i$sdw, "Within-group SD"), "Cohen's f (computed from means; means must differ)")
    } else { g <- num(i$groups, "Number of groups"); chk(g >= 2 && g == round(g), "Number of groups must be an integer >= 2."); f <- pos(i$f, "Cohen's f") }
    n <- find_n(function(n) { df2 <- g * (n - 1); 1 - pf(qf(1 - alpha, g - 1, df2), g - 1, df2, ncp = n * g * f^2) >= pw })
    list(n0 = setNames(rep(n, g), paste("Group", seq_len(g))), est = FALSE, fpc = FALSE, warn = warn,
      name = "One-way ANOVA (balanced)", refs = "cohen1988", es = "f",
      formula = "Power = P(F' > F_crit), F' noncentral F with df (k-1, k(n-1)), ncp = n*k*f^2; n = smallest per-group size meeting target power",
      steps = sprintf("k = %d; f = %g; alpha = %g; power = %g -> n per group = %d", g, f, alpha, pw, n),
      assume = "Equal group sizes; normality; equal variances; omnibus F-test only (pairwise comparisons need a multiplicity-adjusted alpha).",
      code = sprintf("# cross-check with pwr package: pwr::pwr.anova.test(k=%d, f=%g, sig.level=%g, power=%g)", g, f, alpha, pw),
      para = sprintf("For a one-way ANOVA with %d groups, an effect size f = %g, alpha = %g and %g%% power, %d participants per group are required.", g, f, alpha, pw * 100, n))
  },
  ni_mean = {
    M <- pos(i$margin, "Non-inferiority margin"); td <- num(i$td, "Assumed true difference (T - C)"); s <- pos(i$sd, "Standard deviation"); k <- pos(i$k, "Allocation ratio")
    eff <- if (i$dir == "high") td + M else M - td
    chk(eff > 0, "Assumed true difference must lie inside the margin (effective distance to margin must be positive).")
    n1 <- find_n(function(n) pw_t(n, ceiling(k * n), eff, s, alpha, 1) >= pw)
    list(n0 = c(Treatment = n1, Control = ceiling(k * n1)), est = FALSE, fpc = FALSE, warn = warn,
      name = "Non-inferiority trial - continuous outcome",
      formula = "n1 = SD^2 (1+1/k)(Z_(1-a) + Z_b)^2 / (Delta + M)^2   (higher-is-better; one-sided alpha); exact t-based n reported",
      steps = sprintf("Margin M = %g; assumed difference = %g; effective distance = %g; SD = %g -> n1 = %d", M, td, eff, s, n1),
      assume = "One-sided alpha. Margin must be justified clinically (and by historical evidence) BEFORE the study; margin direction set by 'higher/lower is better'.",
      code = sprintf("power.t.test(delta=%g, sd=%g, sig.level=%g, power=%g, alternative='one.sided')  # k = 1", eff, s, alpha, pw),
      para = sprintf("A non-inferiority margin of %g, an assumed true difference of %g, SD %g, one-sided alpha %g and %g%% power give %d (treatment) and %d (control) participants.", M, td, s, alpha, pw * 100, n1, ceiling(k * n1)))
  },
  ni_prop = {
    M <- pos(i$margin, "Non-inferiority margin"); pt_ <- prob(i$pt, "Expected proportion (treatment)"); pc <- prob(i$pc, "Expected proportion (control)"); k <- pos(i$k, "Allocation ratio")
    eff <- if (i$dir == "high") pt_ - pc + M else M - (pt_ - pc)
    chk(eff > 0, "Assumed proportions must lie inside the margin.")
    n1 <- ceiling((pt_ * (1 - pt_) + pc * (1 - pc) / k) * (zA + zB)^2 / eff^2)
    list(n0 = c(Treatment = n1, Control = ceiling(k * n1)), est = FALSE, fpc = FALSE, warn = warn,
      name = "Non-inferiority trial - binary outcome",
      formula = "n1 = [Pt(1-Pt) + Pc(1-Pc)/k] (Z_(1-a)+Z_b)^2 / (Pt - Pc + M)^2   (higher-is-better; unpooled variance)",
      steps = sprintf("M = %g; Pt = %g; Pc = %g; effective distance = %g -> n1 = %d", M, pt_, pc, eff, n1),
      assume = "One-sided alpha; normal approximation; margin pre-specified and justified.",
      code = sprintf("za<-qnorm(1-%g); zb<-qnorm(%g); ceiling((%g*(1-%g)+%g*(1-%g)/%g)*(za+zb)^2/%g^2)", alpha, pw, pt_, pt_, pc, pc, k, eff),
      para = sprintf("For a non-inferiority margin of %g, expected event proportions %g (treatment) and %g (control), one-sided alpha %g and %g%% power, %d and %d participants are required.", M, pt_, pc, alpha, pw * 100, n1, ceiling(k * n1)))
  },
  stop("Unsupported method.", call. = FALSE))
}

# adjustment module: FPC (estimation only) -> design effect -> non-response; each step shown
adjust_n <- function(res, i) {
  df <- data.frame(Group = names(res$n0), Initial = as.integer(res$n0), check.names = FALSE); last <- "Initial"; log <- character()
  if (res$fpc && isTRUE(i$use_fpc)) {
    N <- num(i$N, "Population size N"); chk(N >= 2 && N == round(N), "Population size must be an integer >= 2.")
    df$`After FPC` <- ceiling(df[[last]] / (1 + (df[[last]] - 1) / N)); last <- "After FPC"
    log <- c(log, sprintf("FPC: n = n0 / (1 + (n0-1)/N), N = %d", N))
  }
  if (isTRUE(i$use_deff)) {
    de <- num(i$deff, "Design effect"); chk(de >= 1, "Design effect must be >= 1 (for clustering, DEFF = 1 + (m-1) ICC).")
    df$`After design effect` <- ceiling(df[[last]] * de); last <- "After design effect"; log <- c(log, sprintf("Design effect: n x %g", de))
  }
  r <- as.numeric(i$nr) / 100
  chk(!is.na(r) && r >= 0 && r < 0.9, "Non-response / loss to follow-up must be between 0% and <90%.")
  if (r > 0) { df$`Final (after non-response)` <- ceiling(df[[last]] / (1 - r)); last <- "Final (after non-response)"; log <- c(log, sprintf("Non-response: n / (1 - %g) (not n x (1 + %g))", r, r)) }
  df$Final <- df[[last]]
  list(table = df, total = sum(df$Final), log = log)
}

# ---------------- user interface ----------------
methods <- list(
  "Estimation studies"   = c("Prevalence (single proportion)" = "est_prop", "Single mean" = "est_mean"),
  "Comparative studies"  = c("Two proportions" = "cmp_prop", "Two means" = "cmp_mean", "Paired t-test" = "paired", "One-way ANOVA" = "anova"),
  "Correlation"          = c("Pearson correlation" = "corr"),
  "Diagnostic studies"   = c("Sensitivity & specificity" = "diag_acc"),
  "Clinical trials"      = c("Non-inferiority: mean" = "ni_mean", "Non-inferiority: proportion" = "ni_prop"))

ui_test <- function() tagList(
  selectInput("alpha", "Significance level (alpha)", c("0.05" = 0.05, "0.01" = 0.01, "0.10" = 0.10, "0.025" = 0.025)),
  selectInput("power", "Power", c("80%" = 0.80, "90%" = 0.90, "95%" = 0.95)),
  selectInput("sides", "Test type", c("Two-sided" = 2, "One-sided" = 1)))
ui_conf <- function() selectInput("conf", "Confidence level", c("95%" = 0.95, "99%" = 0.99, "90%" = 0.90))
ui_ni   <- function() tagList(selectInput("alpha", "One-sided alpha", c("0.025" = 0.025, "0.05" = 0.05)),
  selectInput("power", "Power", c("80%" = 0.80, "90%" = 0.90, "95%" = 0.95)),
  selectInput("dir", "Better outcome is...", c("Higher value" = "high", "Lower value" = "low")))

css <- "body{background:#f4f7fa}.hdr{background:#0b3d5c;color:#fff;padding:18px 22px;margin:-15px -15px 15px}.hdr h2{margin:0;font-weight:700}.hdr p{margin:2px 0 0;opacity:.85}
.big{font-size:44px;font-weight:700;color:#0b3d5c}.card{background:#fff;border-radius:8px;padding:16px;box-shadow:0 1px 4px rgba(0,0,0,.12);margin-bottom:12px}
.draft{background:#fff3cd;border-left:4px solid #e0a800;padding:8px 12px;margin-bottom:12px;border-radius:4px;font-size:13px}pre{white-space:pre-wrap}"

ui <- fluidPage(tags$head(tags$style(css), tags$meta(name = "viewport", content = "width=device-width, initial-scale=1")),
  div(class = "hdr", h2("MEDSTAT PRO"), p("Medical Sample Size Calculator"), p(em("Scientifically Accurate Sample Size Calculation for Medical Research."))),
  div(class = "draft", strong("Draft v0.1 - not yet validated."), " Formulas are pending independent statistical review; do not cite as validated."),
  sidebarLayout(
    sidebarPanel(width = 4,
      selectInput("method", "1. Select study type and method", methods),
      h4("2. Enter parameters"), uiOutput("params"), hr(),
      h4("3. Adjustments (optional)"),
      uiOutput("adj"),
      numericInput("nr", "Expected non-response / loss to follow-up (%)", 0, 0, 89, 1),
      checkboxInput("use_deff", "Apply design effect (cluster / complex sampling)", FALSE),
      conditionalPanel("input.use_deff", numericInput("deff", "Design effect (DEFF = 1 + (m-1) x ICC)", 1.5, 1, step = 0.1)),
      checkboxInput("cohen_bench", "My effect size came from Cohen's small/medium/large benchmarks (adds Cohen 1988 to references)", FALSE),
      actionButton("go", "Calculate sample size", class = "btn-primary btn-lg", width = "100%")),
    mainPanel(width = 8, uiOutput("result"))))

# adds references and Cohen (1988) sentence when a standardised effect size or Cohen benchmark is used
finalize <- function(r, i) {
  refs <- r$refs
  if (isTRUE(i$cohen_bench)) refs <- union(refs, "cohen1988")
  if ("cohen1988" %in% refs) r$para <- paste(r$para, if (!is.null(r$es)) sprintf("The standardised effect size (Cohen's %s) follows Cohen (1988).", r$es) else "Effect size benchmarks follow Cohen (1988).")
  r$refs_txt <- c(unlist(REFS[refs]), "Method-specific references: pending verification (see specification document).")
  r
}

# ---------------- server ----------------
server <- function(input, output, session) {
  output$params <- renderUI({
    switch(input$method,
      est_prop = tagList(ui_conf(), numericInput("p", "Expected prevalence (decimal, e.g. 0.30)", 0.30, 0, 1, 0.01),
        numericInput("d", "Precision (margin of error)", 0.05, 0, 1, 0.01), checkboxInput("rel", "Precision is relative (fraction of P)", FALSE)),
      est_mean = tagList(ui_conf(), numericInput("sd", "Expected standard deviation", 10, 0), numericInput("d", "Precision (absolute)", 2, 0)),
      cmp_prop = tagList(ui_test(), numericInput("p1", "Expected proportion, group 1", 0.40, 0, 1, 0.01), numericInput("p2", "Expected proportion, group 2", 0.20, 0, 1, 0.01),
        numericInput("k", "Allocation ratio (n2/n1)", 1, 0.1, step = 0.5)),
      cmp_mean = tagList(ui_test(), radioButtons("es", "Effect size input", c("Raw difference + SD" = "raw", "Cohen's d" = "d")),
        conditionalPanel("input.es == 'd'", numericInput("cd", "Cohen's d (mean difference / SD)", 0.5, 0, step = 0.1)),
        conditionalPanel("input.es != 'd'", numericInput("delta", "Mean difference to detect", 5, 0), numericInput("sd", "Common standard deviation", 10, 0)),
        numericInput("k", "Allocation ratio (n2/n1)", 1, 0.1, step = 0.5)),
      paired = tagList(ui_test(), radioButtons("es", "Effect size input", c("Raw difference + SD of differences" = "raw", "Cohen's d_z" = "d")),
        conditionalPanel("input.es == 'd'", numericInput("cd", "Cohen's d_z (mean difference / SD of differences)", 0.5, 0, step = 0.1)),
        conditionalPanel("input.es != 'd'", numericInput("delta", "Mean difference to detect", 3, 0), numericInput("sd", "SD of the paired differences", 6, 0))),
      corr = tagList(ui_test(), numericInput("rho", "Expected correlation (r)", 0.30, -0.99, 0.99, 0.05)),
      anova = tagList(ui_test(), radioButtons("fmode", "Effect size input", c("Cohen's f directly" = "f", "Expected group means + within-group SD" = "means")),
        conditionalPanel("input.fmode != 'means'", numericInput("groups", "Number of groups", 3, 2, step = 1), numericInput("f", "Cohen's f", 0.25, 0, step = 0.05)),
        conditionalPanel("input.fmode == 'means'", textInput("means", "Expected group means (comma-separated)", "10, 12, 15"), numericInput("sdw", "Common within-group SD", 5, 0)),
        helpText("Cohen's f = SD of group means / within-group SD. 0.10 / 0.25 / 0.40 are conventional benchmarks only; justify from the literature.")),
      diag_acc = tagList(ui_conf(), numericInput("se", "Expected sensitivity", 0.90, 0, 1, 0.01), numericInput("sp", "Expected specificity", 0.85, 0, 1, 0.01),
        numericInput("prev", "Disease prevalence in the study sample", 0.20, 0, 1, 0.01), numericInput("d", "Precision (absolute)", 0.05, 0, 1, 0.01)),
      ni_mean = tagList(ui_ni(), numericInput("margin", "Non-inferiority margin (M > 0)", 3, 0), numericInput("td", "Assumed true difference (T - C)", 0), numericInput("sd", "Standard deviation", 10, 0), numericInput("k", "Allocation ratio (control/treatment)", 1, 0.1, step = 0.5)),
      ni_prop = tagList(ui_ni(), numericInput("margin", "Non-inferiority margin (M > 0)", 0.10, 0, 1, 0.01), numericInput("pt", "Expected proportion, treatment", 0.80, 0, 1, 0.01), numericInput("pc", "Expected proportion, control", 0.80, 0, 1, 0.01), numericInput("k", "Allocation ratio (control/treatment)", 1, 0.1, step = 0.5)))
  })
  output$adj <- renderUI(if (input$method %in% c("est_prop", "est_mean")) tagList(
    checkboxInput("use_fpc", "Finite population correction (small, known population)", FALSE),
    conditionalPanel("input.use_fpc", numericInput("N", "Population size (N)", 1000, 2, step = 1))))

  res <- eventReactive(input$go, tryCatch({
    r <- finalize(run_method(input$method, input), input); a <- adjust_n(r, input); list(ok = TRUE, r = r, a = a)
  }, error = function(e) list(ok = FALSE, msg = conditionMessage(e))))

  report_text <- reactive({
    x <- res(); req(x$ok); r <- x$r; a <- x$a
    paste0("MEDSTAT PRO REPORT (draft v", APP_VERSION, ", unvalidated)\nGenerated: ", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n\nMethod: ", r$name,
      "\n\nFormula:\n", r$formula, "\n\nCalculation:\n", r$steps, "\n\nAssumptions:\n", r$assume,
      "\n\nAdjustments applied:\n", if (length(a$log)) paste(a$log, collapse = "\n") else "None",
      "\n\nResult table:\n", paste(capture.output(print(a$table, row.names = FALSE)), collapse = "\n"),
      "\n\nTotal recruitment target: ", a$total, "\n\nR verification code:\n", r$code, "\n\nProtocol paragraph:\n", r$para,
      "\n\nReferences:\n", paste(r$refs_txt, collapse = "\n"), "\n\nPlease cite this calculation as:\n", app_citation(), "\nMethod ID: ", input$method, " | Engine version: ", APP_VERSION, "\n")
  })

  output$result <- renderUI({
    if (input$go == 0) return(div(class = "card", "Choose a method, enter parameters and press ", strong("Calculate sample size.")))
    x <- res()
    if (!x$ok) return(div(class = "card", style = "border-left:4px solid #c0392b", strong("Cannot calculate: "), x$msg))
    r <- x$r; a <- x$a
    tagList(
      div(class = "card", h4(r$name), span("Final recruitment target (total)"), div(class = "big", a$total),
        if (length(r$warn)) lapply(r$warn, function(w) div(class = "draft", w)), downloadButton("dl", "Download report (.txt)")),
      div(class = "card", h5("Sample size by step"), tableOutput("tbl")),
      tabsetPanel(
        tabPanel("Formula & steps", br(), pre(r$formula), pre(r$steps), if (length(a$log)) pre(paste(a$log, collapse = "\n"))),
        tabPanel("Assumptions", br(), p(r$assume)),
        tabPanel("R code", br(), pre(r$code)),
        tabPanel("References & citation", br(), strong("References used"), lapply(r$refs_txt, p), strong("Please cite this calculation as:"), p(app_citation()), p(em("Method ID: ", input$method, " | Engine version: ", APP_VERSION))),
        tabPanel("Paragraph", br(), p(r$para), p(em("Edit to match your protocol; add verified references.")))))
  })
  output$tbl <- renderTable(res()$a$table, digits = 0)
  output$dl <- downloadHandler(function() paste0("medstat_report_", Sys.Date(), ".txt"), function(file) writeLines(report_text(), file))
}

shinyApp(ui, server)
