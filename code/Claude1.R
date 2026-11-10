## Bayesian OLE-style tail model for radiocarbon dates (end or start of an industry)
## Requires: cmdstanr, posterior, rcarbon (for the calibration curves; swap in your own if you prefer)
## Assumes rcarbon curve data frames have columns CalBP, C14BP, Error.

library(cmdstanr)
library(posterior)
library(rintcal)

## ---------------------------------------------------------------------------
## 1. Calibration likelihood on a grid
## ---------------------------------------------------------------------------
## dates: data.frame with columns
##   id, mean, sd            : the age and its error
##   curve                   : "intcal20", "shcal20" or "marine20"  (used when input = "c14")
##   dR, dR_sd (optional)    : reservoir offset and its error (marine samples)
## input = "c14": mean/sd are conventional 14C ages (BP); calibrated on the grid.
## input = "cal": mean/sd are already on the cal BP scale; a normal likelihood is used.
## grid: calendar ages (cal BP) at cell centres.

cal_lik_matrix <- function(dates, grid, input = c("c14", "cal")) {
  input <- match.arg(input)
  N <- nrow(dates)
  if (input == "cal") {
    return(t(sapply(seq_len(N), function(i) dnorm(grid, dates$mean[i], dates$sd[i]))))
  }
  if (is.null(dates$dR))    dates$dR    <- 0
  if (is.null(dates$dR_sd)) dates$dR_sd <- 0
  curves <- list()
  for (cv in unique(dates$curve)) {
    cc <- rintcal::ccurve(cv)
    cv_cc <- data.frame(calBP = cc[, 1], c14 = cc[, 2], sd = cc[, 3])
    #utils::data(list = cv, package = "rcarbon", envir = environment())
    curves[[cv]] <- cv_cc
  }
  L <- matrix(NA_real_, N, length(grid))
  for (i in seq_len(N)) {
    cu  <- curves[[dates$curve[i]]]
    mu  <- approx(cu$calBP, cu$c14, xout = grid, rule = 2)$y #+ dates$dR[i]
    ce  <- approx(cu$calBP, cu$sd, xout = grid, rule = 2)$y
    sdv <- sqrt(dates$sd[i]^2 + ce^2) # + dates$dR_sd[i]^2)
    L[i, ] <- dnorm(dates$mean[i], mu, sdv)
  }
  L
}

## ---------------------------------------------------------------------------
## 2. Intermediate step: draw calibrated ages instead of rnorm()
##    (feeds your existing custom_OLE_fun loop)
## ---------------------------------------------------------------------------
## Returns an nsim x N matrix of cal BP ages sampled from each date's calibrated PMF.
draw_cal_ages <- function(L, grid, nsim, step = diff(grid)[1]) {
  apply(L, 1, function(p) sample(grid, nsim, replace = TRUE, prob = p / sum(p)) +
          runif(nsim, -step / 2, step / 2))
}

## ---------------------------------------------------------------------------
## 3. Bayesian tail model
## ---------------------------------------------------------------------------
## type = "end"  : estimate the youngest endpoint; window = ages <= tu (cal BP)
## type = "start": estimate the oldest endpoint;  window = ages >= tu (cal BP)
## tu            : window threshold in cal BP. Dates whose calibrated median lies
##                 inside the window are used (the analogue of OLE's k).

fit_ole_bayes <- function(dates, type = c("end", "start"), tu,
                          input = "c14", step = 1, grid_range = c(0, 45000),
                          beta_sd = 0.5, logLam_sd = 1,
                          stan_file = "ole_tail.stan",
                          chains = 4, iter_warmup = 1000, iter_sampling = 1000,
                          adapt_delta = 0.95, seed = 123, ...) {
  type <- match.arg(type)
  sgn  <- if (type == "end") 1 else -1
  
  grid <- seq(grid_range[1] + step / 2, grid_range[2] - step / 2, by = step)
  L    <- cal_lik_matrix(dates, grid, input = input)
  L    <- L / rowSums(L) / step           # per-year density; rescaling by a constant is harmless
  
  x     <- sgn * grid                     # axis where the endpoint is a lower bound
  x_hi  <- sgn * tu
  win   <- (x + step / 2) <= x_hi         # cells fully inside the window
  
  ## calibrated medians and 0.1% quantiles on the x axis (flat prior over the grid)
  ox  <- order(x)
  q_x <- function(p, q) x[ox][which(cumsum(p[ox]) >= q)[1]]
  med <- apply(L, 1, q_x, q = 0.5)
  q01 <- apply(L, 1, q_x, q = 0.001)
  
  sel <- which(med < x_hi)
  if (length(sel) < 3) stop("Fewer than 3 dates inside the window: raise/lower `tu`.")
  
  tau_lo <- min(x) - step / 2
  tau_hi <- min(q01[sel])
  if (tau_hi <= tau_lo) stop("Upper bound for tau is not above the lower bound; check grid_range.")
  
  sdata <- list(N = length(sel), G = sum(win),
                L = L[sel, win, drop = FALSE],
                a = x[win] - step / 2, b = x[win] + step / 2,
                x_hi = max(x[win] + step / 2),
                tau_lo = tau_lo, tau_hi = tau_hi,
                beta_sd = beta_sd, logLam_sd = logLam_sd)
  
  mod <- cmdstan_model(stan_file)
  fit <- mod$sample(data = sdata, chains = chains, parallel_chains = chains,
                    iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                    adapt_delta = adapt_delta, seed = seed,
                    init = function() list(tau = max(tau_lo + 1, tau_hi - runif(1, 1, 200 * step)),
                                           log_beta = rnorm(1, 0, 0.1),
                                           log_Lambda = log(length(sel))),
                    ...)
  
  draws   <- as_draws_df(fit$draws(c("tau", "beta", "v", "Lambda")))
  tau_cal <- sgn * draws$tau              # back to cal BP
  
  ## one-sided 95% bound on the endpoint (the Bayesian counterpart of OLE's upper CI):
  ##   end   -> youngest plausible date (5th percentile of cal BP)
  ##   start -> oldest plausible date  (95th percentile of cal BP)
  one_sided <- if (type == "end") quantile(tau_cal, 0.05) else quantile(tau_cal, 0.95)
  
  list(fit = fit, draws = draws, tau_cal_BP = tau_cal,
       summary = c(n_dates = length(sel),
                   median = median(tau_cal),
                   lo90 = unname(quantile(tau_cal, 0.05)),
                   hi90 = unname(quantile(tau_cal, 0.95)),
                   one_sided_95 = unname(one_sided),
                   v_median = median(draws$v)),
       diagnostics = fit$diagnostic_summary(quiet = TRUE),
       tu = tu, type = type)
}

## ---------------------------------------------------------------------------
## 4. Sensitivity to the window (as you would vary k in OLE)
## ---------------------------------------------------------------------------
sensitivity_ole_bayes <- function(dates, type, tu_values, ...) {
  out <- lapply(tu_values, function(tu) {
    r <- tryCatch(fit_ole_bayes(dates, type = type, tu = tu, ...), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    data.frame(tu = tu, t(r$summary), divergences = sum(r$diagnostics$num_divergent))
  })
  do.call(rbind, out)
}

## ---------------------------------------------------------------------------
## Example
## ---------------------------------------------------------------------------
Dataset <- dates_merge %>%
  filter(Culture == 'Robberg', calAgeBP < 24000) %>%
  distinct(Site, `Stratigraphic context`, .keep_all = TRUE) %>%
  filter(!is.na(`Stratigraphic context`)) %>%
  arrange(desc(calAgeBP)) #%>%
  #head(10)

Dataset <- read_csv(paste0(dir, '/data/OLE_dataset.csv')) %>%
  filter(Culture == 'Robberg', Phase == 'Start') %>%
  mutate(curve = 'shcal20') %>%
  rename(c14 = calAgeBP, c14std = SD, labnr = Culture)

dates <- data.frame(id = Dataset$labnr, mean = Dataset$c14, sd = Dataset$c14std,
                     curve = "shcal20")           # input = "c14" (conventional 14C ages)
## # If Dataset[, 2:3] are already cal BP: use input = "cal" and drop `curve`.
##
## ## intermediate step (works with your existing custom_OLE_fun loop):
grid <- seq(2, 30000, by = 1)
L    <- cal_lik_matrix(dates, grid, input = 'cal')
ages <- draw_cal_ages(L, grid, nsim = 10000)     # 10000 x N matrix, replaces rnorm draws



## ## Bayesian tail model:
# tu reflects the lower ('start') or upper ('end)' limits
res_end <- fit_ole_bayes(dates, type = "start", tu = 16000, stan_file = paste0(dir, "/stan/ole_tail.stan"))
res_end$summary
sens <- sensitivity_ole_bayes(dates, "start", tu_values = c(16000))
