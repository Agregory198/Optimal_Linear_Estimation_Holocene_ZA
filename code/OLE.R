## Function to perform OLE calculations:
## custom_OLE_fun is based one the OLE.fun of the sExtinct package but designed as one-tailed test, 
## with CIupper as the upper bound of the model's 1-α confidence interval and α = 0.05. 
custom_OLE_fun <- function(dd, alpha) {
  dd <- subset(dd, dd[, 2] > 0)
  sights <- rev(sort(dd[, 1]))
  k <- length(sights)
  v <- (1 / (k - 1)) * sum(log((sights[1] - sights[k]) / (sights[1] - sights[2:(k - 1)])))
  e <- matrix(rep(1, k), ncol = 1)
  SU <- (-log(alpha) / length(sights))^-v  
  myfun <- function(i, j, v) {
    (gamma(2 * v + i) * gamma(v + j)) / (gamma(v + i) * gamma(j))
  }
  lambda <- outer(1:k, 1:k, myfun, v = v)
  lambda <- ifelse(lower.tri(lambda), lambda, t(lambda))
  a <- as.vector(solve(t(e) %*% solve(lambda) %*% e)) * solve(lambda) %*% e
  upperCI <- max(sights) + ((max(sights) - min(sights)) / (SU - 1))  
  extest <- sum(t(a) %*% sights)
  res <- data.frame(Estimate = extest, upperCI = upperCI)  
  return(res)
}





###########################################################################
cal_lik_matrix <- function(dates, grid, input = c("c14", "cal")) {
  input <- match.arg(input)
  N <- nrow(dates)
  if (input == "cal") {
    return(t(sapply(seq_len(N), function(i) dnorm(grid, dates$c14[i], dates$c14std[i]))))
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

draw_cal_ages <- function(L, grid, nsim, step = diff(grid)[1]) {
  set.seed(get_seed())
  apply(L, 1, function(p) sample(grid, nsim, replace = TRUE, prob = p / sum(p)) +
          runif(nsim, -step / 2, step / 2))
}

###########################################################################

## Function to estimate the extinction time (end of an industry) from resampling:
## A resampling procedure (n = 10,000 iterations) is incorporated within the function to account for dating uncertainty by drawing random samples 
## from a normal distribution defined by the mean age and standard deviation of each dated context.
T_extinction <- function(data) 
{
 
  
  Output_TE <- data.frame("Estimate" = c(NA),
                          "upperCI" = c(NA))
  
  
  grid <- seq(2, 30000, by = 1)
  L <- cal_lik_matrix(data, grid, 'cal')
  
  set.seed(get_seed())
  ages <- draw_cal_ages(L, grid, nsim = 5000) 
  
  for (i in 1:nrow(ages)){
    n <- 1
    df <- tibble(years = ages[i,])
    df <- df[with(df, order(-df$years)), ]
    df <- as.data.frame(df * -1)
    df$sightings<-1
    OLE<-custom_OLE_fun(df, alpha=0.05)
    Output_TE[nrow(Output_TE) + 1,] <- c(OLE$Estimate, OLE$upperCI)
  }
  
  Output_TE <-na.omit(Output_TE)
  Output_TE$Cul <- "x"
  
  Output_TE$Estimate<- Output_TE$Estimate * -1
  
  Output_TE <- as.data.table(Output_TE)
  return(Output_TE)
  #list(Output_TE, L)
}
  

## Function to estimate the origin time (start of an industry) from resampling:
## A resampling procedure (n = 10,000 iterations) is incorporated within the function to account for dating uncertainty by drawing random samples 
## from a normal distribution defined by the mean age and standard deviation of each dated context.
T_origin <- function(data) 
{
  Output_O <- data.frame("Estimate" = c(NA),
                         "upperCI" = c(NA))
  
  grid <- seq(2, 30000, by = 1)
  L <- cal_lik_matrix(data, grid, 'cal')
  
  set.seed(get_seed())
  ages <- draw_cal_ages(L, grid, nsim = 5000) 
  
  for (i in 1:nrow(ages)){
    n <- 1
    df <- tibble(years = ages[i,])
    df <- df[with(df, order(-df$years)), ]
    df <- as.data.frame(df)
    df$sightings<-1
    OLE<-custom_OLE_fun(df, alpha=0.05)
    Output_O[nrow(Output_O) + 1,] <- c(OLE$Estimate, OLE$upperCI)
  }
  
  
  Output_O <- na.omit(Output_O)
  Output_O$Cul <- "x"
  
  Output_O <- as.data.table(Output_O)
  return(Output_O)
}

