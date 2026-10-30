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


## Function to estimate the extinction time (end of an industry) from resampling:
## A resampling procedure (n = 10,000 iterations) is incorporated within the function to account for dating uncertainty by drawing random samples 
## from a normal distribution defined by the mean age and standard deviation of each dated context.
T_extinction <- function(x) 
{
  Output_TE <- data.frame("Estimate" = c(NA),
                          "upperCI" = c(NA))
  set.seed(123)
  for(i in 1:10000) {                                          
    n <- 1
    func1 <- function(x) rnorm(n, mean = x[1], sd = x[2])
    df<-apply(Dataset[,2:3], 1, FUN = func1)
    df<-as.data.frame(df)
    df <- df[with(df, order(-df)), ]
    df<-as.data.frame(df * -1)
    names(df)[names(df) == "df"] <- "years"
    df$sightings<-1
    OLE<-custom_OLE_fun(df, alpha=0.05)
    Output_TE[nrow(Output_TE) + 1,] <- c(OLE$Estimate, OLE$upperCI)
    
  }
  
  #print(mean(Output_TE$Estimate, na.rm=TRUE))
  #print(mean(Output_TE$upperCI, na.rm=TRUE))
  
  Output_TE <-na.omit(Output_TE)
  Output_TE$Cul <- "x"
  
  Output_TE$Estimate<- Output_TE$Estimate * -1
  
  Output_TE <- as.data.table(Output_TE)
  return(Output_TE)
}


## Function to estimate the origin time (start of an industry) from resampling:
## A resampling procedure (n = 10,000 iterations) is incorporated within the function to account for dating uncertainty by drawing random samples 
## from a normal distribution defined by the mean age and standard deviation of each dated context.
T_origin <- function(x) 
{
  Output_O <- data.frame("Estimate" = c(NA),
                         "upperCI" = c(NA))
  
  set.seed(123)
  for(i in 1:10000) {                                          
    n <- 1
    func1 <- function(x) rnorm(n, mean = x[1], sd = x[2])
    df<-apply(Dataset[,2:3], 1, FUN = func1)
    df<-as.data.frame(df)
    df <- df[with(df, order(-df)), ]
    df<-as.data.frame(df)
    names(df)[names(df) == "df"] <- "years"
    df$sightings<-1
    OLE<-custom_OLE_fun(df, alpha=0.05)
    Output_O[nrow(Output_O) + 1,] <- c(OLE$Estimate, OLE$upperCI)
    
  }
  
  #print(mean(Output_O$Estimate, na.rm=TRUE))
  #print(mean(Output_O$upperCI, na.rm=TRUE))
  
  Output_O <-na.omit(Output_O)
  Output_O$Cul <- "x"
  
  Output_O <- as.data.table(Output_O)
  return(Output_O)
}