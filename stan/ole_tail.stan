// Bayesian analogue of OLE (Roberts & Solow style) for radiocarbon dates.
//
// Idea: the dates near an endpoint (tau) are a Poisson process on the window
// (tau, x_hi] with Weibull-domain intensity
//     rho(x) = lambda * beta * (x - tau)^(beta - 1),   tau < x <= x_hi
// i.e. P(point within distance d of the endpoint) ~ (d / D)^beta.
// OLE's shape v equals 1 / beta (v = 1 <-> roughly uniform rate near the end).
//
// Each date's true calendar age is latent. It is marginalised over a grid using
// the calibration likelihood L[i, g] (computed in R, any curve / reservoir
// correction), with the intensity integrated analytically over each grid cell
// so the likelihood stays continuous in tau.
//
// The model works on an axis where the endpoint is a LOWER bound
// (x = cal BP for an end date; x = -cal BP for a start date).

data {
  int<lower=1> N;                 // dates inside the tail window
  int<lower=1> G;                 // grid cells inside the window
  matrix<lower=0>[N, G] L;        // calibration likelihood, date i at cell g
  vector[G] a;                    // cell lower edges (x axis)
  vector[G] b;                    // cell upper edges (x axis)
  real x_hi;                      // upper limit of the window
  real tau_lo;                    // lower bound for the endpoint
  real tau_hi;                    // upper bound for the endpoint
  real<lower=0> beta_sd;          // prior sd of log(beta); 0.5 is weakly informative around 1
  real<lower=0> logLam_sd;        // prior sd of log(expected count in window)
}

transformed data {
  real eps = 1e-6;
  real logN = log(N);
}

parameters {
  real<lower=tau_lo, upper=tau_hi> tau;   // endpoint (flat prior on its range)
  real log_beta;                          // log tail shape
  real log_Lambda;                        // log expected number of events in window
}

model {
  real beta = exp(log_beta);
  real W = pow(x_hi - tau, beta);
  // intensity mass per cell (zero for cells entirely below tau)
  vector[G] m = pow(fmax(b - tau, eps), beta) - pow(fmax(a - tau, eps), beta);
  vector[N] S = L * m;

  log_beta   ~ normal(0, beta_sd);
  log_Lambda ~ normal(logN, logLam_sd);

  // Poisson-process likelihood with measurement/calibration marks
  target += N * (log_Lambda - log(W)) + sum(log(S + 1e-300)) - exp(log_Lambda);
}

generated quantities {
  real beta = exp(log_beta);
  real v = exp(-log_beta);        // comparable to OLE's v
  real Lambda = exp(log_Lambda);
}
