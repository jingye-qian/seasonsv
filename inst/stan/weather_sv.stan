// Seasonal threshold stochastic volatility model for monthly temperature anomalies.
//   a_t = phi a_{t-1} + exp[(s_m(t) + g_t) / 2] eps_t,      eps_t ~ N(0, 1)
//   g_t = (1 - theta) h + mu1 d_t + theta g_{t-1} + sigma_eta z_t,   z_t ~ N(0, 1)
//   s_m = rho_1 cos(2 pi m / 12) + alpha_1 sin(2 pi m / 12)
//       + rho_2 cos(4 pi m / 12) + alpha_2 sin(4 pi m / 12)   (s_m = 0 if use_seasonality = 0)
//   d_t = 1{a_{t-1} >= monthly 90% quantile of the previous calendar month}
// Priors: phi ~ U(-1, 1); (theta + 1) / 2 ~ Beta(5, 1.5); h ~ N(h_prior_mean, h_prior_sd^2);
//         mu1 ~ N(0, 1); sigma_eta ~ N+(0, 1); rho, alpha ~ N(0, fourier_sd^2).
// The same model and priors as the Monte Carlo; non-centred latent states.

functions {
  vector build_g(vector z, array[] int d, real h, real mu1,
                 real theta, real sigma_eta) {
    int N = rows(z);
    vector[N] g;
    real mu0 = (1 - theta) * h;
    // stationary initialisation of the normal regime
    real stationary_denom = sqrt(fmax((1 - theta) * (1 + theta), 1e-12));
    g[1] = h + sigma_eta / stationary_denom * z[1];
    for (t in 2:N) {
      g[t] = mu0 + mu1 * d[t] + theta * g[t - 1] + sigma_eta * z[t];
    }
    return g;
  }
}

data {
  int<lower=2> N;
  vector[N] a;
  array[N] int<lower=0, upper=1> d;        // d[1] is not used
  matrix[N, 4] X;                          // cos1, sin1, cos2, sin2
  int<lower=0, upper=1> use_seasonality;   // 1: Fourier s_m; 0: s_m = 0
  real<lower=0> fourier_sd;
  real h_prior_mean;                       // log variance of the AR(1) residuals
  real<lower=0> h_prior_sd;
  int<lower=1, upper=N> K;
  array[K] int<lower=2, upper=N> checkpoints;
}

parameters {
  real<lower=-1, upper=1> phi;
  real<lower=-1, upper=1> theta;
  real h;                                  // normal-regime long-run log variance
  real mu1;                                // hot-regime shift
  real<lower=0> sigma_eta;
  vector[2 * use_seasonality] rho;
  vector[2 * use_seasonality] alpha;
  vector[N] z;
}

transformed parameters {
  real mu0 = (1 - theta) * h;
  real<lower=0> sigma2_eta = square(sigma_eta);
}

model {
  vector[N] s = rep_vector(0, N);
  vector[N] g = build_g(z, d, h, mu1, theta, sigma_eta);
  if (use_seasonality == 1) {
    s = X * [rho[1], alpha[1], rho[2], alpha[2]]';
  }
  target += beta_lpdf((theta + 1) / 2 | 5, 1.5);
  h ~ normal(h_prior_mean, h_prior_sd);
  mu1 ~ normal(0, 1);
  sigma_eta ~ normal(0, 1);
  rho ~ normal(0, fourier_sd);
  alpha ~ normal(0, fourier_sd);
  z ~ std_normal();
  // conditional on the first observation
  a[2:N] ~ normal(phi * a[1:(N - 1)], exp(0.5 * (s[2:N] + g[2:N])));
}

generated quantities {
  vector[K] g_check;
  real g_last;
  vector[N] log_variance;                  // s_m(t) + g_t
  {
    vector[N] g = build_g(z, d, h, mu1, theta, sigma_eta);
    vector[N] s = rep_vector(0, N);
    if (use_seasonality == 1) {
      s = X * [rho[1], alpha[1], rho[2], alpha[2]]';
    }
    g_check = g[checkpoints];
    g_last = g[N];
    log_variance = s + g;
  }
}
