data {
  int<lower=1> N;
  real<lower=0> y[N];
}



parameters {

  simplex[3] pi;

  real mu1;
  real<lower=0> delta;

  real<lower=0> sigma1;
  real<lower=0> sigma2;
}

transformed parameters {
  real mu2 = mu1 + delta;
}


model {

pi ~ dirichlet(rep_vector(1.0,3));

mu1 ~ normal(0,5);
delta ~ exponential(1);

sigma1 ~ exponential(1);
sigma2 ~ exponential(1);

  for (n in 1:N) {

  if (y[n] == 0) {

    target += log(pi[1]);

  } else {

    target += log_sum_exp(
      log(pi[2]) + lognormal_lpdf(y[n] | mu1, sigma1),
      log(pi[3]) + lognormal_lpdf(y[n] | mu2, sigma2)
    );

  }
}
}



generated quantities {

  vector[N] p_zero;
  vector[N] p_low;
  vector[N] p_high;

  for (n in 1:N) {

    if (y[n] == 0) {

      p_zero[n] = 1;
      p_low[n]  = 0;
      p_high[n] = 0;

    } else {

      real log_low;
      real log_high;
      real denom;

      log_low =
        log(pi[2]) +
        lognormal_lpdf(y[n] | mu1, sigma1);

      log_high =
        log(pi[3]) +
        lognormal_lpdf(y[n] | mu2, sigma2);

      denom = log_sum_exp(log_low, log_high);

      p_zero[n] = 0;
      p_low[n]  = exp(log_low  - denom);
      p_high[n] = exp(log_high - denom);
    }
  }
}