data {
  int<lower=1> N;
  vector[N] logy;
}

parameters {
  simplex[3] theta;

  real mu1;
  real<lower=0> delta;
  real<lower=0> sigma;
}

transformed parameters {
  real mu2;
  mu2 = mu1 + delta;
}

model {

  // mixture weights
  theta ~ dirichlet(rep_vector(1,3));

  // priors
  mu1 ~ normal(0,5);
  delta ~ normal(0,2);
  sigma ~ exponential(1);



  for (i in 1:N) {

    if (logy[i] == 0) {

      target += log(theta[1]);

    } else {

      target += log(
        theta[2] * exp(normal_lpdf(logy[i] | mu1, sigma)) +
        theta[3] * exp(normal_lpdf(logy[i] | mu2, sigma))
      );

    }
  }
}



// generated quantities {
// 
//   vector[N] p_zero;
//   vector[N] p_low;
//   vector[N] p_high;
// 
//   for (n in 1:N) {
// 
//     if (logy[n] == 0) {
// 
//       p_zero[n] = 1;
//       p_low[n]  = 0;
//       p_high[n] = 0;
// 
//     } else {
// 
//       real log_low;
//       real log_high;
//       real denom;
// 
//       log_low =
//         log(theta[2]) +
//         normal_lpdf(logy[n] | mu1, sigma);
// 
//       log_high =
//         log(theta[3]) +
//         normal_lpdf(logy[n] | mu2, sigma);
// 
//       denom = log_sum_exp(log_low, log_high);
// 
//       p_zero[n] = 0;
//       p_low[n]  = exp(log_low  - denom);
//       p_high[n] = exp(log_high - denom);
//     }
//   }
// }