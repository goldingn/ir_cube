// A1 Log-logistic Model + beta-binomial bioassay and hut counts; hut residual non-centred

functions{
  real log_logistic(real x, real b, real a){
    return(1-(1 / (1 + ((1 - x) / b)^(-a))));
  }
}

data{
  int S;
  array[S] int N_b; // Number in bioassay
  array[S] int N_h; // Number in hut trial
  array[S] int X_b; // Number alive in bioassay
  array[S] int X_h; // Number alive in hut trial
  
  // Random effects
  int nsite; 
  array[S] int site; 
  
  int S_test;
  vector[S_test] theta_b_test;
  vector<lower=0, upper=1>[S] rho_b; // fixed beta-binomial ICC of the bioassay, by insecticide
  vector<lower=0, upper=1>[S] rho_h; // fixed beta-binomial ICC of the hut counts: half the bioassay's
}

parameters{
  array[S] real<lower=0, upper=1> theta_b;
  vector[S] z_h; // standardised hut residual (non-centred)
  real<lower=0> b;
  real<lower=0> a;
  real<lower=0> sigma;
  vector[nsite] r_b;
  vector[nsite] r_h;
  real<lower=0> sigma_b;
  real<lower=0> sigma_h;
}

transformed parameters{
 array[S] real theta_h_bar_logit;
 array[S] real theta_h_logit;
 for(i in 1:S)
  theta_h_bar_logit[i] = logit(log_logistic(theta_b[i], b, a));
 for(i in 1:S)
  theta_h_logit[i] = theta_h_bar_logit[i] + sigma * z_h[i]; // = N(theta_h_bar_logit, sigma)
}

model{
  // Likelihood for bioassay
  X_b ~ beta_binomial(N_b, inv_logit(to_vector(logit(theta_b)) + r_b[site]) .* (1 ./ rho_b - 1),
                     (1 - inv_logit(to_vector(logit(theta_b)) + r_b[site])) .* (1 ./ rho_b - 1));
  
  // Likelihood for huts
  X_h ~ beta_binomial(N_h, inv_logit(to_vector(theta_h_logit) + r_h[site]) .* (1 ./ rho_h - 1),
                     (1 - inv_logit(to_vector(theta_h_logit) + r_h[site])) .* (1 ./ rho_h - 1));
  
  // Priors for shape of log-logistic
  b ~ cauchy(0, 1);
  a ~ normal(0, 2);
  
  // Prior for hut survival
  sigma ~ normal(0, 2);
  z_h ~ std_normal(); // theta_h_logit ~ normal(theta_h_bar_logit, sigma)
    
  // Priors for random effects
  r_b ~ normal(0, sigma_b);
  r_h ~ normal(0, sigma_h);
  sigma_b ~ normal(0, 1);
  sigma_h ~ normal(0, 1);
}

generated quantities{
  vector[S_test] theta_h_test;
  vector[S] logLikelihood;
  for(i in 1:S_test)
    theta_h_test[i] = log_logistic(theta_b_test[i], b, a);
  for(i in 1:S)
    logLikelihood[i] = binomial_logit_lpmf(X_b[i]|N_b[i], logit(theta_b[i]) + r_b[site[i]]) + binomial_logit_lpmf(X_h[i]|N_h[i], theta_h_logit[i] + r_h[site[i]]);

}
