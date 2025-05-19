library(hlikelsm)
library(igraph)

sigma = 1.6
n_samples = 50
#intercept = - 3 * (log(n_samples) - log(log(n_samples)))
intercept = - 3
beta = c(-1.2, 0.4, 4.0, 0, -0.49, 1.1, 0.3, -0.2, 0)
dim_latent = 2
z_sampler = create_z_sampler_spherical_normal(
  dim_latent = dim_latent,
  sigma = sigma
)
test_data = rlsm(
  n_samples = n_samples,
  z_sampler = z_sampler,
  intercept = intercept,
  beta = beta
)
plot(test_data)
y = as_adjacency_matrix(test_data$graph)
lsm_result = fit_lsm(
  test_data$x,
  z_distribution = list(name = "spherical_normal", dim_latent = dim_latent),
  y,
  max_iterations = 30,
  n_initializations = 3,
  var_type = "asymp_exact"
)

summary(lsm_result, confint_level = 0.95)
plot(
  lsm_result$convergence_hlikelihood,
  xlab = "Iteration",
  ylab = "hlikehood"
)
plot(lsm_result$z)

