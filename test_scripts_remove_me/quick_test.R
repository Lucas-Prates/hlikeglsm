library(hlikelsm)
library(igraph)

n_samples = 100
sigma = 1.6
intercept = - 2 * log(n_samples)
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
  beta = beta,
  similarity = "inner_product"
)
plot(test_data)
y = as_adjacency_matrix(test_data$graph)
lsm_result = fit_lsm(
  test_data$x,
  z_distribution = list(name = "spherical_normal", dim_latent = dim_latent),
  y,
  intercept_function = function(n) {-log(n)},
  max_iterations = 30,
  n_initializations = 3,
  z_initialization = "spectral",
  var_type = "asymp_exact",
  similarity = "inner_product"
)

summary(lsm_result, confint_level = 0.95)
plot(
  lsm_result$convergence_hlikelihood,
  xlab = "Iteration",
  ylab = "hlikehood"
)
plot(lsm_result$z)

