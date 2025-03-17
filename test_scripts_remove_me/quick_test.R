library(hlikelsm)
library(igraph)

sigma = 1.6
n_samples = 40
#intercept = 0.2
intercept = - 2 * (log(n_samples) - log(log(n_samples)))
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
edge_density(test_data$graph)
sparse_density_value = (n_samples * log(n_samples)) / (choose(n_samples, 2))
print(sparse_density_value)
plot(test_data)
y = as_adjacency_matrix(test_data$graph)
lsm_result = fit_lsm(
  test_data$x,
  z_distribution = list(name = "spherical_normal", dim_latent = dim_latent),
  y,
  max_iterations = 50,
  n_initializations = 3,
  tolerance = 0.0001
)

summary(lsm_result, confint_level = 0.95)
plot(
  lsm_result$convergence_hlikelihood,
  xlab = "Iteration",
  ylab = "hlikehood"
)
par(mfrow = c(1, 1))
convergence_plot(lsm_result, parameter = "beta", true_value = beta)
convergence_plot(lsm_result, parameter = "intercept", true_value = intercept)
convergence_plot(lsm_result, parameter = "gamma", true_value = sigma)
convergence_plot(lsm_result, parameter = "z")

convergence_plot(lsm_result, parameter = "beta")
convergence_plot(lsm_result, parameter = "intercept")
convergence_plot(lsm_result, parameter = "gamma")
