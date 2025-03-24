library(hlikelsm)
library(igraph)

sigma = 1.6
n_samples = 150
intercept = 0.2
beta = c(-1.2, 0.4, 4.0, 0, -0.49, 1.1, 0.3, -0.2, 0)
dim_latent = 2
z_sampler = create_z_sampler_spherical_normal(
  dim_latent = dim_latent,
  sigma = sigma
)
similarity = "euclidian_norm"
test_data = rlsm(
  n_samples = n_samples,
  z_sampler = z_sampler,
  intercept = intercept,
  beta = beta,
  similarity = similarity
)
plot(test_data)
y = as_adjacency_matrix(test_data$graph)
lsm_result = fit_lsm(
  test_data$x,
  z_distribution = list(name = "spherical_normal", dim_latent = dim_latent),
  similarity = similarity,
  y,
  max_iterations = 30,
  n_initializations = 1
)

summary(lsm_result, confint_level = 0.99)
plot(
  lsm_result$convergence_hlikelihood,
  xlab = "Iteration",
  ylab = "hlikehood"
)
plot(lsm_result$z)
par(mfrow = c(1, 1))
convergence_plot(lsm_result, parameter = "beta", true_value = beta)
convergence_plot(lsm_result, parameter = "intercept", true_value = intercept)
convergence_plot(lsm_result, parameter = "gamma", true_value = sigma)
convergence_plot(lsm_result, parameter = "z")

convergence_plot(lsm_result, parameter = "beta")
convergence_plot(lsm_result, parameter = "intercept")
convergence_plot(lsm_result, parameter = "gamma")
