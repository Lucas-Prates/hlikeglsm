library(lsmml)
library(igraph)

sigma = 1.7
beta = c(-1.2, 0.4, 4.0, 0, -0.49, 1.1, 0.3, -0.2, 0)
intercept = 0.2
z_sampler = create_z_sampler_spherical_normal(
  dim_latent = 2,
  sigma = sigma
)
test_data = rlsm(
  n_samples = 100,
  intercept = intercept,
  beta = beta
)
Y = as_adjacency_matrix(test_data$graph)
lsm_result = fit_lsm(
  test_data$x,
  Y,
  n_iterations = 20,
  n_initializations = 2
)

summary(lsm_result)
diag(lsm_result$beta_var)
lsm_result$eta
lsm_result$predictions
par(mfrow = c(1, 1))
convergence_plot(lsm_result, parameter = "beta", true_value = beta)
convergence_plot(lsm_result, parameter = "intercept", true_value = intercept)
convergence_plot(lsm_result, parameter = "gamma", true_value = sigma)
convergence_plot(lsm_result, parameter = "z")

convergence_plot(lsm_result, parameter = "beta")
convergence_plot(lsm_result, parameter = "intercept")
convergence_plot(lsm_result, parameter = "gamma")

diag(lsm_result$beta_var)
