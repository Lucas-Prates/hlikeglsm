library(lsmml)
library(igraph)

sigma = 0.1
z_sampler = create_z_sampler_gmm(
  n_communities = 1,
  mu = matrix(c(0, 0), nrow = 2),
  sigma = c(sigma)
)
beta = c(-1.2, 0.4, 4.0, 0, -0.49, 1.1, 0.3, -0.2, 0)
intercept = 0.2
test_data = rlsm(
  n_samples = 200,
  z_sampler = z_sampler,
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
lsm_result$beta
lsm_result$gamma
lsm_result$intercept

convergence_plot(lsm_result, parameter = "beta", true_value = beta)
convergence_plot(lsm_result, parameter = "intercept", true_value = intercept)
convergence_plot(lsm_result, parameter = "gamma", true_value = sigma)
convergence_plot(lsm_result, parameter = "z")

convergence_plot(lsm_result, parameter = "beta")
convergence_plot(lsm_result, parameter = "intercept")
convergence_plot(lsm_result, parameter = "gamma")
