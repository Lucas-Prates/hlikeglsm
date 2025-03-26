library(hlikelsm)
library(igraph)

n_samples = 300
intercept = - 0.2
beta = c(-1.2, 0.4, 4.0, 0, -0.49, 1.1, 0.3, -0.2, 0)
dim_latent = 2
z_sampler = create_z_sampler_gmm(
  dim_latent = dim_latent,
  n_communities = 3,
  communities_prob = c(0.33, 0.33, 0.34),
  mu = t(matrix(
    c(
      2, 0,
      0, 2,
      -2, 0
    ),
    nrow = 2
  )),
  sigma = c(0.4, 0.2, 0.1)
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
  max_iterations = 20,
  n_initializations = 5
)

summary(lsm_result, confint_level = 0.99)
plot(
  lsm_result$convergence_hlikelihood,
  xlab = "Iteration",
  ylab = "hlikehood"
)
plot(
  lsm_result$z,
  pch = test_data$metadata$z_parameters$communities,
  xlab = "Z1",
  ylab = "Z2",
  main = "Fitted Z by LSM using mispecified (True: GMM | Fitted: Spherical Normal)"
)
par(mfrow = c(1, 1))
convergence_plot(lsm_result, parameter = "beta", true_value = beta)
convergence_plot(lsm_result, parameter = "intercept", true_value = intercept)
convergence_plot(lsm_result, parameter = "gamma", true_value = sigma)
convergence_plot(lsm_result, parameter = "z")

convergence_plot(lsm_result, parameter = "beta")
convergence_plot(lsm_result, parameter = "intercept")
convergence_plot(lsm_result, parameter = "gamma")
