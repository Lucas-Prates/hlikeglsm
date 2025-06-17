library(hlikelsm)
library(igraph)

sigma = 1.6
n_samples = 150
intercept = - 0.2
beta = c(-1.2, 0.4, 4.0, 0, -0.49, 1.1, 0.3, -0.2, 0)
dim_latent = 2
z_sampler = create_z_sampler_gmm(
  dim_latent = dim_latent,
  n_communities = 2,
  communities_prob = c(0.5, 0.5),
  mu = matrix(
    c(
      2, 0,
      0, 2
    ),
    nrow = 2
  ),
  sigma = c(0.4, 0.2)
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
  z_distribution = list(name = "gmm", dim_latent = dim_latent),
  y,
  max_iterations = 10,
  z_initialization = "spectral"
)

summary(lsm_result, confint_level = 0.99)
plot(
  lsm_result$convergence_hlikelihood,
  xlab = "Iteration",
  ylab = "hlikehood"
)
plot(
  lsm_result$z,
  col = lsm_result$gamma$classification,
  pch = test_data$metadata$z_parameters$communities,
  xlab = "Z1",
  ylab = "Z2",
  main = "Fitted Z by LSM"
)

