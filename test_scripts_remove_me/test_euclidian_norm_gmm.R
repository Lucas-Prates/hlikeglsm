library(hlikelsm)
library(igraph)

set.seed(42)
n_samples = 90
intercept = -0.5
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
system.time(
  lsm_result <- fit_lsm(
    test_data$x,
    z_distribution = list(name = "gmm", dim_latent = dim_latent, n_groups = 3),
    similarity = similarity,
    y,
    max_iterations = 50,
    n_initializations = 3
  )
)
summary(lsm_result, confint_level = 0.99)
par(mfrow = c(1, 1))
plot(
  lsm_result$convergence_hlikelihood,
  xlab = "Iteration",
  ylab = "h-likelihood"
)
plot(lsm_result$z, xlab = "z1", ylab = "z2")
par(mfrow = c(1, 2))
plot(
  test_data$graph,
  vertex.size = 5,
  layout = lsm_result$z,
  main = "Estimated Z"
)
plot(
  test_data$graph,
  vertex.size = 5,
  layout = test_data$z,
  main = "True Z"
)

procrustes_solution = orthogonal_procrustes_matrices(
  test_data$z,
  lsm_result$z
)
par(mfrow = c(1, 2))
plot(
  test_data$graph,
  vertex.color = test_data$metadata$z_parameters$communities,
  vertex.size = 5,
  layout = procrustes_solution$a,
  main = "True Z"
)
plot(
  test_data$graph,
  vertex.size = 5,
  vertex.color = test_data$metadata$z_parameters$communities,
  layout = procrustes_solution$b,
  main = "Estimated Z Procustes"
)


par(mfrow = c(1, 1))
convergence_plot(lsm_result, parameter = "beta", true_value = beta)
convergence_plot(lsm_result, parameter = "intercept", true_value = intercept)
convergence_plot(lsm_result, parameter = "z")

convergence_plot(lsm_result, parameter = "beta")
convergence_plot(lsm_result, parameter = "intercept")
