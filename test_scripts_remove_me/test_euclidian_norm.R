library(hlikelsm)
library(igraph)

set.seed(42)
sigma = 1.6
n_samples = 100
intercept_function = function(n) {
  return(qlogis( log(n) / n))
}
intercept = (1 / 4) * intercept_function(n)
beta = c(-1.2, 0.4, 4.0, 0, -0.49, 1.1, 0.3, -0.2, 0)
dim_latent = 2
z_sampler = create_z_sampler_spherical_normal(
  dim_latent = dim_latent,
  sigma = sigma
)
similarity = "euclidean_norm"
test_data = rlsm(
  n_samples = n_samples,
  z_sampler = z_sampler,
  intercept = intercept,
  beta = beta,
  similarity = similarity
)
plot(test_data)
log(n_samples) / n_samples
ecount(test_data$graph) / (choose(n_samples, 2))
y = as_adjacency_matrix(test_data$graph)
system.time(
  lsm_result <- fit_lsm(
    test_data$x,
    z_distribution = list(name = "spherical_normal", dim_latent = dim_latent),
    similarity = similarity,
    intercept_function = intercept_function,
    y,
    max_iterations = 20,
    n_initializations = 1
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
  vertex.size = 5,
  layout = procrustes_solution$a,
  main = "True Z"
)
plot(
  test_data$graph,
  vertex.size = 5,
  layout = procrustes_solution$b,
  main = "Estimated Z Procustes"
)


par(mfrow = c(1, 1))
convergence_plot(lsm_result, parameter = "beta", true_value = beta)
convergence_plot(lsm_result, parameter = "intercept", true_value = intercept)
convergence_plot(lsm_result, parameter = "z")

convergence_plot(lsm_result, parameter = "beta")
convergence_plot(lsm_result, parameter = "intercept")
