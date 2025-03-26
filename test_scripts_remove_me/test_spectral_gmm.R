library(hlikelsm)
library(igraph)

n_samples = 150
intercept = - 10
beta = 5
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

x_sampler = function(n_samples){
  communities = sample(c(1, 2), n_samples, replace = TRUE)
  x = array(
    0,
    dim = c(n_samples, n_samples, 1)
  )
  for (i in 1:n_samples) {
    for (j in 1:n_samples) {
      if (communities[i] == communities[j]) {
        x[i, j, 1] = 1
      }
    }
  }
  x_info = list(
    x = x,
    parameters = communities
  )
  return(x_info)
}

test_data = rlsm(
  n_samples = n_samples,
  z_sampler = z_sampler,
  x_sampler = x_sampler,
  intercept = intercept,
  beta = beta
)
plot(test_data)
plot(
  test_data$graph,
  vertex.label = test_data$metadata$z_parameters$communities,
  vertex.color = test_data$metadata$x_parameters
)
y = as_adjacency_matrix(test_data$graph)
graph_laplacian = laplacian_matrix(test_data$graph)
graph_eigen = eigen(graph_laplacian)
graph_eigen$values = rev(graph_eigen$values)
graph_eigen$vectors = graph_eigen$vectors[, n_samples:1]
initial_z = graph_eigen$vectors[, 2:3]
plot(
  initial_z,
  col = test_data$metadata$x_parameters,
  xlab = "Z1",
  ylab = "Z2",
  main = "Initial Z from spectral init",
  pch = test_data$metadata$z_parameters$communities
)
lsm_result = fit_lsm(
  test_data$x,
  z_distribution = list(name = "gmm", dim_latent = dim_latent, n_groups = 2),
  y,
  max_iterations = 40,
  n_initializations = 5,
  initial_z = initial_z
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
  main = "Fitted Z by LSM Spectral Init"
)
par(mfrow = c(1, 1))
convergence_plot(lsm_result, parameter = "beta", true_value = beta)
convergence_plot(lsm_result, parameter = "intercept", true_value = intercept)
convergence_plot(lsm_result, parameter = "gamma", true_value = sigma)
convergence_plot(lsm_result, parameter = "z")

convergence_plot(lsm_result, parameter = "beta")
convergence_plot(lsm_result, parameter = "intercept")
convergence_plot(lsm_result, parameter = "gamma")
