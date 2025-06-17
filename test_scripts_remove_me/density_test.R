library(hlikelsm)
library(igraph)

create_similarity_function = function(similarity) {
  switch(
    similarity,
    inner_product = {
      similarity_function = function(zi, zj) {return(zi %*% zj)}
    },
    euclidian_norm = {
      similarity_function = function(zi, zj) {return(- norm(zi - zj, "2") ^ 2)}
    },
    stop("Invalid similarity function! Available functions are
         ('inner_product', 'euclidian_norm') ")
  )
  return(similarity_function)
}

get_observed_eta = function(test_data){
  n = test_data$metadata$n_samples
  beta = test_data$metadata$beta
  observed_eta = numeric(choose(n, 2))
  similarity_function = create_similarity_function(test_data$metadata$similarity)
  current_index = 1
  for(i in 1:n){
    if(i == n){
      break;
    }
    for(j in (i + 1):n){
      observed_eta[current_index] = test_data$x[i, j, ] %*% beta
      observed_eta[current_index] = observed_eta[current_index] + similarity_function(test_data$z[i], test_data$z[j])
      current_index = current_index + 1
    }
  }
  return(observed_eta)
}

cloglog_inv = function(x){
  return(log(-log(1-x)))
}

sigma = 1.6
n_samples = 1000
d_n = function(n){log(n) / n}
r = function(t){log(t)}
#q = function(t){-qlogis(t)}
q = function(t){-cloglog_inv(t)}
intercept = - 2 * max(q(d_n(n_samples)), r(d_n(n_samples)))
#intercept = - 0.2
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
  similarity = "euclidian_norm",
  link = "cloglog"
)
eta = get_observed_eta(test_data)
sim_eta = matrix(rnorm(choose(n_samples, 2) * length(beta)), nrow = choose(n_samples, 2), ncol = length(beta))
sim_eta = sim_eta %*% beta
sim_eta = sim_eta - ((2 * (sigma) ^ 2) * rchisq(choose(n_samples, 2), 2, df = 2))
hist(sim_eta, breaks = 30, col = rgb(1, 0, 0, 0.25))
hist(eta, breaks = 30, col = rgb(0, 0, 1, 0.25), add = T)
plot(test_data)
ecount(test_data$graph)
print(log(n_samples) * n_samples)

hist(eta, breaks = 50, col = rgb(0, 0, 1, 0.25), probability = F)
cloglog = function(mu){1-exp(-exp(mu))}
grid = -intercept + seq(intercept, 0, 0.1)
lines(grid, 150000*cloglog(intercept+grid))


