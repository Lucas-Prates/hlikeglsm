### Chi-squared


g = function(t){plogis(t)}
#g = function(t){1 - exp(-exp(t))}
#g = function(t){pnorm(t)}
d = 2
sigma2 = 3
calculate_p = function(mu, n_sim = 1000000) {
  t = 0
  for(i in 1:d){
    z1 = rnorm(n_sim, 0, sqrt(sigma2))
    z2 = rnorm(n_sim, 0, sqrt(sigma2))
    alpha = (z1 - z2)^2
    t = t + alpha
  }
  return(mean(g(mu + t)))
}

k_d = function(d) {
  k = gamma(d / 2) * (2 ** (d/2))
  return(1 / k)
}

calculate_p_integral = function(mu) {
  f = function(t) {
    v = plogis(t) * (((t - mu) / (2 * sigma2)) ** ((d - 2) / 2)) * exp(- t / (4 * sigma2))
    return(v)
  }
  return(integrate(f, mu, 1000)$value * k_d(d) * exp(mu / (4 * sigma2)) / (2 * sigma2))
}

calculate_p(-1000)
calculate_p_integral(-1000)

d = 2
grid = seq(1e2, 1e3, 1e1)
#p = unlist(lapply(-grid, calculate_p))
p = unlist(lapply(-grid, calculate_p_integral))
ratio = p / plogis(- grid / (4 * sigma2))
plot(grid, ratio, xlab = "mu")

### Normal


g = function(t){plogis(t)}
#g = function(t){1 - exp(-exp(t))}
#g = function(t){pnorm(t)}
theta = 100
sigma2 = 10

calculate_p_integral = function(mu) {
  f = function(t) {
    v = g(t + mu) * dnorm(t, theta, sqrt(sigma2))
    return(v)
  }
  return(integrate(f, -100, 100)$value)
}

calculate_p_integral(-700)
grid = seq(1e1, 7 * 1e2, 1e1)
p = unlist(lapply(-grid, calculate_p_integral))
denominator = plogis(-grid) * exp(theta + (sigma2 / 2)) * 2
ratio = p / denominator
plot(grid, ratio, xlab = "mu")

