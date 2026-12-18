
<!-- README.md is generated from README.Rmd. Please edit that file -->

# hlikeglsm

<!-- badges: start -->

<!-- badges: end -->

# Overview

`hlikeglsm` helps in statistical network analysis by providing
h-likelihood inference functionality for the generalized latent space
model. It allows to simulate from GLSMs, as well as to fit, summarize,
and diagnose the model [Prates et al.](#references).

## Installation

You can install the development version of hlikeglsm from
[GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("Lucas-Prates/hlikeglsm")
```

## Getting Started

A GLSM is statistical model for network data. It measures the effect of
edge covariates on a target network edge information as well as
estimating latent positions and possibly random effects.

We provide an example by analyzing the traditional Lazega’s Lawyers
Advice Network [Lazega E.](#references).

``` r
library(hlikeglsm)
data("lazega_glsm")
```

The `lazega_glsm` object consists of list with three keys: `graph` (the
graph collected by Lazega, as distributed in the ‘sand’ package), `y`
(the adjacency matrix), and `X` (the edge covariates array). Fitting a
GLSM requires only the edge information `y` (can be weights matrix
instead of adjacency matrix) and the covariates array. We fit a GLSM
model and provide a summary of the covariates effects.

``` r
set.seed(42)
covariates_names = c(
  "Exp. Abs. Diff.", "Age Abs. Diff.", "Same Gender", 
  "Same Practice", "Same Office", "Same School"
)
fitted_model = glsm(
  y = lazega_glsm$y,
  X = lazega_glsm$X,
  covariates_names = covariates_names,
  verbose = FALSE,
  similarity = "euclidean"
)
summary(fitted_model)
#> +-------------------------------- glsm summary --------------------------------+
#>   sample size: 36 
#>   dim latent: 2 
#>   link: logit 
#>   interaction: euclidean 
#>   y distribution: bernoulli 
#>   hlikelihood value: -262.5281 
#> +-------------------------- Regression  Coefficients --------------------------+
#>   Coefficient      Estimated value      Sd               Asymp. Conf. Int. 95% 
#> 
#> (Intercept)        -2.2526              0.5219           (-3.2755 ; -1.2296) 
#> Exp. Abs. Diff.    -0.0136              0.0224           (-0.0576 ;  0.0304) 
#> Age Abs. Diff.      0.0367              0.0211           (-0.0046 ;  0.0780) 
#> Same Gender         0.9445              0.3715           ( 0.2163 ;  1.6727) 
#> Same Practice       1.0459              0.2674           ( 0.5218 ;  1.5699) 
#> Same Office         2.2912              0.2767           ( 1.7489 ;  2.8336) 
#> Same School        -0.0176              0.2815           (-0.5694 ;  0.5342) 
#> +------------------------------ Parameters (Z-Y) ------------------------------+
#>   Coefficient      Estimated value    
#> 
#>   Sigma            1.0074             
#> +------------------------------------------------------------------------------+
```

Besides the covariates information, we can also access the latent
variables estimated using the `z_similarity`. They can be used in the
graph layout to aid visualization

``` r
igraph::plot.igraph(
  lazega_glsm$graph,
  layout = fitted_model$z_similarity,
  vertex.size = 3,
  vertex.label = ""
)
```

<img src="man/figures/README-lazega_glsm_layout-1.png" alt="" width="100%" />

Diagnostic tools are also available to access goodness-of-fit.

``` r
plot(
  fitted_model, y = lazega_glsm$y, X = lazega_glsm$X
)
```

<img src="man/figures/README-lazega_diagnostics-1.png" alt="" width="100%" />

## Main Features

### Simulation

We can simulate GLSMs using the `rglsm` function. One of the strengths
of the model is that it can be applied to network problems where the
target variable can have binary, counting, or continuous type.

``` r
sim_data = rglsm(
  n_nodes = 50,
  coefficients = c(-3, 0.8, 0),
  intercept = TRUE,
  random_effects = TRUE,
  y_distribution = "poisson",
  similarity = "inner_product"
)
```

In this case, we simulated from a model with Poisson weights,
considering random effects and inner product similarity (see [Prates et
al.](#references)). Whenever the intercept is true, the first value in
coefficient is considered to be the value of the intercept.

Of course, we can embed the simulated data in a graph framework for
visualization.

``` r
sim_network = igraph::graph_from_adjacency_matrix(
  sim_data$y,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)

igraph::plot.igraph(
  sim_network,
  layout = sim_data$z_similarity,
  vertex.size = 3,
  vertex.label = "",
  edge.width = 0.1 + igraph::E(sim_network) / max(igraph::E(sim_network))
)
```

<img src="man/figures/README-plot_glsm-1.png" alt="" width="100%" />

### Model fitting

The next step is fitting the model. We can control optimization settings
by providing a `glsm_control` object.

``` r
control = glsm_control(
  n_initializations = 10,
  max_iterations = 50,
  z_norm_threshold = 2
)

sim_fitted_model = glsm(
  y = sim_data$y,
  X = sim_data$X,
  control = control,
  random_effects = TRUE,
  y_distribution = "poisson",
  similarity = "inner_product",
  verbose = FALSE
)
```

Since a similarity function and random effects were used, the attribute
`sim_fitted_model$z` contains, on its first column, the random effects,
and on the rest of the coordinates, the latent variables related to the
similarity. The random effects may be accessed directly by the attribute
`sim_fitted_model$nre` (nre stands for “node random effects”), while
`sim_fitted_model$z_similarity` provides the latent variables related to
the similarity.

### Summary and diagnostics

The `summary` function provides basic model metadata, regression
coefficients information (estimated value, standard deviation, and
asymptotic confidence intervals) and nuisance parameters estimates
(parameters associated with the distribution of the latent variables).

``` r
summary(sim_fitted_model, level = 0.99, digits = 3)
#> +-------------------------------- glsm summary --------------------------------+
#>   sample size: 50 
#>   dim latent: 3 
#>   link: log 
#>   interaction: nre_inner_product 
#>   y distribution: poisson 
#>   hlikelihood value: -656.541 
#> +-------------------------- Regression  Coefficients --------------------------+
#>   Coefficient      Estimated value      Sd               Asymp. Conf. Int. 99% 
#> 
#> (Intercept)        -2.699               0.211            (-3.241 ; -2.157)  
#> X1                  0.845               0.082            ( 0.633 ;  1.057)  
#> X2                 -0.056               0.067            (-0.228 ;  0.117)  
#> +------------------------------ Parameters (Z-Y) ------------------------------+
#>   Coefficient      Estimated value    
#> 
#>   Sigma            0.913              
#>   Sigma (NRE)      0.607              
#> +------------------------------------------------------------------------------+
```

The `plot` generic function provides the diagnostic plots. The `what`
argument can be used to show only one of the diagnostic panels, and the
`confidence_band` provides parametric bootstrap Monte Carlo confidence
bands for the residuals.

``` r
plot(
  sim_fitted_model, y = sim_data$y, X = sim_data$X, what = "QQ-residuals",
  confidence_band = TRUE, number_of_repetitions = 100, verbose = FALSE
)
```

<img src="man/figures/README-sim_diagnostics-1.png" alt="" width="100%" />

### Small utilities

Generic functions from linear models, such as `coef`, `vcov`, `confint`,
and `fitted`, can be used directly in the

``` r
print(coef(sim_fitted_model))
#> (Intercept)          X1          X2 
#> -2.69920023  0.84496431 -0.05571117
print(vcov(sim_fitted_model))
#>               [,1]          [,2]          [,3]
#> [1,]  0.0443192325 -0.0048201676  0.0006919353
#> [2,] -0.0048201676  0.0067513915 -0.0001747014
#> [3,]  0.0006919353 -0.0001747014  0.0044747701
print(confint(sim_fitted_model))
#>                 0.025%      0.025%
#> (Intercept) -3.1118145 -2.28658600
#> X1           0.6839202  1.00600838
#> X2          -0.1868205  0.07539811
# fitted value for the edge value between nodes 1 and 2
print(fitted(sim_fitted_model, X = sim_data$X)[1, 2]) 
#> [1] 11.26118
```

## References

Main paper: (insert our paper link :))

Dataset from example: Lazega, E. (2001). The Collegial Phenomenon: The
Social Mechanisms of Cooperation Among Peers in a Corporate Law
Partnership. Oxford University Press
