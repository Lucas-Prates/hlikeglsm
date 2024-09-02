fit_lsm = function(
  X, # node covariates array with nodes by rows and variables by columns
  Y, # adjacency matrix
  dim_latent = 2, # latent space dimension
  link = "logit", # link function used to compute the probabilities
  initialization_method = "random", # initialization method
  n_initializations = 1, # number of different initializations
  n_iterations = 10, # number of iterations in update step
  Z_initialization_sd = runif(n_initializations, 0.1, 1), # Z's are initialized with a MVN(0, sd)
  Z_norm_threshold = sqrt(qlogis(0.999)), # Truncation threshold applied on the updates of Z
  model_return = "best", # can be "best" or "all"
  max_step_norm = 0.5,
  verbose = TRUE
){

  regression_data = build_regression_data(
    n_samples,
    X,
    Y
  )
  best_loglike = -Inf
  best_model_index = NULL
  trace_best_loglike = numeric(n_initializations)
  lsm_objects_list = list()
  
  #initial_parameters = glm(regression_data$Y_regression_vector ~ regression_data$X_regression_matrix, family = binomial())
  #beta = initial_parameters$coefficients[2:(length(initial_parameters$coefficients))]
  #intercept = initial_parameters$coefficients[1]
  if(initialization_method == "mds"){
    Z = cmdscale(dist(Y))
    Z_regression_vector_mds = build_Z_regression_vector(n_samples, Z)
    mds_factor_vector = seq(1 / n_initializations, 1, 1 / n_initializations)
  }
  if(initialization_method == "test"){
    beta = a$parameters$beta
    intercept = a$parameters$intercept
    Z = a$Z
    n_initializations = 1
  }
  for(i in 1:n_initializations){
    ### Initialization
    if(initialization_method == "test"){
      Z_regression_vector = build_Z_regression_vector(n_samples, Z)
    }
    if(initialization_method == "random"){
      Z = matrix(
        rnorm(
          n_samples * dim_latent, 
          0, 
          Z_initialization_sd
        ), 
      nrow = n_samples)
      #Z = Z_initialization_sd * (Z / apply(Z, 1, function(x){norm(x, "2")}))
      Z_regression_vector = build_Z_regression_vector(n_samples, Z)
      
    }
    
    # initialize regression parameters by estimation
    if(initialization_method == "mds"){
      mds_factor = mds_factor_vector[i]
      Z_regression_vector = mds_factor * Z_regression_vector_mds
    }
    update_beta_info = update_beta_lsm(
      X = regression_data$X_regression_matrix,
      Y = regression_data$Y_regression_vector,
      Z_regression_vector = Z_regression_vector,
      initial_beta = NULL,
      initial_intercept = NULL,
      link = link
    )
    
    if(initialization_method != "test"){
      beta = update_beta_info$beta
      intercept = update_beta_info$intercept
    }
    ###
    
    ### Estimation step
    lsm_object_iteration = estimate_lsm(
      n_iterations = n_iterations,
      n_samples = n_samples,
      X = regression_data$X_regression_matrix,
      Y = regression_data$Y_regression_vector,
      regression_data$node_indices_matrix,
      initial_Z = Z,
      initial_beta = beta,
      initial_intercept = intercept,
      link = link,
      Z_norm_threshold = Z_norm_threshold,
      n_initializations = n_initializations,
      current_initialization = i,
      max_step_norm = max_step_norm,
      verbose = verbose
    )
    class(lsm_object_iteration) = "lsm"
    ###
    lsm_objects_list[[i]] = lsm_object_iteration
    if(best_loglike < lsm_object_iteration$loglike){
      best_loglike = lsm_object_iteration$loglike
      best_model_index = i
    }
    trace_best_loglike[i] = best_loglike
  }  
  if(model_return == "best"){
    lsm_object = lsm_objects_list[[best_model_index]]
    lsm_object$trace_best_loglike = trace_best_loglike
    return(lsm_object)
  }
  if(model_return == "all"){
    return(lsm_objects_list)
  }
}

lsm_df = function(n_samples, d, p){
  df = choose(n_samples, 2) - (n_samples * d) - p - 1
  return(df)
}



