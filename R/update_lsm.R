### TODO: All functions here probably have to be implemented in c++
### for performance purposes, e.g. avoid copying the R lsm_info object.


update_regression_parameters = function(
  lsm_info, 
  X_regression_matrix, 
  Y_regression_vector, 
  Z_regression_vector,
  link
){
  #' Updates beta, intercept and gamma
  glm_model = stats::glm(
    Y_regression_vector ~ X_regression_matrix + Z_regression_vector,
    family = stats::binomial(link = link),
    start = c(lsm_info$intercept, lsm_info$beta, lsm_info$gamma)
  )
  lsm_info$intercept = glm_model$coefficients[1]
  dim_beta = ncol(X_regression_matrix)
  lsm_info$beta = glm_model$coefficients[2:(1 + dim_beta)]
  lsm_info$gamma = glm_model$coefficients[dim_beta + 2]
  return(lsm_info)
}

### Updates Z and C in the same equation
### Does not seem to be working
update_latent = function(
  n_samples,
  lsm_info,
  X,
  Y,
  link_function,
  similarity_function,
  epsilon = 1 / (n_samples * n_samples) # avoid taking the log of a negative number
){
  #' Updates the communities, communities probabilities, Z and Z parameter  s
  node_order = sample(1:n_samples)
  nodes_executed = 0
  for(node in node_order){
    #cat(paste0("\r Progress: ", 100 * (nodes_executed / n_samples), "%"))
    print(table(lsm_info$communities))
    nodes_executed = nodes_executed + 1
    node_community = NULL
    node_Z = NULL
    max_logprob = -Inf
    
    
    
    # gets community and Z with maximum log probability
    for(community_id in 1:lsm_info$n_communities){
      logprob = 0
      #logprob = logprob + log(lsm_info$communities_prob[community_id] + epsilon)
      
      ### Optimize on Z
      conditional_logprob_fZ = create_Y_conditional_logprob_as_a_function_of_Z(
        n_samples,
        node,
        X,
        Y,
        lsm_info,
        link_function,
        similarity_function 
      )
      prob_fZ = function(z){
        prob = compute_Z_log_density(z, lsm_info$mu[community_id, ], lsm_info$sigma[community_id])
        prob = prob + conditional_logprob_fZ(z)
        return(prob)
      }
      
      # fnscale = -1 ensures that optim is maximizing the function
      optim_result = optim(lsm_info$Z[i, ], prob_fZ, control = list(fnscale = -1))
      optimal_function_value = optim_result$value
      ###
      
      logprob = logprob + optimal_function_value
      if(max_logprob < logprob){
        max_logprob = logprob
        node_community = community_id
        node_Z = optim_result$par # Z optimal value
      }
    }
    
    # updates node community, community probability and Z
    lsm_info$Z[node, ] = node_Z 
    old_community = lsm_info$communities[node]
    lsm_info$communities[node] = node_community
    lsm_info$communities_prob[node_community] = lsm_info$communities_prob[node_community] + 1 / n_samples
    lsm_info$communities_prob[old_community] = lsm_info$communities_prob[old_community] - 1 / n_samples
    communities_indices_to_update = unique(old_community, node_community)
    # TODO: There are faster ways to update these parameters!
    lsm_info = update_Z_parameters(lsm_info, communities_indices_to_update)
  }
  return(lsm_info)
}


### First it updates Z then it updates C
update_latent2 = function(
  n_samples,
  lsm_info,
  X,
  Y,
  link_function,
  similarity_function,
  epsilon = 1 / (n_samples * n_samples) # avoid taking the log of a negative number
){
  #' Updates the communities, communities probabilities, Z and Z parameter  s
  node_order = sample(1:n_samples)
  nodes_executed = 0
  for(node in node_order){
    #cat(paste0("\r Progress: ", 100 * (nodes_executed / n_samples), "%"))
    print(table(lsm_info$communities))
    nodes_executed = nodes_executed + 1
    node_Z = NULL
    
    ### Optimize on Z
    conditional_logprob_fZ = create_Y_conditional_logprob_as_a_function_of_Z(
      n_samples,
      node,
      X,
      Y,
      lsm_info,
      link_function,
      similarity_function 
    )
    # fnscale = -1 ensures that optim is maximizing the function
    optim_result = optim(lsm_info$Z[i, ], conditional_logprob_fZ, control = list(fnscale = -1))
    node_Z = optim_result$par
    print(paste0("Node Z = ", node_Z))
    # gets community and Z with maximum log probability
    node_community = NULL
    max_logprob = -Inf
    for(community_id in 1:lsm_info$n_communities){
      logprob = 0
      logprob = logprob + log(lsm_info$communities_prob[community_id] + epsilon)
      
      logprob = logprob + compute_Z_log_density(
        node_Z, 
        lsm_info$mu[community_id, ], 
        lsm_info$sigma[community_id]
      )
      print(paste0("logprob = ",logprob))
      if(max_logprob < logprob){
        max_logprob = logprob
        node_community = community_id
      }
    }
    
    # updates node community, community probability and Z
    lsm_info$Z[node, ] = node_Z 
    old_community = lsm_info$communities[node]
    lsm_info$communities[node] = node_community
    lsm_info$communities_prob[node_community] = lsm_info$communities_prob[node_community] + 1 / n_samples
    lsm_info$communities_prob[old_community] = lsm_info$communities_prob[old_community] - 1 / n_samples
    communities_indices_to_update = unique(old_community, node_community)
    # TODO: There are faster ways to update these parameters!
    #lsm_info = update_Z_parameters(lsm_info, communities_indices_to_update)
  }
  return(lsm_info)
}



update_Z_parameters = function(lsm_info, communities_indices_to_update){
  # TODO: replace this function with one that estimates these parameters using
  # sufficient statistics
  for(i in communities_indices_to_update){
    community_indices = which(lsm_info$communities == i)
    lsm_info$mu[i, ] = apply(lsm_info$Z[community_indices, ], MARGIN = 2, FUN = mean)
    lsm_info$sigma[i] = sd(lsm_info$Z[community_indices, ])
  }
  
  return(lsm_info)
}

