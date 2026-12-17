#' Auxiliary function that parses latent information
#'
#' @param random_effects A flag indicating if random effects are present
#' @param similarity The name of the similarity function used
#' @param dim_similarity Dimension of the latent z used in the similarity
parse_latent_information = function(random_effects, similarity, dim_similarity) {
  dim_latent = dim_similarity
  interaction = similarity
  if (is.null(similarity)) {
    interaction = ""
  }
  if (random_effects) {
    interaction = paste0("nre_", interaction)
    dim_latent = dim_latent + 1
    # removes '_' if only random effects are present
    if (interaction == "nre_") {
      interaction = "nre"
    }
  }
  latent_info = list(interaction = interaction, dim_latent = dim_latent)
  return(latent_info)
}
