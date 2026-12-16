#' Frequency prediction of ecological relationships
#'
#' Calculates the frequency and abundance-weighted frequency of ecological
#' relationships between model pairs present in each sample.
#'
#' @param OTU_table A matrix or data frame containing organism abundances,
#'   with organisms in rows and samples in columns. Row names must
#'   correspond to model names in Eco_list.
#' @param Eco_list A data frame returned by make_eco_list().
#' @param weighing_method Either "min" for using the minimum abundance
#'   of the two interacting organisms (default), or "multi" for using
#'   the product of their abundances.
#'
#' @details
#' Organisms with positive abundance are considered present in a sample.
#' Each model pair is counted once.
#'
#' OTUs not represented in Eco_list are excluded with a warning.
#' Abundances of the remaining organisms are not renormalised.
#'
#' All seven ecological relationship categories and Uncertain are retained
#' in the output, including categories with zero frequency.
#'
#' Samples containing fewer than two represented organisms have zero
#' frequencies across all categories.
#'
#' @return A named list containing:
#' \describe{
#'   \item{relations_per_samp}{A data frame containing the number of model
#'   pairs in each ecological relationship category per sample.}
#'   \item{weighed_relations}{A data frame containing the sum of abundance
#'   weights for each ecological relationship category per sample.}
#' }
#'
#' @export

relation_per_sample <- function(OTU_table, Eco_list, weighing_method = "min") {

  if(!weighing_method %in% c("min", "multi")) stop("weighing_method must be either 'min' or 'multi'.")

  # Exclude OTUs without metabolic models
  model_names <- unique(c(Eco_list$Model_1, Eco_list$Model_2))
  excluded <- setdiff(rownames(OTU_table), model_names)

  if(length(excluded) > 0) {
    warning(length(excluded), " OTUs not represented in Eco_list were excluded.")
  }

  OTU_table <- OTU_table[rownames(OTU_table) %in% model_names, , drop = FALSE]

  # Define ecological relationship categories
  relations <- c("Neutralism", "Commensalism", "Amensalism", "Mutualism", "Competition", "Antagonism", "Obligatory symbiosis", "Uncertain")

  # Initialise output data frames
  relations_per_samp <- as.data.frame(matrix(0, nrow = ncol(OTU_table), ncol = length(relations), dimnames = list(colnames(OTU_table), relations)))
  weighed_relations <- relations_per_samp

  # Match model pairs to OTU table rows
  idx1 <- match(Eco_list$Model_1, rownames(OTU_table))
  idx2 <- match(Eco_list$Model_2, rownames(OTU_table))

  # Calculate ecological relationships per sample
  for(i in seq_len(ncol(OTU_table))) {

    abund <- OTU_table[, i]

    abund1 <- abund[idx1]
    abund2 <- abund[idx2]

    present <- which(abund1 > 0 & abund2 > 0)

    if(length(present) == 0) next

    samp_relations <- Eco_list$Relation[present]

    # Calculate pair weights
    if(weighing_method == "min") {
      weights <- pmin(abund1[present], abund2[present])
    } else {
      weights <- abund1[present] * abund2[present]
    }

    # Count and weigh ecological relationships
    for(relat in relations) {
      ind <- samp_relations == relat
      relations_per_samp[i, relat] <- sum(ind)
      weighed_relations[i, relat] <- sum(weights[ind])
    }
  }

  return(list(relations_per_samp = relations_per_samp, weighed_relations = weighed_relations))
}