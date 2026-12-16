#' Classify pairwise ecological relationships
#'
#' Classifies ecological relationships between metabolic models based
#' on changes in growth rates between individual and pairwise simulations.
#'
#' @param growth_file A list containing individual and pairwise growth
#'   simulation results, returned by
#'   \code{\link{metabolic_interactions_with_cobrar}}.
#' @param alpha Positive relative growth change threshold used to
#'   distinguish significant changes from neutral responses.
#'   Defaults to 0.05 (5 percent).
#' @param growth_threshold Positive minimum growth rate required for
#'   an organism to be considered growing. Defaults to 1e-6.
#'
#' @details
#' Growth rates below growth_threshold are treated as zero.
#' Relative growth changes are calculated with respect to individual
#' growth rates when these are at least growth_threshold.
#' Absolute relative changes smaller than alpha are considered neutral.
#'
#' For organisms capable of growing independently, ecological
#' relationships are classified according to their growth responses:
#'
#' \describe{
#'   \item{Neutralism}{Neither organism is affected (0/0).}
#'   \item{Commensalism}{One organism benefits and the other is
#'   unaffected (+/0).}
#'   \item{Amensalism}{One organism is negatively affected and the
#'   other is unaffected (-/0).}
#'   \item{Mutualism}{Both organisms benefit (+/+).}
#'   \item{Competition}{Both organisms are negatively affected (-/-).}
#'   \item{Antagonism}{One organism benefits while the other is
#'   negatively affected (+/-).}
#'   \item{Obligatory symbiosis}{At least one organism cannot grow
#'   independently, but both organisms grow in the pair.}
#'   \item{Uncertain}{Optimisation is unsuccessful, growth data are
#'   missing, or the growth pattern cannot be assigned to any of
#'   the other ecological categories.}
#' }
#'
#' Ecological classifications represent predicted relationships
#' under the simulated metabolic and environmental conditions.
#'
#' @return A data frame with one row per model pair, containing model
#'   names, individual and pairwise growth rates, absolute and relative
#'   growth changes, pairwise optimisation status and ecological
#'   relationship classification.
#'
#' @export
make_eco_list <-
function(growth_file, alpha = 0.05, growth_threshold = 1e-6) {

  if(length(alpha) != 1 || !is.finite(alpha) || alpha <= 0) stop("alpha must be a positive number.")
  if(length(growth_threshold) != 1 || !is.finite(growth_threshold) || growth_threshold <= 0) stop("growth_threshold must be a positive number.")

  pair_growth <- growth_file[["growth_in_pairs"]]
  single_growth <- growth_file[["single_growth"]]

  # Match individual growth rates to paired models
  idx1 <- match(pair_growth$Model_1, single_growth$Model.name)
  idx2 <- match(pair_growth$Model_2, single_growth$Model.name)

  # Construct ecological interaction data frame
  Eco_list <- data.frame(
    Model_1 = pair_growth$Model_1,
    Model_2 = pair_growth$Model_2,
    Model_1_Growth_Alone = single_growth$Biomass_rate_alone[idx1],
    Model_2_Growth_Alone = single_growth$Biomass_rate_alone[idx2],
    Model_1_Growth = pair_growth$Model_1_Growth,
    Model_2_Growth = pair_growth$Model_2_Growth
  )

  # Set growth rates below the threshold to zero
  growth_cols <- c("Model_1_Growth_Alone", "Model_2_Growth_Alone", "Model_1_Growth", "Model_2_Growth")

  for(col in growth_cols) {
    Eco_list[[col]][which(Eco_list[[col]] < growth_threshold)] <- 0
  }

  # Calculate absolute growth changes
  Eco_list$Model_1_Growth_Change <- Eco_list$Model_1_Growth - Eco_list$Model_1_Growth_Alone
  Eco_list$Model_2_Growth_Change <- Eco_list$Model_2_Growth - Eco_list$Model_2_Growth_Alone

  # Calculate signed relative growth changes
  Eco_list$Model_1_Relative_Change <- ifelse(Eco_list$Model_1_Growth_Alone >= growth_threshold, Eco_list$Model_1_Growth_Change / Eco_list$Model_1_Growth_Alone, NA_real_)
  Eco_list$Model_2_Relative_Change <- ifelse(Eco_list$Model_2_Growth_Alone >= growth_threshold, Eco_list$Model_2_Growth_Change / Eco_list$Model_2_Growth_Alone, NA_real_)

  Eco_list$Optimisation_status <- pair_growth$Optimisation_status
  Eco_list$Relation <- rep("Uncertain", nrow(Eco_list))

  # Identify successful individual and pairwise optimisations
  valid <- which(
    Eco_list$Optimisation_status == 5 &
    single_growth$Optimisation_status[idx1] == 5 &
    single_growth$Optimisation_status[idx2] == 5 &
    stats::complete.cases(Eco_list[, growth_cols])
  )

  # Identify obligatory symbiosis
  obligatory <- valid[
    (Eco_list$Model_1_Growth_Alone[valid] == 0 | Eco_list$Model_2_Growth_Alone[valid] == 0) &
    Eco_list$Model_1_Growth[valid] >= growth_threshold &
    Eco_list$Model_2_Growth[valid] >= growth_threshold
  ]

  Eco_list$Relation[obligatory] <- "Obligatory symbiosis"

  # Identify pairs in which both models grow independently
  independent <- valid[
    Eco_list$Model_1_Growth_Alone[valid] >= growth_threshold &
    Eco_list$Model_2_Growth_Alone[valid] >= growth_threshold
  ]

  # Determine significant positive and negative growth changes
  change1 <- Eco_list$Model_1_Relative_Change[independent]
  change2 <- Eco_list$Model_2_Relative_Change[independent]

  sign1 <- ifelse(abs(change1) < alpha, 0, sign(change1))
  sign2 <- ifelse(abs(change2) < alpha, 0, sign(change2))

  # Classify ecological relationships
  Eco_list$Relation[independent[sign1 == 0 & sign2 == 0]] <- "Neutralism"
  Eco_list$Relation[independent[sign1 + sign2 == 1]] <- "Commensalism"
  Eco_list$Relation[independent[sign1 + sign2 == -1]] <- "Amensalism"
  Eco_list$Relation[independent[sign1 + sign2 == 2]] <- "Mutualism"
  Eco_list$Relation[independent[sign1 + sign2 == -2]] <- "Competition"
  Eco_list$Relation[independent[sign1 * sign2 == -1]] <- "Antagonism"

  return(Eco_list)
}
