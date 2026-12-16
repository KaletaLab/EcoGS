#' Calculate pairwise ratios of ecological relationships
#'
#' Calculates log10-transformed pairwise ratios of ecological relationship
#' frequencies across samples using a configurable pseudocount.
#' Both unweighted and abundance-weighted frequencies are supported.
#'
#' @param relations_table A data frame of ecological relationship frequencies
#'   per sample, obtained from either output table of
#'   \code{\link{relation_per_sample}}.
#' @param pseudocount A positive numeric value added to both frequencies
#'   before calculating their ratio. Defaults to 1e-6.
#'
#' @details
#' The Uncertain category is excluded from the calculations.
#' All remaining ecological categories, including obligatory symbiosis,
#' are used to generate pairwise ratios.
#'
#' Ratios are calculated as log10((a + pseudocount) / (b + pseudocount)).
#' When both frequencies are zero, the ratio is returned as NA.
#' Missing, negative or non-finite frequencies also result in NA.
#'
#' A small pseudocount minimises distortion of positive frequencies.
#' However, ratios involving a zero frequency are sensitive to the
#' chosen pseudocount and should not be interpreted as measured fold changes.
#' Users can adjust the pseudocount according to the frequency scale.
#'
#' @return A data frame of log10-transformed pairwise ecological relationship
#'   ratios, with samples as rows and relationship ratios as columns.
#'   For the seven ecological categories, 21 ratios are generated.
#'
#' @export
relation_ratios <- function(relations_table, pseudocount = 1e-6){

  if(length(pseudocount) != 1 || !is.finite(pseudocount) || pseudocount <= 0) stop("pseudocount must be a positive number.")

  # Exclude uncertain relationships
  relations_table <- as.data.frame(relations_table)
  relations_table$Uncertain <- NULL

  # Generate all pairwise combinations of ecological categories
  column_combinations <- utils::combn(colnames(relations_table), 2)

  # Initialise output data frame
  ratio_names <- apply(column_combinations, 2, paste, collapse = "/")
  relative_relations <- as.data.frame(matrix(NA_real_, nrow = nrow(relations_table), ncol = ncol(column_combinations), dimnames = list(rownames(relations_table), ratio_names)))

  # Calculate pseudocount-adjusted log10 ratios
  for(i in seq_len(ncol(column_combinations))) {
    numerator <- relations_table[[column_combinations[1, i]]]
    denominator <- relations_table[[column_combinations[2, i]]]

    valid <- which(is.finite(numerator) & is.finite(denominator) & numerator >= 0 & denominator >= 0 & (numerator > 0 | denominator > 0))

    relative_relations[valid, i] <- log10(numerator[valid] + pseudocount) - log10(denominator[valid] + pseudocount)
  }

  return(relative_relations)
}
