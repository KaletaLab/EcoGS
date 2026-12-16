#' Plotting ecological relations
#'
#' Plots the number of model pairs in each ecological relationship category
#' as returned by make_eco_list().
#'
#' @param Eco_list A data frame returned by make_eco_list().
#' @return A frequency table of ecological relationships.
#'   A bar plot is generated as a side effect.
#'
#' @export
plot_relations <- function(Eco_list){
  freq <- table(Eco_list$Relation)
  freq <- sort(freq)

  colors <- c("Uncertain" = "black",
              "Mutualism" = "orange",
              "Neutralism" = "yellow",
              "Competition" = "pink",
              "Commensalism" = "blue",
              "Antagonism" = "red",
              "Amensalism" = "darkgreen",
              "Obligatory symbiosis" = "purple")

  graphics::barplot(freq,
                    main = "Eco relations",
                    xlab = "Categories",
                    ylab = "Frequency",
                    col = colors[names(freq)])

  return(freq)
}