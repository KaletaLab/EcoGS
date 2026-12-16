#' Simulate pairwise metabolic interactions using cobrar
#'
#' Simulates individual and pairwise growth of genome-scale metabolic
#' models using the cobrar package.
#'
#' @param path_to_models Path to a directory containing metabolic models
#'   in SBML (.xml) format. At least two models are required.
#' @param cores Number of parallel worker processes. Defaults to 1.
#' @param save_pair Logical indicating whether joined models, reaction
#'   fluxes and potential cross-feeding information should be saved
#'   as individual RDS files. Defaults to FALSE.
#'
#' @details
#' Individual growth rates are calculated using flux balance analysis
#' (FBA). Pairwise community models are constructed using cobrar and
#' simulated using parsimonious flux balance analysis.
#'
#' Flux-to-biomass coupling is applied with coupling parameters
#' cpl_c = 400 and cpl_u = 1e-6.
#'
#' Growth rates are returned as NA when optimisation is unsuccessful
#' or an optimal solution is not obtained.
#'
#' Both organisms are considered to grow in a pair when their respective
#' growth rates are at least 1e-6.
#'
#' Potential cross-feeding is identified when one organism secretes
#' a metabolite and the other consumes the same metabolite, using
#' a flux threshold of 1e-6. Cross-feeding detection currently assumes
#' ModelSEED-style extracellular exchange reaction identifiers.
#'
#' @return A list containing two data frames:
#' \describe{
#'   \item{growth_in_pairs}{Pairwise growth rates, potential cross-feeding
#'   metabolites, optimisation status and an indicator of whether both
#'   organisms grew.}
#'   \item{single_growth}{Individual model names, growth rates and
#'   optimisation status.}
#' }
#'
#' @export
metabolic_interactions_with_cobrar <-
function(path_to_models, cores = 1, save_pair = FALSE) {
  `%dopar%` <- foreach::`%dopar%`
  model_files <- list.files(path_to_models, pattern = "\\.xml$", full.names = TRUE)
  if(length(model_files) < 2) stop("At least two xml models are required.")
  model_names <- tools::file_path_sans_ext(basename(model_files))

  i <- NULL
  cl <- parallel::makeCluster(cores)
  on.exit({parallel::stopCluster(cl); foreach::registerDoSEQ()}, add = TRUE)
  parallel::clusterCall(cl, function(paths) .libPaths(paths), .libPaths())
  doParallel::registerDoParallel(cl)
  parallel::clusterExport(cl, c("model_files","model_names"), envir = environment())

  data_growth_alone <- foreach::foreach(i = seq_along(model_files), .combine = rbind) %dopar% {
    mod <- cobrar::readSBMLmod(model_files[i])
    sol <- cobrar::fba(mod)
    growth <- if(sol@ok == 0 && sol@stat == 5) sol@obj else NA_real_
    data.frame("Model name" = model_names[i], "Biomass_rate_alone" = growth, "Optimisation_status" = sol@stat)
  }

  total_combinations <- t(utils::combn(seq_along(model_files), 2))
  parallel::clusterExport(cl, c("model_files","model_names","total_combinations","save_pair"), envir = environment())

  data_growth_pairs <- foreach::foreach(i = seq_len(nrow(total_combinations)), .combine = rbind) %dopar% {
    mycomb <- total_combinations[i,]
    mod1 <- cobrar::readSBMLmod(model_files[mycomb[1]])
    mod2 <- cobrar::readSBMLmod(model_files[mycomb[2]])
    cmod <- cobrar::joinModels(list(mod1, mod2))
    cmod <- cobrar::fluxBMCoupling(cmod, cpl_c = 400, cpl_u = 1e-6)
    sol <- cobrar::pfbaHeuristic(cmod)
    BMrxn <- cobrar::guessBMReaction(cmod)
    bm1 <- BMrxn[grepl("^M1_", BMrxn)]
    bm2 <- BMrxn[grepl("^M2_", BMrxn)]
    if(length(bm1) != 1 || length(bm2) != 1) stop("Expected one biomass reaction per model.")
    growth <- if(sol@ok == 0 && sol@stat == 5) sol@fluxes[cobrar::react_pos(cmod, c(bm1, bm2))] else c(NA_real_, NA_real_)
    both_grew <- if(anyNA(growth)) NA else all(growth >= 1e-6)

    dfCF <- data.frame(exrxn = cmod@react_id[grepl("^M[12]_EX_cpd[0-9]+_e0$", cmod@react_id)])
    dfCF$model <- substr(dfCF$exrxn, 1, 2)
    dfCF$cpd <- sub("_e0$", "", sub("^M[12]_EX_", "", dfCF$exrxn))
    dfCF$rxnname <- cmod@react_name[cobrar::react_pos(cmod, dfCF$exrxn)]
    dfCF$flux <- if(sol@ok == 0 && sol@stat == 5) sol@fluxes[cobrar::react_pos(cmod, dfCF$exrxn)] else rep(NA_real_, nrow(dfCF))
    dfCF_M1 <- dfCF[dfCF$model == "M1", c("cpd", "rxnname", "flux")]
    dfCF_M2 <- dfCF[dfCF$model == "M2", c("cpd", "rxnname", "flux")]
    crossfeed <- merge(dfCF_M1, dfCF_M2, by = "cpd", suffixes = c(".M1", ".M2"))
    crossfeed_M1_M2 <- crossfeed[which(crossfeed$flux.M1 > 1e-6 & crossfeed$flux.M2 < -1e-6), ]
    crossfeed_M2_M1 <- crossfeed[which(crossfeed$flux.M2 > 1e-6 & crossfeed$flux.M1 < -1e-6), ]

     if(save_pair) {
      all_fluxes <- data.frame(REACTION_ID = cmod@react_id, REACTION_NAME = cmod@react_name, REACTION_FLUX = if(sol@ok == 0 && sol@stat == 5) sol@fluxes else rep(NA_real_, length(cmod@react_id)))
      list_internal <- list(joined_model = cmod, common_exchange_reactions = crossfeed$cpd, all_fluxes = all_fluxes, fluxes_from_M1_to_M2 = crossfeed_M1_M2, fluxes_from_M2_to_M1 = crossfeed_M2_M1)
      saveRDS(list_internal, paste0(paste(model_names[mycomb], collapse = "_+_"), ".RDS"))
    }

        data.frame(Model_1 = model_names[mycomb[1]], Model_2 = model_names[mycomb[2]], Model_1_Growth = growth[1], Model_2_Growth = growth[2], Interaction_from_M1_to_M2_IDs = paste(crossfeed_M1_M2$cpd, collapse = ", "), Interaction_from_M1_to_M2_Names = paste(crossfeed_M1_M2$rxnname.M1, collapse = ", "), Interaction_from_M2_to_M1_IDs = paste(crossfeed_M2_M1$cpd, collapse = ", "), Interaction_from_M2_to_M1_Names = paste(crossfeed_M2_M1$rxnname.M2, collapse = ", "), Optimisation_status = sol@stat, Both_Grew = both_grew)
  }

  list(growth_in_pairs = data_growth_pairs, single_growth = data_growth_alone)
}
