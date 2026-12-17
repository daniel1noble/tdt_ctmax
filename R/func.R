#Tree checks function
tree_checks <- function(data, tree, dataCol, type = c("checks", "prune")){
  type = match.arg(type)
  # How many unique species exist in data and tree
  Numbers <- matrix(nrow = 2, ncol = 1)
  Numbers[1,1] <- length(unique(data[,dataCol]))
  Numbers[2,1] <- length(tree$tip.label)
  rownames(Numbers)<- c("Species in data:", "Species in tree:")
  # Missing species or species not spelt correct
  species_list1= setdiff(sort(tree$tip.label), sort(unique(data[,dataCol])))
  species_list2= setdiff(sort(unique(data[,dataCol])), sort(tree$tip.label) )
  if(type == "checks"){
    return(list(SpeciesNumbers = data.frame(Numbers),
                Species_InTree_But_NotData=species_list1,
                Species_InData_But_NotTree=species_list2))
  }
  if(type == "prune"){
    if(length(species_list2) >=1) stop("Sorry, you can only prune a tree when you have no taxa existing in the data that are not in the tree")
    return(ape::drop.tip(tree, species_list1))
  }
}


#' @title TDT Curve Calculation
#' @description This function calculates the slope and CTmax from a TDT curve fit using a linear regression
#' @param data A dataframe containing the data  
#' @return A data frame containing the slope and CTmax
#' @export 
tdt_calc <- function(data){

  # Fit a linear regression to the data
      fit <- lm(log10(t_coma) ~ assay_temp, data = data)
  
  # Extract the slope and CTmax
   slope <- -1/fit$coefficients[2]
   CTmax <- -coef(fit)[1] / coef(fit)[2]
  
  # Return the slope and CTmax
    return(data.frame(z = slope, CTmax = CTmax))

}

#' @title extract_blups
#' @description This function extracts the BLUPs from a mixed model. Columns of both matrices are named by species and are in the same order, so `phy + spp` adds the two effects of the same species.
#' @param sol A matrix containing the BLUPs
#' @param trait A string. The trait to be analysed.
#' @return A list containing the phylogenetic BLUPs and the species BLUPs (`spp` is NULL when the model has no species effect, e.g., one row per species)
extract_blups <- function(sol, trait){
  animal  <- paste0("trait", trait, ".animal.")
  species <- paste0("trait", trait, ".species.")

  phy <- sol[, grepl(animal, colnames(sol), fixed = TRUE), drop = FALSE]
  phy <- phy[, !grepl("Node", colnames(phy), fixed = TRUE), drop = FALSE] # drop internal (ancestral) nodes
  colnames(phy) <- sub(animal, "", colnames(phy), fixed = TRUE) # column names become species names

  spp <- sol[, grepl(species, colnames(sol), fixed = TRUE), drop = FALSE]
  if (ncol(spp) == 0) return(list(phy = phy, spp = NULL))
  colnames(spp) <- sub(species, "", colnames(spp), fixed = TRUE)

  # MCMCglmm orders the phylogenetic effects by the tree and the species effects alphabetically (factor levels). Matrix addition is by position, so put the species effects in the phylogenetic order before anyone adds them.
  spp <- spp[, match(colnames(phy), colnames(spp)), drop = FALSE]
  stopifnot(identical(colnames(phy), colnames(spp)))

  return(list(phy = phy, spp = spp))

}
  

#' @title predict_accuracy
#' @description This function calculates the accuracy of the model predictions compared to the data where we know the actual values
#' @param data A dataframe containing the data
#' @param blups A list containing the phylogenetic BLUPs and the species BLUPs
#' @param trait The trait to be analysed. Note that this is not a string, but the name of the trait
#' @return A data frame containing the actual and predicted values for a given trait
predict_accuracy <- function(data, blups, trait){
  # Get actual data. Note that we have species replicated multiple times. Stick to among species level so need to average the replicate populations of a given species. BLUPs are only estimated for a single species. 

  known <- data %>% filter(!is.na({{trait}})) %>% dplyr::select(species, {{trait}}) %>% group_by(species) %>% summarise(trait = mean({{trait}}))
  
  # Get estimated data
    est <- apply(blups, 2, function(x) median(x))
    est <- est[which(colnames(blups) %in% known$species)]
    est <- data.frame(est)
    est$species <- row.names(est)

  # Join the two
  check <- left_join(known, est, by = "species")

  return(check)
}

#' @title plot_trait_tree
#' @description Plots a circular (fan) phylogeny with one ring of tiles per trait around the tips. A tile takes the trait's colour when the species has at least one observation of that trait, and `missing_col` when it has none (so the model imputes it).
#' @param tree A phylo object. Tip labels must match the species names in `data`.
#' @param data A data frame with one or more rows per species.
#' @param traits Character vector of trait columns in `data`, innermost ring first.
#' @param labels Labels written in the gap of the circle at each ring (character or expressions), innermost first.
#' @param cols Fill colour for each trait when observed.
#' @param missing_col Fill colour when a species has no data for a trait.
#' @param species Name of the species column in `data`.
#' @param cex Size of the tip labels.
#' @param open_angle Angle (degrees) of the gap left in the circle for the ring labels.
#' @param legend_names Trait names used in the key (plain text).
#' @param legend_pos Position of the key, as in `legend()`.
#' @return Invisibly, a logical matrix (species x traits): TRUE where the species has data.
#' @examples
#' \dontrun{
#' plot_trait_tree(tree3, data, traits = c("ctmax", "tdt_z", "cfts"),
#'                 cols = c("#257de0", "#f47230", "#00b894"))
#' }
plot_trait_tree <- function(tree, data, traits, labels = traits, cols,
                            missing_col = "#e3e3e3", species = "species",
                            cex = 0.5, open_angle = 30, legend_names = labels,
                            legend_pos = "topleft"){

  # Which species have at least one observation of each trait, in tip order
  has_data <- sapply(traits, function(tr) tapply(!is.na(data[[tr]]), data[[species]], any))
  has_data <- has_data[tree$tip.label, , drop = FALSE]

  # Ring geometry, in units of tree height
     h <- max(ape::node.depth.edgelength(tree))
  gap0 <- 0.02 * h   # tips to first ring
 width <- 0.055 * h  # radial width of a ring
   gap <- 0.01 * h   # between rings
  ring_in <- gap0 + (seq_along(traits) - 1) * (width + gap) # inner edge of each ring, beyond the tips
  lab_off <- max(ring_in) + width + 0.02 * h
      lim <- (h + lab_off) * 1.35 # room for the tip labels outside the rings

  ape::plot.phylo(tree, type = "fan", open.angle = open_angle, cex = cex, font = 3,
                  label.offset = lab_off, x.lim = c(-lim, lim), y.lim = c(-lim, lim),
                  edge.color = "#666666", edge.width = 0.6, tip.color = "#191919", no.margin = TRUE)

  # Tip angles and radius from the plot just drawn
     pp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
      n <- length(tree$tip.label)
  theta <- atan2(pp$yy[1:n], pp$xx[1:n]) %% (2 * pi)
  r_tip <- max(sqrt(pp$xx[1:n]^2 + pp$yy[1:n]^2))
   half <- min(diff(sort(theta))) / 2 * 0.8 # angular half-width of a tile; 0.8 leaves a thin gap between species

  tile <- function(r0, r1, a, col){
    a <- seq(a - half, a + half, length.out = 20)
    polygon(c(r0 * cos(a), rev(r1 * cos(a))), c(r0 * sin(a), rev(r1 * sin(a))), col = col, border = NA)
  }
  for (k in seq_along(traits)) {
    r0 <- r_tip + ring_in[k]
    for (i in seq_len(n)) tile(r0, r0 + width, theta[i], ifelse(has_data[i, k], cols[k], missing_col))
  }

  # Ring labels in the middle of the gap, written across the ring (tangentially) and never upside down
  st <- sort(theta); d <- diff(c(st, st[1] + 2 * pi)); j <- which.max(d)
  a_gap <- (st[j] + d[j] / 2) %% (2 * pi)
  srt <- (a_gap * 180 / pi - 90) %% 360
  if (srt > 90 && srt < 270) srt <- srt - 180
  for (k in seq_along(traits)) {
    r <- r_tip + ring_in[k] + width / 2
    text(r * cos(a_gap), r * sin(a_gap), labels[[k]], srt = srt, cex = cex * 1.35, col = "#191919")
  }

  # Key: ring colours with the number of species that have data, and the no-data colour
  n_obs <- colSums(has_data)
  key <- c(paste0(legend_names, ": ", n_obs, " of ", n, " species"), "No data (imputed by the model)")
  legend(legend_pos, legend = key, fill = c(cols, missing_col), border = NA, bty = "n",
         cex = cex * 1.5, text.col = "#191919", inset = 0.01)

  invisible(has_data)
}

#' @title phylo_corrs
#' @description This function calculates the phylogenetic correlation between two traits
#' @param vcv A variance covariance matrix
#' @param trait1 The first trait to be analysed
#' @param trait2 The second trait to be analysed
#' @return A vector containing the posterior distribution of the phylogenetic correlation between the two traits
phylo_corrs <- function(vcv, trait1, trait2){
    
    # Grep strings
    animalt1 <- paste0("trait", trait1)
    animalt2 <- paste0("trait", trait2)
    
    # Extract the variance components
    vart1 <- vcv[,grep(paste0(animalt1, ":", animalt1, ".animal"), colnames(vcv))]
    vart2 <- vcv[,grep(paste0(animalt2, ":", animalt2, ".animal"), colnames(vcv))]

    # extract covariance between traits
    cov_name <- paste0(animalt1, ":", animalt2, ".animal")

    # Calculate correlatoon
    r_phylo <- vcv[,cov_name] / sqrt(vart1 * vart2)

    return(r_phylo)
}