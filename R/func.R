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
#' @description This function calculates the slope (z) and the static CTmax at a reference exposure time from a TDT curve fit using a linear regression of log10 knockdown time on temperature
#' @param data A dataframe containing the data, with columns `t_coma` (knockdown time, minutes) and `assay_temp` (°C)
#' @param t_ref Reference exposure time, in the units of `t_coma`. The default (1) gives the intercept CTmax at log10(time) = 0; 60 gives the static CTmax for a 1-h exposure.
#' @return A data frame containing z and CTmax at `t_ref`
#' @export
tdt_calc <- function(data, t_ref = 1){

  # Fit a linear regression to the data
      fit <- lm(log10(t_coma) ~ assay_temp, data = data)
       b0 <- unname(coef(fit)[1])
       b1 <- unname(coef(fit)[2])

  # z is the temperature change that changes knockdown time tenfold; CTmax is the temperature at which knockdown takes t_ref
    return(data.frame(z = -1 / b1, CTmax = (log10(t_ref) - b0) / b1))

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
#' @description This function compares the model's estimates with the data for the species where we know the actual values
#' @param data A dataframe containing the data
#' @param blups A matrix of posterior draws (rows) of each species' estimate (columns named by species)
#' @param trait The trait to be analysed. Note that this is not a string, but the name of the trait
#' @return A data frame with the actual value (`trait`) and the posterior median (`est`) and 95% HPD interval (`lower`, `upper`) of each species' estimate
predict_accuracy <- function(data, blups, trait){
  # Get actual data, averaged within species in case a species has more than one row. BLUPs are only estimated for a single species.
  known <- data %>% filter(!is.na({{trait}})) %>% dplyr::select(species, {{trait}}) %>% group_by(species) %>% summarise(trait = mean({{trait}}))

  # Posterior median and 95% HPD interval of each species' estimate
      b <- as.matrix(blups)[, colnames(blups) %in% known$species, drop = FALSE]
    hpd <- apply(b, 2, function(x) coda::HPDinterval(coda::as.mcmc(x)))
    est <- data.frame(species = colnames(b), est = apply(b, 2, median), lower = hpd[1, ], upper = hpd[2, ])

  # Join the two
  check <- left_join(known, est, by = "species")

  return(check)
}

#' @title plot_trait_tree
#' @description Plots a circular (fan) phylogeny with one ring of tiles per trait around the tips. Each ring has its own hue; a tile's shade shows the species' value (light = low, dark = high, scaled to that trait's range). Species without data for a trait (so the model imputes it) get an empty outlined tile.
#' @param tree A phylo object. Tip labels must match the species names in `data`.
#' @param data A data frame with one or more rows per species.
#' @param traits Character vector of trait columns in `data`, innermost ring first.
#' @param labels Labels written in the gap of the circle at each ring (character or expressions), innermost first.
#' @param cols Base hue for each trait.
#' @param species Name of the species column in `data`.
#' @param cex Size of the tip labels.
#' @param open_angle Angle (degrees) of the gap left in the circle for the ring labels.
#' @param legend_names Trait names (with units) used in the key, plain text.
#' @param legend_digits Decimal places for each trait's range in the key.
#' @param legend_pos "bottomleft" or "topleft" to draw the key inside the tree panel, or "none" to draw it separately with `trait_tree_key()`.
#' @return Invisibly, a list with the species values plotted (`values`, NA = no data) and what `trait_tree_key()` needs to draw the key.
#' @examples
#' \dontrun{
#' plot_trait_tree(tree3, data, traits = c("ctmax", "tdt_z", "cfts"),
#'                 cols = c("#257de0", "#f47230", "#00b894"))
#' }
plot_trait_tree <- function(tree, data, traits, labels = traits, cols,
                            species = "species", cex = 0.5, open_angle = 30,
                            legend_names = labels, legend_digits = rep(1, length(traits)),
                            legend_pos = "bottomleft"){

  # Species mean of each trait, in tip order (NA = no data)
  vals <- sapply(traits, function(tr) tapply(data[[tr]], data[[species]], function(x) if (all(is.na(x))) NA else mean(x, na.rm = TRUE)))
  vals <- vals[tree$tip.label, , drop = FALSE]

  # One sequential ramp per trait: a light tint (low values) through the base hue to a dark shade (high values)
  mix <- function(col, with, p) grDevices::rgb(t((1 - p) * grDevices::col2rgb(col) + p * grDevices::col2rgb(with)), maxColorValue = 255)
  ramps <- lapply(cols, function(cl) grDevices::colorRampPalette(c(mix(cl, "white", 0.75), cl, mix(cl, "black", 0.35)))(101))
  rng <- lapply(seq_along(traits), function(k) range(vals[, k], na.rm = TRUE))
  shade <- function(v, k) ramps[[k]][1 + round(100 * (v - rng[[k]][1]) / diff(rng[[k]]))]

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

  tile <- function(r0, r1, a, col, border = NA){
    a <- seq(a - half, a + half, length.out = 20)
    polygon(c(r0 * cos(a), rev(r1 * cos(a))), c(r0 * sin(a), rev(r1 * sin(a))), col = col, border = border, lwd = 0.5)
  }
  for (k in seq_along(traits)) {
    r0 <- r_tip + ring_in[k]
    for (i in seq_len(n)) {
      if (is.na(vals[i, k])) tile(r0, r0 + width, theta[i], "white", border = "#9a9a9a")
      else tile(r0, r0 + width, theta[i], shade(vals[i, k], k))
    }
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

  key <- list(values = vals, ramps = ramps, range = rng, names = legend_names, digits = legend_digits, n = colSums(!is.na(vals)))
  if (legend_pos == "none") return(invisible(key))

  # Key: per ring (inner first), its name and number of species with data, then a colour bar spanning its range; last, the no-data tile
  usr <- par("usr"); W <- diff(usr[1:2]); H <- diff(usr[3:4]); lcex <- cex * 1.5
   nm <- paste0(legend_names, " (n = ", colSums(!is.na(vals)), ")")
   lo <- sapply(seq_along(traits), function(k) formatC(rng[[k]][1], format = "f", digits = legend_digits[k]))
   hi <- sapply(seq_along(traits), function(k) formatC(rng[[k]][2], format = "f", digits = legend_digits[k]))
   rh <- strheight("M", cex = lcex) * 2.2                          # row height
   bh <- rh * 0.55; bw <- 0.12 * W                                  # colour bar height and width
   x0 <- usr[1] + 0.015 * W
 x_lo <- x0 + max(strwidth(nm, cex = lcex)) + 0.012 * W + max(strwidth(lo, cex = lcex)) # right edge of the low-value labels
x_bar <- x_lo + 0.008 * W
 rows <- length(traits) + 1
y_top <- if (legend_pos == "topleft") usr[4] - 0.015 * H else usr[3] + 0.015 * H + rows * rh
  for (k in seq_along(traits)) {
    y <- y_top - (k - 0.5) * rh
    text(x0, y, nm[k], adj = c(0, 0.5), cex = lcex, col = "#191919")
    text(x_lo, y, lo[k], adj = c(1, 0.5), cex = lcex, col = "#666666")
    xs <- seq(x_bar, x_bar + bw, length.out = 102)
    rect(xs[-102], y - bh / 2, xs[-1], y + bh / 2, col = ramps[[k]], border = NA)
    text(x_bar + bw + 0.008 * W, y, hi[k], adj = c(0, 0.5), cex = lcex, col = "#666666")
  }
  y <- y_top - (rows - 0.5) * rh
  rect(x0, y - bh / 2, x0 + bh, y + bh / 2, col = "white", border = "#9a9a9a", lwd = 0.5)
  text(x0 + bh + 0.008 * W, y, "No data (imputed by the model)", adj = c(0, 0.5), cex = lcex, col = "#191919")

  invisible(key)
}

#' @title trait_tree_key
#' @description Draws the key for `plot_trait_tree(..., legend_pos = "none")` in its own panel, as one row: for each ring (inner first) its name and a colour bar spanning its range, with the number of species with data beneath, then the no-data tile.
#' @param key The list returned invisibly by `plot_trait_tree()`.
#' @param cex Text size.
#' @return Nothing; draws in the current panel.
trait_tree_key <- function(key, cex = 0.85){
  K <- length(key$ramps)
  par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
  w  <- c(rep(0.82 / K, K), 0.18)   # block widths: one per trait, then the no-data tile
  x0 <- c(0, cumsum(w))[1:(K + 1)]
  for (k in seq_len(K)) {
    xl <- x0[k] + 0.01; xr <- x0[k] + w[k] - 0.025
    text(xl, 0.80, key$names[k], adj = c(0, 0.5), cex = cex, col = "#191919")
    text((xl + xr) / 2, 0.18, paste0("n = ", key$n[k]), adj = c(0.5, 0.5), cex = cex, col = "#666666")
    xs <- seq(xl, xr, length.out = 102)
    rect(xs[-102], 0.38, xs[-1], 0.62, col = key$ramps[[k]], border = NA)
    text(xl, 0.18, formatC(key$range[[k]][1], format = "f", digits = key$digits[k]), adj = c(0, 0.5), cex = cex, col = "#666666")
    text(xr, 0.18, formatC(key$range[[k]][2], format = "f", digits = key$digits[k]), adj = c(1, 0.5), cex = cex, col = "#666666")
  }
  xl <- x0[K + 1] + 0.01
  asp <- diff(grconvertX(0:1, "user", "inches")) / diff(grconvertY(0:1, "user", "inches")) # inches per x unit relative to per y unit
  rect(xl, 0.38, xl + 0.24 / asp, 0.62, col = "white", border = "#9a9a9a", lwd = 0.5)       # a square tile as tall as the colour bars
  text(xl, 0.80, "No data", adj = c(0, 0.5), cex = cex, col = "#191919")
  text(xl, 0.18, "(imputed)", adj = c(0, 0.5), cex = cex, col = "#666666")
}

#' @title phylo_corrs
#' @description This function calculates the phylogenetic correlation between two traits
#' @param vcv A variance covariance matrix
#' @param trait1 The first trait to be analysed
#' @param trait2 The second trait to be analysed
#' @return A vector containing the posterior distribution of the phylogenetic correlation between the two traits
phylo_corrs <- function(vcv, trait1, trait2){
    
    # Column names in the VCV (exact names, so "ctmax" never matches "ctmax_1h")
    t1 <- paste0("trait", trait1)
    t2 <- paste0("trait", trait2)

    # Extract the phylogenetic variances and the covariance between traits
    vart1 <- vcv[, paste0(t1, ":", t1, ".animal")]
    vart2 <- vcv[, paste0(t2, ":", t2, ".animal")]
    covar <- vcv[, paste0(t1, ":", t2, ".animal")]

    # Calculate correlation
    r_phylo <- covar / sqrt(vart1 * vart2)

    return(r_phylo)
}
#' @title total_corrs
#' @description This function calculates the correlation between two traits across species, combining the phylogenetic and residual (species-level, non-phylogenetic) covariances
#' @param vcv A variance covariance matrix (the VCV of an MCMCglmm fit with `animal` and `units` terms)
#' @param trait1 The first trait to be analysed
#' @param trait2 The second trait to be analysed
#' @return A vector containing the posterior distribution of the total correlation between the two traits
total_corrs <- function(vcv, trait1, trait2){

    # (Co)variance summed over the phylogenetic and residual levels
    tot <- function(a, b) vcv[, paste0("trait", a, ":trait", b, ".animal")] + vcv[, paste0("trait", a, ":trait", b, ".units")]

    # Calculate correlation
    r_total <- tot(trait1, trait2) / sqrt(tot(trait1, trait1) * tot(trait2, trait2))

    return(r_total)
}

#' @title loso_cv
#' @description Leave-one-species-out cross-validation of the multivariate phylogenetic model. For each species with an observed value of `trait`, the `hold` traits of that species are set to missing, the model is refitted, and the held-out values are predicted from the values MCMCglmm imputes for them (data augmentation, stored in `$Liab` with `pl = TRUE`). The prediction therefore uses the phylogeny and the species' remaining traits, exactly as for a species that truly lacks the data.
#' @param data A data frame with one row per species, an `animal` column matching the tree, and the response columns.
#' @param tree The phylogeny passed to MCMCglmm as the pedigree.
#' @param traits The response columns, in the order used in the model.
#' @param trait The trait whose observed values define the held-out species.
#' @param hold The traits set to missing together for a held-out species (e.g., z and static CTmax, which come from the same TDT curve).
#' @param extra Extra fixed-effect terms appended to `~ -1 + trait` (e.g., a covariate on one trait); covariates must have no missing values.
#' @param prior,nitt,burnin,thin Passed to MCMCglmm.
#' @param cores Number of refits run in parallel (forked; use 1 on Windows).
#' @return A data frame with, for each held-out species and each `hold` trait it has data for: the observed value, the posterior mean prediction and the 95% HPD prediction interval.
loso_cv <- function(data, tree, traits, trait, hold = trait, extra = "", prior, nitt, burnin, thin, cores = 1){

  n    <- nrow(data)
  form <- as.formula(paste0("cbind(", paste(traits, collapse = ", "), ") ~ -1 + trait", extra))
  held <- which(!is.na(data[[trait]]))

  one_fold <- function(i){
    d <- data
    d[i, hold] <- NA
    set.seed(i)
    m <- MCMCglmm::MCMCglmm(form, random = ~us(trait):animal, rcov = ~us(trait):units, pedigree = tree,
                            family = rep("gaussian", length(traits)), prior = prior,
                            nitt = nitt, burnin = burnin, thin = thin, pl = TRUE, verbose = FALSE, data = d)

    # $Liab holds one column per data cell, trait-major: column (k - 1) * n + i is row i of trait k
    stopifnot(ncol(m$Liab) == n * length(traits))
    do.call(rbind, lapply(hold[!is.na(unlist(data[i, hold]))], function(h){
      draws <- m$Liab[, (match(h, traits) - 1) * n + i]
      hpd   <- coda::HPDinterval(coda::as.mcmc(draws))
      data.frame(species = data$species[i], trait = h, observed = data[i, h],
                 predicted = mean(draws), lower = hpd[1], upper = hpd[2])
    }))
  }

  res <- parallel::mclapply(held, one_fold, mc.cores = cores)
  failed <- vapply(res, inherits, logical(1), what = "try-error")
  if (any(failed)) stop("Cross-validation refits failed for: ", paste(data$species[held][failed], collapse = ", "))
  do.call(rbind, res)
}

#' @title cv_summary
#' @description Summarises leave-one-species-out predictions for each trait: correlation between observed and predicted values (with its 95% confidence interval), root-mean-square error, the error of a no-skill baseline that predicts each species from the mean of the other species, the proportional reduction in squared error relative to that baseline, and the coverage of the 95% prediction intervals.
#' @param cv The data frame returned by `loso_cv()` (one or several, row-bound).
#' @return One row per trait.
cv_summary <- function(cv){
  do.call(rbind, lapply(split(cv, cv$trait), function(x){
    ct   <- stats::cor.test(x$observed, x$predicted)
    null <- (sum(x$observed) - x$observed) / (nrow(x) - 1)  # leave-one-out mean of the other species
    mse  <- mean((x$observed - x$predicted)^2); mse0 <- mean((x$observed - null)^2)
    data.frame(trait = x$trait[1], n = nrow(x), r = unname(ct$estimate), r_lower = ct$conf.int[1], r_upper = ct$conf.int[2],
               rmse = sqrt(mse), rmse_null = sqrt(mse0), skill = 1 - mse / mse0,
               coverage = mean(x$observed >= x$lower & x$observed <= x$upper))
  }))
}
