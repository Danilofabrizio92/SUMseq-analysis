.run_mofa_reticulate <- function(object, outfile, save_data) {
  
  # sanity checks
  if (!is(object, "MOFA")) stop("'object' has to be an instance of MOFA")
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop("Package \"reticulate\" is required but is not installed.", call. = FALSE)
  }
  
  # Initiate reticulate
  mofa <- import("mofapy2")
  
  # Call entry point
  mofa_entrypoint <- mofa$run.entry_point$entry_point()
  
  # Set data options
  mofa_entrypoint$set_data_options(
    scale_views = object@data_options$scale_views,
    scale_groups = object@data_options$scale_groups,
    center_groups = object@data_options$center_groups,
    use_float32 = object@data_options$use_float32
  )
  
  # Set samples metadata
  if (.hasSlot(object, "samples_metadata")) {
    mofa_entrypoint$data_opts$samples_metadata <- r_to_py(lapply(object@data_options$groups,
                                                                 function(g) object@samples_metadata[object@samples_metadata$group == g,]))
  }
  
  # Set features metadata
  if (.hasSlot(object, "features_metadata")) {
    mofa_entrypoint$data_opts$features_metadata <- r_to_py(unname(lapply(object@data_options$views,
                                                                         function(m) object@features_metadata[object@features_metadata$view == m,])))
  }
  
  # r_to_py will convert a list with a single name to a string,
  # hence those are to be wrapped in `list()`
  maybe_list <- function(xs) {
    if (length(xs) > 1) {
      xs
    } else {
      list(xs)
    }
  }
  
  # Set the data
  mofa_entrypoint$set_data_matrix(
    data = r_to_py( unname(lapply(object@data, function(x) unname( lapply(x, function(y) r_to_py(t(y)) ))) ) ),
    likelihoods = unname(object@model_options$likelihoods),
    views_names = r_to_py(as.list(object@data_options$views)),
    groups_names = r_to_py(as.list(object@data_options$groups)),
    samples_names = r_to_py(lapply(unname(lapply(object@data[[1]], colnames)), maybe_list)),
    features_names = r_to_py(lapply(unname(lapply(object@data, function(x) rownames(x[[1]]))), maybe_list))
  )
  
  # Set covariates
  if (.hasSlot(object, "covariates") && !is.null(object@covariates)) {
    sample_cov_to_py <- r_to_py(unname(lapply(object@covariates, function(x) unname(r_to_py(t(x))))))
    cov_names_2_py <- r_to_py(covariates_names(object))
    mofa_entrypoint$set_covariates(sample_cov_to_py, cov_names_2_py)
  }
  
  # Set model options
  mofa_entrypoint$set_model_options(
    factors     = object@model_options$num_factors,
    spikeslab_factors = object@model_options$spikeslab_factors,
    spikeslab_weights = object@model_options$spikeslab_weights,
    ard_factors       = object@model_options$ard_factors,
    ard_weights       = object@model_options$ard_weights
  )
  
  # Set training options
  mofa_entrypoint$set_train_options(
    iter             = object@training_options$maxiter,
    convergence_mode = object@training_options$convergence_mode,
    dropR2           = object@training_options$drop_factor_threshold,
    startELBO        = object@training_options$startELBO,
    freqELBO         = object@training_options$freqELBO,
    seed             = object@training_options$seed,
    gpu_mode         = object@training_options$gpu_mode,
    gpu_device       = object@training_options$gpu_device,
    verbose          = object@training_options$verbose,
    outfile          = object@training_options$outfile,
    weight_views     = object@training_options$weight_views,
    save_interrupted = object@training_options$save_interrupted
  )
  
  
  # Set stochastic options
  if (object@training_options$stochastic) {
    mofa_entrypoint$set_stochastic_options(
      learning_rate    = object@stochastic_options$learning_rate,
      forgetting_rate  = object@stochastic_options$forgetting_rate,
      batch_size       = object@stochastic_options$batch_size,
      start_stochastic = object@stochastic_options$start_stochastic
    )
  }
  
  # Set mefisto options
  if (.hasSlot(object, "covariates") && !is.null(object@covariates) & length(object@mefisto_options)>1) {
    warping_ref <- which(groups_names(object) == object@mefisto_options$warping_ref)
    mofa_entrypoint$set_smooth_options(
      scale_cov           = object@mefisto_options$scale_cov,
      start_opt           = as.integer(object@mefisto_options$start_opt),
      n_grid              = as.integer(object@mefisto_options$n_grid),
      opt_freq            = as.integer(object@mefisto_options$opt_freq),
      model_groups        = object@mefisto_options$model_groups,
      sparseGP            = object@mefisto_options$sparseGP,
      frac_inducing       = object@mefisto_options$frac_inducing,
      warping             = object@mefisto_options$warping,
      warping_freq        = as.integer(object@mefisto_options$warping_freq),
      warping_ref         = warping_ref-1, # 0-based python indexing
      warping_open_begin  = object@mefisto_options$warping_open_begin,
      warping_open_end    = object@mefisto_options$warping_open_end,
      warping_groups      = r_to_py(object@mefisto_options$warping_groups)
    )
  }
  
  # Build the model
  mofa_entrypoint$build()
  
  # Run the model
  mofa_entrypoint$run()
  
  # Interpolate
  if (.hasSlot(object, "covariates") && !is.null(object@covariates) & length(object@mefisto_options)>1) {
    if(!is.null(object@mefisto_options$new_values)) {
      new_values <- object@mefisto_options$new_values
      if(is.null(dim(new_values))){
        new_values <- matrix(new_values, nrow = 1)
      }
      mofa_entrypoint$predict_factor(new_covariates = r_to_py(t(new_values)))
    }
  }
  
  # Save the model output as an hdf5 file
  mofa_entrypoint$save(outfile, save_data = save_data)
  
}


mofaRunOverview <- function(mofa) {
  x <- plot_variance_explained(mofa, x="view", y="factor", max_r2 = 9)$data
  
  factors <- 1:length(unique(x$factor))
  # make matrix for plotting
  pF <- matrix(nrow = length(unique(x$factor)), ncol = length(unique(x$view)),
               dimnames = list(paste0("Factor",1:length(unique(x$factor))),unique(x$view)))
  for(i in rownames(pF)) {
    for(j in colnames(pF)) {
      pF[i,j] <- x[x$view == j & x$factor == i,"value"]
    }
  }
  
  metaDat <- mofa@samples_metadata[,meta]
  rownames(metaDat) <- mofa@samples_metadata$sample
  
  # factor weights
  f.dt <- do.call(rbind, mofa@expectations$Z)
  
  # cor
  p <- matrix(nrow = ncol(f.dt), ncol = length(meta),
              dimnames = list(colnames(f.dt), colnames(metaDat)))
  
  c <- matrix(nrow = ncol(f.dt), ncol = length(meta),
              dimnames = list(colnames(f.dt), colnames(metaDat)))
  
  metaDat <- metaDat[match(rownames(f.dt), rownames(metaDat)),]
  stopifnot(identical(rownames(f.dt), rownames(metaDat)))
  
  for(col in colnames(metaDat)) {
    if(is.character(metaDat[,col])) {
      metaDat[,col] <- as.numeric(as.factor(metaDat[,col]))
    } else if(is.factor(metaDat[,col])) {
      metaDat[,col] <- as.numeric(metaDat[,col])
    }
  }
  
  for(i in rownames(p)) {
    for(j in colnames(p)) {
      p[i,j] <-  cor.test(f.dt[,i],metaDat[,j])$p.value
    }
  }
  
  for(i in rownames(c)) {
    for(j in colnames(c)) {
      c[i,j] <-  as.numeric(cor.test(f.dt[,i],metaDat[,j])$estimate)
    }
  }
  
  # -log10 pval
  p <- -log10(p)
  
  # cap pval
  p[p > 100] <- 100
  
  # long format
  p <- melt(p)
  colnames(p) <- c("factor","meta","pvalue")
  p$cor <- melt(c)$value
  p$factor <- factor(p$factor, levels = c(paste0("Factor",rev(factors))))
  
  # plot
  col <- cols[["reds"]](pF)
  pVar <- as.ggplot(Heatmap(pF,
                            col = col,
                            row_names_side = "left",
                            row_dend_side = "right",
                            show_column_names = TRUE,
                            cluster_columns = FALSE,
                            cluster_rows = FALSE,
                            column_names_rot = 0,
                            name = "% variance",
                            rect_gp = gpar(col = "black", lwd = 1),
                            border_gp = gpar(col = "black", lty = 1),
                            cell_fun = function(j, i, x, y, w, h, col) {
                              grid.text(round(pF[i, j], digits = 2), x, y)})) +
    ggtitle(paste0("Variance explained by view")) +
    theme(plot.title = element_text(hjust = 0.5))
  
  col <- cols[["BuRd"]]
  pCor <- ggplot(p, aes(meta,factor,fill=cor,size=pvalue)) + geom_point(pch = 21) +
    scale_size(name = "-log10(padj)") +
    scale_fill_gradient2(low = col[1],mid=col[2],high=col[3], name = "Pearson\ncor.") +
    theme_minimal() + theme(axis.text = element_text(color = "black", size = 12)) +
    xlab("") + ylab("") + ggtitle("Pearson cor. between\nlatent factors and metadata")
  
  return(pVar + pCor + plot_layout(widths = c(1,1.3)))
}

