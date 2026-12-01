# Shared validation for follow-up analyses using a saved assessment split.
breeding_saved_assessment <- function(trait_output) {
  assessment <- file.path(trait_output, "assessment")
  receipt <- readRDS(gbs_project_path(file.path(assessment, "assessment_completion.rds")))
  trait <- readRDS(gbs_project_path(file.path(trait_output, "trait_selection.rds")))$trait
  split <- breeding_delimited_table(file.path(assessment, "assessment_split.tsv"))
  if (!all(c("sample_id", "fingerprint_group", "source_group", "role") %in% names(split)) ||
      anyNA(split[c("sample_id", "fingerprint_group", "source_group", "role")]) ||
      anyDuplicated(split$sample_id) || any(!split$role %in% c("training", "assessment"))) {
    stop("Invalid saved assessment registry.")
  }
  training <- split$role == "training"
  if (!identical(receipt$training_ids, split$sample_id[training]) ||
      !identical(receipt$assessment_ids, split$sample_id[!training]) ||
      !identical(receipt$phenotype_values_used_to_assign_split, FALSE) ||
      length(intersect(split$fingerprint_group[training], split$fingerprint_group[!training]))) {
    stop("The saved assessment roles disagree or share a fingerprint group.")
  }
  model_dir <- file.path(assessment, "GP")
  model <- breeding_load_model(model_dir)
  if (!identical(model$provenance$outer_test_phenotypes_used, FALSE) ||
      !setequal(model$preprocessing$line_audit$sample_id, receipt$training_ids) ||
      any(!model$training_ids %in% receipt$training_ids)) {
    stop("Follow-up requires an assessment model fitted exclusively on the saved discovery lines.")
  }
  model_receipt <- readRDS(gbs_project_path(file.path(model_dir, "completion.rds")))
  list(model = model, trait = trait, split = split, model_sha256 = model_receipt$model_sha256,
       ids = receipt$assessment_ids)
}

# Experimental XGBoost SNP nomination and separate within-panel confirmation.
breeding_ml_assessment <- function(trait_output) {
  saved <- breeding_saved_assessment(trait_output)
  xgb <- saved$model$models$xgboost
  if (is.null(xgb) || !identical(xgb$training_ids, saved$model$training_ids)) {
    stop("Nomination requires XGBoost fitted exclusively on the saved discovery lines.")
  }
  saved
}

breeding_ml_shap_ranking <- function(learner, z, chunk_rows) {
  if (!nrow(z) || !identical(colnames(z), learner$marker_ids) ||
      any(rownames(z) %in% learner$training_ids)) stop("Invalid XGBoost attribution rows or marker order.")
  booster <- xgboost::xgb.load.raw(learner$fit$serialized_booster)
  total <- setNames(numeric(ncol(z)), colnames(z))
  max_error <- max_fraction <- 0
  for (start in seq.int(1L, nrow(z), by = chunk_rows)) {
    rows <- seq.int(start, min(start + chunk_rows - 1L, nrow(z)))
    dm <- xgboost::xgb.DMatrix(z[rows, , drop = FALSE], nthread = 1L)
    prediction <- as.numeric(stats::predict(booster, dm))
    native <- as.matrix(stats::predict(booster, dm, predcontrib = TRUE, approxcontrib = FALSE))
    if (!identical(dim(native), c(length(rows), ncol(z) + 1L)) ||
        (!is.null(colnames(native)) && !identical(colnames(native)[seq_len(ncol(z))], colnames(z)))) {
      stop("Native TreeSHAP marker or row order differs.")
    }
    audit <- breeding_native_shap_audit(native, prediction)
    if (!all(audit$scale_aware_pass)) stop("Native TreeSHAP reconstruction failed its precision check.")
    max_error <- max(max_error, audit$absolute_residual)
    max_fraction <- max(max_fraction, audit$absolute_residual / audit$allowed_residual)
    total <- total + colSums(abs(native[, seq_len(ncol(z)), drop = FALSE]))
  }
  list(score = total / nrow(z), max_error = max_error, max_tolerance_fraction = max_fraction)
}

breeding_ml_project_pcs <- function(prep, z, n_pcs = 2L, allele_scale = FALSE) {
  # Use the same training-only local LD pruning rule as the structure module.
  map <- prep$markers
  map$ref <- substr(map$alleles, 1L, 1L)
  map$alt <- substr(map$alleles, 3L, 3L)
  dataset <- new_genomic_dataset(prep$training$genotype,
    data.frame(sample_id = prep$training_ids, breeding_material_type = "unknown",
      breeding_material_type_source = "unused_for_pca"), map,
    provenance = list(fractional_dosage_allowed = TRUE))
  training <- prep$training$z
  if (allele_scale) {
    p <- prep$center / 2
    multiplier <- prep$scale / sqrt(2 * p * (1 - p))
    if (any(!is.finite(multiplier))) stop("The discovery panel has an invalid PCA marker scale.")
    training <- sweep(training, 2L, multiplier, "*")
    z <- sweep(z, 2L, multiplier, "*")
  }
  pruned <- ld_prune_structure_markers(dataset, training)$marker_ids
  pca <- stats::prcomp(training[, pruned, drop = FALSE], center = FALSE, scale. = FALSE, rank. = n_pcs)
  if (ncol(pca$rotation) != n_pcs || pca$sdev[n_pcs] <= sqrt(.Machine$double.eps) * pca$sdev[1L]) {
    stop("The discovery panel has too few estimable ancestry PCs.")
  }
  list(training = pca$x, assessment = z[, pruned, drop = FALSE] %*% pca$rotation, markers = pruned)
}

breeding_ml_splines <- function(training, query = training) {
  parts <- lapply(seq_len(ncol(training)), function(j) {
    basis <- splines::ns(training[, j], df = 3L)
    x <- stats::predict(basis, query[, j])
    colnames(x) <- paste0("PC", j, "_spline", seq_len(ncol(x)))
    x
  })
  result <- do.call(cbind, parts)
  rownames(result) <- rownames(query)
  result
}

breeding_ml_fixed_designs <- function(prep, z, split, sample_metadata, covariate_columns, pcs = NULL) {
  pcs <- pcs %||% breeding_ml_project_pcs(prep, z)
  pc <- pcs$assessment
  spline_pc <- breeding_ml_splines(pcs$training, pc)
  ids <- rownames(z)
  recorded <- split[match(ids, split$sample_id), c("sample_id", "source_group"), drop = FALSE]
  if (!is.null(sample_metadata)) {
    metadata <- breeding_metadata(breeding_input_metadata(sample_metadata), ids)
    additional <- setdiff(covariate_columns, "source_group")
    if (!all(additional %in% names(metadata))) stop("A requested trial covariate is missing from metadata.")
    recorded[additional] <- metadata[additional]
  }
  if (!all(covariate_columns %in% names(recorded))) stop("Supply recorded trial covariates in sample_metadata.")
  covariates <- recorded[covariate_columns]
  for (column in names(covariates)) {
    value <- covariates[[column]]
    if (anyNA(value) || any(!nzchar(as.character(value))) ||
        (is.numeric(value) && any(!is.finite(value)))) stop("Incomplete trial covariate: ", column)
    if (!is.numeric(value)) covariates[[column]] <- factor(value)
  }
  varying <- vapply(covariates, function(x) length(unique(x)) > 1L, logical(1L))
  fixed <- matrix(1, nrow(z), 1L, dimnames = list(ids, "(Intercept)"))
  if (any(varying)) {
    fixed <- stats::model.matrix(~ ., covariates[varying])
    rownames(fixed) <- ids
  }
  if (ncol(fixed) > 1L) colnames(fixed)[-1L] <- paste0("trial_", colnames(fixed)[-1L])
  list(primary = cbind(fixed, pc), sensitivity = cbind(fixed, spline_pc),
       pc_markers = pcs$markers, constant_covariates = names(covariates)[!varying])
}

breeding_ml_discovery_response <- function(saved, phenotypes) {
  x <- if (is.character(phenotypes)) breeding_delimited_table(phenotypes) else phenotypes
  if (!is.data.frame(x)) stop("Supply the trait's discovery phenotypes or its original phenotype file.")
  x <- breeding_input_name(x, "sample_id", "Taxa")
  if (!"sample_id" %in% names(x)) stop("Discovery phenotypes need sample_id or Taxa.")
  ids <- saved$split$sample_id[saved$split$role == "training"]
  x <- x[x$sample_id %in% ids, , drop = FALSE]
  if (all(c("trait", "value") %in% names(x))) {
    x <- x[which(x$trait == saved$trait), c("sample_id", "value"), drop = FALSE]
  } else {
    if (!saved$trait %in% names(x)) stop("The original phenotype table lacks the saved trait.")
    x <- data.frame(sample_id = x$sample_id, value = x[[saved$trait]])
  }
  if (!is.numeric(x$value)) x$value <- breeding_input_numeric(as.character(x$value), "Discovery phenotypes")
  y <- gbs_training_response(x, ids)
  expected <- saved$model$request$training_phenotype_sha256
  matches <- function(v) identical(digest::digest(v, algo = "sha256"), expected)
  converted <- if (is.integer(y)) setNames(as.numeric(y), ids) else if (all(y == trunc(y) & abs(y) <= .Machine$integer.max)) {
    setNames(as.integer(y), ids)
  }
  if (!matches(y) && (is.null(converted) || !matches(converted))) {
    stop("Discovery phenotypes differ from those used for the saved raw XGBoost fit.")
  }
  y[saved$model$training_ids]
}

breeding_ml_rank_order <- function(score) {
  index <- order(-score, names(score), method = "radix")
  names(score)[index[score[index] > 0]]
}

breeding_ml_leads <- function(ranking, markers, cap) {
  ids <- head(breeding_ml_rank_order(ranking$score), cap)
  index <- match(ids, markers$marker_id)
  leads <- markers[index, c("marker_id", "chromosome", "position_bp", "alleles"), drop = FALSE]
  leads$chromosome <- as.character(leads$chromosome)
  leads$reference_allele <- substr(leads$alleles, 1L, 1L)
  leads$counted_allele <- substr(leads$alleles, 3L, 3L)
  leads$rank <- seq_len(nrow(leads))
  leads$mean_abs_tree_shap <- unname(ranking$score[ids])
  rownames(leads) <- NULL
  leads
}

breeding_ml_loco <- function(z, chromosomes, tested_chromosomes) {
  stopifnot(length(chromosomes) == ncol(z), !anyNA(chromosomes), all(tested_chromosomes %in% chromosomes))
  total <- tcrossprod(z)
  setNames(lapply(tested_chromosomes, function(chr) {
    on_chr <- chromosomes == chr
    if (sum(!on_chr) < 2L) return(list(n_markers = sum(!on_chr), K = NULL))
    K <- (total - tcrossprod(z[, on_chr, drop = FALSE])) / sum(!on_chr)
    list(n_markers = sum(!on_chr), K = K)
  }), tested_chromosomes)
}

breeding_nominate_ml_candidates <- function(trait_output, query, markers = NULL, output,
                                            sample_metadata = NULL, covariate_columns = "source_group",
                                            max_candidates = 10L, min_genotype_class = 5L,
                                            alpha = .05, chunk_rows = 64L, input_memory_gib = 2,
                                            ancestry_sensitivity = FALSE, discovery_phenotypes = NULL) {
  integers <- c(max_candidates, min_genotype_class, chunk_rows)
  if (length(integers) != 3L || any(!is.finite(integers)) || any(integers < 1 | integers != floor(integers)) ||
      length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1 ||
      !is.character(covariate_columns) || anyNA(covariate_columns) || anyDuplicated(covariate_columns) ||
      any(!nzchar(covariate_columns) | covariate_columns == "sample_id")) stop("Invalid nomination settings.")
  if (!is.logical(ancestry_sensitivity) || length(ancestry_sensitivity) != 1L || is.na(ancestry_sensitivity) ||
      ancestry_sensitivity != !is.null(discovery_phenotypes)) {
    stop("Supply discovery_phenotypes together with ancestry_sensitivity = TRUE.")
  }
  saved <- breeding_ml_assessment(trait_output)
  prep <- saved$model$preprocessing
  y <- if (ancestry_sensitivity) breeding_ml_discovery_response(saved, discovery_phenotypes)
  if (is.character(query) && !is.matrix(query)) {
    imported <- breeding_read_genotypes(query, markers, sample_ids = saved$ids,
      maximum_memory_gib = input_memory_gib, reference_markers = prep$imputer$markers)
  } else {
    imported <- breeding_read_query(query, markers, saved$model, input_memory_gib)
  }
  gbs_validate_calls(imported$genotype)
  if (!all(saved$ids %in% rownames(imported$genotype))) stop("Genotypes for saved assessment IDs are missing.")
  raw <- imported$genotype[saved$ids, , drop = FALSE]
  output_path <- gbs_project_path(output, must_exist = FALSE)
  if (!dir.create(output_path, recursive = TRUE, showWarnings = FALSE)) stop("Choose a new nomination output folder.")
  n <- length(saved$ids)
  chromosomes <- as.character(prep$markers$chromosome)
  max_kinships <- min(max_candidates * (if (ancestry_sensitivity) 2 else 1), length(unique(chromosomes)))
  size_gib <- as.double(length(raw) + length(prep$training$z)) * 8 * 6 / 1024^3
  kinship_gib <- as.double(n)^2 * 8 * (max_kinships + 6) / 1024^3
  shap_gib <- min(chunk_rows, n) * (length(chromosomes) + 1) * 8 * 4 / 1024^3
  budget <- gbs_parallel_budget(prep$config$resources, size_gib + kinship_gib, .25 + shap_gib, 1L)
  prepared <- breeding_apply_preprocessor(raw, imported$markers, prep, file.path(output, "checkpoints"))
  z <- prepared$z
  booster <- saved$model$models$xgboost
  ranking <- breeding_ml_shap_ranking(booster, z, chunk_rows)
  leads <- breeding_ml_leads(ranking, prep$markers, max_candidates)
  if (!nrow(leads)) stop("The saved XGBoost model has no positive SNP attribution scores.")
  evaluated <- leads
  pcs <- NULL
  if (ancestry_sensitivity) {
    pcs <- breeding_ml_project_pcs(prep, z, n_pcs = 5L, allele_scale = TRUE)
    stopifnot(identical(rownames(pcs$training), names(y)))
    fixed <- qr(cbind(intercept = 1, breeding_ml_splines(pcs$training)))
    if (fixed$rank != ncol(fixed$qr) || nrow(fixed$qr) <= fixed$rank) stop("Too few independent discovery lines to fit five spline PCs.")
    residual <- setNames(as.numeric(qr.resid(fixed, y)), names(y))
    if (stats::sd(residual) <= sqrt(.Machine$double.eps) * stats::sd(y)) stop("No usable discovery phenotype variation remains after spline PC adjustment.")
    fit <- breeding_fit_learner("xgboost", prep$training$z, residual, prep$config, booster$seed)
    adjusted_ranking <- breeding_ml_shap_ranking(fit, z, chunk_rows)
    adjusted <- breeding_ml_leads(adjusted_ranking, prep$markers, max_candidates)
    evaluated <- rbind(cbind(leads, discovery_arm = "raw"),
      cbind(adjusted, discovery_arm = rep("spline_5", nrow(adjusted))))
  }
  design <- breeding_ml_fixed_designs(prep, z, saved$split, sample_metadata, covariate_columns, pcs)
  kinship <- breeding_ml_loco(z, chromosomes, unique(evaluated$chromosome))
  calls <- raw[rownames(z), unique(evaluated$marker_id), drop = FALSE]
  plan <- list(schema = if (ancestry_sensitivity) 2L else 1L, trait = saved$trait, shortlist = evaluated, observed_dosage = calls,
    design = design, kinship = kinship, assessment_qc = prepared$line_audit, split = saved$split,
    covariates = covariate_columns, alpha = alpha, min_genotype_class = min_genotype_class,
    max_candidates = max_candidates, model_sha256 = saved$model_sha256, memory_budget = budget,
    assessment_calls_sha256 = digest::digest(raw[, prep$predictor_ids, drop = FALSE], algo = "sha256"),
    shap_max_additivity_error = ranking$max_error, shap_max_tolerance_fraction = ranking$max_tolerance_fraction,
    nomination_uses_assessment_phenotypes = FALSE)
  data.table::fwrite(leads, file.path(output, "shortlist.tsv"), sep = "\t")
  if (ancestry_sensitivity) {
    plan$ancestry_sensitivity <- list(n_pcs = 5L, spline_df = 3L,
      discovery_phenotype_sha256 = saved$model$request$training_phenotype_sha256,
      shap_max_additivity_error = adjusted_ranking$max_error, shap_max_tolerance_fraction = adjusted_ranking$max_tolerance_fraction)
    data.table::fwrite(adjusted, file.path(output, "shortlist_spline_5.tsv"), sep = "\t")
    comparison <- prep$markers[match(colnames(calls), prep$markers$marker_id), c("marker_id", "chromosome", "position_bp")]
    comparison$raw_rank <- match(comparison$marker_id, breeding_ml_rank_order(ranking$score))
    comparison$spline_5_rank <- match(comparison$marker_id, breeding_ml_rank_order(adjusted_ranking$score))
    comparison$raw_nominated <- comparison$marker_id %in% leads$marker_id
    comparison$spline_5_nominated <- comparison$marker_id %in% adjusted$marker_id
    comparison$raw_mean_abs_tree_shap <- unname(ranking$score[comparison$marker_id])
    comparison$spline_5_mean_abs_tree_shap <- unname(adjusted_ranking$score[comparison$marker_id])
    data.table::fwrite(comparison, file.path(output, "ranking_comparison.tsv"), sep = "\t", na = "NA")
  }
  data.table::fwrite(prepared$line_audit, file.path(output, "assessment_line_qc.tsv"), sep = "\t")
  plan_path <- file.path(output, "nomination.rds")
  gbs_parallel_atomic(plan, plan_path)
  receipt <- list(status = "shortlist_frozen", sha256 = digest::digest(file = plan_path, algo = "sha256"),
    trait = saved$trait, nominees = nrow(leads), discovery_lines = length(prep$training_ids),
    assessment_lines_attributed = nrow(z))
  if (ancestry_sensitivity) receipt$ancestry_sensitivity_nominees <- nrow(adjusted)
  gbs_parallel_atomic(receipt, file.path(output, "completion.rds"))
  receipt
}

# Variance-component ratio estimated once per chromosome under the no-SNP model.
breeding_ml_loco_weight <- function(y, X, K) {
  if (is.null(K) || nrow(X) <= ncol(X) || qr(X)$rank < ncol(X) || length(unique(y)) < 2L) return(NA_real_)
  eig <- eigen(K, symmetric = TRUE)
  if (min(eig$values) < -1e-8 * max(1, eig$values)) stop("LOCO kinship is not positive semidefinite.")
  values <- pmax(eig$values, 0)
  y <- drop(crossprod(eig$vectors, y))
  X <- crossprod(eig$vectors, X)
  df <- length(y) - ncol(X)
  objective <- function(weight) {
    variance <- (1 - weight) + weight * values
    fit <- stats::lm.fit(X / sqrt(variance), y / sqrt(variance))
    rss <- sum(fit$residuals^2)
    if (fit$rank < ncol(X) || rss <= 0) return(Inf)
    df * log(rss / df) + sum(log(variance)) + 2 * sum(log(abs(diag(qr.R(fit$qr)))))
  }
  upper <- 1 - 1e-5
  fit <- stats::optimize(objective, c(0, upper))
  losses <- c(objective(0), fit$objective, objective(upper))
  if (any(is.finite(losses))) c(0, fit$minimum, upper)[which.min(losses)] else NA_real_
}

breeding_ml_dosage_test <- function(dose, y, fixed, min_class, alpha, K = NULL, weight = 0) {
  stopifnot(identical(names(y), names(dose)), identical(rownames(fixed), names(y)))
  keep <- is.finite(dose) & is.finite(y)
  count <- tabulate(dose[keep] + 1L, nbins = 3L)
  result <- data.frame(n = sum(keep), n_dosage_0 = count[1L], n_dosage_1 = count[2L], n_dosage_2 = count[3L],
    beta = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, p_value = NA_real_, status = "tested")
  no_call <- function(reason) transform(result, status = reason)
  if (sum(count >= min_class) < 2L) return(no_call("insufficient_genotype_class_support"))
  if (!is.finite(weight)) return(no_call("loco_null_model_unavailable"))
  X <- cbind(fixed[keep, , drop = FALSE], dosage = dose[keep])
  response <- y[keep]
  if (length(response) <= ncol(X)) return(no_call("insufficient_residual_degrees_of_freedom"))
  if (length(unique(response)) < 2L) return(no_call("residual_variance_unavailable"))
  if (weight > 0) {
    variance <- K[keep, keep, drop = FALSE] * weight
    diag(variance) <- diag(variance) + 1 - weight
    root <- t(chol(variance))
    X <- forwardsolve(root, X)
    response <- drop(forwardsolve(root, response))
  }
  fit <- stats::lm.fit(X, response)
  if (fit$rank < ncol(X)) return(no_call("dosage_or_covariates_rank_deficient"))
  j <- ncol(X)
  covariance <- chol2inv(qr.R(fit$qr))
  pivot <- match(j, fit$qr$pivot)
  se <- sqrt(covariance[pivot, pivot] * sum(fit$residuals^2) / fit$df.residual)
  if (!is.finite(se) || se <= 0) return(no_call("residual_variance_unavailable"))
  beta <- unname(fit$coefficients[j])
  half_width <- stats::qt(1 - alpha / 2, fit$df.residual) * se
  result$beta <- beta
  result$se <- se
  result$ci_lower <- beta - half_width
  result$ci_upper <- beta + half_width
  result$p_value <- 2 * stats::pt(abs(beta / se), fit$df.residual, lower.tail = FALSE)
  result
}

breeding_confirm_ml_candidates <- function(nomination, phenotypes, output) {
  receipt <- readRDS(gbs_project_path(file.path(nomination, "completion.rds")))
  plan_path <- gbs_project_path(file.path(nomination, "nomination.rds"))
  if (!identical(receipt$status, "shortlist_frozen") ||
      !identical(receipt$sha256, digest::digest(file = plan_path, algo = "sha256"))) {
    stop("The frozen nomination fails its completion checksum.")
  }
  plan <- readRDS(plan_path)
  if (!plan$schema %in% c(1L, 2L) || !identical(plan$nomination_uses_assessment_phenotypes, FALSE)) {
    stop("Invalid XGBoost nomination plan.")
  }
  table <- breeding_input_trait_table(phenotypes, plan$trait)$phenotypes
  ids <- rownames(plan$observed_dosage)
  must_be_assessment <- plan$split$sample_id[plan$split$role == "assessment"]
  if (!all(ids %in% must_be_assessment)) stop("Confirmation includes lines outside the assessment registry.")
  table <- table[table$sample_id %in% ids, , drop = FALSE]
  assert_unique_nonmissing(table$sample_id, "Assessment phenotype IDs")
  y <- setNames(table$value[match(ids, table$sample_id)], ids)
  observed <- is.finite(y)
  if (sum(observed) < 3L) stop("Fewer than three assessment lines have finite phenotypes.")
  design <- plan$design
  weights <- vapply(plan$kinship, function(x) {
    K <- if (is.null(x$K)) NULL else x$K[observed, observed, drop = FALSE]
    breeding_ml_loco_weight(y[observed], design$sensitivity[observed, , drop = FALSE], K)
  }, numeric(1L))
  paired <- identical(plan$schema, 2L)
  if (paired) {
    common <- do.call(rbind, lapply(colnames(plan$observed_dosage), function(marker) {
      chr <- plan$shortlist$chromosome[match(marker, plan$shortlist$marker_id)]
      loco <- plan$kinship[[chr]]
      support <- breeding_ml_dosage_test(plan$observed_dosage[, marker], y, design$sensitivity,
        plan$min_genotype_class, plan$alpha, loco$K, weights[[chr]])
      cbind(loco_markers = loco$n_markers, loco_weight = weights[[chr]], support)
    }))
    results <- cbind(plan$shortlist, analysis = "spline_pc_loco", common[match(plan$shortlist$marker_id,
      colnames(plan$observed_dosage)), , drop = FALSE])
  } else results <- do.call(rbind, lapply(seq_len(nrow(plan$shortlist)), function(i) {
    lead <- plan$shortlist[i, , drop = FALSE]
    dose <- plan$observed_dosage[, lead$marker_id]
    loco <- plan$kinship[[lead$chromosome]]
    weight <- weights[[lead$chromosome]]
    primary <- breeding_ml_dosage_test(dose, y, design$primary, plan$min_genotype_class, plan$alpha)
    sensitivity <- breeding_ml_dosage_test(dose, y, design$sensitivity, plan$min_genotype_class, plan$alpha, loco$K, weight)
    rbind(cbind(lead, analysis = "linear_pc", loco_markers = NA_integer_, loco_weight = NA_real_, primary),
          cbind(lead, analysis = "spline_pc_loco", loco_markers = loco$n_markers, loco_weight = weight, sensitivity))
  }))
  results$trait <- plan$trait
  results$family_size <- if (paired) plan$max_candidates else nrow(plan$shortlist)
  results$confidence_level <- 1 - plan$alpha
  results$bonferroni_p <- pmin(1, results$p_value * results$family_size)
  results$passes_adjusted_threshold <- results$bonferroni_p <= plan$alpha
  output_path <- gbs_project_path(output, must_exist = FALSE)
  if (!dir.create(output_path, recursive = TRUE, showWarnings = FALSE)) stop("Choose a new confirmation output folder.")
  result_path <- file.path(output, "confirmation.tsv")
  data.table::fwrite(results, result_path, sep = "\t", na = "NA")
  summary <- list(status = "confirmation_complete", confirmation_file = result_path, trait = plan$trait,
    shortlist_sha256 = receipt$sha256, n_assessment_with_phenotype = sum(observed),
    n_nominated = nrow(plan$shortlist), n_tested_primary = sum(results$status == "tested" & results$analysis == "linear_pc"),
    n_tested_sensitivity = sum(results$status == "tested" & results$analysis == "spline_pc_loco"))
  if (paired) summary$ancestry_sensitivity <- TRUE
  gbs_parallel_atomic(summary, file.path(output, "completion.rds"))
  summary
}
