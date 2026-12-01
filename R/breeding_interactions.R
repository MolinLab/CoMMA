# Discovery-only dosage-product screening and separate assessment tests.
breeding_interaction_pc_fit <- function(raw, map, n_pcs) {
  if (n_pcs == 0L) return(NULL)
  order <- order(as.character(map$chromosome), map$position_bp, map$marker_id, method = "radix")
  index <- order[unique(round(seq(1, length(order), length.out = min(256L, length(order)))))]
  map <- map[index, , drop = FALSE]
  map$ref <- substr(map$alleles, 1L, 1L)
  map$alt <- substr(map$alleles, 3L, 3L)
  genotype <- raw[, map$marker_id, drop = FALSE]
  dataset <- new_genomic_dataset(genotype,
    data.frame(sample_id = rownames(raw), breeding_material_type = "unknown",
      breeding_material_type_source = "interaction_followup"), map)
  scaled <- prepare_structure_matrix(dataset)
  pruned <- ld_prune_structure_markers(dataset, scaled$standardized)$marker_ids
  if (n_pcs > min(nrow(raw) - 1L, length(pruned))) stop("Too few discovery lines or LD-pruned markers for n_pcs.")
  fit <- stats::prcomp(scaled$standardized[, pruned, drop = FALSE], center = FALSE, scale. = FALSE, rank. = n_pcs)
  if (fit$sdev[n_pcs] <= sqrt(.Machine$double.eps) * fit$sdev[1L]) stop("Too few estimable discovery PCs.")
  list(markers = pruned, center = scaled$marker_means[pruned],
    scale = sqrt(2 * scaled$allele_frequency[pruned] * (1 - scaled$allele_frequency[pruned])),
    rotation = fit$rotation, training = fit$x)
}

breeding_interaction_pc_project <- function(raw, basis) {
  if (is.null(basis)) return(NULL)
  z <- sweep(raw[, basis$markers, drop = FALSE], 2L, basis$center, "-")
  z[is.na(z)] <- 0
  sweep(z, 2L, basis$scale, "/") %*% basis$rotation
}

breeding_interaction_design <- function(ids, split, pcs, include_source_group) {
  groups <- factor(split$source_group[match(ids, split$sample_id)])
  stopifnot(!anyNA(groups), is.null(pcs) || identical(rownames(pcs), ids))
  fixed <- if (include_source_group && nlevels(groups) > 1L) stats::model.matrix(~ groups) else matrix(1, length(ids), 1L)
  rownames(fixed) <- ids
  cbind(fixed, pcs)
}

breeding_interaction_top_markers <- function(imputed, raw, y, fixed, max_markers, min_class) {
  ids <- colnames(imputed)
  stopifnot(identical(rownames(imputed), names(y)), identical(rownames(raw), names(y)),
    identical(rownames(fixed), names(y)), all(ids %in% colnames(raw)))
  design <- qr(fixed)
  response <- qr.resid(design, y)
  sum_y <- sum(response^2)
  if (nrow(fixed) <= design$rank + 1L || sum_y <= .Machine$double.eps * sum(y^2)) {
    stop("The discovery phenotype has insufficient variation after covariate adjustment.")
  }
  score <- rep(NA_real_, length(ids))
  for (start in seq.int(1L, length(ids), by = 256L)) {
    index <- seq.int(start, min(length(ids), start + 255L))
    mark <- ids[index]
    dose <- qr.resid(design, imputed[, mark, drop = FALSE])
    sum_x <- colSums(dose^2)
    observed <- raw[, mark, drop = FALSE]
    n_classes <- (colSums(observed == 0, na.rm = TRUE) >= min_class) +
      (colSums(observed == 1, na.rm = TRUE) >= min_class) + (colSums(observed == 2, na.rm = TRUE) >= min_class)
    score[index] <- ifelse(n_classes >= 2L & sum_x > 1e-10,
      pmin(1, abs(drop(crossprod(dose, response))) / sqrt(sum_x * sum_y)), NA_real_)
  }
  eligible <- which(is.finite(score))
  top <- head(eligible[order(-score[eligible], ids[eligible], method = "radix")], max_markers)
  if (length(top) < 2L) stop("Fewer than two discovery SNPs have enough genotype support.")
  data.frame(marker_id = ids[top], marginal_rank = seq_along(top), absolute_partial_r = score[top])
}

breeding_dosage_product_test <- function(a, b, y, fixed, min_class, alpha) {
  stopifnot(identical(names(a), names(y)), identical(names(b), names(y)), identical(rownames(fixed), names(y)))
  keep <- is.finite(a) & is.finite(b) & is.finite(y)
  a <- a[keep]
  b <- b[keep]
  y <- y[keep]
  n <- length(y)
  result <- data.frame(n = n, genotype_combinations = length(unique(a + 3L * b)),
    beta = NA_real_, se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, p_value = NA_real_, status = "tested")
  unsupported <- function(reason) transform(result, status = reason)
  if (sum(tabulate(a + 1L, nbins = 3L) >= min_class) < 2L ||
      sum(tabulate(b + 1L, nbins = 3L) >= min_class) < 2L) {
    return(unsupported("insufficient_genotype_class_support"))
  }
  covariates <- fixed[keep, , drop = FALSE]
  basis <- qr(covariates)
  X <- cbind(covariates[, basis$pivot[seq_len(basis$rank)], drop = FALSE], a, b, a * b)
  if (n <= ncol(X)) return(unsupported("insufficient_residual_degrees_of_freedom"))
  fit <- stats::lm.fit(X, y)
  if (fit$rank < ncol(X)) return(unsupported("dosage_terms_rank_deficient"))
  j <- ncol(X)
  pivot <- match(j, fit$qr$pivot)
  se <- sqrt(chol2inv(qr.R(fit$qr))[pivot, pivot] * sum(fit$residuals^2) / fit$df.residual)
  if (!is.finite(se) || se <= 0) return(unsupported("residual_variance_unavailable"))
  beta <- unname(fit$coefficients[j])
  width <- stats::qt(1 - alpha / 2, fit$df.residual) * se
  result$beta <- beta
  result$se <- se
  result$ci_lower <- beta - width
  result$ci_upper <- beta + width
  result$p_value <- 2 * stats::pt(abs(beta / se), fit$df.residual, lower.tail = FALSE)
  result
}

breeding_interaction_tests <- function(pairs, raw, y, fixed, min_class, alpha) {
  do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    breeding_dosage_product_test(raw[, pairs$marker_a[i]], raw[, pairs$marker_b[i]], y, fixed, min_class, alpha)
  }))
}

breeding_run_interactions <- function(trait_output, query, phenotypes, output, markers = NULL,
                                      max_markers = 20L, max_pairs = 20L, n_pcs = NULL, min_genotype_class = 5L,
                                      alpha = .05, input_memory_gib = 2) {
  path <- gbs_project_path(output, must_exist = FALSE)
  if (file.exists(path)) stop("Choose a new interaction output folder.")
  saved <- breeding_saved_assessment(trait_output)
  prep <- saved$model$preprocessing
  n_pcs <- n_pcs %||% prep$config$GWAS$n_pcs %||% 2L
  include_cohort <- prep$config$GWAS$include_source_group %||% TRUE
  integer_in <- function(x, low, high) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x == floor(x) && x >= low && x <= high
  }
  if (!integer_in(max_markers, 2L, .Machine$integer.max) || !integer_in(max_pairs, 1L, .Machine$integer.max) ||
      !integer_in(n_pcs, 0L, 255L) || !integer_in(min_genotype_class, 1L, .Machine$integer.max) ||
      !is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("Set max_markers to at least 2, max_pairs and min_genotype_class to positive integers, n_pcs to 0–255, and alpha strictly between 0 and 1.")
  }
  trait <- saved$trait
  phenotypes <- breeding_input_trait_table(phenotypes, trait)$phenotypes
  assert_unique_nonmissing(phenotypes$sample_id, "Interaction phenotype IDs")
  discover <- prep$training_ids
  raw <- prep$imputer$reference
  stopifnot(identical(rownames(raw), discover), identical(colnames(prep$training$z), prep$markers$marker_id))
  y <- gbs_training_response(phenotypes, discover)
  basis <- breeding_interaction_pc_fit(raw, prep$markers, n_pcs)
  fixed <- breeding_interaction_design(discover, saved$split, basis$training, include_cohort)
  selected <- breeding_interaction_top_markers(prep$training$z, raw, y, fixed, max_markers, min_genotype_class)
  pair_count <- choose(nrow(selected), 2L)
  if (pair_count > .Machine$integer.max) stop("Reduce max_markers so the discovery pair grid can be indexed.")
  pair_memory <- pair_count * 2048 / 1024^3
  gbs_parallel_budget(prep$config$resources, pair_memory, .25, 1L)
  combination <- utils::combn(selected$marker_id, 2L)
  pairs <- data.frame(marker_a = combination[1L, ], marker_b = combination[2L, ])
  tests <- breeding_interaction_tests(pairs, raw, y, fixed, min_genotype_class, alpha)
  names(tests) <- paste0("discovery_", names(tests))
  scan <- cbind(pairs, tests)
  eligible <- which(scan$discovery_status == "tested")
  priority <- eligible[order(scan$discovery_p_value[eligible], pairs$marker_a[eligible], pairs$marker_b[eligible], method = "radix")]
  chosen <- head(priority, max_pairs)
  if (!length(chosen)) stop("No discovery pair had enough support for an interaction test.")
  scan$discovery_rank <- match(seq_len(nrow(scan)), priority)
  scan$nominated <- seq_len(nrow(scan)) %in% chosen
  nominations <- scan[chosen, , drop = FALSE]
  for (label in c("a", "b")) {
    map <- prep$markers[match(nominations[[paste0("marker_", label)]], prep$markers$marker_id), , drop = FALSE]
    nominations[[paste0("chromosome_", label)]] <- map$chromosome
    nominations[[paste0("position_bp_", label)]] <- map$position_bp
    nominations[[paste0("counted_allele_", label)]] <- substr(map$alleles, 3L, 3L)
  }
  required_ids <- unique(c(nominations$marker_a, nominations$marker_b, basis$markers))
  expected <- prep$markers[match(required_ids, prep$markers$marker_id), , drop = FALSE]
  ids <- saved$ids
  if (is.character(query) && !is.matrix(query)) {
    imported <- breeding_read_genotypes(query, markers, sample_ids = ids,
      maximum_memory_gib = input_memory_gib, reference_markers = expected)
    query <- imported$genotype
    markers <- imported$markers
  } else markers <- breeding_input_markers(markers)
  if (!is.matrix(query) || !all(ids %in% rownames(query)) || !all(required_ids %in% colnames(query)) ||
      anyDuplicated(rownames(query)) || anyDuplicated(colnames(query))) {
    stop("Supply the saved assessment genotypes and all required SNPs.")
  }
  query <- query[ids, required_ids, drop = FALSE]
  gbs_validate_calls(query)
  gbs_preprocessing_map(markers, required_ids, expected)
  covariates <- breeding_interaction_design(ids, saved$split, breeding_interaction_pc_project(query, basis), include_cohort)
  if (!dir.create(path, recursive = TRUE, showWarnings = FALSE)) stop("Could not create the interaction output folder.")
  data.table::fwrite(selected, file.path(path, "discovery_markers.tsv"), sep = "\t", na = "NA")
  data.table::fwrite(scan, file.path(path, "discovery_pairs.tsv"), sep = "\t", na = "NA")
  plan <- list(trait = trait, shortlist = nominations, discovery_ids = discover, assessment_ids = ids, pcs = basis,
    include_source_group = include_cohort, n_pcs = n_pcs, min_genotype_class = min_genotype_class,
    alpha = alpha, model_sha256 = saved$model_sha256, discovery_phenotype_sha256 = digest::digest(y, algo = "sha256"),
    assessment_genotype_sha256 = digest::digest(query, algo = "sha256"), used_assessment_phenotypes_for_nomination = FALSE)
  plan_path <- file.path(path, "interaction_nomination.rds")
  gbs_parallel_atomic(plan, plan_path)
  response <- setNames(phenotypes$value[match(ids, phenotypes$sample_id)], ids)
  result <- cbind(trait = trait, nominations,
    breeding_interaction_tests(nominations, query, response, covariates, min_genotype_class, alpha))
  result$family_size <- nrow(nominations)
  result$adjusted_p <- pmin(1, result$family_size * result$p_value)
  result$confirmed <- is.finite(result$adjusted_p) & result$adjusted_p <= alpha
  result_file <- file.path(output, "interaction_results.tsv")
  data.table::fwrite(result, file.path(path, "interaction_results.tsv"), sep = "\t", na = "NA")
  receipt <- list(status = "interaction_followup_complete", trait = trait,
    discovery_markers = nrow(selected), screened_pairs = nrow(scan), nominated_pairs = nrow(nominations),
    tested_pairs = sum(result$status == "tested"), confirmed_pairs = sum(result$confirmed), n_pcs = n_pcs,
    nomination_file = file.path(output, "interaction_nomination.rds"),
    nomination_sha256 = digest::digest(file = plan_path, algo = "sha256"),
    results_file = result_file, result = result)
  gbs_parallel_atomic(receipt, file.path(path, "completion.rds"))
  receipt
}
