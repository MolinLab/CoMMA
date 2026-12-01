# Genotype-only fold construction and shared, training-only GP assessment.
breeding_check_cv <- function(folds, n_pcs, learners) {
  if (is.null(folds)) return(invisible(NULL))
  count <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x == floor(x)
  if (!count(folds) || folds < 2L || folds > 10L || !count(n_pcs) || n_pcs < 1L || n_pcs > 5L || !length(learners)) {
    stop("Cross-validation requires GP learners, cv_folds from 2 to 10, and cv_pcs from 1 to 5.")
  }
}

breeding_cv_strata <- function(reference, markers, metadata, folds, n_pcs, config, seed) {
  # Bound the descriptive PCA before allocating any full standardized matrix.
  map <- gbs_preprocessing_map(markers, colnames(reference))
  order <- order(as.character(map$chromosome), map$position_bp, map$marker_id, method = "radix")
  if (length(order) > 1500L) order <- order[round(seq(1, length(order), length.out = 1500L))]
  gbs_parallel_budget(config$resources, as.double(nrow(reference)) * length(order) * 8 * 8 / 1024^3, .25, 1L)
  calls <- reference[metadata$sample_id, order, drop = FALSE]
  map <- map[order, , drop = FALSE]
  qc <- gbs_reference_qc(calls, config$predictor_qc)
  usable <- qc$marker_id[qc$retained]
  if (length(usable) < n_pcs || nrow(calls) <= n_pcs) stop("Too few eligible markers or lines for cv_pcs. Supply genetic_stratum or use fewer PCs.")
  map <- map[match(usable, map$marker_id), , drop = FALSE]
  map$ref <- substr(map$alleles, 1L, 1L)
  map$alt <- substr(map$alleles, 3L, 3L)
  dataset <- new_genomic_dataset(calls[, usable, drop = FALSE],
    data.frame(sample_id = rownames(calls), breeding_material_type = "unknown", breeding_material_type_source = "cv_design"), map)
  z <- prepare_structure_matrix(dataset)$standardized
  pruned <- ld_prune_structure_markers(dataset, z)$marker_ids
  fit <- stats::prcomp(z[, pruned, drop = FALSE], center = FALSE, scale. = FALSE, rank. = as.integer(n_pcs))
  if (ncol(fit$x) < n_pcs || fit$sdev[n_pcs] <= sqrt(.Machine$double.eps) * fit$sdev[1L]) {
    stop("Too few estimable LD-pruned PCs for this split. Supply genetic_stratum or use fewer PCs.")
  }
  scores <- fit$x
  centers <- min(5L, floor(nrow(scores) / folds), nrow(unique(as.data.frame(scores))))
  if (centers < 2L) stop("A genotype-stratified split needs at least two genetic groups. Supply genetic_stratum or use fewer folds.")
  group <- with_seed_preserved(seed, stats::kmeans(scores, centers = centers, nstart = 20L,
    iter.max = 100L, algorithm = "Lloyd"))
  if (isTRUE(group$ifault != 0L)) stop("Genotype stratum clustering did not converge.")
  list(stratum = paste0("PC_group_", group$cluster), pca_markers = pruned)
}

breeding_cv_registry <- function(reference, markers, metadata, folds, n_pcs, config, seed) {
  if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed) || seed < 0 || seed > .Machine$integer.max ||
      seed != floor(seed)) stop("Supply a non-negative integer seed for cross-validation.")
  metadata <- metadata[order(metadata$sample_id, method = "radix"), , drop = FALSE]
  supplied <- !is.null(metadata$genetic_stratum)
  structure <- if (!supplied) breeding_cv_strata(reference, markers, metadata, folds, n_pcs, config, seed)
  genetic <- as.character(if (supplied) metadata$genetic_stratum else structure$stratum)
  fingerprint <- as.character(metadata$fingerprint_group %||% vapply(metadata$sample_id, function(id) {
    digest::digest(as.integer(reference[id, ]), algo = "sha256")
  }, character(1L)))
  eligible <- as.logical(metadata$assessment_eligible %||% rep(TRUE, nrow(metadata)))
  if (anyNA(genetic) || any(!nzchar(genetic)) || anyNA(fingerprint) || any(!nzchar(fingerprint)) || anyNA(eligible)) {
    stop("Cross-validation strata, fingerprint groups and eligibility must be complete.")
  }
  members <- split(seq_len(nrow(metadata)), factor(fingerprint, levels = sort(unique(fingerprint), method = "radix")))
  joint <- paste(metadata$source_group, genetic, sep = " / ")
  allocation <- vapply(members, function(i) joint[i[1L]], character(1L))
  assignable <- vapply(members, function(i) all(eligible[i]), logical(1L))
  if (sum(assignable) < folds) stop("Fewer eligible fingerprint groups than CV folds.")
  assignment <- with_seed_preserved(seed, {
    assignment <- setNames(rep(NA_integer_, length(members)), names(members))
    total <- integer(folds)
    for (stratum in sort(unique(allocation[assignable]), method = "radix")) {
      groups <- which(assignable & allocation == stratum)
      groups <- groups[order(-lengths(members[groups]), stats::runif(length(groups)))]
      within <- integer(folds)
      tie <- sample.int(folds)
      for (group in groups) {
        fold <- order(within, total, tie)[1L]
        assignment[group] <- fold
        size <- length(members[[group]])
        within[fold] <- within[fold] + size
        total[fold] <- total[fold] + size
      }
    }
    assignment
  })
  fold <- unname(assignment[fingerprint])
  if (!setequal(fold[!is.na(fold)], seq_len(folds)) || any(nrow(metadata) - tabulate(fold, folds) < 3L)) {
    stop("The fingerprint groups could not form nonempty CV folds with at least three training lines each.")
  }
  registry <- data.frame(sample_id = metadata$sample_id, source_group = metadata$source_group, genetic_stratum = genetic,
    allocation_stratum = unname(allocation[fingerprint]), fingerprint_group = fingerprint, fold = fold)
  list(registry = registry, strata_source = if (supplied) "provided_genetic_stratum" else "LD_pruned_genotype_PCA",
    n_pcs = if (supplied) NA_integer_ else as.integer(n_pcs), pca_markers = structure$pca_markers)
}

breeding_run_cv <- function(reference, markers, observed, metadata, design, learners, config, seed, output,
                            trait, unit, shared, timing) {
  registry <- design$registry
  dir.create(output)
  registry_file <- file.path(output, "fold_assignments.tsv")
  data.table::fwrite(registry, registry_file, sep = "\t", na = "NA")
  gbs_parallel_atomic(list(seed = seed, strata_source = design$strata_source, n_pcs = design$n_pcs,
    pca_markers = design$pca_markers, phenotype_values_used_to_assign_folds = FALSE), file.path(output, "design.rds"))
  folds <- sort(unique(stats::na.omit(registry$fold)))
  results <- lapply(folds, function(fold) {
    membership <- registry
    held <- which(registry$fold == fold)
    membership$role <- "training"
    membership$role[held] <- "assessment"
    dir <- file.path(output, sprintf("fold_%02d", fold))
    fit <- breeding_run_assessment(reference, markers, observed, metadata, membership, learners, config, seed,
      dir, trait, unit, FALSE, shared, timing)
    predictions <- utils::read.delim(file.path(fit$predictions_dir, "predictions.tsv"),
      colClasses = c(sample_id = "character"), stringsAsFactors = FALSE)
    metrics <- utils::read.delim(fit$metrics_file, stringsAsFactors = FALSE)
    list(predictions = cbind(fold = fold, predictions), metrics = cbind(fold = fold, metrics))
  })
  predictions <- do.call(rbind, lapply(results, `[[`, "predictions"))
  ids <- registry$sample_id[!is.na(registry$fold)]
  pooled <- breeding_score_predictions(predictions, observed[match(ids, observed$sample_id), , drop = FALSE], ids)
  files <- file.path(output, c("predictions.tsv", "fold_metrics.tsv", "pooled_metrics.tsv"))
  data.table::fwrite(predictions, files[1L], sep = "\t", na = "NA")
  data.table::fwrite(do.call(rbind, lapply(results, `[[`, "metrics")), files[2L], sep = "\t", na = "NA")
  data.table::fwrite(pooled, files[3L], sep = "\t", na = "NA")
  receipt <- list(status = "cross_validation_complete", folds = length(folds), strata_source = design$strata_source,
    n_pcs = design$n_pcs, assessment_lines = length(ids), assignments_file = registry_file,
    predictions_file = files[1L], fold_metrics_file = files[2L], pooled_metrics_file = files[3L])
  gbs_parallel_atomic(receipt, file.path(output, "completion.rds"))
  receipt
}
