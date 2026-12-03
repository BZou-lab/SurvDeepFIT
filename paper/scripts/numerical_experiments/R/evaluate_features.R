evaluate_features <- function(method, features, important, pvalues, scores, config) {
  truth <- features %in% important
  valid <- is.finite(pvalues) & pvalues >= 0 & pvalues <= 1
  selected <- rep(NA, length(features))
  selected[valid] <- pvalues[valid] < config$selection$alpha
  ranks <- rank(replace(pvalues, !valid, NA_real_),
                ties.method = "average", na.last = "keep")
  rejection <- as.numeric(selected)

  feature_table <- data.frame(feature = features, important = truth,
                              score = as.numeric(scores), pvalue = as.numeric(pvalues),
                              valid_inference = valid, selected = selected,
                              rejection = rejection, rank = as.numeric(ranks))
  # A partial p-value vector must not silently reduce a type-I-error denominator.
  metrics <- data.frame(
    average_power = if (all(valid[truth])) mean(rejection[truth]) else NA_real_,
    type1_error = if (all(valid[!truth])) mean(rejection[!truth]) else NA_real_,
    rank_sum = if (all(is.finite(ranks))) sum(ranks[truth]) else NA_real_,
    n_selected = sum(selected %in% TRUE), n_invalid_pvalues = sum(!valid),
    inference_applicable = TRUE)
  list(features = feature_table, metrics = metrics)
}
