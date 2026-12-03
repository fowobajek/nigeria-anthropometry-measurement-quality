review_metric_vector <- function(y, p, w) {
    if (!any(is.finite(w) & w > 0)) 
        return(setNames(rep(NA_real_, 7), c("brier", "logloss", "auroc", "average_precision", "prevalence", 
            "calibration_intercept", "calibration_slope")))
    a <- metrics(y, p, w)
    unlist(a[, .(brier, logloss, auroc, average_precision, prevalence, calibration_intercept, calibration_slope)], 
        use.names = TRUE)
}

prediction_intervals <- function(d, preds, tag, B = B_EVAL, groups = c("state", "v190", 
    "v106", "b4", "v025")) {
    groups <- intersect(groups, names(d))
    cells <- list(overall = seq_len(nrow(d)))
    labels <- data.table(cell = "overall", group = "overall", level = "all")
    for (g in groups) for (v in unique(as.character(d[[g]]))) {
        ix <- which(if (is.na(v)) 
            is.na(d[[g]])
        else !is.na(d[[g]]) & as.character(d[[g]]) == v)
        if (sum(d$y[ix]) < 20 || sum(1 - d$y[ix]) < 20 || uniqueN(d$psu[ix]) < 10) 
            next
        id <- paste0("cell", length(cells) + 1L)
        cells[[id]] <- ix
        labels <- rbind(labels, data.table(cell = id, group = g, level = v))
    }
    catalog <- CJ(cell = names(cells), model = names(preds), metric = names(review_metric_vector(d$y, preds[[1]], 
        d$wt)))
    catalog[, `:=`(target, paste0("t", seq_len(.N)))]
    score <- function(w) {
        vals <- list()
        for (cell in names(cells)) for (model in names(preds)) {
            ix <- cells[[cell]]
            v <- review_metric_vector(d$y[ix], preds[[model]][ix], w[ix])
            vals[[paste(cell, model, sep = "|")]] <- v
        }
        setNames(vapply(seq_len(nrow(catalog)), function(j) vals[[paste(catalog$cell[j], catalog$model[j], 
            sep = "|")]][[catalog$metric[j]]], numeric(1)), catalog$target)
    }
    point <- score(d$wt)
    intervals <- bootstrap_intervals(point, function(b) score(d$wt * rescale_mult(d, SEED + 700000L + b)), B, tag)
    out <- merge(merge(catalog, intervals, by = "target"), labels, by = "cell")
    out[, `:=`(inference, "Pointwise rescaled PSU interval conditional on fitted predictions; no multiplicity correction")]
    write_csv(out, file.path(OUT, paste0(tag, "_metric_intervals.csv")))
    invisible(out)
}

bootstrap_intervals <- function(point, draw, B, label) {
    targets <- names(point)[is.finite(point)]
    rows <- lapply(seq_len(B), function(i) {
        tryCatch({
            value <- draw(i)[targets]
            as.data.table(c(list(replicate = i), as.list(value), list(error = NA_character_)))
        }, error = function(e) {
            as.data.table(c(list(replicate = i), as.list(setNames(rep(NA_real_, length(targets)), targets)),
                            list(error = conditionMessage(e))))
        })
    })
    draws <- rbindlist(rows, use.names = TRUE)
    write_csv(draws, file.path(OUT, paste0(label, "_draws.csv")))
    rbindlist(lapply(names(point), function(name) {
        valid <- draws[[name]]
        valid <- valid[is.finite(valid)]
        ok <- length(valid) >= ceiling(.95 * B) && is.finite(point[[name]])
        lim <- if (ok) unname(quantile(valid, c(.025, .975))) else c(NA_real_, NA_real_)
        data.table(target = name, estimate = point[[name]], lower = lim[1], upper = lim[2],
                   successful = length(valid), requested = B, interval_status = if (ok) "pointwise" else "insufficient_draws")
    }))
}
