assignment_audit <- function(d, k) {
    f <- folds(d, k)
    stopifnot(!anyNA(f), !anyNA(d$measurer))
    z <- rbindlist(lapply(seq_len(k), function(j) {
        te <- which(f == j)
        tr <- which(f != j)
        pu <- tr[!d$measurer[tr] %in% d$measurer[te]]
        data.table(folds = k, fold = j, test_n = length(te), ordinary_n = length(tr), purged_n = length(pu), 
            retained_fraction = if (length(tr)) 
                length(pu)/length(tr)
            else NA_real_, purged_measurers = uniqueN(d$measurer[pu]))
    }))
    z[, `:=`(min_retained_fraction = 0.5, min_purged_measurers = 20L)]
    z[, `:=`(retention_pass = is.finite(retained_fraction) & retained_fraction >= min_retained_fraction, measurer_pass = purged_measurers >= 
        min_purged_measurers)]
    z[, `:=`(fold_pass, test_n > 0 & retention_pass & measurer_pass)]
    z[, `:=`(reason, fcase(test_n == 0L, "Empty test fold", !retention_pass & !measurer_pass, "Below both training-retention and measurer thresholds", 
        !retention_pass, "Below training-retention threshold", !measurer_pass, "Below measurer threshold", 
        default = "Passed"))]
    list(fold = f, table = z, feasible = all(z$fold_pass))
}

measurement_difference_tenths <- function(first, repeat_measure) {
    a <- first * 10
    b <- repeat_measure * 10
    if (any(!is.finite(c(a, b))) || any(abs(a - round(a)) > 1e-07) || any(abs(b - round(b)) > 1e-07)) 
        stop("Repeat measurements must be finite values recorded in tenths")
    round(a) - round(b)
}

review_weighted_quantile <- function(x, w, p) {
    ok <- is.finite(x) & is.finite(w) & w > 0
    if (!any(ok)) 
        return(NA_real_)
    x <- x[ok]
    w <- w[ok]
    o <- order(x)
    x[o][which(cumsum(w[o])/sum(w) >= p)[1]]
}

review_agreement_vector <- function(pair, w) {
    ans <- numeric()
    for (yr in sort(unique(pair$year))) for (measure in c("height", "weight")) {
        ix <- which(pair$year == yr & pair$measurement == measure)
        q <- pair[ix]
        ww <- w[ix]
        mu <- wm(q$difference, ww)
        sd <- sqrt(wm((q$difference - mu)^2, ww))
        cut <- if (measure == "height") 
            10
        else 2
        v <- c(weighted_mean = mu, weighted_sd = sd, loa_lower = mu - 1.96 * sd, loa_upper = mu + 1.96 * sd, 
            weighted_median_absolute = review_weighted_quantile(abs(q$difference), ww, 0.5), weighted_p95_absolute = review_weighted_quantile(abs(q$difference), 
                ww, 0.95), flagged_half_percent = 100 * wm(as.numeric(abs(q$difference_tenths) > cut/2), ww), 
            flagged_primary_percent = 100 * wm(as.numeric(abs(q$difference_tenths) > cut), ww), flagged_double_percent = 100 * 
                wm(as.numeric(abs(q$difference_tenths) > cut * 2), ww))
        names(v) <- paste(yr, measure, names(v), sep = "|")
        ans <- c(ans, v)
    }
    ans
}

paired_measurements <- function(d) {
    rbindlist(lapply(c("height", "weight"), function(v) {
        first <- d[[paste0(v, "_first")]]
        second <- d[[paste0(v, "_repeat")]]
        ok <- is.finite(first) & is.finite(second) & first > 0 & second > 0
        out <- d[ok, .(year, wt, psu, strata, reason)]
        out[, `:=`(measurement = v, mean_pair = (first[ok] + second[ok]) / 2,
                 difference_tenths = measurement_difference_tenths(first[ok], second[ok]))]
        out[, difference := difference_tenths / 10]
        out
    }))
}
write_measurement_tables <- function(d, pair, assignment, with_intervals = TRUE) {
    write_csv(assignment, file.path(OUT, "assignment_feasibility.csv"))
    cohort <- d[, .(children = .N, events = sum(y), PSUs = uniqueN(psu), states = uniqueN(na.omit(state)),
                     effective_n = neff(wt), weighted_percent = 100 * wm(y, wt)), by = year]
    write_csv(cohort, file.path(OUT, "cohort.csv"))
    coverage <- rbindlist(lapply(c("height", "weight"), function(v) {
        paired <- is.finite(d[[paste0(v, "_first")]]) & is.finite(d[[paste0(v, "_repeat")]])
        d[, .(year, wt, paired, measurement = v)]
    }))[, .(eligible_n = .N, paired_n = sum(paired), paired_percent = 100 * mean(paired),
            weighted_paired_percent = 100 * wm(as.numeric(paired), wt)), by = .(year, measurement)]
    write_csv(coverage, file.path(OUT, "repeat_coverage.csv"))
    summary <- pair[, .(n = .N, weighted_mean = wm(difference, wt), unweighted_mean = mean(difference),
                         median_absolute = median(abs(difference)), p95_absolute = quantile(abs(difference), .95),
                         weighted_sd = sqrt(wm((difference - wm(difference, wt))^2, wt)),
                         flagged_percent = 100 * wm(as.numeric(abs(difference_tenths) > if (measurement[1] == "height") 10 else 2), wt)),
                     by = .(year, measurement)]
    summary[, `:=`(loa_lower = weighted_mean - 1.96 * weighted_sd, loa_upper = weighted_mean + 1.96 * weighted_sd)]
    write_csv(summary, file.path(OUT, "repeat_agreement.csv"))
    by_reason <- pair[, .(paired_n = .N, flagged_n = sum(abs(difference_tenths) > if (measurement[1] == "height") 10 else 2),
                          flagged_percent = 100 * wm(as.numeric(abs(difference_tenths) > if (measurement[1] == "height") 10 else 2), wt)),
                      by = .(year, measurement, reason)]
    write_csv(by_reason, file.path(OUT, "repeat_agreement_by_reason.csv"))
    if (with_intervals) {
        point <- review_agreement_vector(pair, pair$wt)
        ci <- bootstrap_intervals(point, function(b) review_agreement_vector(pair, pair$wt *
                                  rescale_mult(pair, SEED + 700000L + b)), B_EVAL, "agreement")
        write_csv(ci, file.path(OUT, "repeat_agreement_intervals.csv"))
    }
}
