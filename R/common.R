wm <- function(x, w) {
    i <- is.finite(x) & is.finite(w) & w > 0
    if (!any(i)) 
        return(NA_real_)
    sum(x[i] * w[i])/sum(w[i])
}

neff <- function(w) sum(w)^2/sum(w^2)

num <- function(x) as.numeric(haven::zap_labels(x))

getn <- function(d, v) if (v %in% names(d)) num(d[[v]]) else rep(NA_real_, nrow(d))

getlab <- function(d, v) if (v %in% names(d)) as.character(haven::as_factor(d[[v]])) else rep(NA_character_, 
    nrow(d))

state_name <- function(x) {
    x <- tools::toTitleCase(tolower(trimws(x)))
    x[grepl("abuja|^fct", x, ignore.case = TRUE)] <- "FCT"
    x
}

key <- function(...) do.call(paste, c(list(...), sep = ":"))

assert_unique <- function(d, cols, label) {
    if (anyDuplicated(d[, ..cols])) 
        stop("Non-unique ", label, " key: ", paste(cols, collapse = ","))
    invisible(TRUE)
}

join_safe <- function(x, y, by, label) {
    assert_unique(y, by, label)
    n <- nrow(x)
    z <- merge(x, y, by = by, all.x = TRUE, sort = FALSE, suffixes = c("", ".joined"))
    stopifnot(nrow(z) == n)
    z
}

weights_round <- function(d, w = "wt") {
    a <- d[[w]]
    a/ave(a, d$year, FUN = sum)/length(unique(d$year))
}

