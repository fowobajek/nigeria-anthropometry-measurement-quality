`%||%` <- function(x, y) if (is.null(x)) y else x

numeric_features <- c("b11", "bord", "v012", "v133", "v201", "v212", "v438", "v445", "v715", "v730", "mv012", 
    "mv133", "hv009", "hv012", "hv013", "hv220", "hv216", "m14", "m13", "fw104", "fw107", "fw110")

clean_feature <- function(x) {
    labs <- attr(x, "labels")
    bad <- labs[grepl("don't know|dont know|^dk$|missing|inconsistent|not applicable|not present|refused|flagged|out of plausible|not weighed", 
        names(labs), ignore.case = TRUE)]
    if (is.numeric(x)) {
        z <- num(x)
        z[z %in% bad] <- NA_real_
    }
    else z <- as.character(x)
    if (length(labs) > 0) {
        z <- as.character(haven::as_factor(x))
        z[num(x) %in% bad] <- NA_character_
        z <- tolower(trimws(z))
    }
    if (grepl("^NA([ -]|$)", attr(x, "label") %||% "", ignore.case = TRUE)) 
        z[] <- NA
    z
}

features <- function(d, vars) {
    o <- data.table(row = seq_len(nrow(d)))
    for (v in intersect(vars, names(d))) {
        x <- d[[v]]
        z <- clean_feature(x)
        if (v %in% numeric_features) {
            z <- num(x)
            labs <- attr(x, "labels")
            bad <- labs[grepl("don't know|^dk$|missing|inconsistent|not applicable|not weighed|flagged|not present|refused|out of plausible", 
                names(labs), ignore.case = TRUE)]
            z[z %in% bad] <- NA_real_
            if (grepl("^NA([ -]|$)", attr(x, "label") %||% "", ignore.case = TRUE)) 
                z[] <- NA
        }
        if (v == "v438") 
            z[!is.na(z) & (z < 1000 | z > 2200)] <- NA_real_
        if (v == "v445") 
            z[!is.na(z) & (z < 1200 | z > 6000)] <- NA_real_
        o[[v]] <- z
    }
    o[, `:=`(row, NULL)]
    o
}

HHV <- c("hv009", "hv012", "hv013", "hv219", "hv220", "hv201", "hv205", "hv206", "hv213", "hv214", "hv215", 
    "hv226", "hv216")

design_fields <- function(d, y, p = "v") {
    cluster <- getn(d, paste0(p, "021"))
    cluster[is.na(cluster)] <- getn(d, paste0(p, "001"))[is.na(cluster)]
    st <- getn(d, paste0(p, "022"))
    if (length(unique(na.omit(st))) < 2) {
        st <- getn(d, paste0(p, "024")) * 10 + getn(d, paste0(p, "025"))
        log_msg("Documented legacy stratum reconstruction for ", y, " ", p)
    }
    data.table(year = y, wt = getn(d, paste0(p, "005"))/1e+06, psu = key(y, cluster), strata = key(y, st), 
        hh = key(y, getn(d, paste0(p, "001")), getn(d, paste0(p, "002"))), state = state_name(getlab(d, if (p == 
            "hv") 
            "shstate"
        else "sstate")), zone = tools::toTitleCase(tolower(getlab(d, paste0(p, "024")))))
}

read_inputs <- function(input_dir, manifest) {
    files <- list.files(input_dir, pattern = "[.]sav$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
    sources <- unique(manifest[, .(year, recode, basename)])
    inputs <- list()
    for (i in seq_len(nrow(sources))) {
        src <- sources[i]
        hit <- files[tolower(basename(files)) == tolower(src$basename)]
        if (length(hit) != 1L) stop("Expected one copy of ", src$basename, ", found ", length(hit))
        cols <- manifest[year == src$year & recode == src$recode, variable]
        header <- names(haven::read_sav(hit, n_max = 0))
        wanted <- header[match(cols, tolower(header))]
        if (anyNA(wanted)) stop("Missing variables in ", src$basename, ": ", paste(cols[is.na(wanted)], collapse = ", "))
        d <- as.data.table(haven::read_sav(hit, col_select = tidyselect::all_of(wanted)))
        setnames(d, tolower(names(d)))
        inputs[[paste(src$year, src$recode)]] <- d
    }
    inputs
}

prepare_round <- function(year, inputs) {
    r <- inputs[[paste(year, "PR")]]
    h <- inputs[[paste(year, "HR")]]
    k <- copy(inputs[[paste(year, "KR")]])
    ir <- inputs[[paste(year, "IR")]]
    d <- design_fields(r, year, "hv")
    d[, `:=`(b16 = getn(r, "hvidx"), age = getn(r, "hc1"), b4 = tolower(getlab(r, "hv104")),
             haz = getn(r, "hc70") / 100, home = getn(r, "hv103") == 1, reason = getn(r, "hc35"),
             measurer = key(year, getn(r, "hc21")), height_first = getn(r, "hc3a") / 10,
             height_repeat = getn(r, "hc3b") / 10, weight_first = getn(r, "hc2a") / 10,
             weight_repeat = getn(r, "hc2b") / 10)]
    d[, id := key(hh, b16)]
    d <- d[home == TRUE & age >= 0 & age < 60 & is.finite(haz) & abs(haz) <= 6 & wt > 0]
    d[, y := as.numeric(haz < -2)]
    d[grepl(":NA$", measurer), measurer := NA_character_]
    for (v in c("height_first", "height_repeat", "weight_first", "weight_repeat"))
        d[get(v) <= 0 | get(v) > 900, (v) := NA_real_]

    hh <- cbind(data.table(hh = key(year, getn(h, "hv001"), getn(h, "hv002"))), features(h, HHV))
    d <- join_safe(d, hh, "hh", "household")
    extra <- setdiff(intersect(NUTR, names(ir)), names(k))
    k[, mother := key(year, caseid)]
    mothers <- cbind(data.table(mother = key(year, ir$caseid)), ir[, ..extra])
    k <- join_safe(k, mothers, "mother", "maternal interview")
    child_keys <- data.table(hh = key(year, getn(k, "v001"), getn(k, "v002")), b16 = getn(k, "b16"))
    used <- setdiff(intersect(NUTR, names(k)), c("b4", names(d)))
    maternal <- cbind(child_keys, features(k, used))
    maternal[, `:=`(first_birth = getn(k, "bord") == 1, maternal_birth_age = (getn(k, "b3") - getn(k, "v011")) / 12)]
    maternal <- maternal[b16 > 0 & b16 < 99]
    maternal[, unique_match := .N == 1L, by = .(hh, b16)]
    d <- join_safe(d, maternal[unique_match == TRUE][, unique_match := NULL], c("hh", "b16"), "child to maternal interview")
    assert_unique(d, "id", "eligible child")
    d
}
