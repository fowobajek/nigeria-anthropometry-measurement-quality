#!/usr/bin/env Rscript
suppressPackageStartupMessages({
    library(data.table)
    library(haven)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3 || !args[1] %in% c("audit", "analyse")) {
    stop("Usage: Rscript run.R {audit|analyse} INPUT_DIRECTORY OUTPUT_DIRECTORY")
}
mode <- args[1]
OUT <- args[3]
if (dir.exists(OUT) && length(list.files(OUT, all.files = TRUE, no.. = TRUE))) stop("Choose an empty output directory")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
ROOT <- dirname(normalizePath(sub("^--file=", "", script_arg)))
for (name in c("common", "cohort", "models", "agreement", "inference", "figures"))
    source(file.path(ROOT, "R", paste0(name, ".R")))
log_msg <- message
write_csv <- function(d, path) fwrite(d, path, na = "NA")
SEED <- 20261117L
PROFILE <- "full"
TUNE_N <- 30L
B_EVAL <- 1000L
setDTthreads(1L)
inputs <- read_inputs(args[2], fread(file.path(ROOT, "input_fields.csv")))
rounds <- c(2018L, 2024L)
cohort <- rbindlist(lapply(rounds, prepare_round, inputs = inputs), fill = TRUE)
frame <- unique(rbindlist(lapply(rounds, function(yr) design_fields(inputs[[paste(yr, "IR")]], yr)[, .(year, psu, strata)])))
assert_unique(frame, "psu", "all respondent primary sampling units")
survey_frame <- function() frame
train <- cohort[year == 2018]
test <- cohort[year == 2024 & !is.na(measurer)]
audit <- assignment_audit(test, 5)
decision <- audit$table
if (!audit$feasible) {
    audit <- assignment_audit(test, 3)
    decision <- rbind(decision, audit$table)
}
pairs <- paired_measurements(cohort)
write_measurement_tables(cohort, pairs, decision, with_intervals = mode == "analyse")
save_figures(pairs, decision, OUT)
writeLines(if (audit$feasible) "Feasible assignment" else "Primary comparison not estimable under the prespecified assignments",
           file.path(OUT, "decision.txt"))
if (mode == "analyse") {
    if (audit$feasible) stop("The reported study failed its assignment gates. Verify your source files before reproducing the secondary analyses.")
    f <- folds(train)
    cfg <- tune_tree(train[f != 1L], train[f == 1L], NUTR, "2018")
    fitted <- train_tree(train, NUTR, cfg)
    predictions <- list(temporal_secondary = predict_tree(fitted, test))
    model_metrics <- metrics(test$y, predictions[[1]], test$wt)
    write_csv(cbind(model = "temporal_secondary", model_metrics), file.path(OUT, "secondary_temporal_performance.csv"))
    write_csv(prediction_subgroups(test, predictions), file.path(OUT, "secondary_temporal_subgroups.csv"))
    write_csv(prediction_calibration(test, predictions), file.path(OUT, "secondary_temporal_calibration.csv"))
    prediction_intervals(test, predictions, "secondary_temporal")
}
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
