save_figures <- function(pairs, decision, directory) {
    assignment <- ggplot2::ggplot(decision, ggplot2::aes(x = factor(fold), y = 100 * retained_fraction)) +
        ggplot2::geom_col(fill = "#206783") + ggplot2::facet_wrap(~folds, labeller = ggplot2::label_both) +
        ggplot2::labs(x = "Held-out fold", y = "Ordinary training records retained (%)",
                      caption = "The prespecified minimum was 50% in every fold.") + ggplot2::theme_bw()
    ggplot2::ggsave(file.path(directory, "assignment_retention.pdf"), assignment, width = 7, height = 4)
    centres <- pairs[, .(centre = wm(difference, wt), sd = sqrt(wm((difference - wm(difference, wt))^2, wt))),
                     by = .(measurement, year)]
    for (central in c(FALSE, TRUE)) {
        rows <- if (central) pairs[abs(difference_tenths) <= ifelse(measurement == "height", 20, 4)] else pairs
        plot <- ggplot2::ggplot(rows, ggplot2::aes(mean_pair, difference)) +
            ggplot2::geom_point(alpha = .14, size = .40) +
            ggplot2::facet_wrap(ggplot2::vars(measurement, year), scales = "free", ncol = 2,
                                labeller = ggplot2::labeller(measurement = c(height = "Height (cm)", weight = "Weight (kg)"))) +
            ggplot2::labs(x = "Mean of first and repeat", y = "First minus repeat") + ggplot2::theme_bw()
        if (central) {
            plot <- plot + ggplot2::geom_hline(yintercept = 0, linetype = 2) +
                ggplot2::labs(caption = "Central view only. All pairs contribute to the agreement estimates.")
        } else {
            plot <- plot + ggplot2::geom_hline(data = centres, ggplot2::aes(yintercept = centre), colour = "#9A3C25") +
                ggplot2::geom_hline(data = centres, ggplot2::aes(yintercept = centre - 1.96 * sd), linetype = 2) +
                ggplot2::geom_hline(data = centres, ggplot2::aes(yintercept = centre + 1.96 * sd), linetype = 2)
        }
        outfile <- if (central) "agreement_central.png" else "agreement_full.png"
        ggplot2::ggsave(file.path(directory, outfile), plot, width = 8, height = 6, dpi = 300)
    }
}
