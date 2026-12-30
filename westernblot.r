library(ggplot2)

#Files are not available for public at the moment
#Fold change of POL 1
pol1_data <- data.frame(
  Time_num = c(0, 1, 2, 4, 6, 12, 24),
  Norm_0h  = c(1, 0.90186762, 0.98219033, 0.87748586, 1.14778292, 1.09509112, 0.54531436)
)

pol2_data <- data.frame(
  Time_num = c(0, 2, 4, 6, 8, 12, 24),
  Norm_0h  = c(1, 0.84375752, 0.82895797, 0.76818407, 0.71277966, 0.38746296, 0.00524536)
)

#POL I and Pol II - fold change
combined_data <- rbind(
  data.frame(Time_num = pol1_data$Time_num, Norm_0h = pol1_data$Norm_0h, Protein = "Pol 1"),
  data.frame(Time_num = pol2_data$Time_num, Norm_0h = pol2_data$Norm_0h, Protein = "Pol 2")
)

p3 <- ggplot(combined_data, aes(x = Time_num, y = Norm_0h, color = Protein)) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.5) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = c("Pol 1" = "#2C7BB6", "Pol 2" = "#E75480")) +
  scale_x_continuous(breaks = c(0, 1, 2, 4, 6, 8, 12, 24)) +
  scale_y_continuous(limits = c(0, 1.3)) +
  labs(
    title = "Pol I & Pol II - Fold change",
    x = "Time (hours)",
    y = "Normalised to 0h",
    color = "Protein"
  ) +
  theme_minimal(base_size = 13)

print(p3)
ggsave("Pol1_vs_Pol2_normaliserad_0h.png", plot = p3, width = 7.5, height = 4.5, dpi = 300)
