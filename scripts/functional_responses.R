## functional responses
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

setwd("~/Documents/GitHub/AusVertPestErad")
pars <- read_csv(
  "data/output/scenario_inputs_used.csv",
  show_col_types = FALSE
) |>
  select(
    analysis_unit,
    functional_response_scale,
    functional_response_shape
  )

response_multiplier <- function(residual_fraction, scale, shape) {
  1 + scale * (residual_fraction^(-shape) - 1)
}

plot_dat <- crossing(
  pars,
  residual_fraction = 10^seq(0, -3, length.out = 500)
) |>
  mutate(
    proportion_removed = 1 - residual_fraction,
    effort_multiplier = response_multiplier(
      residual_fraction,
      functional_response_scale,
      functional_response_shape
    )
  )

functional_response_plot <- ggplot(
  plot_dat,
  aes(
    x = proportion_removed,
    y = effort_multiplier,
    colour = analysis_unit
  )
) +
  geom_line(linewidth = 0.8) +
  scale_x_continuous(
    labels = percent_format(accuracy = 0.1),
    breaks = c(0, 0.5, 0.9, 0.99, 0.999),
    limits = c(0, 0.999)
  ) +
  scale_y_log10(
    labels = label_number()
  ) +
  labs(
    x = "Proportion of initial population removed",
    y = "Relative effort multiplier",
    colour = "Analysis unit"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.text = element_text(face = "italic")
  )

ggsave(
  filename = "functional_response_relationships.png",
  plot = functional_response_plot,
  width = 10,
  height = 7,
  dpi = 400
)

functional_response_plot

## export plot_dat
head(plot_dat)
setwd("~/Documents/GitHub/AusVertPestErad/plots")
write.csv(plot_dat, "funct_resp_plot_dat.csv")
