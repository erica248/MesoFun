# Tukey letters on boxplot

# create a function to plot tukey results for 1 group on a boxplot

# to use this function in your own script, add the following line to your script
# and call the function normally
# source('./path_to_this_file/Tukey_boxplot_with_1_group.R')

# call libraries ----
library(tidyverse)
library(ggsignif) # for Tukey 
library(multcompView) # for compact letter display

# define the function
tukey_boxplot_with_1_group <- function(data, group, y_value, y_pos_multiplier = 1.15) {
  group_str <- deparse(substitute(group))
  y_value_str <- deparse(substitute(y_value))
  
  # Single ANOVA and Tukey HSD
  aov_model <- aov(as.formula(paste(y_value_str, "~", group_str)), data = data)
  tukey <- TukeyHSD(aov_model)
  cld <- multcompLetters4(aov_model, tukey)

    # Extract letters
  letters_df <- as.data.frame.list(cld[[group_str]]$Letters)
  tukey_results <- data.frame(
    group = names(letters_df),
    letter = unlist(letters_df),
    stringsAsFactors = FALSE
  )
  colnames(tukey_results)[1] <- group_str

  # Calculate y positions
  Tukey_letters <- data %>%
    group_by_at(group_str) %>%
    summarise(
      y_pos = y_pos_multiplier * quantile(.data[[y_value_str]], probs = 0.75, na.rm = TRUE),
      .groups = 'drop'
    ) %>%
    left_join(tukey_results, by = group_str)
  
  # Create plot
  ggplot(data, aes_string(x = group_str, y = y_value_str, color = group_str)) + 
    stat_summary(fun = 'mean', geom = 'crossbar') +
    geom_jitter(width = 0.3, alpha = 0.5) +
    geom_text(data = Tukey_letters,
              aes_string(x = group_str, y = Inf, label = "letter"), vjust = 1.5, fontface = 'bold') +
    theme_minimal() +
    theme(panel.grid = element_blank(),
          # Box around each facet (perimeter border)
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          # Bold facet labels (strip text)
          strip.text = element_text(face = "bold"),
          # Position strip text at top (it's already there by default)
          # But ensure it has space above the box
          strip.placement = "outside",  # Puts label outside the box
          ) +
    scale_color_viridis_d()
}

# Usage ----

# generate random data - sub your own here
# df <- expand_grid(
#   group = factor(LETTERS[1:4]),  # 4 categories for group1
#   rep = 1:3
# ) %>%
#   # Add random y values (normal distribution)
#   mutate(y_value = rnorm(n(), mean = 10, sd = 2))
# 
# # View the result
# print(df, n = 20)

# tukey_boxplot_with_1_group(df, group, y_value)
