# Tukey letters on boxplot

# create a function to plot tukey results for 2 groups on a boxplot

# to use this function in your own script, add the following line to your script
# and call the function normally
# source('./path_to_this_file/Tukey_boxplot_with_2_groups.R')

library(tidyverse)
library(ggsignif) # for Tukey 
library(multcompView) # For compact letter display


tukey_boxplot_with_2_groups <- function(data, group1, group2, y_value, facet_wrap_scales = 'free', y_pos_multiplier = 1.15) {
  # Convert to strings
  group1_str <- deparse(substitute(group1))
  group2_str <- deparse(substitute(group2))
  y_value_str <- deparse(substitute(y_value))
  
  # Perform Tukey HSD tests for each group
  tukey_results <- data %>%
    group_by_at(group1_str) %>%
    group_modify(~ {
      # Perform ANOVA using formula with strings
      formula_str <- paste(y_value_str, "~", group2_str)
      aov_model <- aov(as.formula(formula_str), data = .x)
      
      # Tukey HSD test
      tukey <- TukeyHSD(aov_model)
      
      # Get compact letter display
      cld <- multcompLetters4(aov_model, tukey)
      
      # Extract letters for each group
      letters_df <- as.data.frame.list(cld[[group2_str]]$Letters)
      
      # Create result dataframe
      result <- data.frame(
        group = names(letters_df),
        letter = unlist(letters_df),
        stringsAsFactors = FALSE
      )
      
      # Set proper column name
      colnames(result)[1] <- group2_str
      
      return(result)
    })
  
  # Calculate y positions for letters
  Tukey_letters <- data %>%
    group_by_at(c(group1_str, group2_str)) %>%
    summarise(
      y_pos = y_pos_multiplier*quantile(.data[[y_value_str]], probs = 0.75, na.rm = TRUE),
      .groups = 'drop'
    ) %>%
    left_join(tukey_results, by = c(group1_str, group2_str))
  
  # Create plot
  p <- ggplot(data, aes_string(x = group2_str, y = y_value_str, color = group2_str)) + 
    stat_summary(fun = 'mean', geom = 'crossbar') +
    geom_jitter(width = 0.3, alpha = 0.5) +
    geom_text(data = Tukey_letters,
              aes_string(x = group2_str, y = Inf, label = "letter"), vjust = 1.5, fontface = 'bold') +
    facet_wrap(as.formula(paste("~", group1_str)), scales = facet_wrap_scales) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      # Box around each facet (perimeter border)
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      # Bold facet labels (strip text)
      strip.text = element_text(face = "bold"),
      
      # Position strip text at top (it's already there by default)
      # But ensure it has space above the box
      strip.placement = "outside",  # Puts label outside the box
    )
    scale_color_viridis_d(begin = 0, end = 0.9)
  
  return(p)
}

# apply the function ----

# # generate random data - sub your own here
# df <- expand_grid(
#   group1 = factor(LETTERS[1:4]),  # 4 categories for group1
#   group2 = factor(paste0('G', 1:4)),          # 4 categories for group2
#   rep = 1:3
# ) %>%
#   # Add random y values (normal distribution)
#   mutate(y_value = rnorm(n(), mean = 10, sd = 2))
# 
# # View the generated data
# print(df, n = 20)
# 
# # use the function
# tukey_boxplot_with_2_groups(df, group1, group2, y_value)
