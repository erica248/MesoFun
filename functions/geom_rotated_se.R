# load libraries
library(ggplot2)
library(tidyverse)

# Rotated X-shaped SE bars following PCA
geom_rotated_se <- function(data, x, y, group, se_mult = 1, linewidth = 1) {
  
  se_data <- data %>%
    group_by({{group}}) %>%
    summarise(
      center_x = mean({{x}}),
      center_y = mean({{y}}),
      cov_mat = list(cov(cbind({{x}}, {{y}}))),
      eigen_vectors = list(eigen(cov_mat[[1]])$vectors),
      eigen_values = list(eigen(cov_mat[[1]])$values),
      n = n(),
      se_pc1 = sqrt(eigen_values[[1]][1] / n) * se_mult,
      se_pc2 = sqrt(eigen_values[[1]][2] / n) * se_mult,
      dir_pc1_x = eigen_vectors[[1]][1, 1],
      dir_pc1_y = eigen_vectors[[1]][2, 1],
      dir_pc2_x = eigen_vectors[[1]][1, 2],
      dir_pc2_y = eigen_vectors[[1]][2, 2],
      .groups = "drop"
    ) %>%
    mutate(
      # PC1 line (major axis)
      pc1_x1 = center_x - se_pc1 * dir_pc1_x,
      pc1_y1 = center_y - se_pc1 * dir_pc1_y,
      pc1_x2 = center_x + se_pc1 * dir_pc1_x,
      pc1_y2 = center_y + se_pc1 * dir_pc1_y,
      
      # PC2 line (minor axis)
      pc2_x1 = center_x - se_pc2 * dir_pc2_x,
      pc2_y1 = center_y - se_pc2 * dir_pc2_y,
      pc2_x2 = center_x + se_pc2 * dir_pc2_x,
      pc2_y2 = center_y + se_pc2 * dir_pc2_y
    )
  
  list(
    # PC1 (solid - major axis)
    geom_segment(data = se_data,
                 aes(x = pc1_x1, y = pc1_y1,
                     xend = pc1_x2, yend = pc1_y2,
                     color = {{group}}),
                 linewidth = linewidth),
    
    # PC2 (dashed - minor axis)
    geom_segment(data = se_data,
                 aes(x = pc2_x1, y = pc2_y1,
                     xend = pc2_x2, yend = pc2_y2,
                     color = {{group}}),
                 linewidth = linewidth)
  )
}