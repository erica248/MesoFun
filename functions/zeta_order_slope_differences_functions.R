# call libraries
library(zetadiv)

# Define a function to run diffslope2 on distance decay slopes for a range of zeta orders
# Input:
# precomputed zeta models as a list with min and max zeta orders
# output:
# data frame with distance decay slope differences and significance
# for all pairs of zeta diversity orders

zeta_order_slope_differences_function <- function(
    linear_distance_decay_models,
    permutations = 1000
) {
    min_zeta_order = linear_distance_decay_models$min_zeta_order
    max_zeta_order = linear_distance_decay_models$max_zeta_order
    zeta_distance_decay_model_list = linear_distance_decay_models$zeta_distance_decay_models
    # Define helper function to run diffslope2 for a given pair of orders
    run_diffslope_for_zeta_order_pairs <- function(
        order1,
        order2,
        zeta_distance_decay_model_list,
        permutations = 1000
    ) {
        # Extract the precomputed zeta models for the given orders by their names
        zeta_ddecay_lm_1 <- zeta_distance_decay_model_list[[paste0('zeta_diversity_order_', order1)]]
        zeta_ddecay_lm_2 <- zeta_distance_decay_model_list[[paste0('zeta_diversity_order_', order2)]]
        
        # Extract distances and zeta values from the models
        x1 <- zeta_ddecay_lm_1$distance
        y1 <- zeta_ddecay_lm_1$zeta.val
        x2 <- zeta_ddecay_lm_2$distance
        y2 <- zeta_ddecay_lm_2$zeta.val
        
        # Apply diffslope2(x1, y1, x2, y2) from simba
        diffslope_result <- diffslope2(x1, y1, x2, y2, permutations = permutations)
        
        return(diffslope_result)
    }

    # Generate combinations of orders
    order_combinations <- combn(min_zeta_order:max_zeta_order, 2)

    # Initialize an empty data frame to store results
    results_table <- data.frame(
        zeta_order_1 = integer(),
        zeta_order_2 = integer(),
        slope_difference = numeric(),
        p_value = numeric(),
        stringsAsFactors = FALSE
    )

    # Apply the function for each pair and store the results in the table
    for (i in 1:ncol(order_combinations)) {
        pair <- order_combinations[, i]
        order1 <- pair[1]
        order2 <- pair[2]
        
        # Run diffslope2 and get the result
        slope_diff <- run_diffslope_for_zeta_order_pairs(order1, order2, zeta_distance_decay_model_list, permutations = 1000)
        
        # Extract slope difference and p-value from the result
        slope_diff_value <- slope_diff$slope.diff
        p_val <- slope_diff$signif
        
        # Store the result in the data frame
        results_table <- rbind(results_table, data.frame(
            zeta_order_1 = order1,
            zeta_order_2 = order2,
            slope_difference = slope_diff_value,
            p_value = p_val
        ))
    }
    
    return(results_table)
}

# linear distance decay models function
# input:
    # min_zeta_order to compute a linear distance decay model on
    # max_zeta_order
    # coordinate df with coordinates of plots
    # presence absence df with columns with species and 
    # rows with presence or absence for each plot from coordinate_df
# output:
# a list with min_zeta_order, max_zeta_order, 
# and a list of output distance decay models from Zeta.ddecay in zetadiv
linear_distance_decay_models_function <- function(
    min_zeta_order, 
    max_zeta_order, 
    coordinate_df,
    presence_absence_df
    ) {
        zeta_distance_decay_model_list <- list()
        for (order in min_zeta_order:max_zeta_order) {
            model_name <- paste0('zeta_diversity_order_', order)
            zeta_distance_decay_model_list[[model_name]] <- Zeta.ddecay(
                coordinate_df, 
                presence_absence_df, 
                order = order
            )
    }
        return(list(
            min_zeta_order = min_zeta_order,
            max_zeta_order = max_zeta_order,
            zeta_distance_decay_models = zeta_distance_decay_model_list
            )
        )

}