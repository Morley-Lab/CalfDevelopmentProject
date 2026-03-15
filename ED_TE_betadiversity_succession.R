# =============================================================================
# DISTANCE-TO-CENTROID TRAJECTORY ANALYSIS
# Baseline: Pre3 centroid
# =============================================================================

library(vegan)
library(ggplot2)
library(phyloseq)
library(dplyr)
library(tidyr)

# Starting phyloseq object
calf_beta_div_group_TE.css

# =============================================================================
# STEP 1: DATA PREPARATION
# =============================================================================

# Get metadata
meta <- as(sample_data(calf_beta_div_group_TE.css), "data.frame")

# Order weaning factor correctly
meta$weaning <- factor(meta$weaning, 
                       levels = c("Pre1", "Pre2", "Pre3", "Post1", "Post2"))

# Define color palette
# cohort_palette <- c("Pre3" = "#559e83", 
#                     "Pre2" = "#1b85b8", 
#                     "Pre1" = "#5a5255", 
#                     "Post1" = "#ae5a41", 
#                     "Post2" = "#c3cb71")

# =============================================================================
# STEP 2: CALCULATE DISTANCE MATRICES
# =============================================================================

# Get OTU table (samples as rows)
otu <- as(otu_table(calf_beta_div_group_TE.css), "matrix")
if(taxa_are_rows(calf_beta_div_group_TE.css)) otu <- t(otu)

# Calculate distance matrices
dist_BC <- vegdist(otu, method = "bray")
dist_jacc <- vegdist(otu, method = "jaccard", binary = TRUE)

# Adonis2 modeling
# Full model omnibus test
adonis2(dist_BC ~ weaning, data = meta, by= NULL, permutations = 999, correction = "BH")  #0.002
# By "margin" to test each variable
adonis2(dist_BC ~ weaning, data = meta, by= "margin", permutations = 999, correction = "BH") #0.001



# # =============================================================================
# # STEP 3: CALCULATE DISTANCE TO Post2 CENTROID
# # =============================================================================
# 
# Function to calculate distance to a specific group's centroid
 dist_to_group_centroid <- function(dist_obj, metadata, group_var, target_group, n_axes = NULL) {
   
   # First, note that n_axes is maximum (n-1), can't be greater than samples
   # However, for distance calculations, you should choose enough axes to accurately represent distance
# "Full" can give more accurate distance but risk of overfitting; usually "default" or a truncated number like 10-20
   
   # Perform PCoA
  pcoa <- cmdscale(dist_obj, k = nrow(as.matrix(dist_obj)) - 1, eig = TRUE)
   
   # Determine how many axes to use
   if(is.null(n_axes)) {
     # Use axes that explain >0 variance (positive eigenvalues)
     n_axes <- sum(pcoa$eig > 0)
   }
   n_axes <- min(n_axes, ncol(pcoa$points))
   
   # Get coordinates
   coords <- pcoa$points[, 1:n_axes]
   
   # Calculate variance explained
   var_explained <- sum(pcoa$eig[1:n_axes]) / sum(pcoa$eig[pcoa$eig > 0]) * 100
   cat("Using", n_axes, "PCoA axes explaining", round(var_explained, 1), "% of variance\n")
   
   # Identify target group samples
   target_samples <- rownames(metadata)[metadata[[group_var]] == target_group]
  
   # Calculate centroid of target group (mean coordinates)
  centroid <- colMeans(coords[target_samples, , drop = FALSE])
   
   # Calculate Euclidean distance from each sample to target centroid
   distances <- apply(coords, 1, function(x) {
     sqrt(sum((x - centroid)^2))
   })
  
   # Return list with distances and additional info
   return(list(
     distances = distances,
     centroid = centroid,
     coords = coords,
     var_explained = var_explained,
     eigenvalues = pcoa$eig
   ))
 }
 # Calculate distances to Post2 centroid
 cat("\n=== Bray-Curtis ===\n")
 BC_centroid <- dist_to_group_centroid(dist_BC, meta, "weaning", "Post2")
 
 cat("\n=== Jaccard ===\n")
 Jacc_centroid <- dist_to_group_centroid(dist_jacc, meta, "weaning", "Post2")
 
 # Add to metadata
 meta$BC_centroid_dist <- BC_centroid$distances
 meta$Jacc_centroid_dist <- Jacc_centroid$distances

# =============================================================================
# STEP 4: COMPARE WITH MEAN DISTANCE APPROACH
# =============================================================================

# Calculate mean distances for comparison
 dist_BC_mat <- as.matrix(dist_BC)
 dist_jacc_mat <- as.matrix(dist_jacc)
 baseline_samples <- rownames(meta)[meta$weaning == "Post2"]
 
 dist_to_baseline <- function(dist_mat, baseline_ids) {
   sapply(rownames(dist_mat), function(s) {
     if(s %in% baseline_ids) {
       other_baseline <- setdiff(baseline_ids, s)
       if(length(other_baseline) > 0) mean(dist_mat[s, other_baseline]) else 0
     } else {
       mean(dist_mat[s, baseline_ids])
     }
   })
 }
 
 meta$BC_mean_dist <- dist_to_baseline(dist_BC_mat, baseline_samples)
 meta$Jacc_mean_dist <- dist_to_baseline(dist_jacc_mat, baseline_samples)
# 
# # Compare methods
# cat("\n=== Correlation: Centroid vs Mean Distance ===\n")
# cat("Bray-Curtis:", round(cor(meta$BC_centroid_dist, meta$BC_mean_dist), 3), "\n")
# cat("Jaccard:", round(cor(meta$Jacc_centroid_dist, meta$Jacc_mean_dist), 3), "\n")
# 
# # Scatter plot comparison
# par(mfrow = c(1, 2))
# plot(meta$BC_mean_dist, meta$BC_centroid_dist, 
#      xlab = "Mean Distance", ylab = "Centroid Distance",
#      main = "Bray-Curtis: Method Comparison", pch = 19, col = cohort_palette[meta$weaning])
# abline(0, 1, lty = 2, col = "gray")
# 
# plot(meta$Jacc_mean_dist, meta$Jacc_centroid_dist,
#      xlab = "Mean Distance", ylab = "Centroid Distance", 
#      main = "Jaccard: Method Comparison", pch = 19, col = cohort_palette[meta$weaning])
# abline(0, 1, lty = 2, col = "gray")
# par(mfrow = c(1, 1))

# =============================================================================
# STEP 5: PLOT MEAN DISTANCE TRAJECTORIES
# =============================================================================

# Bray-Curtis trajectory
p_BC_mean <- ggplot(meta, aes(x = weaning, y = BC_mean_dist, fill = weaning)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
  stat_summary(fun = mean, geom = "line", aes(group = 1), 
               linewidth = 1.2, color = "black") +
  stat_summary(fun = mean, geom = "point", size = 4, color = "black") +
  scale_fill_manual(values = cohort_palette) +
  labs(x = "Weaning Stage", 
       y = "Distance to Post 2 Mean",
       title = "Resistome Divergence from Post2 Mean (Bray-Curtis)") +
  theme_bw(base_size = 14) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold"))

print(p_BC_mean)

# Jaccard trajectory
p_Jacc_mean <- ggplot(meta, aes(x = weaning, y = Jacc_mean_dist, fill = weaning)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
  stat_summary(fun = mean, geom = "line", aes(group = 1), 
               linewidth = 1.2, color = "black") +
  stat_summary(fun = mean, geom = "point", size = 4, color = "black") +
  scale_fill_manual(values = cohort_palette) +
  labs(x = "Weaning Stage", 
       y = "Distance to Post 2 Mean",
       title = "Resistome Divergence from Post2 Mean (Jaccard)") +
  theme_bw(base_size = 14) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold"))

print(p_Jacc_mean)

# Combined plot
library(patchwork)
p_BC_mean + p_Jacc_mean

# =============================================================================
# STEP 6: VISUALIZE CENTROID IN PCoA SPACE
# =============================================================================

# Create PCoA plot showing centroid
# pcoa_df <- data.frame(
#   PC1 = BC_centroid$coords[, 1],
#   PC2 = BC_centroid$coords[, 2],
#   weaning = meta$weaning
# )
# 
# centroid_df <- data.frame(
#   PC1 = BC_centroid$centroid[1],
#   PC2 = BC_centroid$centroid[2],
#   label = "Post2\nCentroid"
# )
# 
# p_pcoa <- ggplot(pcoa_df, aes(x = PC1, y = PC2, color = weaning)) +
#   geom_point(size = 3, alpha = 0.7) +
#   geom_point(data = centroid_df, aes(x = PC1, y = PC2), 
#              color = "black", size = 6, shape = 4, stroke = 2, inherit.aes = FALSE) +
#   geom_text(data = centroid_df, aes(x = PC1, y = PC2, label = label),
#             vjust = -1.5, color = "black", fontface = "bold", inherit.aes = FALSE) +
#   scale_color_manual(values = cohort_palette) +
#   labs(x = "PCoA Axis 1", y = "PCoA Axis 2",
#        title = "PCoA with Post2 Centroid (Bray-Curtis)",
#        color = "Weaning Stage") +
#   theme_bw(base_size = 14) +
#   theme(plot.title = element_text(face = "bold"))
# 
# print(p_pcoa)
# 
# # Add distance lines from each sample to centroid
# p_pcoa_lines <- ggplot(pcoa_df, aes(x = PC1, y = PC2)) +
#   geom_segment(aes(xend = centroid_df$PC1, yend = centroid_df$PC2, color = weaning),
#                alpha = 0.3) +
#   geom_point(aes(color = weaning), size = 3) +
#   geom_point(data = centroid_df, aes(x = PC1, y = PC2), 
#              color = "black", size = 6, shape = 4, stroke = 2) +
#   scale_color_manual(values = cohort_palette) +
#   labs(x = "PCoA Axis 1", y = "PCoA Axis 2",
#        title = "Distance to Post2 Centroid Visualized",
#        color = "Weaning Stage") +
#   theme_bw(base_size = 14) +
#   theme(plot.title = element_text(face = "bold"))
# 
# print(p_pcoa_lines)

# =============================================================================
# STEP 7: STATISTICAL TESTS
# =============================================================================

cat("\n=== Kruskal-Wallis Tests (Mean Distance) ===\n")

kw_BC <- kruskal.test(BC_mean_dist ~ weaning, data = meta)
cat("\nBray-Curtis:\n")
print(kw_BC) #chi: 10.85; p-value = 0.03

kw_Jacc <- kruskal.test(Jacc_mean_dist ~ weaning, data = meta)
cat("\nJaccard:\n")
print(kw_Jacc) #chi: 21.89, p-value = 0.0002

# Pairwise Wilcoxon tests (each group vs Post2)
cat("\n=== Wilcoxon Tests vs Post2 (Mean Distance) ===\n")

wilcox_results <- data.frame(
  Comparison = character(),
  BC_pvalue = numeric(),
  Jacc_pvalue = numeric(),
  stringsAsFactors = FALSE
)

Post2_BC <- meta$BC_mean_dist[meta$weaning == "Post2"]
Post2_Jacc <- meta$Jacc_mean_dist[meta$weaning == "Post2"]

for(group in c( "Pre1","Pre2","Pre3", "Post1")) {
  group_BC <- meta$BC_mean_dist[meta$weaning == group]
  group_Jacc <- meta$Jacc_mean_dist[meta$weaning == group]
  
  wilcox_results <- rbind(wilcox_results, data.frame(
    Comparison = paste0(group, " vs Post2"),
    BC_pvalue = wilcox.test(group_BC, Post2_BC)$p.value,
    Jacc_pvalue = wilcox.test(group_Jacc, Post2_Jacc)$p.value
  ))
}

wilcox_results$BC_padj <- p.adjust(wilcox_results$BC_pvalue, method = "BH")
wilcox_results$Jacc_padj <- p.adjust(wilcox_results$Jacc_pvalue, method = "BH")

print(wilcox_results)

# =============================================================================
# STEP 8: SUMMARY STATISTICS
# =============================================================================

summary_mean <- meta %>%
  group_by(weaning) %>%
  summarise(
    n = n(),
    BC_mean = mean(BC_mean_dist),
    BC_sd = sd(BC_mean_dist),
    BC_median = median(BC_mean_dist),
    Jacc_mean = mean(Jacc_mean_dist),
    Jacc_sd = sd(Jacc_mean_dist),
    Jacc_median = median(Jacc_mean_dist),
    .groups = "drop"
  )

cat("\n=== Summary Statistics (Mean Distance) ===\n")
print(summary_mean)

# =============================================================================
# STEP 9: COMBINED TRAJECTORY PLOT (Both Metrics)
# =============================================================================

# meta_long <- meta %>%
#   dplyr::select(weaning, BC_centroid_dist, Jacc_centroid_dist) %>%
#   pivot_longer(cols = c(BC_centroid_dist, Jacc_centroid_dist),
#                names_to = "Metric",
#                values_to = "Distance") %>%
#   mutate(Metric = recode(Metric,
#                          "BC_centroid_dist" = "Bray-Curtis",
#                          "Jacc_centroid_dist" = "Jaccard"))
# 
# p_combined <- ggplot(meta_long, aes(x = weaning, y = Distance, color = Metric, group = Metric)) +
#   stat_summary(fun = mean, geom = "line", linewidth = 1.5) +
#   stat_summary(fun = mean, geom = "point", size = 4) +
#   stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
#   scale_color_manual(values = c("Bray-Curtis" = "#d95f02", "Jaccard" = "#7570b3")) +
#   labs(x = "Weaning Stage",
#        y = "Mean Distance to Post2 Centroid (± SE)",
#        title = "Microbiome Divergence Trajectories (Centroid Method)",
#        subtitle = "Comparing compositional (Bray-Curtis) vs. membership (Jaccard) changes") +
#   theme_bw(base_size = 14) +
#   theme(plot.title = element_text(face = "bold"),
#         legend.position = "bottom")
# 
# print(p_combined)

# =============================================================================
# STEP 10: METHOD COMPARISON PLOT
# =============================================================================

# Compare centroid vs mean distance results
# meta_compare <- meta %>%
#   dplyr::select(weaning, BC_centroid_dist, BC_mean_dist, Jacc_centroid_dist, Jacc_mean_dist) %>%
#   pivot_longer(cols = -weaning,
#                names_to = c("Metric", "Method"),
#                names_pattern = "(BC|Jacc)_(centroid_dist|mean_dist)",
#                values_to = "Distance") %>%
#   mutate(
#     Metric = recode(Metric, "BC" = "Bray-Curtis", "Jacc" = "Jaccard"),
#     Method = recode(Method, "centroid_dist" = "Centroid", "mean_dist" = "Mean")
#   )
# 
# p_method_compare <- ggplot(meta_compare, aes(x = weaning, y = Distance, 
#                                              color = Method, group = Method)) +
#   stat_summary(fun = mean, geom = "line", linewidth = 1.2) +
#   stat_summary(fun = mean, geom = "point", size = 3) +
#   facet_wrap(~Metric, scales = "free_y") +
#   scale_color_manual(values = c("Centroid" = "#1b9e77", "Mean" = "#d95f02")) +
#   labs(x = "Weaning Stage",
#        y = "Distance to Post2 Baseline",
#        title = "Comparison: Centroid vs Mean Distance Methods") +
#   theme_bw(base_size = 14) +
#   theme(plot.title = element_text(face = "bold"),
#         legend.position = "bottom")
# 
# print(p_method_compare)

# =============================================================================
# MANTEL TESTS FOR TIME SUCCESSION ANALYSIS
# =============================================================================

library(vegan)
library(ggplot2)
library(dplyr)

# =============================================================================
# STEP 1: CREATE WEANING STAGE DISTANCE MATRICES
# =============================================================================

# Method A: Rank-based distance (treats stages as equally spaced)
weaning_rank <- as.numeric(factor(meta$weaning, 
                                  levels = c("Pre1", "Pre2", "Pre3", "Post1", "Post2")))

weaning_rank_dist <- dist(weaning_rank)

# =============================================================================
# STEP 2: BASIC MANTEL TESTS
# =============================================================================

cat("\n")
cat("===========================================================\n")
cat("MANTEL TESTS: Microbiome Distance ~ Weaning Stage Distance\n")
cat("===========================================================\n")

# Bray-Curtis vs Weaning (rank-based)
cat("\n--- Bray-Curtis vs Weaning Rank ---\n")
mantel_BC_rank <- mantel(dist_BC, weaning_rank_dist, method = "spearman", permutations = 999)
print(mantel_BC_rank)

# Jaccard vs Weaning (rank-based)
cat("\n--- Jaccard vs Weaning Rank ---\n")
mantel_Jacc_rank <- mantel(dist_jacc, weaning_rank_dist, method = "spearman", permutations = 999)
print(mantel_Jacc_rank)
