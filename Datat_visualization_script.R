install.packages('pheatmap')





normalized_gene <- 'https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/Python/Dataset/hbr_uhr_top_deg_normalized_counts.csv'
normalized_gene <- read.csv(normalized_gene, header = T)

library(pheatmap)

colnames(normalized_gene [, 2:7])

pheatmap(mat = normalized_gene [, 2:7],
         labels_row = normalized_gene$X,
         fontsize = 8,
         color = colorRampPalette(c('white','steelblue'))(50),
         )


deg_result <- read.csv('https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/Python/Dataset/hbr_uhr_deg_chr22_with_significance.csv',
                       header = T)
head(deg_result)

# assign colors manually
deg_result$color <- "grey"   # default not significant
deg_result$color[deg_result$significance == "up"] <- "green"
deg_result$color[deg_result$significance == "down"] <- "orange"

plot(x = deg_result$log2FoldChange, 
     y = deg_result$X.log10PAdj,
     xlab = 'log2FoldChange',
     ylab = '-log10PAdj',
     xlim = c(-5, 10),
     ylim = c(0, 200),
     pch = 19,
     col = deg_result$color,
     )
legend(x = 5.0,
       y = 190,
       title = "significance",
       legend = c("up", "down", "ns"),
       col = c("green", "orange", "grey"),
       pch = 19,
       bty = "0",
       box.col = "grey",)


# dashed vertical lines at ±1
abline(v = c(-1, 1), lty = 2)
abline(h = -log10(0.05), lty = 2)


breast_cancer_data <- read.csv('https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/Python/Dataset/data-3.csv',
                       header = T)
head(breast_cancer_data)

color_map <- c("B" = "orange", "M" = "blue")
colors <- color_map[breast_cancer_data$diagnosis]

plot(x = breast_cancer_data$radius_mean, 
     y = breast_cancer_data$texture_mean,
     xlab = 'radius_mean',
     ylab = 'texture_mean',
     ylim = c(10, 40),
     xlim = c(10, 25),
     pch = 19,
     col = colors)

legend(x = 20,
       y = 38,
       title = "diagnosis",
       legend = c("B", "M"),       # labels
       col = c("orange", "blue"),
       pch = 19,
       bty = "0",
       box.col = "grey")


colnames(breast_cancer_data [, 3:8])

c_mat <- cor(breast_cancer_data [, 3:8])

pheatmap(mat = c_mat,
         border_color = 'black',
         fontsize = 8,
         cluster_row = F,
         cluster_cols = F,
         display_numbers = T,
         number_format = '%.1f',
        color = colorRampPalette(c("#2c7bb6", "#abd9e9", "steelblue"))(100))


plot(x = breast_cancer_data$smoothness_mean, 
     y = breast_cancer_data$compactness_mean,
     xlab = 'smoothness_mean',
     ylab = 'compactness_mean',
     ylim = c(0.05, 0.35),
     xlim = c(0.050, 0.150),
     pch = 19,
     col = colors)

legend(x = 0.05,
       y = 0.35,
       title = "diagnosis",
       legend = c("B", "M"),       # labels
       col = c("orange", "blue"),
       pch = 19,
       bty = "0",
       box.col = "grey")

dens_B <- density(breast_cancer_data$area_mean[breast_cancer_data$diagnosis == "B"])
dens_M <- density(breast_cancer_data$area_mean[breast_cancer_data$diagnosis == "M"])

# Plot first density (B)
plot(dens_M,
     col = "blue",
     lwd = 2,
     main = "kernel Density of area_mean by Diagnosis",
     xlab = "area_mean",
     ylab = "Density",
     ylim = c(0, max(dens_B$y, dens_M$y) * 1.1)
)

polygon(dens_M,
        col = adjustcolor("blue", alpha.f = 0.4),
        border = "blue")

# Add second density
lines(dens_B, col = "orange", lwd = 2)
polygon(dens_B,
        col = adjustcolor("orange", alpha.f = 0.4),
        border = "orange")

legend("topright",
       title = "diagnosis",
       legend = c("M", "B"),
       col = c("blue", "orange"),
       lwd = 8,
       bty = "0")


#use this function to create transparent colors
transparent_color <- function(color, percent = 50, name = NULL) {
  #      color = color name
  #    percent = % transparency
  #       name = an optional name for the color
  
  ## Get RGB values for named color
  rgb.val <- col2rgb(color)
  
  ## Make new color using input color as base and alpha set by transparency
  t.col <- rgb(rgb.val[1], rgb.val[2], rgb.val[3],
               max = 255,
               alpha = (100 - percent) * 255 / 100,
               names = name)
  
  ## Save the color
  invisible(t.col)
}

hb_pal <- c("#4e79a7", 
            "#8cd17d", 
            "#e15759", 
            "#fabfd2", 
            "#a0cbe8", 
            "#59a14f", 
            "#b07aa1", 
            "#ff9d9a", 
            "#f28e2b", 
            "#f1ce63",
            "#79706e",
            "#d4a6c8",
            "#e9e9e9",
            "#ffbe7d",
            "#bab0ac",
            "#9d7660",
            "#d37295",
            "#86bcb6",
            "#362a39",
            "#cd9942")

install.packages("readxl")
install.packages("ggplot2")
install.packages("pheatmap")
install.packages("igraph")


library("readxl")
library("ggplot2")
library("pheatmap")
library("igraph")

hb_a <- read_excel('Hackbio/hb_stage_2.xlsx', sheet = 'a')
hb_a$cell_type <- as.factor(hb_a$cell_type)
hb_a$new_ratio <- as.numeric(hb_a$new_ratio)
hb_a <- na.omit(hb_a)

cell_types <- levels(hb_a$cell_type)

colors_used <- sapply(seq_along(cell_types), function(i) {
  transparent_color(hb_pal[i], percent = 40)
})

p1 <- ggplot(hb_a, aes(x = cell_type, y = new_ratio, fill = cell_type)) +
  geom_boxplot(
    outlier.shape = 16,
    outlier.size = 1.5,
    outlier.alpha = 0.7
  ) +
  scale_fill_manual(values = colors_used) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  ) +
  labs(
    x = "Cell Type",
    y = "New RNA Ratio"
  )

p1

# read sheet b file
hb_b <- read_excel('Hackbio/hb_stage_2.xlsx', sheet = 'b')
hb_b$half_life <- as.numeric(hb_b$half_life)
hb_b$alpha <- as.numeric(hb_b$alpha)
#cleanup file
hb_b <- na.omit(hb_b)

#Transform to Log 2
hb_b$log2_half_life <- log2(hb_b$half_life)
hb_b$log2_alpha <- log2(hb_b$alpha)

#Define cutoffs
v_cut <- median(hb_b$log2_half_life)
h_cut <- median(hb_b$log2_alpha)

#quadrant assignment
hb_b$regime <- with(hb_b,
                    ifelse(log2_half_life >= v_cut & log2_alpha >= h_cut, "High-High",
                           ifelse(log2_half_life >= v_cut & log2_alpha <  h_cut, "High-Low",
                                  ifelse(log2_half_life <  v_cut & log2_alpha >= h_cut, "Low-High",
                                         "Low-Low")))
)
 

hb_b$regime <- as.factor(hb_b$regime)
#colors
regime_colors <- c(
  "High-High" = transparent_color(hb_pal[9], 30),
  "High-Low"  = transparent_color(hb_pal[1], 30),
  "Low-High"  = transparent_color(hb_pal[6], 30),
  "Low-Low"   = transparent_color(hb_pal[11], 30)
)

p2 <- ggplot(hb_b, aes(x = log2_half_life, y = log2_alpha, color = regime)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_vline(xintercept = v_cut, linetype = "dashed") +
  geom_hline(yintercept = h_cut, linetype = "dashed") +
  scale_color_manual(values = regime_colors) +
  theme_classic() +
  labs(
    x = "log2(Half-life)",
    y = "log2(Alpha)",
    color = "Regime"
  )

p2 
# Read sheet c
hb_c <- read_excel("Hackbio/hb_stage_2.xlsx", sheet = "c")

# Set gene names as rownames
gene_names <- hb_c[[1]]

# Remove first column
hb_c_matrix <- as.matrix(hb_c[,-1])

# Assign rownames
rownames(hb_c_matrix) <- gene_names

# Ensure numeric matrix
hb_c_matrix <- apply(hb_c_matrix, 2, as.numeric)
rownames(hb_c_matrix) <- gene_names
# Extract column names
colnames_df <- colnames(hb_c_matrix)

# Split into CellType and Time
annotation_df <- data.frame(
  CellType = sapply(strsplit(colnames_df, "_"), `[`, 1),
  Time     = sapply(strsplit(colnames_df, "_"), `[`, 2)
)

rownames(annotation_df) <- colnames_df

cell_levels <- unique(annotation_df$CellType)
time_levels <- unique(annotation_df$Time)

annotation_colors <- list(
  CellType = setNames(
    sapply(seq_along(cell_levels), function(idx)
      transparent_color(
        hb_pal[(idx - 1) %% length(hb_pal) + 1],
        percent = 30
      )
    ),
    cell_levels
  ),
  Time = setNames(
    sapply(seq_along(time_levels), function(idx)
      transparent_color(
        hb_pal[(idx + 4 - 1) %% length(hb_pal) + 1],
        percent = 30
      )
    ),
    time_levels
  )
)
#Plot pheatmap
p3 <- pheatmap(
  hb_c_matrix,
  cluster_rows = TRUE,     # cluster genes
  cluster_cols = FALSE,    # keep time order fixed
  annotation_col = annotation_df,
  annotation_colors = annotation_colors,
  show_rownames = FALSE,
  scale = "row",
  color = colorRampPalette(c("#2166ac", "white", "#4e79a7"))(100)
)

p3

# Read sheet d_1
hb_d1 <- read_excel("Hackbio/hb_stage_2.xlsx", sheet = "d_1")

# First column assumed to contain pathway names
pathway_names <- hb_d1[[1]]

# Remove first column and convert to numeric matrix
hb_d1_matrix <- as.matrix(hb_d1[,-1])
hb_d1_matrix <- apply(hb_d1_matrix, 2, as.numeric)

# Assign rownames
rownames(hb_d1_matrix) <- pathway_names

# Create heatmap
p4 <- pheatmap(
  hb_d1_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  scale = "none",
  color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
  breaks = seq(
    min(hb_d1_matrix, na.rm = TRUE),
    max(hb_d1_matrix, na.rm = TRUE),
    length.out = 101
  )
)

p4 

# Read sheet e
hb_e <- read_excel("Hackbio/hb_stage_2.xlsx", sheet = "e")

# Ensure correct data types
hb_e$half_life <- as.numeric(hb_e$half_life)
hb_e$alpha <- as.numeric(hb_e$alpha)
hb_e$count <- as.numeric(hb_e$count)
hb_e$stage <- as.factor(hb_e$stage)

# Remove NAs
hb_e <- na.omit(hb_e)

# Bubble plot
p5 <- ggplot(hb_e, aes(x = half_life,
                 y = alpha,
                 color = stage,
                 size = count)) +
  geom_point(alpha = 0.8) +
  scale_size_continuous(range = c(3, 12)) +
  theme_classic() +
  labs(
    x = "Half-life",
    y = "Alpha",
    color = "Stage",
    size = "Count"
  )
p5

hb_f <- read_excel("Hackbio/hb_stage_2.xlsx", sheet = "f")

#  column  by position
colnames(hb_f)[1:3] <- c("cell_type", "stage", "proportion")

# Subset s00h and s72h
hb_f <- hb_f[hb_f$stage %in% c("s00h", "s72h"), ]

# Colors using your function + palette
cell_cols <- setNames(
  c(
    transparent_color(hb_pal[4], 40),  # B
    transparent_color(hb_pal[1], 40)   # Plasma
  ),
  unique(hb_f$cell_type)
)

# Plot
p6 <- ggplot(hb_f, aes(x = stage, y = proportion, fill = cell_type)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.3) +  # bar borders
  scale_fill_manual(values = cell_cols) +
  scale_y_continuous(limits = c(0, 0.3)) +
  theme_classic() +
  theme(
    legend.box.background = element_rect(color = "black", fill = NA), # legend border
    legend.background = element_rect(fill = "white"),
    legend.key = element_rect(color = "black")
  ) +
  labs(
    x = "Time",
    y = "Proportion",
    fill = "Cell type"
  )

p6
library(readxl)
library(igraph)
hb_g <- read_excel("Hackbio/hb_stage_2.xlsx", sheet = "g")

# Adjacency matrix
mat <- as.matrix(hb_g[,-1])
rownames(mat) <- hb_g[[1]]
storage.mode(mat) <- "numeric"

# Directed graph
g <- graph_from_adjacency_matrix(
  mat,
  mode = "directed",
  weighted = TRUE,
  diag = FALSE
)

# Remove zero-weight edges safely
g <- delete_edges(g, E(g)[E(g)$weight == 0])

# Normalize weights safely
w_norm <- E(g)$weight / max(E(g)$weight)

# Plot (no separate layout object)
plot(
  g,
  layout = layout_with_fr(g),
  edge.arrow.size = 0.6,
  edge.width = w_norm * 3,
  vertex.size = 28,
  vertex.label.cex = 0.9,
  vertex.color = transparent_color(hb_pal[6], 30),
  edge.color = "grey40"
)


install.packages("patchwork")
library(patchwork)

library(grid)
library(pheatmap)

p3_grob <- grid.grabExpr(
  pheatmap(
    hb_c_matrix,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_df,
    annotation_colors = annotation_colors,
    show_rownames = FALSE,
    scale = "row",
    color = colorRampPalette(c("#2166ac", "white", "#4e79a7"))(100)
  )
)

p4_grob <- grid.grabExpr(
  pheatmap(
    hb_d1_matrix,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    scale = "none",
    color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100)
  )
)
library(ggplotify)

install.packages("ggplotify")
library(ggplotify)

p3_plot <- as.ggplot(p3_grob)
p4_plot <- as.ggplot(p4_grob)
library(patchwork)

final_plot <- ((p1 | p2) /
  (p3_plot | p4_plot) /
  (p5 | p6))

final_plot
library(ggplot2)
ggsave("Hackbio/Figure2_complete.png",
       final_plot,
       width = 14,
       height = 18,
       dpi = 300)
