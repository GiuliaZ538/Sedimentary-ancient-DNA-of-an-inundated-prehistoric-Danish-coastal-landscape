###############Model_figures#####################
#Rscript is given for model1, repeat same steps for model2
#packages
library(ggplot2)
library(tibble)

#subsetting the Y_data file and taxa with support values (beta > 95)
meta_data <- read.csv ("data/meta_data_categories.csv")
Y_clr = readRDS("data/Y_data.rds")

#define predictors (excluding Intercept)
postBeta <- getPostEstimate(model1, parName = "Beta")

target_rows <- 2:4
env_names   <- c("SST", "Sea_Level", "salinityN_scale")

#check significance for each predictor individually
sig_matrix <- postBeta$support[target_rows, ] > 0.95 | postBeta$supportNeg[target_rows, ] > 0.95
#keep taxa that are significant for at least one of the predictors
sig_taxa_mask <- colSums(sig_matrix) > 0
#get the names of taxa that passed this multi-predictor filter
sig_taxa_names <- colnames(postBeta$support)[sig_taxa_mask]

my_predictors <- c("SST", "Sea_Level", "salinityN_scale")
num_preds <- length(my_predictors)
plot_vars <- c("SST","Sea_Level","salinityN_scale")

options(scipen = 999)

support_df <- data.frame(
  Genus      = rep(colnames(model1$Y), each = num_preds),
  Predictor  = rep(my_predictors, times = ncol(Y_clr)),
  mean_beta  = as.vector(postBeta$mean[2:4, ]),
  P_pos      = as.vector(postBeta$support[2:4, ]),
  P_neg      = as.vector(postBeta$supportNeg[2:4, ])
)
#add category column
support_df$new <- meta_data$category[match(support_df$Genus, meta_data$name)]
names(support_df)[names(support_df) == 'new'] <- 'category'
unique(support_df$category)

#filter support data based on previous support filter
support_df_filtered <- support_df %>%
  filter(Genus %in% sig_taxa_names)
unique(support_df_filtered$category)

#unsupported taxa
support_df_excluded <- support_df %>%
  filter(!Genus %in% sig_taxa_names)
write.csv(support_df_excluded, "excluded_nosupport_m1.csv", row.names = FALSE)

#all taxa excluded by category
cat_excluded <- c("Terrestrial Arthropods" ,"Crustaceans", "Terrestrial Arthropods",
                  "Amphibians", "Terrestrial Mammals",
                  "Foraminifera", "Fungi", "Birds", "Woody Plants", "Terrestrial & freshwater plants")

excluded_taxa_category <- support_df_filtered %>%
  filter(category %in% cat_excluded)
write.csv(excluded_taxa_category, "excluded_taxa_category.csv", row.names = FALSE)

support_df_filtered <- support_df_filtered %>%
  filter(!category %in% cat_excluded)
unique(support_df_filtered$category)
write.csv(support_df_filtered, "support_filtered_m1.csv", row.names = FALSE)
########################################
#filter dataset - bivalves, gastropods and fish we keep all of them (also not supported ones)
bivalves_df_all <- support_df %>%
  filter(category == "Bivalves")
fish_df_all <- support_df %>% 
  filter(category == "Fish")
gastropods_df_all <- support_df %>% 
  filter(category == "Gastropods")

seagrass_df <- support_df %>%
  filter(category == "Seagrasses")
macroalgae_df <- support_df_filtered %>%
  filter(category == "Macroalgae")

diet_taxa <- rbind(bivalves_df_all,fish_df_all,gastropods_df_all,seagrass_df,macroalgae_df)

#Non-dietary taxa
Dinoflagellates_df <- support_df_filtered %>%
  filter(category == "Dinoflagellates")

Diatoms_df <- support_df_filtered %>% 
  filter(category == "Diatoms")

Phytoplankton_Protists_df <- support_df_filtered %>% 
  filter(category == "Phytoplankton & Protists")

Marine_Invertebrates_df  <- support_df_filtered %>% 
  filter(category == "Marine Invertebrates")

Environmental_taxa <- rbind(Dinoflagellates_df, Diatoms_df, Phytoplankton_Protists_df, Marine_Invertebrates_df)

#move non-dietary from bivalves list
genera_to_move <- c("Thracia", "Mysia") 
taxa_to_move <- diet_taxa %>%
  filter(Genus %in% genera_to_move) %>%
  mutate(category = "Marine Invertebrates")

#add these modified rows to environmental_taxa
Environmental_taxa <- bind_rows(Environmental_taxa, taxa_to_move)
#remove them from the original diet_taxa3 table so they are fully "moved"
diet_taxa <- diet_taxa %>%
  filter(!Genus %in% genera_to_move)

#add asterisks for significance
Environmental_taxa <- Environmental_taxa %>%
  mutate(
    # Check if either support exceeds 95%
    is_sig = P_pos > 0.95 | P_neg > 0.95,
    
    # Assign asterisks
    sig = case_when(
      P_pos > 0.99  | P_neg > 0.99  ~ "**",
      P_pos > 0.95  | P_neg > 0.95  ~ "*",
      .default = ""
    )
  )

diet_taxa <- diet_taxa %>%
  mutate(
    # Check if either support exceeds 95%
    is_sig = P_pos > 0.95 | P_neg > 0.95,
    
    # Assign asterisks
    sig = case_when(
      P_pos > 0.99  | P_neg > 0.99  ~ "**",
      P_pos > 0.95  | P_neg > 0.95  ~ "*",
      .default = ""
    )
  )

taxa_for_model1 <- rbind(Environmental_taxa, diet_taxa)
write.csv(taxa_for_model1, "taxa_for_model1.csv", row.names = FALSE)
#repeat for model2
################################Building the plot#################
#extract Sea level predictor name
sea_cov <- unique(taxa_for_model1$Predictor)[grep("Sea_level", unique(taxa_for_model1$Predictor), ignore.case = TRUE)[1]]

custom_category_order <- c(
  "Fish",
  "Bivalves",
  "Gastropods",
  "Marine Invertebrates",
  "Seagrasses",
  "Macroalgae",
  "Diatoms" ,
  "Phytoplankton & Protists"
)
sl_df <- taxa_for_model1 %>%
  filter(Predictor == sea_cov) %>%
  distinct(Genus, category, mean_beta)

rev_cats <- rev(custom_category_order)

ordered_taxa_list <- lapply(rev_cats, function(cat_name) {
  sub_df <- sl_df %>% filter(category == cat_name)
  if (nrow(sub_df) == 0) return(character(0))
  # sort ascending so the highest Beta is at the top of each catgeory
  sub_df <- sub_df %>% arrange(mean_beta)
  return(sub_df$Genus)
})
#flatten to a single vector for barplot
taxon_order_rev <- unlist(ordered_taxa_list)
taxon_order_rev <- unique(taxon_order_rev)
num_taxa <- length(taxon_order_rev)

cat_ordered_rev <- sl_df$category[match(taxon_order_rev, sl_df$Genus)]

################ R2 STAT (explanatory power)
#generated by fitting_comparison_waic.R
fit.m1= readRDS("data/fit_model1_insample.rds")
fit.m2 = readRDS("data/fit_model2_insample.rds")

taxon_r2 <- fit.m1$R2
names(taxon_r2) <- model1$spNames
# stop if any plotted taxon is missing
r2_ordered <- taxon_r2[taxon_order_rev]
r2_ordered[r2_ordered < 0] <- 0 

mean (r2_ordered,na.rm = TRUE)
median(r2_ordered, na.rm = TRUE)
range(r2_ordered, na.rm = TRUE)

#checkinf specific r2 values
taxon_r2["Clupea"]
taxon_r2["Sprattus"]
taxon_r2["Mytilus"]

###################Variance partitioning
#subset raw VP
my_predictors <- c("SST", "Sea_Level", "salinityN_scale")
vp_rows <- my_predictors        
vp_mat <- vp1$vals[vp_rows, taxon_order_rev, drop = FALSE]
colSums(vp_mat)

rownames(vp1$vals) 
vp_rows <- c(my_predictors, "Random: time")
vp_mat  <- vp1$vals[vp_rows, taxon_order_rev, drop = FALSE]

#beta and sigma values
beta_full <- taxa_for_model1 %>%
  distinct(Predictor, Genus, .keep_all = TRUE) %>%
  select(Predictor, Genus, mean_beta) %>%
  pivot_wider(names_from = Genus, values_from = mean_beta) %>%
  tibble::column_to_rownames("Predictor") %>%
  as.matrix()

beta_full <- beta_full[my_predictors, taxon_order_rev, drop = FALSE]

sig_star_mat <- taxa_for_model1 %>%
  distinct(Predictor, Genus, .keep_all = TRUE) %>%
  select(Predictor, Genus, sig) %>%
  pivot_wider(names_from = Genus, values_from = sig, values_fill = "") %>%
  tibble::column_to_rownames("Predictor") %>%
  as.matrix()

sig_star_mat[is.na(sig_star_mat)] <- ""
sig_star_mat <- sig_star_mat[my_predictors, taxon_order_rev, drop = FALSE]

col_s <- colSums(vp_mat, na.rm = TRUE)
col_s[col_s == 0] <- 1 
vp_mat <- sweep(vp_mat, 2, col_s, "/")

unique(taxa_for_model1$Genus)

#define common names vs scientific names (model1)###
name_map <- c(
  "Clupea"           = "bold('Herring')~italic('(Clupea)')",
  "Engraulis"        = "bold('Anchovy')~italic('(Engraulis)')",
  "Gobius"           = "bold('Goby')~italic('(Gobius)')",
  "Sprattus"         = "bold('Sprat')~italic('(Sprattus)')",
  "Anguilla"         = "bold('Eel')~italic('(Anguilla)')",
  "Gadus"            = "bold('Cod')~italic('(Gadus)')",
  "Scomber"          = "bold('Mackerel')~italic('(Scomber)')",
  "Platichthys"      = "bold('Flounder')~italic('(Platichthys)')",
  "Pomatoschistus"   = "bold('Sand goby')~italic('(Pomatoschistus)')",
  "Pleuronectes"     = "bold('Plaice')~italic('(Pleuronectes)')",
  "Gobiusculus"      = "bold('Two-spotted goby')~italic('(Gobiusculus)')",
  "Salvelinus"       = "bold('Char')~italic('(Salvelinus)')",
  "Limanda"          = "bold('Dab')~italic('(Limanda)')",
  "Thracia"          = "bold('Thracia clam')~italic('(Thracia)')",
  "Cerastoderma"     = "bold('Common cockle')~italic('(Cerastoderma)')",
  "Abra"             = "bold('Furrow shell')~italic('(Abra)')",
  "Heteranomia"      = "bold('Jingle shell')~italic('(Heteranomia)')",
  "Mysia"            = "bold('Mysia clam')~italic('(Mysia)')",
  "Mytilus"          = "bold('Blue mussel')~italic('(Mytilus)')",
  "Ostrea"           = "bold('Flat oyster')~italic('(Ostrea)')",
  "Littorina"        = "bold('Periwinkle')~italic('(Littorina)')",
  "Steromphala"      = "bold('Top snail')~italic('(Steromphala)')",
  "Harmothoe"        = "bold('Scale worm')~italic('(Harmothoe)')",
  "Clytia"           = "bold('Jellyfish')~italic('(Clytia)')",
  "Arenicola"        = "bold('Lugworm')~italic('(Arenicola)')",
  "Ciona"            = "bold('Vase tunicate')~italic('(Ciona)')",
  "Oikopleura"       = "bold('Appendicularian tunicate')~italic('(Oikopleura)')",
  "Halichondria"     = "bold('Breadcrumb sponge')~italic('(Halichondria)')",
  "Asterias"         = "bold('Starfish')~italic('(Asterias)')",
  "Mertensia"        = "bold('Comb jelly')~italic('(Mertensia)')",
  "Zostera"          = "bold('Eelgrass')~italic('(Zostera)')",
  "Ruppia"           = "bold('Ditch grass')~italic('(Ruppia)')",
  "Halidrys"         = "bold('Sea oak')~italic('(Halidrys)')",
  "Ahnfeltia"        = "bold('Red alga')~italic('(Ahnfeltia)')",
  "Fucus"            = "bold('Rockweed')~italic('(Fucus)')",
  "Pseudo-nitzschia" = "bold('Pennate diatom')~italic('(Pseudo-nitzschia)')",
  "Navicula"         = "bold('Pennate diatom')~italic('(Navicula)')",
  "Phaeocystis"      = "bold('Haptophyte')~italic('(Phaeocystis)')",
  "Teleaulax"        = "bold('Cryptophyte')~italic('(Teleaulax)')",
  "Aureococcus"      = "bold('Haptophyte')~italic('(Aureococcus)')",
  "Micromonas"       = "bold('Green microalga')~italic('(Micromonas)')",
  "Ostreococcus"     = "bold('Green microalga')~italic('(Ostreococcus)')",
  "Nannochloropsis"  = "bold('Stramenopiles')~italic('(Nannochloropsis)')",
  "Bathycoccus"      = "bold('Green microalga')~italic('(Bathycoccus)')",
  "Bigelowiella"     = "bold('Flagellates')~italic('(Bigelowiella)')",
  "Emiliania"        = "bold('Haptophyte')~italic('(Emiliania)')",
  "Pseudopedinella"  = "bold('Stramenopiles')~italic('(Pseudopedinella)')",
  "Gracilechinus"    = "bold('Sea urchin')~italic('(Gracilechinus)')",
  "Lepidochitona" = "bold('Chiton')~italic('(Lepidochitona)')",
  "Bolinopsis" = "bold('Comb jelly')~italic('(Bolinopsis)')",
  "Rhizosolenia" = "bold('Centric diatom')~italic('(Rhizosolenia)')",
  "Picochlorum" = "bold('Green microalga')~italic('(Picochlorum)')",
  "Pycnococcus" = "bold('Green microalga')~italic('(Pycnococcus)')",
  "Skeletonema" = "bold('Centric diatom')~italic('(Skeletonema)')"
)

#define common names vs scientific names (model2)###
name_map <- c(
  "Lingulaulax"     = "bold('Dinoflagellate')~italic('(Lingulaulax)')",
  "Chaetoceros"     = "bold('Centric diatom')~italic('(Chaetoceros)')",
  "Navicula"        = "bold('Pennate diatom')~italic('(Navicula)')",
  "Pseudo-nitzschia" = "bold('Pennate diatom')~italic('(Pseudo-nitzschia)')",
  "Aureococcus"     = "bold('Haptophyte')~italic('(Aureococcus)')",
  "Bigelowiella"    = "bold('Flagellate')~italic('(Bigelowiella)')",
  "Emiliania"       = "bold('Haptophyte')~italic('(Emiliania)')",
  "Micromonas"      = "bold('Green microalgae')~italic('(Micromonas)')",
  "Nannochloropsis" = "bold('Stramenopiles')~italic('(Nannochloropsis)')",
  "Pseudopedinella" = "bold('Stramenopiles')~italic('(Pseudopedinella)')",
  "Teleaulax"       = "bold('Cryptophyte')~italic('(Teleaulax)')",
  "Ostreococcus"    = "bold('Green microalgae')~italic('(Ostreococcus)')",
  "Phaeocystis"     = "bold('Haptophyte')~italic('(Phaeocystis)')",
  "Arenicola"       = "bold('Lugworm')~italic('(Arenicola)')",
  "Asterias"        = "bold('Starfish')~italic('(Asterias)')",
  "Clytia"          = "bold('Jellyfish')~italic('(Clytia)')",
  "Harmothoe"       = "bold('Scale worm')~italic('(Harmothoe)')",
  "Oikopleura"      = "bold('Appendicularian tunicate')~italic('(Oikopleura)')",
  "Flustra"         = "bold('Hornwrack')~italic('(Flustra)')",
  "Mertensia"       = "bold('Comb jelly')~italic('(Mertensia)')",
  "Gracilechinus"   = "bold('Sea urchin')~italic('(Gracilechinus)')",
  "Clupea"          = "bold('Herring')~italic('(Clupea)')",
  "Platichthys"     = "bold('Flounder')~italic('(Platichthys)')",
  "Gadus"           = "bold('Cod')~italic('(Gadus)')",
  "Limanda"         = "bold('Dab')~italic('(Limanda)')",
  "Pleuronectes"    = "bold('Plaice')~italic('(Pleuronectes)')",
  "Anguilla"        = "bold('Eel')~italic('(Anguilla)')",
  "Gobius"          = "bold('Goby')~italic('(Gobius)')",
  "Scomber"         = "bold('Mackerel')~italic('(Scomber)')",
  "Pomatoschistus"  = "bold('Sand goby')~italic('(Pomatoschistus)')",
  "Sprattus"        = "bold('Sprat')~italic('(Sprattus)')",
  "Salvelinus"      = "bold('Char')~italic('(Salvelinus)')",
  "Gobiusculus"     = "bold('Two-spotted goby')~italic('(Gobiusculus)')",
  "Engraulis"       = "bold('Anchovy')~italic('(Engraulis)')",
  "Abra"            = "bold('Furrow shell')~italic('(Abra)')",
  "Cerastoderma"    = "bold('Common cockle')~italic('(Cerastoderma)')",
  "Mytilus"         = "bold('Blue mussel')~italic('(Mytilus)')",
  "Thracia"         = "bold('Thracia clam')~italic('(Thracia)')",
  "Ostrea"          = "bold('Flat oyster')~italic('(Ostrea)')",
  "Heteranomia"     = "bold('Jingle shell')~italic('(Heteranomia)')",
  "Mysia"           = "bold('Mysia clam')~italic('(Mysia)')",
  "Zostera"         = "bold('Eelgrass')~italic('(Zostera)')",
  "Ahnfeltia"       = "bold('Red alga')~italic('(Ahnfeltia)')",
  "Fucus"           = "bold('Rockweed')~italic('(Fucus)')",
  "Halidrys"        = "bold('Sea oak')~italic('(Halidrys)')",
  "Steromphala"     = "bold('Top snail')~italic('(Steromphala)')",
  "Littorina"       = "bold('Periwinkle')~italic('(Littorina)')",
  "Bathycoccus"      = "bold('Green microalgae')~italic('(Bathycoccus)')",
  "Ruppia"           = "bold('Ditch grass')~italic('(Ruppia)')",
  "Chlorellaceae" = "bold('Green microalga')~italic('(Chlorellaceae)')",
  "Picochlorum" = "bold('Green microalga')~italic('(Picochlorum)')",
  "Pycnococcus" = "bold('Green microalga')~italic('(Pycnococcus)')",
  "Rhynchopus" = "bold('Flagellate')~italic('(Rhynchopus)')",
  "Plagiotropis" = "bold('Pennate diatom')~italic('(Plagiotropis)')",
  "Ciona"            = "bold('Vase tunicate')~italic('(Ciona)')",
  "Rhizosolenia" = "bold('Centric diatom')~italic('(Rhizosolenia)')",
  "Bolinopsis" = "bold('Comb jelly')~italic('(Bolinopsis)')",
  "Halichondria"     = "bold('Breadcrumb sponge')~italic('(Halichondria)')",
  "Lepidochitona" = "bold('Chiton')~italic('(Lepidochitona)')"
)
#helper function to map Beta values to colors
heat_cols <- colorRampPalette(c("#8B1A1A", "white","#238B45"))(100)
beta_to_col <- function(val, zlim, col_palette) {
  if(is.na(val)) return("grey")
  idx <- round((val - zlim[1]) / (zlim[2] - zlim[1]) * 99) + 1
  idx <- max(1, min(100, idx))
  return(col_palette[idx])
}
#format plot labels
formatted_labels <- sapply(taxon_order_rev, function(x) {
  if (x %in% names(name_map)) {
    parse(text = name_map[x])[[1]]
  } else {
    parse(text = paste0("bold('", x, "')"))[[1]]
  }
})

#Variance partitioning color code
cols_vp <- c(
  "SST"                 = "#08519C",  # Deep Marine Blue (L* ~ 35)
  "Sea_Level"          = "#A4D3EE",  # Pale Ice Blue (L* ~ 90)
  "salinityN_scale"     = "#2B6B78",  # True Deep Petrol Teal (L* ~ 35, distinct green-blue)
  "Random: Time"        = "#efefef"  # Mid-Light Gray (L* ~ 77)
)

####Plotting ########################
#layout geometry coordinates
r2_x_left  <- 1.08
r2_x_right <- 1.28
x_start    <- 1.38
strip_w    <- 0.12
gap        <- 0.02
bar_h      <- 0.8

max_beta <- max(abs(beta_full), na.rm = TRUE)
zlim     <- c(-max_beta, max_beta)
max_r2_scale <- max(0.5, ceiling(max(r2_ordered) * 10) / 10)

pdf("HMSC_model1.pdf", height = 16, width = 15)
par(mar = c(12, 28, 6, 18), xpd = TRUE)

#horizontal barplot
bp <- barplot(
  vp_mat, 
  horiz     = TRUE, 
  col       = cols_vp, 
  border    = NA, 
  names.arg = rep("", num_taxa), 
  las       = 1, 
  xlim      = c(0, 1.8), 
  axes      = FALSE
)
#custom formatted names on the y-axis
for (i in seq_along(bp)) {
  text(
    x      = -0.02, 
    y      = bp[i], 
    labels = formatted_labels[[i]], 
    adj    = c(1, 0.5), 
    cex    = 1.2
  )
}
#category dividers & category Labels
cat_splits <- which(cat_ordered_rev[-1] != cat_ordered_rev[-length(cat_ordered_rev)])
x_end_line <- x_start + length(plot_vars) * (strip_w + gap) - gap

for (s in cat_splits) {
  y_line <- (bp[s] + bp[s + 1]) / 2
  lines(
    x   = c(-0.85, x_end_line), 
    y   = c(y_line, y_line), 
    col = "grey75", 
    lty = "dashed", 
    lwd = 0.8
  )
}
unique_cats_in_plot <- unique(na.omit(cat_ordered_rev))
for (cat_name in unique_cats_in_plot) {
  idx <- which(cat_ordered_rev == cat_name)
  text(
    x      = -0.75, 
    y      = mean(bp[idx]), 
    labels = cat_name, 
    font   = 2, 
    cex    = 0.75, 
    adj    = c(1, 0.5), 
    col    = "black"
  )
}

#r2 dot plot
rect(
  xleft   = r2_x_left, 
  ybottom = min(bp) - bar_h / 2, 
  xright  = r2_x_right, 
  ytop    = max(bp) + bar_h / 2, 
  col     = "white", 
  border  = "grey40", 
  lwd     = 0.8
)

r2_tick_x <- seq(r2_x_left, r2_x_right, length.out = 3)
segments(
  x0  = r2_tick_x[2], 
  y0  = min(bp) - bar_h / 2, 
  x1  = r2_tick_x[2], 
  y1  = max(bp) + bar_h / 2, 
  col = "grey75", 
  lty = "solid", 
  lwd = 1.4
)
r2_x_pos <- r2_x_left + (r2_ordered / max_r2_scale) * (r2_x_right - r2_x_left)
points(
  x   = r2_x_pos, 
  y   = bp, 
  pch = 21, 
  bg  = "black", 
  col = "black", 
  cex = 0.85
)
#header
text(
  x      = (r2_x_left + r2_x_right) / 2, 
  y      = max(bp) + 1.2, 
  labels = expression(R^2), 
  cex    = 0.8, 
  font   = 2, 
  adj    = c(0.5, 0)
)
#bottom Axis
r2_ticks <- seq(0, max_r2_scale, length.out = 3)
segments(x0 = r2_x_left, y0 = 0, x1 = r2_x_right, y1 = 0, col = "grey40", lwd = 0.8)
segments(x0 = r2_tick_x, y0 = 0, x1 = r2_tick_x, y1 = -0.3, col = "grey40", lwd = 0.8)
text(x = r2_tick_x, y = -0.9, labels = sprintf("%.2f", r2_ticks), cex = 0.55)

#Beta heatmap strips & significance asterisks
for (k in 1:length(plot_vars)) { 
  xl <- x_start + (k - 1) * (strip_w + gap)
  xr <- xl + strip_w
  
  for (j in 1:num_taxa) {
    cell_col <- beta_to_col(beta_full[k, j], zlim, heat_cols)
    rect(xl, bp[j] - bar_h / 2, xr, bp[j] + bar_h / 2, col = cell_col, border = NA)
    
    star_val <- sig_star_mat[k, j]
    if (!is.na(star_val) && star_val != "") {
      text(
        x      = (xl + xr) / 2, 
        y      = bp[j] - 0.05, 
        labels = star_val, 
        cex    = 0.75, 
        font   = 2, 
        col    = "black"
      )
    }
  }

#predictor names at top
  text(
    x      = (xl + xr) / 2, 
    y      = max(bp) + 1.2, 
    labels = plot_vars[k], 
    cex    = 0.7, 
    srt    = 45, 
    adj    = c(0, 0)
  )
}
#horizontal Beta Gradient Legend ---
leg_y     <- -1.5        
leg_h     <- 0.5          
leg_x_end <- x_start + length(plot_vars) * (strip_w + gap) - gap

legend_image <- as.raster(matrix(heat_cols, nrow = 1))
rasterImage(legend_image, xleft = x_start, ybottom = leg_y, 
            xright = leg_x_end, ytop = leg_y + leg_h)

text(
  x      = seq(x_start, leg_x_end, length.out = 3), 
  y      = leg_y - 0.6, 
  labels = round(seq(zlim[1], zlim[2], length.out = 3), 2), 
  cex    = 0.6
)

text(
  x      = (x_start + leg_x_end) / 2, 
  y      = leg_y + leg_h + 0.6, 
  labels = expression(paste("Posterior mean ", beta)), 
  cex    = 0.7, 
  font   = 2
)
#VP qxis & bottom legend
axis(1, at = seq(0, 1, 0.25), labels = paste0(seq(0, 100, 25), "%"), cex.axis = 0.8, pos = 0)
mtext("Proportion of total explained variance", side = 1, line = 2.5, at = 0.5, cex = 0.8, font = 2)

legend(
  x      = 0, 
  y      = -4.5, 
  legend = rownames(vp_mat), 
  fill   = cols_vp, 
  border = NA, 
  bty    = "n", 
  cex    = 0.7, 
  horiz  = TRUE
)
dev.off()