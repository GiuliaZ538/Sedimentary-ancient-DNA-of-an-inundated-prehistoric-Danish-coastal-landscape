###########################Eukaryotic reads - ancient DNA authentication ###################
#packages
library(forcats)
library(future)
library(ggh4x)
library(gghighlight)
library(ggplot2)
library(ggpubr)
library(ggridges)
library(gplots)
library(gridExtra)
library(lvplot)
library(patchwork)
library(plotly)
library(purrr)
library(qpdf)
library(RColorBrewer)
library(readxl)
library(reshape2)
library(rioja)
library(scales)
library(stringr)
library(tidyverse)
library(vegan)
library(viridis)

#load functions
source ("02_metaDMG/Functions/damage_est_function.R")
source ("02_metaDMG/Functions/dmg.R")
source ("02_metaDMG/Functions/get_calculate_plot_grid.R")
source ("02_metaDMG/Functions/get_dmg_decay_fit.R")
source ("02_metaDMG/Functions/perk_wrapper_function.R")
source ("02_metaDMG/Functions/perk_wrapper.R")
source ("02_metaDMG/Functions/perk.R")

#load raw files
metadata <- read.csv ("data/metadata.csv", sep = ",")
metadata_reads <- read.csv ("data/metadata_reads.csv", sep = ",")
au23 <- read.csv("data/concatenated_metaDMG_AU23.tsv", sep = "\t")
au24 <- read.csv("data/concatenated_metaDMG_AU24.tsv", sep = "\t")

#change filename column
names(au23)[names(au23) == "filename"] <- "sample"
names(au24)[names(au24) == "filename"] <- "sample"

#changing sample name to short format 
df1 <- au23
df2 <- au24

df1$Short_names <- sub(".*(AU\\d+).*-(\\d+)_.*", "\\1_\\2", df1$sample)
unique(df1$Short_names)

df2$Short_names <- sub(".*(WP1\\.AU24\\.(?:TU|THU)\\.\\d+).*", "\\1", df2$sample)
unique(df2$Short_names)

au23 <- df1
au24 <- df2

#filtering at genus level
au23_genus100 <- au23 %>% filter(nreads >= 100, grepl ("genus", rank))
au24_genus100 <- au24 %>% filter(nreads >= 100, grepl ("genus", rank))

#add column with domains
au23_genus100d <- au23_genus100 %>%
  mutate(Domain = case_when(
    # If the path contains 'Viruses' or starts with 'v__', label as Virus
    grepl("virus", taxa_path, ignore.case = TRUE) ~ "Viruses",
    # If it's already labeled d__Bacteria or d__Archaea
    grepl("Bacteria", taxa_path) ~ "Bacteria",
    grepl("Archaea", taxa_path) ~ "Archaea",
    # Catch-all for Eukaryotes if they don't have the d__ prefix
    grepl("Eukaryot", taxa_path, ignore.case = TRUE) ~ "Eukaryota",
    TRUE ~ "Unclassified/Other"
  ))
unique(au23_genus100d$Domain)

#check for AU24 classification domains
au24_genus100d <- au24_genus100 %>%
  mutate(Domain = case_when(
    # If the path contains 'Viruses' or starts with 'v__', label as Virus
    grepl("virus", taxa_path, ignore.case = TRUE) ~ "Viruses",
    # If it's already labeled d__Bacteria or d__Archaea
    grepl("Bacteria", taxa_path) ~ "Bacteria",
    grepl("Archaea", taxa_path) ~ "Archaea",
    # Catch-all for Eukaryotes if they don't have the d__ prefix
    grepl("Eukaryot", taxa_path, ignore.case = TRUE) ~ "Eukaryota",
    TRUE ~ "Unclassified/Other"
  ))
unique(au24_genus100d$Domain)

#filter for Eukaryotes only
au23_genus100_euk <- au23_genus100d %>%
  filter(
    str_detect(taxa_path, "Eukaryota") & 
      !str_detect(taxa_path, "Bacteria") & 
      !str_detect(taxa_path, "Archaea") & 
      !str_detect(taxa_path, "Viruses")
  )
au24_genus100_euk <- au24_genus100d %>%
  filter(
    str_detect(taxa_path, "Eukaryota") & 
      !str_detect(taxa_path, "Bacteria") & 
      !str_detect(taxa_path, "Archaea") & 
      !str_detect(taxa_path, "Viruses")
  )

#Calculating Concordance Correlation Coefficient (CCC)
set.seed(42)

au23_genus100_euk <- au23_genus100_euk |> 
  dplyr::rename(label = Short_names)|> 
  dplyr::rename(tax_name = taxid, n_reads = nreads)
samples <- au23_genus100_euk$label |> unique()
dat23_euk100 <- dmg_fwd_CCC(au23_genus100_euk, samples, ci = "asymptotic", nperm = 100, nproc = 10)

au24_genus100_euk <- au24_genus100_euk |> 
  dplyr::rename(label = Short_names)|> 
  dplyr::rename(tax_name = taxid, n_reads = nreads)
samples <- au24_genus100_euk$label |> unique()
dat24_euk100 <- dmg_fwd_CCC(au24_genus100_euk,samples,ci = "asymptotic", nperm = 100, nproc = 4)

#applying thresholds
dat23_euk100_filt <- dat23_euk100 |>
  ungroup() |>
  inner_join(au23_genus100_euk) |>
  mutate(fit = ifelse(rho_c >= 0.85 & C_b > 0.9 & round(rho_c_perm_pval, 3) < 0.1 & !is.na(rho_c), "good", "bad")) |>
  mutate(fit = ifelse(q_CI_h >= 1 | c_CI_l <= 0, "bad", fit))

dat24_euk100_filt <- dat24_euk100 |>
  ungroup() |>
  inner_join(au24_genus100_euk) |>
  mutate(fit = ifelse(rho_c >= 0.85 & C_b > 0.9 & round(rho_c_perm_pval, 3) < 0.1 & !is.na(rho_c), "good", "bad")) |>
  mutate(fit = ifelse(q_CI_h >= 1 | c_CI_l <= 0, "bad", fit))

datextracted_euk100_fit <- datextracted_euk100 |>
  ungroup() |>
  inner_join(extracted_familyD) |>
  mutate(fit = ifelse(rho_c >= 0.85 & C_b > 0.9 & round(rho_c_perm_pval, 3) < 0.1 & !is.na(rho_c), "good", "bad")) |>
  mutate(fit = ifelse(q_CI_h >= 1 | c_CI_l <= 0, "bad", fit))

datextracted_euk100_fit <- datextracted_euk100_fit %>%
  rename(name = family_name)

au24_join_fit <- rbind(datextracted_euk100_fit, dat23_euk100_filt, dat24_euk100_filt)
write.csv(au24_join_fit, "au24_join_fit.csv")

#emove control
au24_join_fitC <- au24_join_fit %>%
  filter(!grepl("Exr", label))
unique(au24_join_fitC$label)

table <- au24_join_fitC %>%
  group_by(Short_names) %>%
  mutate(A_threshold = quantile(A[fit == "good" & Zfit > 2], probs = 0.1, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(is_dmg = ifelse(A > A_threshold & fit == "good" & Zfit > 2, "Damaged", "Non-damaged"))
unique(table$A_threshold)

#density plot (Supplementary Fig.8)
selected_sites <- c("AU24_THU", "AU24_TUE", "AU23") # Replace with your actual site names
png(file = "AU_Damage_Density_overview.png", width = 6, height = 10, units = "in", res = 600)
au24_join_fitC %>%
  # 1. Filter for breadth and your specific sites
  filter(nreads > 500) %>%
  filter(CoreID %in% selected_sites) %>%
  # 2. Lock in site order for the legend
  mutate(CoreID = factor(CoreID, levels = selected_sites)) %>%
  # 3. Plot with transparency (alpha) to see overlapping areas
  ggplot(aes(x = A, fill = CoreID, color = CoreID)) +
  geom_density(alpha = 0.3) +
  theme_minimal() +
  labs(
    title = "Damage (A) Distribution by CoreID",
    x = "Damage Value (A)",
    y = "Density"
  ) +
  theme(legend.position = "bottom")
dev.off()

#(supplementary fig. 9) CANT FIND THE ONES FROM METADMG EUKARYOTES ! I changed it
# 1. Shared data prep so both panels have identical y-axis order
table$Median_ages_BP <- as.numeric(table$Median_ages_BP)
core_labels <- c(
  "AU24THU" = "Core 3",
  "AU24TU"  = "Core 2",
  "AU23"    = "Core 1"
)

df_plot <- tableC %>% 
  filter(Site %in% site_order) %>%
  mutate(
    Median_ages_BP = as.numeric(as.character(Median_ages_BP)),
    is_dmg = recode(is_dmg, "Damaged" = "good", "Non-damaged" = "bad"),
    Short_label = fct_rev(reorder(Short_label, Median_ages_BP, na.rm = TRUE))
  )

plotAe <- ggplot(df_plot, aes(x = A, y = Short_label)) +
  geom_point(aes(color = is_dmg),
             position = position_jitter(height = 0.2),
             alpha = 0.4, size = 1.2) +
  geom_point(aes(x = A_b_threshold),
             shape = "|", size = 4, color = "grey50") +
  facet_grid(Site ~ ., scales = "free_y", space = "free_y")+
  scale_color_manual(values = c("good" = "#00CDCD", "bad" = alpha("#FF4040", 0.8))) +
  labs(title = "a",
       x = "Damage (A)",
       y = "Sample name",
       color = "Fit") +
  theme_minimal() +
  theme(
    strip.text.y = element_blank(), # Hidden on left panel so strips only appear on the right
    axis.text.y = element_text(size = 6),
    panel.spacing = unit(0.3, "lines"),
    legend.position = "bottom",
    panel.border = element_rect(color = "grey90", fill = NA, linewidth = 0.5)
  )

# 3. Panel B: Read Length (mean_L)
plotBe <- ggplot(df_plot, aes(x = mean_rlen, y = Short_label)) +
  geom_point(aes(color = is_dmg),
             position = position_jitter(height = 0.2),
             alpha = 0.4, size = 1.2) +
  scale_x_continuous(limits = c(30, 120),
                     breaks = seq(30, 120, by = 20)) +
  facet_grid(Site ~ ., scales = "free_y", space = "free_y",
             labeller = labeller(Site = core_labels))+
  scale_color_manual(values = c("good" = "#00CDCD", "bad" = alpha("#FF4040", 0.3))) +
  labs(title = "b",
       subtitle = " ", # Keeps plot top aligned with plotA
       x = "Mean length (bp)",
       y = NULL,
       color = "Fit") +
  theme_minimal() +
  theme(
    strip.text.y = element_text(angle = -90, face = "bold", size = 9),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y = element_blank(),
    panel.spacing = unit(0.3, "lines"),
    legend.position = "bottom",
    panel.border = element_rect(color = "grey90", fill = NA, linewidth = 0.5)
  )

#4. Combine and save
pdf("Damage_threshold.pdf", width = 8, height = 10)
(plotAe + theme(legend.position = "none") | plotBe) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
dev.off()

#Assess damage profiles good - bad fits
tax_au24 <- dat24_euk100_filt |>
  ungroup() |>
  filter(fit == "good") |>
  group_by(label) |>
  slice_sample(n = 100) |>
  ungroup()

tax_au23 <- dat23_euk100_filt |>
  ungroup() |>
  filter(fit == "good") |>
  group_by(label) |>
  slice_sample(n = 100) |>
  ungroup()

#plot
#to run also for au23
plots24_good_100 <- purrr::map(
  .x = samples,
  dat = tax_au23,
  .f = function(x, dat, orient = "fwd", pos = 25, 
                p_breaks = c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)) {
    
    data <- dat |> dplyr::filter(label == x)
    n_plots <- length(data$tax_name)
    
    # Create all plots with smaller text
    l <- lapply(data$name, function(X) {
      df1 <- data |> dplyr::filter(name == X)
      
      # Extract the number of reads for this specific plot
      # We take the first value in case there are multiple rows
      reads <- df1$n_reads[1]
      
      p <- get_dmg_decay_fit(df1, orient = orient, pos = pos, p_breaks = p_breaks)
      
      # Combine Name and n_reads into the title
      p <- p + ggtitle(paste0(X, " (n = ", format(reads, scientific = FALSE), ")"))
      
      # Make text smaller for readability in dense layouts
      p + theme(
        plot.title = element_text(size = 8, face = "bold"),
        axis.title = element_text(size = 7),
        axis.text = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7)
      )
    })
    
    # Split plots into chunks of 25 per page (bigger plots)
    plot_chunks <- split(l, ceiling(seq_along(l) / 25))
    n_pages <- length(plot_chunks)
    
    # Group pages into sets of 4 per PDF
    pdf_groups <- split(seq_len(n_pages), ceiling(seq_len(n_pages) / 4))
    
    # Create multiple PDFs
    purrr::iwalk(pdf_groups, function(page_indices, group_idx) {
      pdf_file <- sprintf("plots_%s_part%s.pdf", x, group_idx)
      pdf(pdf_file, width = 14, height = 10)  # slightly larger landscape pages
      
      for (i in page_indices) {
        page_plots <- plot_chunks[[i]]
        grid_size <- calculate_plot_grid(length(page_plots))
        plot <- ggpubr::ggarrange(
          plotlist = page_plots, 
          ncol = grid_size$cols, 
          nrow = grid_size$rows, 
          align = "hv"
        )
        tit <- paste0(x, " -- ", unique(data$label))
        annotated <- ggpubr::annotate_figure(
          plot, 
          top = ggpubr::text_grob(tit, color = "black", face = "bold", size = 10)
        )
        print(annotated)
      }
      dev.off()
    })
  },
  .progress = TRUE
)

# merge all PDFs into one big file
pdf_good23_100 <- list.files(pattern = "^plots_.*\\.pdf$")
pdf_combine(input = pdf_good23_100, output = "plots_23good_100_merged.pdf")

# 100 reads, bad fit file
tax_bad23<- dat23_euk10_filt |>
  ungroup() |>
  filter(fit == "bad") |>
  group_by(label) |>
  slice_sample(n = 100) |>
  ungroup()

tax_bad24 <- dat24_euk10_filt |>
  ungroup() |>
  filter(fit == "bad") |>
  group_by(label) |>
  slice_sample(n = 100) |>
  ungroup()

#plot - modified number of reads specified 
#to run also for au23
plots_bad24_100<- purrr::map(
  .x = samples,
  dat = tax_bad24,
  .f = function(x, dat, orient = "fwd", pos = 25, 
                p_breaks = c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)) {
    
    data <- dat |> dplyr::filter(label == x)
    n_plots <- length(data$tax_name)
    
    # Create all plots with smaller text
    l <- lapply(data$name, function(X) {
      df1 <- data |> dplyr::filter(name == X)
      
      # Extract the number of reads for this specific plot
      # We take the first value in case there are multiple rows
      reads <- df1$n_reads[1]
      
      p <- get_dmg_decay_fit(df1, orient = orient, pos = pos, p_breaks = p_breaks)
      
      # Combine Name and n_reads into the title
      p <- p + ggtitle(paste0(X, " (n = ", format(reads, scientific = FALSE), ")"))
      
      # Make text smaller for readability in dense layouts
      p + theme(
        plot.title = element_text(size = 8, face = "bold"),
        axis.title = element_text(size = 7),
        axis.text = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7)
      )
    })
    
    # Split plots into chunks of 25 per page (bigger plots)
    plot_chunks <- split(l, ceiling(seq_along(l) / 25))
    n_pages <- length(plot_chunks)
    
    # Group pages into sets of 4 per PDF
    pdf_groups <- split(seq_len(n_pages), ceiling(seq_len(n_pages) / 4))
    
    # Create multiple PDFs
    purrr::iwalk(pdf_groups, function(page_indices, group_idx) {
      pdf_file <- sprintf("plots_%s_part%s.pdf", x, group_idx)
      pdf(pdf_file, width = 14, height = 10)  # slightly larger landscape pages
      
      for (i in page_indices) {
        page_plots <- plot_chunks[[i]]
        grid_size <- calculate_plot_grid(length(page_plots))
        plot <- ggpubr::ggarrange(
          plotlist = page_plots, 
          ncol = grid_size$cols, 
          nrow = grid_size$rows, 
          align = "hv"
        )
        tit <- paste0(x, " -- ", unique(data$label))
        annotated <- ggpubr::annotate_figure(
          plot, 
          top = ggpubr::text_grob(tit, color = "black", face = "bold", size = 10)
        )
        print(annotated)
      }
      dev.off()
    })
  },
  .progress = TRUE
)

# merge all PDFs into one big file
pdf_bad24_100 <- list.files(pattern = "^plots_.*\\.pdf$")
pdf_combine(input = pdf_bad24_100, output = "plots_bad24_100_merged.pdf")
##############
#normalizing by sequencing depth (reds before mapping)
normalized_data_euk100 <- au24_join_fitC %>%
  # This 'join' attaches the correct 'TotalReads' to every row based on SampleID
  left_join(metadata_reads, by = join_by(Short_names == Sample_name)) %>%
  mutate(
    # CPM Calculation: (Raw / Sample-Specific Total) * 1,000,000
    NormCount = (n_reads / reads_after_sga_filtering ) * 100) 
write.csv(normalized_data_euk100, file = "AU_metaDMG_eukaryotes100_normalized_all.csv")

#Plot damage by taxonomic group (Extended Data Fig.1)
dat_plot <- dat_euk100 %>%
  filter(!(category %in% excluded_categories_low))
unique(dat_main_categories$category)

plot_data_final <- dat_plot %>%
  # 1. Remove unwanted categories
  filter(!(category %in% excluded_categories_low))   %>%
  # 2. Fix the data type for the Age column
  mutate(Median_ages_BP = as.numeric(as.character(Median_ages_BP))) %>%
  # 3. Calculate total abundance per taxon (to find the 'winners')
  group_by(category, name) %>%
  mutate(taxon_total = sum(NormCount, na.rm = TRUE)) %>%
  ungroup() %>%
  # 4. Filter to keep only the top_n_value taxa per category
  group_by(category) %>%
  filter(taxon_total %in% sort(unique(taxon_total), decreasing = TRUE))%>%
  ungroup() %>%
  # Set the order of the facets by Realm
  mutate(realm = factor(realm, levels = c("Benthic", "Pelagic", "Terrestrial"))) %>%
  # Reorder the 'name' column based on the 'realm' column
  mutate(name = reorder(name, as.numeric(realm)))

quartz()
plotAc <- plot_data_final %>% 
  ggplot(aes(x = Median_ages_BP, y = A)) +
  #geom_jitter(aes(color = fit), alpha = 0.2, size = 1) +
  #geom_boxplot(aes(fill = fit), outlier.shape = NA, alpha = 0.7) +
  geom_boxplot(aes(fill = fit), outlier.shape = NA, alpha = 0.5, width = 0.5) +
  # 2. Draw jitter second so points are on top
  geom_jitter(aes(color = fit), alpha = 0.5, size = 1, width = 0.1) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") + 
  coord_flip() +
  scale_x_reverse() +
  theme_minimal() +
  labs(x = "Median Ages BP", y = "Damage (A)", title = "DNA Damage") +
  theme(
    # This removes the text and the background box for the facets
    strip.text.y = element_blank(),
    strip.background = element_blank(),
    legend.position = "none"
  )
plotAc

plotBc <- plot_data_final %>% 
  ggplot(aes(x = Median_ages_BP, y = mean_rlen)) +
  #geom_jitter(aes(color = fit), alpha = 0.2, size = 1) +
  #geom_boxplot(aes(fill = fit), outlier.shape = NA, alpha = 0.7) +
  geom_boxplot(aes(fill = fit), outlier.shape = NA, alpha = 0.5, width = 0.5) +
  # 2. Draw jitter second so points are on top
  geom_jitter(aes(color = fit), alpha = 0.5, size = 1, width = 0.1) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") + 
  coord_flip() +
  scale_x_reverse() +
  theme_minimal() +
  labs(x = "", y = "Mean Read Length (bp)", title = "Fragmentation") +
  theme(
    strip.text.y = element_text(angle = 0, size = 8, face = "bold"),
    axis.text.y = element_blank(), # Remove redundant ages on the second plot
    axis.ticks.y = element_blank()
  )
plotBc

# 4. Patchwork & Save
final_plotb <- (plotAc | plotBc) + 
  plot_layout(guides = "collect") & 
  theme(legend.position = "bottom")

#save png file
png(file = "AU_dmg_summary_byCategory.png", width = 10, height = 10, units = "in", res = 600)
print(final_plotb)
dev.off()

metaDMG_norm <- read.csv("~/Documents/COPENHAGEN/PROGETTO/SEACHANGE/CORES_AARHUS/AU_24/Data_processing/Last_AGG/AU23_24_cores/AU_metaDMG_damaged_euk100_normalized.csv")
