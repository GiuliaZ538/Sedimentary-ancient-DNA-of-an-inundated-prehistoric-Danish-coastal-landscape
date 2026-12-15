#############Preparing Y_data and X_data for model run#####################
#packages
library(corrplot)

#load files
data <- read.csv ("data/metaDMG_euk100_norm.csv")
X_data <- readRDS("data/X_data.rds")

####################X_data
#loqd variable tables
seaL <- read.csv("data/seaL.csv")
sst <- read.csv("data/sst.csv")
salinity_norse <- read.csv("data/Salinity_norsminde_diatoms.csv")

#start building X_data from data with correct age range
X_data <- data.frame(AgeBP = data$Median_agesBP)

#interpolate variables with ages
X_data$sst <- approx(x = sst$Ages, y = sst$Temperature_C, 
                    xout = X_data$AgeBP, rule = 2)$y
X_data$SeaLevel <- approx(x = seaL$Ages, y = seaL$Relative_level_m, 
                         xout = X_data$AgeBP, rule = 2)$y
X_data$salinityN <- approx(x = salinity_norse$AgeBP, y = salinity_norse$gL_1, 
                           xout = X_data$AgeBP, rule = 2)$y
#scale variables
X_data$sst <- as.numeric(scale(X_data$sst))
X_data$SeaLevel <- as.numeric(scale(X_data$SeaLevel))
X_data$salinityN <- as.numeric(scale(X_data$salinityN))

#remove top samples
remove_ages <- c(7425, 7524)

X_data <- X_data %>%
  filter(!AgeBP%in% remove_ages)

#checking collinearity among variables
colnames(X_data) <- c("AgeBP", "SST(°C)", "Sea level", "Salinity")
numeric_X <- X_data[, sapply(X_data, is.numeric)]
cor_table <- cor(numeric_X, use = "pairwise.complete.obs")
print(round(cor_table, 2))

labels_matrix <- cor_table
#we keep the diagonal as NA so we don't show "1.00" for every variable
diag(labels_matrix) <- NA 
#hide low correlations
labels_matrix[abs(labels_matrix) < 0.6] <- NA

#plot
quartz()
corrplot(cor_table, 
         method = "circle", 
         type = "upper", 
         tl.col = "black", 
         tl.srt = 45)

#add labels from "filtered" matrix on top
corrplot(cor_table, 
         add = TRUE, 
         type = "upper", 
         method = "number", 
         addCoef.col = "black", 
         diag = FALSE, 
         tl.pos = "n", 
         cl.pos = "n", 
         number.cex = 0.7,
         number.digits = 2,
         na.label = "")  
saveRDS(X_data, "X_data.rds")

###########################Y_data
#make wide table
Y_wide <- data %>%
  select(Median_ages_BP, name, NormCount) %>%
  pivot_wider(names_from = name, values_from = NormCount, values_fill = 0) %>%
  # Ensure it's sorted the same way as your environment data
  arrange(Median_ages_BP) 

#convert to a numeric matrix for HMSC
#we remove the SampleID column so only numbers remain
Y_matrix <- as.matrix(Y_wide[,-1])
rownames(Y_matrix) <- Y_wide$Median_ages_BP

#filter for the same time period of the Xdata
Y_data_filt <- Y_matrix[
  rownames(Y_matrix) %in% as.character(X_data$AgeBP),
  ,
  drop = FALSE
]

dim(X_data)
dim(Y_data_filt)
head(rownames(Y_data_filt))

#save normalized counts for damaged reads for the ages of interest for the model
write.csv(Y_data_filt, "wide_table_filt_m1.csv", row.names = FALSE)

#calculate sample occupancy for taxa
presence_freq <- colSums(Y_data_filt > 0, na.rm = TRUE) /
  nrow(Y_data_filt)
summary(presence_freq)

Y_data_filt10 <- Y_data_filt[, presence_freq >= 0.10, drop = FALSE]
Y_data_filt20 <- Y_data_filt[, presence_freq >= 0.20, drop = FALSE]
Y_data_filt30 <- Y_data_filt[, presence_freq >= 0.30, drop = FALSE]

cat("Y_data_filt:", ncol(Y_data_filt), "\n") 
cat(">=10%:", ncol(Y_data_filt10), "\n")
cat(">=20%:", ncol(Y_data_filt20), "\n") 
cat(">=30%:", ncol(Y_data_filt30), "\n")

unique(colnames(Y_data_filt10))

#CLR-transformation
ncol(Y_data_filt10)

#zero replacement function
zero_replace <- function(x, delta = NULL) {
  if (is.null(delta)) delta <- min(x[x > 0]) * 0.65
  x[x == 0] <- delta
  x <- x / rowSums(x)
  x
}

clr <- function(x) {
  lx <- log(x)
  lx - rowMeans(lx)
}
#zero replace 
Y_prep10 <- zero_replace(Y_data_filt10)
Y_clr10 <- clr(Y_prep10)

unique(colnames(Y_data))
saveRDS(Y_clr10, file ="Y_data.rds")

#checks on CLR and delta
delta_new <- min(Y_data_filt10[Y_data_filt10 > 0], na.rm = TRUE) * 0.65
delta_new

delta_old <- min(Y_data[Y_data > 0], na.rm = TRUE) * 0.65
delta_old

min_positive <- min(Y_data_filt10[Y_data_filt10 > 0], na.rm = TRUE)
c(min_positive = min_positive, delta = delta_new)

min_positive_old <- min(Y_data[Y_data > 0], na.rm = TRUE)
c(min_positive = min_positive_old, delta = delta_old)

max(abs(rowSums(Y_clr10)))
sum(duplicated(t(Y_clr10)))
