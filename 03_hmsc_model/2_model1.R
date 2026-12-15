library(Hmsc)

Y_data <- readRDS("Y_data.rds")
X_data <- readRDS("X_data.rds")

studyDesign <- data.frame(time = as.factor(X_data$AgeBP))

time_matrix <- as.matrix(as.numeric(levels(studyDesign$time)))
rownames(time_matrix) <- levels(studyDesign$time)

rL.time_continuous <- HmscRandomLevel(sData = time_matrix)

model1 <- Hmsc(
  Y = Y_data,
  XData = X_data,
  XFormula = ~ SST + Sea_Level + salinityN_scale,
  studyDesign = studyDesign,
  ranLevels = list(time = rL.time_continuous),
  distr = "normal"
)

cat("Starting CPU test...\n")

model1 <- sampleMcmc(
  hM = model1,
  samples = 10000,
  transient = 2000000,
  thin = 100,
  nChains = 3,
  nParallel = 3,
  engine = "R"
)

saveRDS(model1, "model1.rds")

cat("CPU test completed.\n")
