library(Hmsc)

Y_data <- readRDS("Y_data.rds")
X_data <- readRDS("X_data.rds")

model2 <- Hmsc(
  Y = Y_data,
  XData = X_data,
  XFormula = ~ SST + Sea_Level + salinityN_scale,
  distr = "normal"
)

cat("Starting CPU test...\n")

model2 <- sampleMcmc(
  hM = model2,
  samples = 10000,
  transient = 100000,
  thin = 100,
  nChains = 3,
  nParallel = 3,
  engine = "R"
)

saveRDS(model2, "model2.rds")

cat("CPU test completed.\n")
