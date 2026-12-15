library(Hmsc)

# ----------------------------
# MODEL WITH TIME = MODEL1
# ----------------------------

model1 <- readRDS("model1.rds")

#fitting explanatory r2
pred_model1 <- computePredictedValues(
  hM = model1,
  expected = TRUE
)

fit_model1 <- evaluateModelFit(
  hM = model1,
  predY = pred_model1
)

waic_model1 <- computeWAIC(model1)

saveRDS(fit_model1, "fit_model1_insample.rds")
saveRDS(waic_model1, "waic_model1.rds")

rm(pred_model1, model1)
gc()

# ----------------------------
# MODEL WITHOUT TIME = MODEL2
# ----------------------------

model2 <- readRDS("model2.rds")

#fitting explanatory r2
pred_model2 <- computePredictedValues(
  hM = model2,
  expected = TRUE
)

fit_model2 <- evaluateModelFit(
  hM = model2,
  predY = pred_model2
)

waic_model2 <- computeWAIC(model2)

saveRDS(fit_model2, "fit_model2_insample.rds")
saveRDS(waic_model2, "waic_model2.rds")

rm(pred_model2, model2)
gc()


##fitting checks
fit_model2 <- readRDS("fit_model2_insample.rds")
fit_model1   <- readRDS("fit_model1_insample.rds")

waic_model2 <- readRDS("waic_model2.rds")
waic_model1   <- readRDS("waic_model1.rds")

comp <- data.frame(
  Metric = c(
    "WAIC",
    "Delta WAIC",
    "Mean fitted R2",
    "Mean fitted RMSE"
  ),
  No_Time = c(
    round(waic_model2, 2),
    round(waic_model2 - min(waic_model2, waic_model1), 2),
    round(mean(fit_model2$R2, na.rm = TRUE), 4),
    round(mean(fit_model2$RMSE, na.rm = TRUE), 4)
  ),
  With_Time = c(
    round(waic_model1, 2),
    round(waic_model1 - min(waic_model2, waic_model1), 2),
    round(mean(fit_model1$R2, na.rm = TRUE), 4),
    round(mean(fit_model1$RMSE, na.rm = TRUE), 4)
  )
)

print(comp)
write.csv(comp, "model_comparison.csv", row.names = FALSE )
