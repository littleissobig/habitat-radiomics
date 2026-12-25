rm(list = ls())

library(tidyverse)
fusion <- read.csv(
  r"(D:\Paper\first paper\four_feature_set\fusion.csv)"
) 
fusion$TRG <- factor(fusion$TRG, 
                     levels = c(0,1))

table(fusion$TRG)


library(car)

feature_diff_test <- function(df, group_col, feature_cols){
  result_list <- list()
  
  for(i in seq_along(feature_cols)){
    current_feature <- feature_cols[i]
    feature_values <- df[[current_feature]]
    group_values <- df[[group_col]]
    
    group_levels <- unique(group_values)
    norm_p_values <- c()
    
    for (single_group in group_levels){

      vals_in_group <- feature_values[group_values == single_group]

      shapiro_p <- shapiro.test(vals_in_group)$p.value

      norm_p_values <- c(norm_p_values, shapiro_p)
    }
    
    
    is_normal_dist <- all(norm_p_values > 0.05) 
    

    if (is_normal_dist) {
     
      test_result <- t.test(feature_values ~ group_values)
      test_type <- "Welch t-test"  
    } else {

      test_result <- wilcox.test(feature_values ~ group_values)
      test_type <- "Mann-Whitney U test" 
    }
    

    result_list[[i]] <- list(
      Feature = current_feature,      
      Test_Type = test_type,           
      P_Value = test_result$p.value,   
      P_Adjust_FDR = NA               
    )
  }
  

  all_test_results <- do.call(rbind.data.frame, result_list)

  all_test_results$P_Adjust_FDR <- p.adjust(all_test_results$P_Value, method = "fdr")
  

  significant_features <- all_test_results %>% 
    filter(P_Adjust_FDR < 0.05) %>%  
    pull(Feature)                   
  

  return(list(
    all_test_results = all_test_results,    
    significant_features = significant_features 
  ))
}



filter_no_variance <- function(df, group_col, feature_cols) {

  valid_cols <- sapply(feature_cols, function(col) {

    all(sapply(split(df[[col]], df[[group_col]]), function(x) {
      length(unique(na.omit(x))) > 1
    }))
  })

  valid_feats <- feature_cols[valid_cols]
  cat("保留有效特征数：", length(valid_feats), "\n")
  return(valid_feats)
}




feature_cols <- setdiff(colnames(fusion), c("ID", "ID_new", "TRG"))

group_col <- "TRG"

valid_feats <- filter_no_variance(fusion, group_col, feature_cols)


diff_fusion<- feature_diff_test(fusion, 
                                group_col = group_col,
                                feature_cols = valid_feats)


df_diff_fusion<- diff_fusion$all_test_results



df_diff_fusion <- df_diff_fusion %>%
  filter(P_Value < 0.1) 

df_diff_ori_hs<- df_diff_ori_hs%>%
  mutate(p_adjust_fdr = p.adjust(P_Value, method = "fdr"))

write.csv(df_diff_ori_hs, 
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\feature_selection\fusion\after_t_test.csv)",
          row.names = FALSE)





library(Hmisc)

library(corrplot)

spearman_res <- rcorr(as.matrix(fusion[df_diff_ori_hs$Feature]), type = "spearman")
spearman_r <- round(spearman_res$r, 3) 
spearman_p <- round(spearman_res$P, 4) 



pdf("correlation.pdf", width = 9/2.54, height = 9/2.54, family = "Times")
par(family = "serif", bg = "white", mar = c(2.2,1,2.2,1))
corrplot(spearman_r,
         method = "square",
         type = "full",
         tl.cex =1e-10,              
         tl.col = "black",
         number.cex = 0.01,       
         col = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100)
         #p.mat = spearman_p,
         #insig = "p-value",
         #sig.level = -1
)
dev.off()




sig_index <- which(
  abs(spearman_r) > 0.8 & 
    spearman_p < 0.05 & 
    lower.tri(spearman_r),    
  arr.ind = TRUE
)

result <- data.frame(
  Feature1 = rownames(spearman_r)[sig_index[, 1]],
  Feature2 = colnames(spearman_r)[sig_index[, 2]],
  Correlation = spearman_r[sig_index],
  P_value = spearman_p[sig_index]
)


feature_cor <- unique(c(result$Feature1, result$Feature2)) 


df_feature_cor_p <- data.frame(
  Feature = feature_cor,
  Feature_P_value = df_diff_ori_hs$P_Value[match(feature_cor, df_diff_ori_hs$Feature)]
)


result <- left_join(
  result,                
  df_feature_cor_p,      
  by = c("Feature1" = "Feature")  
) %>% rename(P1 = Feature_P_value)

result <- left_join(
  result,                
  df_feature_cor_p,      
  by = c("Feature2" = "Feature")  
) %>% rename(P2 = Feature_P_value)

result <- result %>%
  mutate(P_max = pmax(P1, P2)) %>%  
  arrange(desc(P_max))  


deleted_features <- c()


for (i in 1:nrow(result)) {
  
  f1 <- result$Feature1[i]
  f2 <- result$Feature2[i]
  
  
  current_features <- c(f1, f2)[!c(f1, f2) %in% deleted_features]
  
  if (length(current_features) < 2) {
    next
  }
  
  
  
  p1 <- df_feature_cor_p$Feature_P_value[match(current_features[1], df_feature_cor_p$Feature)]
  p2 <- df_feature_cor_p$Feature_P_value[match(current_features[2], df_feature_cor_p$Feature)]
  
 
  f_del <- ifelse(p1 > p2, current_features[1], current_features[2])
  
  
  deleted_features <- unique(c(deleted_features, f_del))
}


kept_features <- feature_cor[!feature_cor %in% deleted_features]


after_spearman_ori <- df_diff_ori_hs[-(match(deleted_features, df_diff_ori_hs$Feature)),]



write.csv(after_spearman_fusion,  
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\feature_selection\fusion\after_spearman.csv)",
          row.names = FALSE)

length(after_spearman_fusion$Feature)


library(glmnet)
library(caret)

set_sel <- fusion %>%
  select(ID, ID_new, TRG, after_spearman_fusion$Feature)


set_sel$TRG <- as.numeric(set_sel$TRG) - 1 


preproc <- preProcess(set_sel[, 4:ncol(set_sel)],  
                      method = c("center", "scale"))  


set_std <- predict(preproc, set_sel[, 4:ncol(set_sel)]) 

set_std <- cbind(set_sel[, 1:3], set_std) 

X_matrix <- as.matrix(set_std[4:ncol(set_std)])
Y_numeric <- set_std$TRG



lasso_full <- glmnet(X_matrix, Y_numeric, 
                     family = "binomial", 
                     alpha = 1)

lasso_full$lambda 

pdf("lasso_path_fusion.pdf", width = 9/2.54, height = 8/2.54, family = "Times")
par(family = "serif", mar = c(2,1.5,1,0),
    cex.lab = 0.83,
    cex.axis = 0.75,
    mgp = c(1, 0.5, 0)) 

plot(lasso_full, xvar = "lambda", 
     xlab = "Log(Lambda)", ylab = "Coefficient Value")

abline(v = log(cv_lasso$lambda.1se), col = "black", lty = 2)
dev.off()


set.seed(123)

cv_lasso <- cv.glmnet(X_matrix, Y_numeric,
                      family = "binomial",
                      alpha = 1,
                      nfolds = 10,
                      stratify = TRUE,
                      type.measure = "deviance")

cv_lasso$lambda 
cv_lasso$lambda.min 
cv_lasso$lambda.1se 
min(cv_lasso$cvm) 
cv_lasso$cvsd[which.min(cv_lasso$cvm)] 


coef_min <- coef(cv_lasso, s = "lambda.min")


selected_min <- which(coef_min[-1] != 0)


features_sel_min <- rownames(coef_min)[coef_min@i + 1][-1]
df_features_sel_min <- data.frame(
  Features = features_sel_min
)

write.csv(df_features_sel_min,
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\feature_selection\fusion\df_features_sel_min.csv)",
          row.names = FALSE)

features_sel_min_lfm_hs <- features_sel_min  



coef_1se <- coef(cv_lasso, s = "lambda.1se")


selected_1se <- which(coef_1se[-1] != 0)


features_sel_1se <- rownames(coef_1se)[coef_1se@i + 1][-1]
df_features_sel_1se <- data.frame(
  Features = features_sel_1se
)
write.csv(df_features_sel_1se,
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\feature_selection\fusion\df_features_sel_1se.csv)",
          row.names = FALSE)


features_sel_1se_ori_hs <- features_sel_1se


pdf("lasso_cross_fusion.pdf", width = 9/2.54, height = 8/2.54, family = "Times")
par(family = "serif", mar = c(2,1.5,1,0),
    cex.lab = 0.83,
    cex.axis = 0.75,
    mgp = c(1, 0.5, 0)) 
plot(cv_lasso)
dev.off()
text(x = log(cv_lasso$lambda.min), y = max(cv_lasso$cvm), 
     labels = "λ.min", pos = 4, col = "red", cex = 0.8)
text(x = log(cv_lasso$lambda.1se), y = max(cv_lasso$cvm), 
     labels = "λ.1se", pos = 2, col = "blue", cex = 0.8)

abline(v = log(cv_lasso$lambda.min), lty = 2, col = "red", lwd = 2)
abline(v = log(cv_lasso$lambda.1se), lty = 2, col = "blue", lwd = 2)
legend("topright", 
       legend = c("λ.min", "λ.1se"), 
       col = c("red", "blue"), 
       lty = 2, lwd = 2, cex = 0.8)

dev.off()




set_std_lm <- set_std
set_std_lm$TRG <- factor(set_std_lm$TRG, levels = c(0,1))
str(set_std_lm$TRG)


features_lm_lfm_hs <- features_sel_min_lfm_hs

features_lm_lfm_hs <- glm(reformulate(features_lm_lfm_hs , response = "TRG"),
                          data = set_std_lm,
                          family = binomial())


summary(features_lm_lfm_hs )
exp(coef(features_lm_lfm_hs ))
confint(features_lm_lfm_hs )
car::vif(features_lm_lfm_hs )


library(broom)
df_lm_ori_hs <- tidy(features_lm_lfm_hs , conf.int = TRUE, exponentiate = TRUE) %>%
  select(
    term,
    estimate,         
    conf.low,         
    conf.high,       
    p.value           
  ) %>%
  rename(
    Variable = term,
    OR = estimate,
    CI_Lower = conf.low,
    CI_Upper = conf.high,
    P_value = p.value
  )

write.csv(df_lm_ori_hs,
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\logistic_results\df_lm_ori_hs.csv)",
          row.names = FALSE)




library(pROC)

prep_fusion <- predict(features_lm_lfm_hs , newdata = set_std_lm, type = 'response')

roc_fusion <- roc(response = set_std_lm$TRG,
                  predictor = prep_fusion,
                  levels = c('0','1'),
                  direction = '<')
auc_app_fusion <- pROC::auc(roc_fusion)
ci.auc(roc_fusion)



roc.test(auc_app_fusion, auc_app_ori_hs, method = "delong")





library(ggplot2)

roc_all <- list(
  "ori" = roc_ori,
  "ori_hs" = roc_ori_hs,
  "lfm_hs" = roc_lfm_hs,
  "fusion" = roc_fusion
)

p_roc <- ggroc(roc_all, legacy.axes = T, size = 1.3) +
  geom_segment(aes(x =0, xend = 1, y = 0, yend = 1), linetype = 3, color = 'black')+
  labs(title = 'ROCs Curves', color = NULL)+
  scale_color_manual(
    values = c("#c868a8","#5298d8","#82c2b0","#F07C6C"),
    labels = c("Radiomics AUC = 0.698",
               "OI_HS AUC = 0.791",
               "LFM_HS AUC = 0.792",
               "fusion AUC = 0.865")
  )+
  theme(
    
    text = element_text(family = "serif"),
    
    
    plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
    
    
    axis.title = element_text(face = "bold", size = 10),
    
    
    axis.text = element_text(face = "plain", size = 9),
    
    
    panel.border = element_rect(colour = "black", fill=NA, size=1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    
    legend.position = c(0.7,0.2),
    
    legend.text = element_text(face = "plain", size = 9))


ggsave(
  "roc.pdf",
  plot = p_roc,
  width = 9,
  height = 9,
  units = "cm",
  device = "pdf",
  dpi = 600
)


you_ori <- coords(roc_ori , x = "best", best.method = "youden", transpose = TRUE)[1]
you_ori_hs <- coords(roc_ori_hs , x = "best", best.method = "youden", transpose = TRUE)[1]
you_lfm_hs <- coords(roc_lfm_hs , x = "best", best.method = "youden", transpose = TRUE)[1]
you_fusion <- coords(roc_fusion , x = "best", best.method = "youden", transpose = TRUE)[1]

set_std_prep <- set_std %>%
  mutate(prep_ori = prep_ori,
         prep_ori_hs = prep_ori_hs,
         prep_lfm_hs = prep_lfm_hs,
         prep_fusion = prep_fusion) %>%
  relocate(prep_ori, prep_ori_hs, prep_lfm_hs, prep_fusion, .after = TRG)

set_std_prep <- set_std_prep %>%
  mutate(ori_label = ifelse(prep_ori >= you_ori, 1, 0),
         ori_hs_label = ifelse(prep_ori_hs >= you_ori_hs, 1, 0),
         lfm_hs_label = ifelse(prep_lfm_hs >= you_lfm_hs, 1, 0),
         fusion_label = ifelse(prep_fusion >= you_fusion, 1, 0)) %>%
  relocate(ori_label, .after = prep_ori) %>%
  relocate(ori_hs_label, .after = prep_ori_hs) %>%
  relocate(lfm_hs_label, .after = prep_lfm_hs) %>%
  relocate(fusion_label, .after = prep_fusion)


library(boot)

calculate_metrics_with_ci <- function(TP, FP, TN, FN, conf.level = 0.95, R = 1000){
  n <- TP + FP + TN + FN
  
  accuracy    <- (TP + TN) / n
  sensitivity <- TP / (TP + FN)
  specificity <- TN / (TN + FP)
  ppv         <- TP / (TP + FP)  
  npv         <- TN / (TN + FN)  
  f1_score    <- 2 * TP / (2 * TP + FP + FN)
  
  
  acc_test <- binom.test(TP + TN, n, conf.level = conf.level)
  sens_test <- binom.test(TP, TP + FN, conf.level = conf.level)
  spec_test <- binom.test(TN, TN + FP, conf.level = conf.level)
  ppv_test <- binom.test(TP, TP + FP, conf.level = conf.level)
  npv_test <- binom.test(TN, TN + FN, conf.level = conf.level)
  
  
  
  pred_labels <- c(rep(1, TP), rep(0, FN), rep(1, FP), rep(0, TN))
  true_labels <- c(rep(1, TP), rep(1, FN), rep(0, FP), rep(0, TN))
  boot_data <- data.frame(predicted = pred_labels, actual = true_labels)
  
  
  f1_bootstrap_func <- function(data, indices){
    
    d <- data[indices, ]
    
    
    tp <- sum(d$predicted == 1 & d$actual == 1)
    fp <- sum(d$predicted == 1 & d$actual == 0)
    fn <- sum(d$predicted == 0 & d$actual == 1)
    
    if (tp + fp + fn == 0) {
      return(0)
    }
    
    precision <- if (tp + fp == 0) { 0 } else { tp / (tp + fp) }
    recall <- if (tp + fn == 0) { 0 } else { tp / (tp + fn) }
    
    if (precision + recall == 0) {
      return(0)
    }
    
    return(2 * precision * recall / (precision + recall))
  }
  

  set.seed(12345)
  boot_results <- boot(
    data = boot_data,
    statistic = f1_bootstrap_func,
    R = R
  )
  
 
  f1_ci <- boot.ci(
    boot.out = boot_results,
    type = "perc",
    conf = conf.level
  )
  
  
  f1_lower <- f1_ci$percent[4]
  f1_upper <- f1_ci$percent[5]
  
  
  results <- data.frame(
    Metric = c("Accuracy", "Sensitivity", "Specificity", 
               "PPV (Precision)", "NPV", "F1-score"),
    Abbreviation = c("ACC", "SEN", "SPE", "PPV", "NPV", "F1"),
    
    Estimate = round(c(
      accuracy, sensitivity, specificity,
      ppv, npv, f1_score
    ), 3),
    
    CI_Lower = round(c(
      acc_test$conf.int[1], sens_test$conf.int[1], spec_test$conf.int[1],
      ppv_test$conf.int[1], npv_test$conf.int[1], f1_lower
    ), 3),
    
    CI_Upper = round(c(
      acc_test$conf.int[2], sens_test$conf.int[2], spec_test$conf.int[2],
      ppv_test$conf.int[2], npv_test$conf.int[2], f1_upper
    ), 3),
    
    P_Value = round(c(
      acc_test$p.value, sens_test$p.value, spec_test$p.value,
      ppv_test$p.value, npv_test$p.value, NA
    ), 4)
  )
  
  
  return(list(
    
    Summary = results,
    
    Confusion_Matrix = matrix(
      c(TN, FP, FN, TP),
      nrow = 2,
      byrow = FALSE,
      dimnames = list(
        Predicted = c("Negative (0)", "Positive (1)"),
        Actual = c("Negative (0)", "Positive (1)")
      )
    ),
    
    Sample_Info = list(
      Total = n,
      Actual_Positive = TP + FN,
      Actual_Negative = FP + TN,
      Predicted_Positive = TP + FP,
      Predicted_Negative = TN + FN,
      Prevalence = (TP + FN) / n
    ),
    
    Method_Info = list(
      Proportion_Metrics = "Exact binomial test (Clopper-Pearson)",
      F1_Score = "Bootstrap percentile interval",
      Bootstrap_Replications = R,
      Confidence_Level = conf.level,
      Random_Seed = 12345
    ),
    
    Raw_Tests = list(
      accuracy_test = acc_test,
      sensitivity_test = sens_test,
      specificity_test = spec_test,
      ppv_test = ppv_test,
      npv_test = npv_test,
      bootstrap_results = boot_results
    )
  ))
}


cm_to_metrics_ci <- function(cm, conf.level = 0.95, R = 1000) {
  
  tab <- cm$table
  
  TP <- tab[2,2]  
  FP <- tab[2,1]  
  TN <- tab[1,1]  
  FN <- tab[1,2]  
  
  return(calculate_metrics_with_ci(TP, FP, TN, FN, conf.level, R))
} 


cm_ori <- confusionMatrix(data = set_std_prep$ori_label, 
                          reference = set_std_prep$TRG, positive = '1')

cm_ori_hs <- confusionMatrix(data = set_std_prep$ori_hs_label, 
                             reference = set_std_prep$TRG, positive = '1')

cm_lfm_hs <- confusionMatrix(data = set_std_prep$lfm_hs_label, 
                             reference = set_std_prep$TRG, positive = '1')


cm_fusion <- confusionMatrix(data = set_std_prep$fusion_labe, 
                             reference = set_std_prep$TRG, positive = '1')


metrics_ori <- cm_to_metrics_ci(cm_ori, conf.level = 0.95, R = 1000)

metrics_ori_hs <- cm_to_metrics_ci(cm_ori_hs, conf.level = 0.95, R = 1000)

metrics_lfm_hs <- cm_to_metrics_ci(cm_lfm_hs, conf.level = 0.95, R = 1000)

metrics_fusion <- cm_to_metrics_ci(cm_fusion, conf.level = 0.95, R = 1000)


df_metrics_ori <- metrics_ori$Summary
df_metrics_ori_hs <- metrics_ori_hs$Summary
df_metrics_lfm_hs <- metrics_lfm_hs$Summary
df_metrics_fusion <- metrics_fusion$Summary

write.csv(df_metrics_fusion,
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\logistic_results\fusion\df_metrics_fusion.csv)",
          row.names = FALSE)




library(caret)
library(dplyr)
library(ggplot2)
set_std_boot <- set_std

set_std_boot$TRG <- factor(set_std_boot$TRG, 
                           levels = c(0, 1),    
                           labels = c("neg", "pos")) 

fixed_features <- features_sel_1se_fusion
formula_glm <- reformulate(fixed_features, response = "TRG")

set.seed(2)
boot_index <- createResample(1:nrow(set_std_boot), times = 1000)


ctrl_train <- trainControl(
  method = "boot",
  number = 1000,
  classProbs = TRUE,
  savePredictions = "all",
  summaryFunction = twoClassSummary,
  verboseIter = TRUE,
  index = boot_index,        
  indexOut = boot_index      
)


model_train_fusion <- train(
  formula_glm,
  method = "glm",
  data = set_std_boot,
  family = binomial,
  trControl = ctrl_train,
  metric = "ROC"
)

auc_train_fusion<- model_train_fusion$resample$ROC


ctrl_val <- trainControl(
  method = "boot",
  number = 1000,
  classProbs = TRUE,
  savePredictions = "all",
  summaryFunction = twoClassSummary,
  verboseIter = TRUE,
  index = boot_index,                 
  indexOut = lapply(boot_index, function(x) 1:nrow(set_std_boot)) 
)


model_val_fusion <- train(
  formula_glm,
  method = "glm",
  data = set_std_boot,
  family = binomial,
  trControl = ctrl_val,
  metric = "ROC"
)

auc_val_fusion <- model_val_fusion$resample$ROC


auc_opti_fusion <- mean(auc_train_fusion)-mean(auc_val_fusion)

auc_correct_fusion <- auc_app_fusion - auc_opti_fusion


auc_fusion <- data.frame(
  auc_app = rep(auc_app_fusion, 1000),
  auc_train = auc_train_fusion,
  auc_val = auc_val_fusion,
  auc_opti = auc_train_fusion- auc_val_fusion
)

auc_fusion <- auc_fusion %>%
  mutate(auc_correct = auc_app - auc_opti)


write.csv(auc_fusion,
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\feature_selection\fusion\auc_fusion_1se.csv)",
          row.names = FALSE)






cal_df_fusion <- set_std_prep %>%
  select(TRG, prep_fusion) %>%
  mutate(TRG = as.numeric(TRG) - 1,
         prep_fusion = unname(prep_fusion))


library(rms)



cal_set_sel_fusion <- fusion %>%
  select(ID, ID_new, TRG, after_spearman_fusion$Feature)

preproc_fusion <- preProcess(cal_set_sel_fusion[,4:ncol(cal_set_sel_fusion)],
                             method = c("center", "scale"))

cal_set_std_fusion <- predict(preproc_fusion, cal_set_sel_fusion[,4:ncol(cal_set_sel_fusion)])

cal_set_std_fusion <- cbind(cal_set_sel_fusion[,1:3], cal_set_std_fusion)



features_sel_min_ori 
features_sel_1se_ori_hs 
features_sel_min_lfm_hs 
features_sel_1se_fusion 



lrm_fusion <- lrm(as.formula(paste("TRG ~", paste(features_sel_1se_fusion, collapse = " + "))), 
                  data = cal_set_std_fusion, 
                  x = TRUE, 
                  y = TRUE)

set.seed(11111)
cal_obj_fusion <- calibrate(lrm_fusion, 
                            method = "boot", 
                            B = 1000,
                            predy = seq(0,1, by = 0.1)) 


plot(cal_obj_fusion, 
     xlab = "Predicted Probability",
     ylab = "Actual Probability",
     main = "Calibration Curve with 1000 Bootstrap Samples-fusion",
     subtitles = TRUE,
     conf.int = TRUE)



df_cal_fusion <- data.frame(
  pred = cal_obj_fusion[, "predy"],                    
  calibrated = cal_obj_fusion[, "calibrated.corrected"] 
)



df_cal_all <- bind_rows(
  df_cal_ori %>% mutate(Model="ori"),
  df_cal_ori_hs %>% mutate(Model="ori_hs"),
  df_cal_lfm_hs %>% mutate(Model="lfm_hs"),
  df_cal_fusion %>% mutate(Model="fusion")
)

df_cal_all$Model <- 
  factor(df_cal_all$Model,levels = c("ori","ori_hs","lfm_hs","fusion"))

p_cal_all <- ggplot(df_cal_all, aes(x=pred,y=calibrated,color=Model))+
  geom_line(linewidth=1)+
  annotate("segment",x=0,y=0,xend=1,yend=1,linetype=3,color="black")+
  scale_x_continuous(breaks=seq(0,1,0.1),limits=c(0,1))+
  scale_y_continuous(breaks=seq(0,1,0.1),limits=c(0,1))+
  coord_cartesian(xlim=c(0,1),ylim=c(0,1))+
  scale_color_manual(
    values = c("#c868a8","#5298d8","#82c2b0","#F07C6C"),
    labels = c(
      "Radiomics   MAE=0.035",
      "OI_HS       MAE=0.026",
      "LFM_HS      MAE=0.029",
      "fusion      MAE=0.043"
    ))+
  labs(x="Predicted Probability",y="Actual Probability",title="Optimism-Corrected Calibration Curves",
       color = NULL)+
  theme(
    
    text = element_text(family = "serif"),
    
    
    plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
    
    
    axis.title = element_text(face = "bold", size = 10),
    
    
    axis.text = element_text(face = "plain", size = 9),
    
   
    panel.border = element_rect(colour = "black", fill=NA, size=1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white"),
    
   
    legend.position = c(0.7,0.2),

    legend.text = element_text(family = "serif", face = "plain", size = 9))

ggsave(
  "cal.pdf",
  plot = p_cal_all,
  width = 9,
  height = 9,
  units = "cm",
  device = "pdf",
  dpi = 600
)


library(dcurves)


cal_df_ori
cal_df_ori_hs
cal_df_lfm_hs
cal_df_fusion



dca_result_lfm_hs <- dca(TRG ~ prep_lfm_hs,
                         data = cal_df_lfm_hs,
                         label = list(prep_lfm_hs = "lfm_hs model"),
                         thresholds = seq(0, 1, by = 0.01))
plot(dca_result_lfm_hs, smooth = TRUE, show_ggplot_code = TRUE)


dca_df_ori <- dca_result_ori$dca

dca_df_ori_hs <- dca_result_ori_hs$dca

dca_df_lfm_hs <- dca_result_lfm_hs$dca

dca_df_fusion <- dca_result_fusion$dca



dca_all <- bind_rows(dca_df_ori, dca_df_ori_hs, dca_df_lfm_hs, dca_df_fusion)



dca_mod <- dca_all %>%
  filter(!label %in% c("Treat None","Treat All"))


dca_base_line <- filter(dca_df_ori, label %in% c("Treat None","Treat All"))

dca_mod$label <- ifelse(dca_mod$label == "ori model", "Radiomics", 
                        ifelse(dca_mod$label == "ori_hs model", "OI_HS",
                               ifelse(dca_mod$label == "lfm_hs model", "LFM_HS", "fusion")))


p_dca <- ggplot(dca_mod, 
                aes(x = threshold, 
                    y = net_benefit, 
                    color = label,
                    linetype=label,
                    size = label)) +
 
  geom_line()+
  
  geom_line(data = dca_base_line) +
  
  scale_color_manual(
    limits = c("Radiomics","OI_HS","LFM_HS","fusion","Treat None","Treat All"),
    values = c(
      "Radiomics" = "#c868a8",
      "OI_HS" = "#5298d8",
      "LFM_HS" = "#82c2b0",
      "fusion" = "#F07C6C",
      "Treat None" = "black", 
      "Treat All" = "black"
    )
  ) +
  
  scale_linetype_manual(
    limits = c("Radiomics","OI_HS","LFM_HS","fusion","Treat None","Treat All"),
    values = c(
      "Radiomics" = "solid",
      "OI_HS" = "solid",
      "LFM_HS" = "solid",
      "fusion" = "solid",
      "Treat None" = "dotted", 
      "Treat All" = "solid"
    )
  ) +
  
  scale_size_manual(
    limits = c("Radiomics","OI_HS","LFM_HS","fusion","Treat None","Treat All"),
    values = c(
      "Radiomics" = 1,
      "OI_HS" = 1,
      "LFM_HS" = 1,
      "fusion" = 1,
      "Treat None" = 0.8, 
      "Treat All" = 1.2
    )
  ) +
  
  labs(
    x = "Threshold Probability",
    y = "Net Benefit",
    title = "Decision Curve Analysis",
    color = NULL,
    linetype = NULL,
    size = NULL
  ) +
  scale_x_continuous(limits = c(0, 1),
                     breaks = seq(0, 1, by = 0.2),
                     expand = c(0,0)) +
  scale_y_continuous(
    limits = c(-0.1, 0.4),
    expand = expansion(mult = c(0, 0.05))
  )+
  theme(
    plot.title = element_text(hjust = 0.5, size = 11, face = "bold", family = "serif"),
    legend.position = c(0.92, 0.9), 
    legend.justification = c("right", "top"), 
    panel.border = element_rect(colour = "black", fill=NA, size=1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white"),
    
    axis.text.x = element_text(family = "serif", size = 9),
    axis.text.y = element_text(family = "serif", size = 9),
    axis.title.x = element_text(family = "serif", size = 10, face = "bold"),
    axis.title.y = element_text(family = "serif", size = 10, face = "bold"),
    legend.text = element_text(size = 9, family = "serif")
  )


ggsave(
  "dca.pdf",
  plot = p_dca,
  width = 9,
  height = 9,
  units = "cm",
  device = "pdf",
  dpi = 600
)







library(fmsb)

df_radar <- bind_cols(
  df_metrics_ori %>% select(Metric, Estimate),
  df_metrics_ori_hs %>% select(Estimate),
  df_metrics_lfm_hs %>% select(Estimate),
  df_metrics_fusion %>% select(Estimate)
) %>%
  set_names(c("Metric", "ori", "ori_hs", "lfm_hs", "fusion"))



df_t2 = df_radar %>%
  column_to_rownames("Metric") %>%
  mutate(across(everything(), as.numeric)) %>%
  t() %>% as.data.frame() %>%
  rownames_to_column("Model")


radar_data <- data.frame(
  Accuracy = c(1, 0, df_t2$Accuracy),
  F1_score = c(1, 0, df_t2$`F1-score`),
  Sensitivity = c(1, 0, df_t2$Sensitivity),
  Specificity = c(1, 0, df_t2$Specificity),
  PPV = c(1, 0, df_t2$`PPV (Precision)`),
  NPV = c(1, 0, df_t2$NPV)
)



pdf("RadarPlots.pdf", width = 9/2.54, height = 9/2.54, family = "Times")
par(family = "serif", bg = "white", mar = c(2.2,1,2.2,1))
radarchart(
  radar_data,
  seg = 4, 
  axistype = 1, 
  pcol = c("#c868a8","#5298d8","#82c2b0","#F07C6C"),  
  plwd = 1.5,  
  plty = c(1, 1), 
  cglcol = "black",  
  cglwd = 1,  
  cglty = 1, 
  caxislabels = seq(0.2, 1, 0.2),  
  calcex = 0.7, 
  axislabcol = "black",
  vlabels = colnames(radar_data),  
  vlcex = 1
)

legend("bottom",legend=df_t2$Model,lty=1,pch=19,
       col= c("#c868a8","#5298d8","#82c2b0","#F07C6C"),bty="n",ncol=4,cex=1)

title(main = "Radar Plots", cex.main = 1.1, font.main = 1)
dev.off()


rm(list = ls())
library(tidyverse)
library(car)
library(Hmisc)
library(glmnet)
library(pROC)
library(caret)


fusion <- read.csv(
  r"(D:\Paper\first paper\four_feature_set\fusion.csv)"
)
fusion$TRG <- factor(fusion$TRG, levels = c(0,1))

N_total <- nrow(fusion)
B <- 1000                         
set.seed(1)

rds_save_path <- r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\bootstrap_nest.rds)"
out_dir <- r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\boot_out)"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

res_list <- vector("list", length = B)





filter_no_variance <- function(df, group_col, feature_cols) {
  valid_cols <- sapply(feature_cols, function(col) {
    all(split(df[[col]], df[[group_col]]) %>%
          sapply(function(x) length(unique(na.omit(x))) > 1))
  })
  valid_feats <- feature_cols[valid_cols]
  return(valid_feats)
}


univar_diff_test <- function(df, group_col, feature_cols) {
  out_list <- list()
  for(i in seq_along(feature_cols)){
    f_name <- feature_cols[i]
    f_vec <- df[[f_name]]
    g_vec <- df[[group_col]]
    g_lv <- unique(g_vec)
    p_shapiro <- c()
    all_normal <- TRUE
    for(g in g_lv){
      subv <- f_vec[g_vec == g]
      subv <- na.omit(subv)
      if(length(subv) < 5 || length(unique(subv)) <= 1){
        all_normal <- FALSE
        break
      }
      p_shapiro <- c(p_shapiro, shapiro.test(subv)$p.value)
    }
    if(all_normal){
      all_normal <- all(p_shapiro > 0.05)
    }
    if(all_normal){
      p_val <- t.test(f_vec ~ g_vec)$p.value
      test_type <- "Welch t-test"
    }else{
      p_val <- wilcox.test(f_vec ~ g_vec)$p.value
      test_type <- "Mann-Whitney U"
    }
    out_list[[i]] <- tibble(Feature = f_name, Test_Type = test_type, P_Value = p_val)
  }
  out_df <- bind_rows(out_list)
  return(out_df)
}


for (b in 1:B) {
  cat("\n==================== 第", b, "/", B, "轮 ====================\n")
  
  run_one <- function(){
    n_zero = 0
    n_uni  = 0
    n_corr = 0
    n_lasso= 0
    
   
    inbag_idx <- sample(seq_len(N_total), size = N_total, replace = TRUE)
    inbag_df  <- fusion[inbag_idx, ]
    all_feat_cols <- setdiff(colnames(inbag_df), c("ID","ID_new","TRG"))
    
    
    valid_feats <- filter_no_variance(inbag_df, "TRG", all_feat_cols)
    n_zero <- length(valid_feats)
    if(n_zero == 0){
      return(list(
        rep = b, lambda_sel = NA, n_feat = 0, selected_feats = NA,
        auc_in = NA, auc_full = NA, fail = TRUE,
        fail_reason = "No features left after zero-variance filter",
        n0 = n_zero, n1 = n_uni, n2 = n_corr, n3 = n_lasso
      ))
    }
    
    
    df_univar <- univar_diff_test(inbag_df, "TRG", valid_feats)
    df_p01 <- df_univar %>% filter(P_Value < 0.1)
    feat_after_univ <- df_p01$Feature
    n_uni <- length(feat_after_univ)
    if(n_uni == 0){
      return(list(
        rep = b, lambda_sel = NA, n_feat = 0, selected_feats = NA,
        auc_in = NA, auc_full = NA, fail = TRUE,
        fail_reason = "No features passed univariate P<0.1",
        n0 = n_zero, n1 = n_uni, n2 = n_corr, n3 = n_lasso
      ))
    }
    
    
    feat_after_corr <- feat_after_univ
    if(length(feat_after_univ) >= 2){
      sp_mat <- as.matrix(inbag_df[, feat_after_univ])
      sp_res <- rcorr(sp_mat, type = "spearman")
      sp_r <- sp_res$r
      sp_p <- sp_res$P
      sig_idx <- which(abs(sp_r) > 0.8 & sp_p < 0.05 & lower.tri(sp_r), arr.ind = TRUE)
      if(nrow(sig_idx) > 0){
        pair_tb <- tibble(
          Feature1 = rownames(sp_r)[sig_idx[,1]],
          Feature2 = colnames(sp_r)[sig_idx[,2]],
          Corr = sp_r[sig_idx],
          P1 = df_p01$P_Value[match(Feature1, df_p01$Feature)],
          P2 = df_p01$P_Value[match(Feature2, df_p01$Feature)]
        ) %>% mutate(Pmax = pmax(P1,P2)) %>% arrange(desc(Pmax))
        del_feats <- c()
        for(k in 1:nrow(pair_tb)){
          f1 <- pair_tb$Feature1[k]
          f2 <- pair_tb$Feature2[k]
          curr <- c(f1,f2)[!c(f1,f2) %in% del_feats]
          if(length(curr)<2) next
          p1 <- df_p01$P_Value[match(curr[1], df_p01$Feature)]
          p2 <- df_p01$P_Value[match(curr[2], df_p01$Feature)]
          f_del <- ifelse(p1>p2, curr[1], curr[2])
          del_feats <- unique(c(del_feats, f_del))
        }
        feat_after_corr <- setdiff(feat_after_univ, del_feats)
      }
    }
    n_corr <- length(feat_after_corr)
    if(n_corr == 0){
      return(list(
        rep = b, lambda_sel = NA, n_feat = 0, selected_feats = NA,
        auc_in = NA, auc_full = NA, fail = TRUE,
        fail_reason = "No features left after Spearman pruning",
        n0 = n_zero, n1 = n_uni, n2 = n_corr, n3 = n_lasso
      ))
    }
    
  
    inbag_sub <- inbag_df %>% select(ID,ID_new,TRG,all_of(feat_after_corr))
    preproc <- preProcess(inbag_sub[, feat_after_corr], method = c("center","scale"))
    inbag_std <- predict(preproc, inbag_sub[, feat_after_corr])
    inbag_std <- cbind(inbag_sub[, c("ID","ID_new","TRG")], inbag_std)
    
    full_sub <- fusion %>% select(ID,ID_new,TRG,all_of(feat_after_corr))
    full_std <- predict(preproc, full_sub[, feat_after_corr])
    full_std <- cbind(full_sub[, c("ID","ID_new","TRG")], full_std)
    
    
    cv_lasso <- cv.glmnet(
      x = as.matrix(inbag_std[, feat_after_corr]),
      y = as.numeric(inbag_std$TRG)-1,
      family = "binomial", alpha = 1,
      nfolds = 10, type.measure = "deviance"
    )
    coef_min <- coef(cv_lasso, s = "lambda.min")
    feats_min <- rownames(coef_min)[coef_min@i + 1][-1]
    coef_1se <- coef(cv_lasso, s = "lambda.1se")
    feats_1se <- rownames(coef_1se)[coef_1se@i + 1][-1]
    
  
    if(length(feats_min) <= length(feats_1se)){
      final_feats <- feats_min
      lambda_choice <- "min"
    }else{
      final_feats <- feats_1se
      lambda_choice <- "1se"
    }
    n_lasso <- length(final_feats)
    if(n_lasso == 0){
      return(list(
        rep = b, lambda_sel = lambda_choice, n_feat = 0, selected_feats = NA,
        auc_in = NA, auc_full = NA, fail = TRUE,
        fail_reason = "LASSO selected zero features",
        n0 = n_zero, n1 = n_uni, n2 = n_corr, n3 = n_lasso
      ))
    }
    
    
    form <- as.formula(paste0("TRG ~ ", paste(final_feats, collapse = "+")))
    fit_glm <- glm(form, data = inbag_std, family = binomial())
    
    pred_in <- predict(fit_glm, newdata = inbag_std, type = "response")
    roc_in <- roc(response = inbag_std$TRG, predictor = pred_in, quiet = TRUE)
    auc_in <- as.numeric(roc_in$auc)
    
    pred_full <- predict(fit_glm, newdata = full_std, type = "response")
    roc_full <- roc(response = full_std$TRG, predictor = pred_full, quiet = TRUE)
    auc_full <- as.numeric(roc_full$auc)
    
    return(list(
      rep = b,
      lambda_sel = lambda_choice,
      n_feat = n_lasso,
      selected_feats = final_feats,
      auc_in = auc_in,
      auc_full = auc_full,
      fail = FALSE,
      fail_reason = NA,
      n0 = n_zero,
      n1 = n_uni,
      n2 = n_corr,
      n3 = n_lasso
    ))
  }
  
  one_res <- tryCatch(run_one(), error = function(e){
    cat("!!! 本轮报错：", e$message, "\n")
    return(list(
      rep = b, lambda_sel = NA, n_feat = 0, selected_feats = NA,
      auc_in = NA, auc_full = NA, fail = TRUE,
      fail_reason = paste0("code error: ", e$message),
      n0 = NA, n1 = NA, n2 = NA, n3 = NA
    ))
  })
  res_list[[b]] <- one_res
  
 
  if(b %% 50 == 0){
    saveRDS(res_list, file = rds_save_path)
    cat("---- checkpoint saved at round", b, "\n")
  }
}
saveRDS(res_list, file = rds_save_path)




auc_tb <- map_dfr(res_list, function(x){
  tibble(
    round = x$rep,
    lambda_choice = x$lambda_sel,
    n_selected = x$n_feat,
    auc_inbag = x$auc_in,
    auc_full = x$auc_full,
    fail = x$fail,
    reason = x$fail_reason
  )
})
write_csv(auc_tb, file.path(out_dir, "01_auc_per_round.csv"))


feat_wide <- map_dfr(res_list, function(x){
  if(isTRUE(x$fail) || is.na(x$selected_feats[1])){
    return(tibble(round = x$rep))
  }
  ft <- x$selected_feats
  out <- as_tibble(t(ft))
  colnames(out) <- paste0("feat_", seq_len(ncol(out)))
  out$round <- x$rep
  out %>% relocate(round)
})
write_csv(feat_wide, file.path(out_dir, "02_selected_features_wide.csv"))


feat_long <- map_dfr(res_list, function(x){
  if(isTRUE(x$fail) || is.na(x$selected_feats[1])) return(NULL)
  tibble(round = x$rep, Feature = x$selected_feats)
})
write_csv(feat_long, file.path(out_dir, "03_selected_features_long.csv"))


stage_tb <- map_dfr(res_list, function(x){
  tibble(
    round = x$rep,
    n_after_zerovar = x$n0,
    n_after_univ_p01 = x$n1,
    n_after_spearman = x$n2,
    n_after_lasso = x$n3
  )
})
write_csv(stage_tb, file.path(out_dir, "04_feature_count_at_each_stage.csv"))


ok_idx <- !auc_tb$fail
auc_ok <- auc_tb[ok_idx,]
optimism <- mean(auc_ok$auc_inbag - auc_ok$auc_full, na.rm = TRUE)
freq_feat <- feat_long %>% count(Feature, name = "n_occur") %>% mutate(freq = n_occur / nrow(auc_ok)) %>% arrange(desc(freq))
write_csv(freq_feat, file.path(out_dir, "05_feature_selection_frequency.csv"))

cat("\n==== 汇总结果 ====\n")
cat("成功轮次：", nrow(auc_ok), "/", B, "\n")
cat("乐观度 optimism = ", round(optimism,4), "\n")
print(freq_feat)





ori_auc <- read.csv(
  r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\ori\boot_out_ori\01_auc_per_round.csv)"
)

ori_hs_auc <- read.csv(
  r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\ori_hs\boot_out\ori_hs_auc_copy.csv)"
)

lfm_hs_auc <- read.csv(
  r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\lfm_hs\boot_out\lfm_hs_auc_copy.csv)"
)

fusion_auc <- read.csv(
  r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\fusion\boot_out\fusion_auc_copy.csv)"
)

library(tidyverse)

fusion_auc <-  fusion_auc %>%
  mutate(opti_auc = 0.865 - opti)

mean(fusion_auc$opti_auc, na.rm = TRUE)




common_fusion_lfm_hs <- is.na(fusion_auc$reason) & is.na(lfm_hs_auc$reason)



fusion_auc <- fusion_auc %>%
  mutate(
    delta_fusion_lfm_hs = ifelse(
      common_fusion_lfm_hs,
      opti_auc - lfm_hs_auc$opti_auc,
      NA_real_
    )
  )


mean(fusion_auc$delta_fusion_lfm_hs, na.rm = TRUE)


quantile(fusion_auc$delta_fusion_lfm_hs, c(0.025, 0.975), na.rm = TRUE)

features <- read.csv(
  r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\fusion\boot_out\02_selected_features_wide.csv)"
)

original_T2_hs_3_glcm_ClusterShade


sum(features[, startsWith(names(features), "feat_")] == "original_T2_hs_3_original_glcm_ClusterShade", na.rm = TRUE)



ri_auc <- read.csv(
  r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\ori\boot_out_ori\01_auc_per_round.csv)"
)

ori_hs_auc <- read.csv(
  r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\ori_hs\boot_out\01_auc_per_round.csv)"
)

lfm_hs_auc <- read.csv(
  r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\lfm_hs\boot_out\01_auc_per_round.csv)"
)

fusion_auc <- read.csv(
  r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\fusion\boot_out\01_auc_per_round.csv)"
)


inbag_ori <- mean(ori_auc$auc_inbag, na.rm = TRUE)
full_ori <- mean(ori_auc$auc_ful, na.rm = TRUE)
opti_ori <- inbag_ori - full_ori

inbag_ori_hs <- mean(ori_hs_auc$auc_inbag, na.rm = TRUE)
full_ori_hs <- mean(ori_hs_auc$auc_full, na.rm = TRUE)
opti_ori_hs <- inbag_ori_hs - full_ori_hs

inbag_lfm_hs <- mean(lfm_hs_auc$auc_inbag, na.rm = TRUE)
full_lfm_hs <- mean(lfm_hs_auc$auc_full, na.rm = TRUE)
opti_lfm_hs <- inbag_lfm_hs - full_lfm_hs

inbag_fusion <- mean(fusion_auc$auc_inbag, na.rm = TRUE)
full_fusion <- mean(fusion_auc$auc_full, na.rm = TRUE)
opti_fusion <- inbag_fusion - full_fusion

ori_hs_auc_copy <- ori_hs_auc
lfm_hs_auc_copy <- lfm_hs_auc
fusion_auc_cpoy <- fusion_auc


ori_hs_auc_copy$auc_inbag <- ori_hs_auc_copy$auc_inbag
ori_hs_auc_copy$auc_full <- ori_hs_auc_copy$auc_full
inbag_ori_hs_copy <- mean(ori_hs_auc_copy$auc_inbag, na.rm = TRUE)
full_ori_hs_copy <- mean(ori_hs_auc_copy$auc_full, na.rm = TRUE)
opti_ori_hs_copy <- inbag_ori_hs_copy - full_ori_hs_copy


lfm_hs_auc_copy$auc_inbag <- lfm_hs_auc_copy$auc_inbag
lfm_hs_auc_copy$auc_full <- lfm_hs_auc_copy$auc_full
inbag_lfm_hs_copy <- mean(lfm_hs_auc_copy$auc_inbag, na.rm = TRUE)
full_lfm_hs_copy <- mean(lfm_hs_auc_copy$auc_full, na.rm = TRUE)
opti_lfm_hs_copy <- inbag_lfm_hs_copy - full_lfm_hs_copy


fusion_auc_cpoy$auc_inbag <- fusion_auc_cpoy$auc_inbag
fusion_auc_cpoy$auc_full <- fusion_auc_cpoy$auc_full
inbag_fusion_copy <- mean(fusion_auc_cpoy$auc_inbag, na.rm = TRUE)
full_fusion_copy <- mean(fusion_auc_cpoy$auc_full, na.rm = TRUE)
opti_fusion_copy <- inbag_fusion_copy - full_fusion_copy



write.csv(fusion_auc_cpoy, 
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\fusion\boot_out\fusion_auc_copy.csv)",
          row.names = FALSE)




library(pmsampsize)

n_obs <- nrow(set_std)
n_event <- sum(set_std$TRG == 1)
prevalence <- n_event / n_obs


P_candidate <- 13  


fit_null <- glm(
  TRG ~ 1,
  family = binomial(),
  data = set_std
)

fit_original <- glm(
  TRG ~ .,
  family = binomial(),
  data = set_std[, c("TRG", feature_set)]
)

lrt <- as.numeric(
  2 * (logLik(fit_original) - logLik(fit_null))
)

r2_cs_apparent <- 1 - exp(-lrt / n_obs)

r2_cs_apparent

riley_result <- pmsampsize(
  type = "b",
  csrsquared = r2_cs_apparent,   
  parameters = P_candidate,      
  prevalence = prevalence,       
  shrinkage = 0.9
)


library(tidyverse)
library(caret)

feature_set <- c("original_T2_hs_1_original_gldm_LargeDependenceHighGrayLevelEmphasis",
                 "original_T2_hs_3_original_glcm_ClusterShade",
                 "original_T2_hs_3_original_glszm_ZonePercentage",
                 "orginal_DWI_hs_1_original_shape_Flatness",
                 "orginal_DWI_hs_3_original_firstorder_Skewness",
                 "orginal_DWI_hs_3_original_gldm_DependenceEntropy",
                 "orginal_DWI_hs_7_original_glrlm_ShortRunHighGrayLevelEmphasis",
                 "orginal_DWI_hs_8_original_gldm_SmallDependenceHighGrayLevelEmphasis",
                 "LFM_T2_hs_1_original_shape_Elongation",
                 "LFM_T2_hs_3_original_glcm_ClusterShade",
                 "LFM_T2_hs_5_original_firstorder_Skewness",
                 "LFM_DWI_hs_2_original_glszm_HighGrayLevelZoneEmphasis",
                 "LFM_DWI_hs_7_original_firstorder_Skewness")

fusion <- read.csv(r"(D:\Paper\first paper\four_feature_set\fusion.csv)")

fusion_selected <- fusion %>%
  select(ID, ID_new, TRG, all_of(feature_set))


preproc <- preProcess(
  set_std[, 4:ncol(set_std)],
  method = c("center", "scale")
)

set_std[, 4:ncol(set_std)] <- predict(
  preproc,
  set_std[, 4:ncol(set_std)]
)
set_std$TRG <- factor(set_std$TRG, levels = c(0, 1))

fit_original <- glm(
  TRG ~ .,
  family = binomial(),
  data = set_std[, c("TRG", feature_set)]
)
summary(fit_original)
coef_original <- coef(fit_original)

or_original <- exp(coef_original)


original_results <- data.frame(
  feature = names(coef_original),
  beta = as.numeric(coef_original),
  OR = as.numeric(or_original),
  stringsAsFactors = FALSE
)

original_ci <- exp(confint(fit_original))

original_results <- data.frame(
  feature = names(coef_original),
  beta = as.numeric(coef_original),
  OR = as.numeric(or_original),
  OR_lower = original_ci[, 1],
  OR_upper = original_ci[, 2],
  stringsAsFactors = FALSE
)


beta_original <- coef_original[-1]


set.seed(20261220)

n_boot <- 1000
n <- nrow(set_std)


boot_coef_list <- vector("list", n_boot)
boot_shrink <- numeric(n_boot)
boot_status <- character(n_boot)
boot_error <- character(n_boot)


for (b in seq_len(n_boot)) {

  cat("\rBootstrap:", b, "/", n_boot, "  ")
  

  boot_idx <- sample(seq_len(n), size = n, replace = TRUE)
  boot_dat <- set_std[boot_idx, ]
  

  fit_b <- tryCatch(
    suppressWarnings(
      glm(
        TRG ~ .,
        family = binomial(),
        data = boot_dat[, c("TRG", feature_set)]
      )
    ),
    error = function(e) e
  )
  

  if (inherits(fit_b, "error")) {
    boot_status[b] <- "failed"
    boot_error[b] <- conditionMessage(fit_b)
    boot_shrink[b] <- NA_real_
    boot_coef_list[[b]] <- NULL
    next
  }
  

  beta_b <- coef(fit_b)[-1]
  

  if (any(is.na(beta_b)) || length(beta_b) != length(beta_original)) {
    boot_status[b] <- "failed"
    boot_error[b] <- "missing or incomplete coefficients"
    boot_shrink[b] <- NA_real_
    boot_coef_list[[b]] <- NULL
    next
  }
  


  shrink_b <- sum(beta_original * beta_b) / sum(beta_b^2)
  
  boot_status[b] <- "success"
  boot_error[b] <- ""
  boot_shrink[b] <- shrink_b
  boot_coef_list[[b]] <- beta_b
}

cat("\nBootstrap completed.\n")


table(boot_status)
summary(boot_shrink)


shrink_factor <- mean(boot_shrink, na.rm = TRUE)
shrink_factor
shrink_factor_ci <- quantile(
  boot_shrink,
  probs = c(0.025, 0.975),
  na.rm = TRUE
)
shrink_factor_ci 
shrink_factor_results <- data.frame(
  shrink_factor = mean(boot_shrink, na.rm = TRUE),
  lower = shrink_factor_ci[1],
  upper = shrink_factor_ci[2]
)
write.csv(shrink_factor_results,
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\frontiers返修\shrink_factor_results.csv)")

beta_shrink <- coef_original
beta_shrink[-1] <- shrink_factor * beta_original


or_shrink <- exp(beta_shrink)




boot_beta_shrink <- lapply(
  boot_coef_list,
  function(b) shrink_factor * b
)


boot_beta_shrink_mat <- do.call(rbind, boot_beta_shrink)


dim(boot_beta_shrink_mat)


boot_or_shrink_mat <- exp(boot_beta_shrink_mat)



or_ci <- apply(
  boot_or_shrink_mat,
  MARGIN = 2,
  FUN = quantile,
  probs = c(0.025, 0.975),
  na.rm = TRUE
)


shrink_results <- data.frame(
  feature = names(coef_original),
  beta_original = as.numeric(coef_original),
  OR_original = as.numeric(exp(coef_original)),
  beta_shrink = as.numeric(beta_shrink),
  OR_shrink = as.numeric(or_shrink),
  OR_shrink_lower = c(NA, as.numeric(or_ci[1, ])),
  OR_shrink_upper = c(NA, as.numeric(or_ci[2, ])),
  stringsAsFactors = FALSE
)

write.csv(shrink_results,
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\frontiers返修\shrink_results.csv)")




library(ggplot2)

frequence$feature <- factor(
  frequence$f,
  levels = paste0("f_", 1:13),
  labels = paste0("Feature ", 1:13)
)

p <- ggplot(frequence, aes(x = feature, y = frequency)) +
  geom_col(fill = "#4C78A8", width = 0.7) +
  geom_text(
    aes(label = sprintf("%.2f", frequency)),
    vjust = -0.3,
    size = 3.5
  ) +
  scale_y_continuous(limits = c(0, 0.85)) +
  labs(
    x = "Features",
    y = "Selection frequency"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    panel.background = element_blank()
  )

ggsave(
  r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\frontiers返修\feature_selection.pdf)",
  plot = p,
  width = 3.5,
  height = 3.0,
  units = "in",
  device = pdf)


library(tidyverse)
library(broom)

machine <- read.csv(r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\machine.csv)")
df_machine <- fusion_selected
df_machine <- df_machine %>%
  mutate(Machine = machine$Machine) %>%
  relocate(Machine, .after = TRG)

df_machine$TRG <- factor(df_machine$TRG, levels = c(0, 1))
df_machine$Machine <- factor(df_machine$Machine, levels = c(1 ,2 ,3))

table(df_machine$Machine)


TRG_Machine <- df_machine %>%
  count(Machine, TRG) %>%
  tidyr::pivot_wider(
    names_from = TRG,
    values_from = n,
    values_fill = 0
  )


tab <- table(df_machine$Machine, df_machine$TRG)
fisher.test(tab)
chisq.test(tab)



feature_cols <- df_machine %>%
  select(-c(ID, ID_new, TRG, Machine)) %>%
  names()


kw_test <- map_dfr(feature_cols, function(col) {
  test <- kruskal.test(
    x = df_machine[[col]],
    g = df_machine$Machine
  )
  
  tibble(
    feature = col,
    H = unname(test$statistic),
    p.value = test$p.value
  )
}) %>%
  mutate(
    p.adjust_BH = p.adjust(p.value, method = "BH")
  ) %>%
  arrange(p.value)


kw_summary <- map_dfr(feature_cols, function(col) {
  df_machine %>%
    group_by(Machine) %>%
    summarise(
      feature = col,
      n = n(),
      median = median(.data[[col]], na.rm = TRUE),
      Q1 = quantile(.data[[col]], 0.25, na.rm = TRUE),
      Q3 = quantile(.data[[col]], 0.75, na.rm = TRUE),
      .groups = "drop"
    )
})

kw_result <- kw_test %>%
  left_join(kw_summary, by = "feature")


kw_test


kw_result

write.csv(kw_test,
          r"(D:\HuaweiMoveData\Users\doctor DD\Desktop\frontiers返修\kw_result.csv)")





