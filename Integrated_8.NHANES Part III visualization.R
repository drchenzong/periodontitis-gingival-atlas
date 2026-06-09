# —— 完整连续脚本：三张渐变图 + 因果森林 Top20 渐变图（剔除所有不合理负向变量），所有文字均黑色、大小12 ——  
rm(list = ls())
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

# 1) 安装并加载依赖
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(dplyr)
library(ggplot2)

# 2) 读取 RDS 对象
ann_list_en  <- readRDS("nhanes_annotation_list.rds")
lasso_anno   <- readRDS("nhanes_lasso_selected.rds")
imp_df_anno  <- readRDS("nhanes_rf_importance_annotated.rds")
imp_xgb_anno <- readRDS("nhanes_xgb_importance_annotated.rds")

# 3) 构造注释表
ann_df <- data.frame(
  Variable   = names(ann_list_en),
  Annotation = unname(ann_list_en),
  stringsAsFactors = FALSE
)

# 4) 剔除名单
base_exclude <- c(
  "RIDSTATR","RIAGENDR","RIDAGEYR","SIALANG",
  "WTINT2YR","WTMEC2YR","SDMVPSU","SDMVSTRA",
  "INDHHIN2","INDFMIN2","INDFMPIR",
  "DMDHHSIZ","DMDFMSIZ","DMDHHSZA","DMDHHSZB","DMDHHSZF",
  "DMDHRGND","DMDHGRAGE","DMDHRBR4","DMDHREDU","DMDHRMAR",
  "OHDEXSTS","OHDXRSTS","OHAREC","OHARNF","OHAROTH","OHAPOS"
)
drop_annots <- c(
  "Proxy used in SP Interview?","Proxy used in MEC Interview?","Total bottled water drank yesterday",
  "Country of birth","Walk or bicycle","Standing Height (cm)","Tuna eaten during past 30 days",
  "Blood ever tested for HIV virus?","Source of Health Status Data","Phosphorus (mg)",
  "Recommendation Care Status Code","Combination food number", "Numbers of days taken medicine",
  "# of meals not home prepared","HH ref person's age in years", "Main reason for last dental visit",
  "Questionnaire Mode Flag","# of adults 60 years or older in HH", "Minutes sedentary activity",
  "# of children 6-17 years old in HH","Albumin (g/dL)",  "Blood urea nitrogen (mg/dL)",
  "Are you now reducing salt in diet", "White blood cell count (1000 cells/uL)",
  "Total bottled water drank yesterday (gm)"
)
exclude_vars <- unique(c(
  base_exclude,
  ann_df$Variable[ann_df$Annotation %in% drop_annots]
))

# 5) 200 段紫→红渐变色盘
grad_colors <- colorRampPalette(c(
  "#6A3D9A","#CAB2D6","#A6CEE3","#1F78B4",
  "#33A02C","#B2DF8A","#FDBF6F","#FF7F00",
  "#FB9A99","#E31A1C"
))(200)

# 6) RF/XGB 预处理：按 Annotation 去重保最大
imp_df_anno  <- imp_df_anno  %>% group_by(Annotation) %>% slice_max(Importance, n = 1, with_ties = FALSE) %>% ungroup()
imp_xgb_anno <- imp_xgb_anno %>% group_by(Annotation) %>% slice_max(Importance, n = 1, with_ties = FALSE) %>% ungroup()

# 7) 通用 Top20 筛选
get_top20 <- function(df, val_col) {
  df %>%
    distinct(Variable, .keep_all = TRUE) %>%
    filter(
      !grepl("(OHX|TOOTH)", Variable, ignore.case = TRUE),
      !Variable %in% exclude_vars,
      !grepl("\\.", Variable),
      !is.na(Annotation)
    ) %>%
    arrange(desc(.data[[val_col]])) %>%
    head(20)
}

# 8) 渐变绘图（正向，拆 200 段）—— 统一文字风格
plot_pos <- function(df, val_col, y_label, out_png) {
  top20 <- get_top20(df, val_col)
  n     <- nrow(top20)
  v_max <- max(top20[[val_col]], na.rm = TRUE)
  segs  <- do.call(rbind, lapply(seq_len(n), function(i) {
    v  <- top20[[val_col]][i]
    br <- seq(0, v_max, length.out = 201)
    data.frame(
      Annotation = top20$Annotation[i],
      xmin       = head(br, -1),
      xmax       = tail(br, -1),
      ymid       = n - i + 1,
      idx        = seq_len(200),
      draw       = tail(br, -1) <= v
    )
  }))
  segs <- segs %>% filter(draw) %>% mutate(fill = grad_colors[idx])
  p <- ggplot(segs, aes(xmin = xmin, xmax = xmax, ymin = ymid - 0.4, ymax = ymid + 0.4, fill = fill)) +
    geom_rect(color = NA) +
    scale_fill_identity() +
    scale_y_continuous(breaks = 1:n, labels = rev(top20$Annotation), expand = expansion(add = 0.5)) +
    labs(title = paste0("Top 20 ", y_label, " (Filtered)"), x = y_label, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(
      text               = element_text(color = "black", size = 12),
      axis.text          = element_text(color = "black", size = 12),
      axis.title         = element_text(color = "black", size = 12),
      plot.title         = element_text(color = "black", size = 12, hjust = 0.5),
      panel.grid.major.y = element_blank()
    )
  ggsave(out_png, p, width = 8, height = 6, dpi = 300)
}

# 9) 渐变绘图（双向 LASSO）—— 统一文字风格 & 标题动态化
plot_lasso <- function(df, val_col, y_label, out_png) {
  tmp   <- df %>% mutate(Abs = abs(.data[[val_col]]))
  top20 <- get_top20(tmp, "Abs")
  n     <- nrow(top20)
  v_min <- min(top20[[val_col]], na.rm = TRUE)
  v_max <- max(top20[[val_col]], na.rm = TRUE)
  segs  <- do.call(rbind, lapply(seq_len(n), function(i) {
    v <- top20[[val_col]][i]
    brn <- seq(v_min, 0, length.out = 201)
    dfn <- data.frame(
      Annotation = top20$Annotation[i],
      xmin       = head(brn, -1),
      xmax       = tail(brn, -1),
      ymid       = n - i + 1,
      idx        = rev(seq_len(200)),
      draw       = tail(brn, -1) >= v & tail(brn, -1) <= 0
    )
    brp <- seq(0, v_max, length.out = 201)
    dfp <- data.frame(
      Annotation = top20$Annotation[i],
      xmin       = head(brp, -1),
      xmax       = tail(brp, -1),
      ymid       = n - i + 1,
      idx        = seq_len(200),
      draw       = tail(brp, -1) >= 0 & tail(brp, -1) <= v
    )
    rbind(dfn, dfp)
  }))
  segs <- segs %>% filter(draw) %>% mutate(fill = grad_colors[idx])
  p <- ggplot(segs, aes(xmin = xmin, xmax = xmax, ymin = ymid - 0.4, ymax = ymid + 0.4, fill = fill)) +
    geom_rect(color = NA) +
    scale_fill_identity() +
    scale_y_continuous(breaks = 1:n, labels = rev(top20$Annotation), expand = expansion(add = 0.5)) +
    labs(title = paste0("Top ", n, " ", y_label, " (Filtered)"), x = y_label, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(
      text               = element_text(color = "black", size = 12),
      axis.text          = element_text(color = "black", size = 12),
      axis.title         = element_text(color = "black", size = 12),
      plot.title         = element_text(color = "black", size = 12, hjust = 0.5),
      panel.grid.major.y = element_blank()
    )
  ggsave(out_png, p, width = 8, height = 6, dpi = 300)
}

# 10) 生成前三张渐变图
plot_lasso(lasso_anno,   "Coefficient", "Coefficient",                "NHANES_LASSO_Coefficients.png")
plot_pos( imp_df_anno,   "Importance",  "Importance",                 "NHANES_RF_Importances.png")
plot_pos( imp_xgb_anno,  "Importance",  "Gain",                       "NHANES_XGBoost_Gains.png")

# —— 因果森林图 ——  
# 11) 读取并合并
sig_bin  <- read.csv("causes_binary_W_to_PD_significant.csv",    stringsAsFactors = FALSE)
sig_cont <- read.csv("causes_continuous_W_to_PD_significant.csv", stringsAsFactors = FALSE)

sig_all <- bind_rows(sig_bin, sig_cont) %>%
  mutate(ATE = ifelse(!is.na(ATE), ATE, ATE_per_unit)) %>%
  left_join(ann_df, by = "Variable") %>%
  mutate(Annotation = Annotation.x) %>%
  filter(
    !Variable %in% exclude_vars,
    !grepl("(OHX|TOOTH)", Variable, ignore.case = TRUE),
    !grepl("overwight", Annotation, ignore.case = TRUE),
    !grepl("heart failure", Annotation, ignore.case = TRUE),
    !is.na(Annotation),
    !Annotation %in% c(
      "Another ASA schedule: frequency of doses","Use hormone pills w/estrogen only",
      "Sea bass eaten during past 30 days","Any teeth became loose without an injury",
      "In past yr did you have sunburn?","Received dialysis in past 12 months",
      "Used estrogen/progestin combo pills","Porgy eaten during past 30 days",
      "Injury/injct made muscles sore/painful","Dr told to take daily low-dose aspirin?",
      "Taking prescription for hypertension","Proxy used in MEC Interview?",
      "Ever had treatment for gum disease?", "Ever told you had a stroke",
      "Noticed a tooth that doesn't look right","Taking low-dose aspirin on your own?",
      "Breathe fumes from glue?","Ever been told of bone loss around teeth",
      "Taking birth control pills now?","Any babies weigh 9 lbs or more?",
      "Used marijuana every month for a year?","Crabs eaten in past 30 days",
      "Trout eaten in past 30 days","HH Child hungry in last 12 months",
      "Used Depo-Provera or injectables?","Unit of measure: months, years",
      "Had a hysterectomy?","Still have asthma","Ever had blood cholesterol checked",
      "Wheezing or whistling in chest - past yr","Chest sound wheezy during exercise",
      "HH FS benefit: receive in last 12 months","Breathe fumes from diesel fuel?",
      "Bring up phlegm most days - 3 mo period","Are you now reducing salt in diet",
      "Dr. prescribed medication for asthma?","Breathe fumes from degreasing cleaners?",
      "Told benefits of checking blood sugar","Coughing most days - over 3 mo period",
      "Community/Government meals delivered","Had blood tested past three years",
      "Served active duty in US Armed Forces","Are you now reducing fat in diet",
      "Interpreter used in MEC Interview?","Breastfed any child at least 1 month?",
      "Crayfish eaten during past 30 days","Perch eaten during past 30 days",
      "Ever had kidney stones?", "Ever told had congestive heart failure",
      "Interpreter used in Family Interview?","Strenuous exercise in the past 3 days?",
      "Do you think you might have gum disease?","Did you eat this meal at home?",
      "SP have head cold or chest cold","Thiamin (Vitamin B1) (mg)", "Taking insulin now",
      "Urinated before reaching the toilet","Vigorous recreational activities",
      "Had asthma attack in past year","What kind of cancer","Close relative had diabetes?",
      "Ever taken birth control pills?","Looked up MyPyramid on internet","Heard of Food Pyramid",
      "Oral cancer exam where Dr feels neck","Breathe fumes from paints?",
      "Leak urine before reaching toilet","Doctor ever said you were overweight",
      "Received HPV vaccine","Tuna eaten during past 30 days","Trouble seeing even with glass/contacts",
      "Vigorous work activity","HH Cut size of child meals","Doctor tell you to take BP at home?",
      "Take blood pressure at home last 12 mos?","Walk or bicycle","HH Adults not eat whole day",
      "HH Lost weight, no money for food","HH Eat less than should","Breathe fumes from fingernail polish?",
      "Ever told doctor had trouble sleeping?","Past 3 days muscle injury, bruise, injct",
      "Flatfish eaten during past 30 days","Ever told you had cancer or malignancy","Ever use female hormones?",
      "Ever told by doctor have sleep disorder?","Need special equipment to walk","Ever receive blood transfusion",
      "Require special healthcare equipment","SFA 14:0 (Tetradecanoic) (gm)","Mussels eaten during past 30 days",
      "Other shellfish eaten past 30 days","Told to take prescription for cholesterol",
      "SP have flu, pneumonia, ear infection?","Age when cervical cancer first diagnosed",
      "Blood ever tested for HIV virus?","Moderate recreational activities","Taken prescription medicine, past month",
      "Are you now controlling or losing weight","HH ref person’s country of birth","Cod eaten during past 30 days",
      "Private well?","Other muscle pain/soreness last 3 days","HH ref person’s country of birth","Limitations keeping you from working",
      "Are you now increasing exercise","Feel could be at risk for diabetes","Borderline Hypertension",
      "Used tobacco/nicotine last 5 days?","Clams eaten during past 30 days","Catfish eaten during past 30 days",
      "Close relative had asthma?","Other unknown fish eaten in past 30 days","HH Emergency food received",
      "Last time used methamphetamine","Doctor told you to exercise","FTC Carbon Monoxide Content",
      "Ever told have health risk for diabetes","How long ago at swimming pool?","Interpreter used in SP Interview?",
      "HH ref person's country of birth","HH FS benefit: ever received",
      "Age first used cocaine","HH ref person's gender","CERAD: Score Delayed Recall",
      "SFA 18:0 (Octadecanoic) (gm)","Does anyone smoke inside home?","Leak urine during nonphysical activities",
      "Main respondent for this interview","Animal Fluency: Score Total","Segmented neutrophils num (1000 cell/uL)",
      "Red cell distribution width (%)","How many days use dental floss/device","Upper Leg Length (cm)",
      "White blood cell count (1000 cell/uL)","Albumin (g/dL)", "Crabs eaten during past 30 days","Trout eaten during past 30 days",
      "Sea bass eaten in past 30 days","Porgy eaten in past 30 days", "Ever told you had emphysema",
      "Now taking prescribed medicine for HBP", "White blood cell count (1000 cells/uL)"
    )
  ) %>%                            
  
  # 12) 先按 Annotation 去重：保留绝对 ATE 最大那条
  group_by(Annotation) %>%
  slice_max(abs(ATE), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  # 再按绝对 ATE 排序并取 Top20
  arrange(desc(abs(ATE))) %>%
  slice_head(n = 20)


# 13) 绘制因果森林 Top20 渐变图
plot_lasso(
  df      = sig_all,
  val_col = "ATE",
  y_label = "Estimated ATE on PD_flag",
  out_png = "top20_causal_forest_factors.png"
)

message("✔ 四张图已生成并保存：NHANES_LASSO_Coefficients.png, NHANES_RF_Importances.png, NHANES_XGBoost_Gains.png, top20_causal_forest_factors.png")

