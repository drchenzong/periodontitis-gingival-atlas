###############################################
# Step 0: 清空工作空间（根据需要可解除注释）
###############################################
rm(list = ls()); gc()

###############################################
# Step 1: 设置工作目录（请根据实际情况调整路径）
###############################################
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

###############################################
# Step 2: 加载必要的 R 包
###############################################
library(haven)      # 读取 SAS XPT 文件
library(dplyr)      # 数据整合
library(ggplot2)    # 绘图
library(ggrepel)    # 绘图时防止文本重叠
library(openxlsx)   # 写入 Excel 文件
library(tidyr)      # 数据整形
library(stats)      # 基础 R 的统计函数
library(survey)   # NHANES 复杂抽样设计
library(ipw)      # 逆概率加权

if (!requireNamespace("survey", quietly=TRUE)) {
  install.packages("survey")
}
if (!requireNamespace("ipw", quietly=TRUE)) {
  install.packages("ipw")
}
###############################################
# Step 3: 读取 NHANES 数据文件（原模块）
###############################################
nh_path <- "NHANES"
cat(">>> Step 3: 读取原模块数据文件...\n")
demo   <- read_xpt(file.path(nh_path, "DEMO_G.XPT"))      # 人口学数据
ohxper <- read_xpt(file.path(nh_path, "OHXPER_G.XPT"))    # 牙周检查数据（LOA与PPD）
cbc    <- read_xpt(file.path(nh_path, "CBC_G.XPT"))       # 血细胞计数数据
glu    <- read_xpt(file.path(nh_path, "GLU_G.XPT"))       # 空腹血糖数据
ogtt   <- read_xpt(file.path(nh_path, "OGTT_G.XPT"))      # 口服葡萄糖耐量试验数据
ohxdn  <- read_xpt(file.path(nh_path, "OHXDEN_G.XPT"))    # 牙齿缺失数据
biopro <- read_xpt(file.path(nh_path, "BIOPRO_G.XPT"))    # 生化数据（如 CRP）
ssana2 <- read_xpt(file.path(nh_path, "SSANA2_G.XPT"))    # 自身抗体数据 1
ssdfs  <- read_xpt(file.path(nh_path, "SSDFS_G.XPT"))     # 自身抗体数据 2

###############################################
# Step 3.5: 读取膳食数据文件
###############################################
cat(">>> Step 3.5: 读取膳食数据文件...\n")
dr1tot <- read_xpt(file.path(nh_path, "DR1TOT_G.XPT"))
dr2tot <- read_xpt(file.path(nh_path, "DR2TOT_G.XPT"))
dr1iff <- read_xpt(file.path(nh_path, "DR1IFF_G.XPT"))
dr2iff <- read_xpt(file.path(nh_path, "DR2IFF_G.XPT"))

###############################################
# Step 4: 自动读取并合并所有 NHANES 模块（按 SEQN 预聚合去重，跳过 hms/Date 列）
###############################################



library(dplyr)

nh_path   <- "NHANES"
xpt_files <- list.files(nh_path,
                        pattern    = "\\.xpt$",
                        full.names = TRUE,
                        ignore.case=TRUE)

# 1) 先读 DEMO_G 作为主表
demo_fp <- xpt_files[grepl("DEMO_G\\.xpt$", xpt_files, ignore.case=TRUE)]
if(length(demo_fp) != 1) stop("没找到或找到多个人口学 DEMO_G 文件！")
nh_data <- read_xpt(demo_fp) %>% distinct(SEQN, .keep_all=TRUE)
message("主表 DEMO_G 读取完毕，样本数：", nrow(nh_data))

# 2) 其余模块逐一合并
other_fps <- setdiff(xpt_files, demo_fp)
for(fp in other_fps){
  message("正在合并模块：", basename(fp))
  tab <- tryCatch(read_xpt(fp), error = function(e){
    message("  读取失败，跳过：", e$message); return(NULL)
  })
  if(is.null(tab) || !"SEQN" %in% names(tab)){
    message("  无 SEQN 列，跳过。"); next
  }
  
  # 只保留 SEQN + numeric + character + factor
  keep <- sapply(tab, function(col) {
    is.numeric(col) || is.character(col) || is.factor(col) || identical(names(col), "SEQN")
  })
  tab <- tab[, keep]
  
  # 按 SEQN 聚合：numeric -> mean，character/factor -> first
  tab2 <- tab %>%
    group_by(SEQN) %>%
    summarise(
      # 数值取平均
      across(where(is.numeric), ~ mean(.x, na.rm=TRUE)),
      # 字符和因子都直接拿第一条
      across(where(~ is.character(.x) || is.factor(.x)), ~ .x[1]),
      .groups = "drop"
    )
  
  rm(tab); gc()
  
  # left_join 回主表
  nh_data <- nh_data %>% left_join(tab2, by = "SEQN")
  rm(tab2); gc()
  message("  合并后样本数：", nrow(nh_data))
}

message("✔ 所有模块已合并，最终样本数：", nrow(nh_data))

###############################################
# —— Step 4.1: 自动提取 *.XPT 内置字段注释并补齐 ann_list_en ——
###############################################
# 预创建空注释表
ann_list_en <- character(0)

# 把 xpt_files 里所有文件循环一遍，提取 haven::read_xpt() 的列标签
ann_auto <- list()                                   # 新建空列表收集注释
for(fp in xpt_files){
  tab_tmp <- tryCatch(read_xpt(fp), error = function(e) NULL)
  if(is.null(tab_tmp)) next
  for(cl in names(tab_tmp)){
    lbl <- attr(tab_tmp[[cl]], "label")              # 变量标签
    if(!is.null(lbl) && lbl != "") ann_auto[[cl]] <- lbl
  }
  rm(tab_tmp) ; gc()
}
ann_auto <- unlist(ann_auto, use.names = TRUE)       # 变成具名向量


#  只用官方 label 
ann_list_en <- ann_auto      


# —— 小检验：随机抽 20 个字段看看注释长什么样 ——
set.seed(2025)
sample_keys  <- sample(names(ann_auto), 20)
ann_preview  <- data.frame(Variable   = sample_keys,
                           Annotation = ann_auto[sample_keys],
                           stringsAsFactors = FALSE)
print(ann_preview)

# 现在 ann_list_en 已经包含手写 + 自动抓取的全部注释，
# 后面任何 write.csv 时直接用 ann_list_en 即可，不会再出现 NA 或占位符。

###############################################
# —— Step 4.2: 统计自动注释覆盖率（插在刚才 Step 4.1 之后）——
###############################################
cat("\n>>> 自动注释统计 <<<\n")
cat("  内置标签抓取条数 (ann_auto)  :", length(ann_auto), "\n")
cat("  手动+自动合并后总注释数       :", length(ann_list_en), "\n")
# 看看还有多少变量仍缺失注释
missing_now <- setdiff(names(nh_data), names(ann_list_en))
cat("  仍无注释的字段数量           :", length(missing_now), "\n")
if(length(missing_now) <= 20){
  cat("  无注释字段预览：", paste(missing_now, collapse = ", "), "\n")
} else {
  cat("  （>20 条，此处省略，可另存 csv 查看）\n")
}
# 保存字典 # ##############################################
saveRDS(ann_list_en, file = "NHANES_Variables_Annotation.rds")

# 加载字典 # ##############################################
ann_list_en <- readRDS("NHANES_Variables_Annotation.rds")


###############################################
# Step 5: 合并膳食数据
###############################################
cat(">>> Step 5: 合并膳食数据...\n")
diet_vars <- c("DR1TSUGR", "DR1TFIBE", "DR1TKCAL", "DR1TPROT",
               "DR1TCARB", "DR1TTFAT", "DR1TFDFE", "DR1TCALC",
               "DR1TIRON", "DR1TPOTA", "DR1TVC")
diet_data <- dr1tot %>%
  inner_join(dr2tot, by = "SEQN") %>%
  inner_join(dr1iff, by = "SEQN") %>%
  inner_join(dr2iff, by = "SEQN")
diet_data_agg <- diet_data %>%
  group_by(SEQN) %>%
  summarise(across(all_of(diet_vars), ~mean(.x, na.rm = TRUE))) %>%
  ungroup()
cat("膳食数据汇总后样本数：", nrow(diet_data_agg), "\n")
nh_data <- nh_data %>% left_join(diet_data_agg, by = "SEQN")
cat("膳食数据合并后样本数：", nrow(nh_data), "\n")

###############################################
# Step 6: 处理人口学指标：收入、教育及年龄分组
###############################################
cat(">>> Step 6: 提取人口学指标...\n")
nh_data <- nh_data %>%
  mutate(Income    = INDFMPIR,              # 贫困收入比
         Education = DMDEDUC2,              # 教育水平（1～5级）
         AgeGroup  = ifelse(RIDAGEYR >= 60, ">=60", "<60"))
cat("Income 分布：\n"); print(table(nh_data$Income, useNA = "ifany"))
cat("Education 分布：\n"); print(table(nh_data$Education, useNA = "ifany"))
cat("年龄分组 (>=60 vs <60)：\n"); print(table(nh_data$AgeGroup, useNA = "ifany"))

###############################################
# Step 7: 构建牙周炎分组变量 PD_flag（改进版）
###############################################
cat(">>> Step 7: 构建 PD_flag（改进版）...\n")
las_vars <- grep("LAS", names(nh_data), ignore.case = TRUE, value = TRUE)
if(length(las_vars) == 0){
  stop("错误：数据中未找到名称包含 'LAS' 的变量！")
}
get_ppd_var <- function(las_var) {
  ppd_var <- gsub("LAS", "PCD", las_var, ignore.case = TRUE)
  if(ppd_var %in% names(nh_data)) return(ppd_var) else return(NA)
}
ppd_vars <- sapply(las_vars, get_ppd_var)
valid_idx <- which(!is.na(ppd_vars))
las_vars_valid <- las_vars[valid_idx]
ppd_vars_valid <- ppd_vars[valid_idx]
nh_data$PD_flag <- sapply(1:nrow(nh_data), function(i) {
  las_values <- as.numeric(nh_data[i, las_vars_valid])
  ppd_values <- as.numeric(nh_data[i, ppd_vars_valid])
  sum(las_values >= 4 & ppd_values >= 5, na.rm = TRUE) >= 2
})
cat("PD_flag 分组统计：\n"); print(table(nh_data$PD_flag))



###############################################
# Step 7.5: Recode all yes/no vars to 0/1
###############################################
yesno_vars <- names(nh_data)[
  sapply(nh_data, function(x) {
    ux <- unique(na.omit(x))
    all(ux %in% c(1,2,7,9,77,99))
  })
]
nh_data <- nh_data %>%
  mutate(across(
    all_of(yesno_vars),
    ~ case_when(
      . %in% c(7,9,77,99) ~ NA_real_,
      . == 2             ~ 0,
      . == 1             ~ 1,
      TRUE               ~ NA_real_
    )
  ))

###############################################
# —— Step 7.6: 为所有 Yes/No 变量生成 *_bin 列 —— 
###############################################
# yesno_vars 已在 Step 7.5 定义，里面包含了所有 1/2/7/9 这类题目的列名
for(var in yesno_vars){
  # 新列名：原名 + "_bin"
  bin_name <- paste0(var, "_bin")
  # 直接复用已经重编码好的 0/1
  nh_data[[bin_name]] <- nh_data[[var]]
}
message("✅ 已生成二元变量列：", paste0(yesno_vars, "_bin"), collapse = ", ")


###############################################
# Step 8: 定义关注的候选连续变量（包含旧变量和新增变量）
###############################################
cat(">>> Step 8: 定义关注的连续变量列表...\n")
# 原有变量
bio_vars <- c("LBXSAL", "LBDSALSI", "LBXSATSI", "LBXSASSI", "LBXSAPSI")
metabolic_vars <- c("LBXGLU", "LBDGLUSI", "LBXIN", "LBDINSI", "PHAFSTHR", "PHAFSTMN",
                    "LBXGLT", "LBDGLTSI")
blood_vars <- c("LBXWBCSI", "LBXLYPCT", "LBXMOPCT", "LBXNEPCT", "LBXEOPCT",
                "LBXBAPCT", "LBDLYMNO", "LBDMONO", "LBDNENO", "LBDEONO",
                "LBDBANO", "LBXRBCSI", "LBXHGB", "LBXHCT", "LBXMCVSI",
                "LBXMCHSI", "LBXMC", "LBXRDW", "LBXPLTSI", "LBXMPSI")
body_vars <- c("BMXBMI", "BMXWT", "BMXHT", "BMXSAD1", "DXDTOBMD", 
               "DXDTOFAT", "DXXAGRAT")
diet_vars  <- c("DR1TSUGR", "DR1TFIBE", "DR1TKCAL", "DR1TPROT",
                "DR1TCARB", "DR1TTFAT", "DR1TFDFE", "DR1TCALC",
                "DR1TIRON", "DR1TPOTA", "DR1TVC")


# 找到所有 DIQ/DID 开头的变量
diabetes_vars <- grep("^(DIQ|DID)", names(nh_data), value = TRUE)

# 把它们跟之前几组一起放到 all_candidate_vars
all_candidate_vars <- unique(c(
  bio_vars,
  metabolic_vars,
  blood_vars,
  body_vars,
  diet_vars,
  diabetes_vars
))

# 再去 nh_data 里筛一遍现存的
all_vars <- intersect(names(nh_data), all_candidate_vars)
cat("最终用于分析的连续变量数目：", length(all_vars), "\n")


# 新增变量，将您提供的所有变量统一放入此向量
additional_vars <- c(
  # 住房相关
  "WTSVOC2Y", "VTQ210", "VTQ220", "VTQ200A", "VTQ230A", "VTQ230B",
  "VTQ240A", "VTQ240B", "VTQ250A", "VTQ250B", "VTQ260A", "VTQ260B",
  "VTQ270A", "VTQ270B", "VTQ280A", "VTQ280B", "VTQ280C", "VTQ280D",
  "VTQ280E", "VTQ280F", "VTQ280G",
  # 烟草使用相关
  "SMQ680", "SMQ690A", "SMQ690B", "SMQ690C", "SMQ690D", "SMQ690E",
  "SMQ690F", "SMQ700", "SMQ710", "SMQ720", "SMQ725", "SMQ740",
  "SMQ750", "SMQ755", "SMQ770", "SMQ780", "SMQ785", "SMQ800",
  "SMQ815", "SMQ817", "SMQ819", "SMQ830", "SMQ840", "SMAQUEX",
  "SMD410", "SMD415", "SMD415A", "SMD430",
  # 吸烟历史
  "SMQ020", "SMD030", "SMQ040", "SMQ050Q", "SMQ050U", "SMD055", "SMD057",
  "SMQ077", "SMD641", "SMD650", "SMD093", "SMDUPCA", "SMD100BR", "SMD100FL",
  "SMD100MN", "SMD100LN", "SMD100TR", "SMD100NI", "SMD100CO", "SMQ621",
  "SMD630", "SMQ660", "SMQ664M", "SMQ664C", "SMQ664W", "SMQ664B", "SMQ664O",
  "SMQ670", "SMAQUEX2",
  # 女性生殖相关
  "RHQ010", "RHQ015", "RHQ020", "RHQ031", "RHD042", "RHQ060", "RHQ065",
  "RHQ070", "RHQ131", "RHQ135C", "RHD143", "RHD152", "RHQ160", "RHQ162",
  "RHQ163", "RHQ165", "RHQ166", "RHQ168", "RHQ169", "RHQ170A", "RHQ172",
  "RHD173", "RHQ171", "RHQ175", "RHD180", "RHQ176", "RHD190", "RHQ195",
  "RHQ197", "RHQ200", "RHQ205", "RHQ275A", "RHD280", "RHQ291", "RHQ305",
  "RHQ332", "RHQ395", "RHQ420", "RHQ435B", "RHD442", "RHQ460Q", "RHQ460U",
  "RHQ510", "RHQ519", "RHQ520", "RHQ535", "RHQ540", "RHQ541A", "RHQ541B",
  "RHQ541C", "RHQ552", "RHQ554", "RHQ558", "RHQ560Q", "RHQ560U", "RHQ562",
  "RHQ566", "RHQ568Q", "RHQ568U", "RHQ570", "RHQ574", "RHQ576Q", "RHQ576U",
  "RHQ578", "RHQ580", "RHQ584", "RHQ586Q", "RHQ586U", "RHQ596", "RHQ600",
  "RHQ602Q", "RHQ602U",
  # 阿司匹林/处方药相关
  "RXQ510", "RXQ515", "RXQ520", "RXQ525G", "RXQ525Q", "RXQ525U", "RXD530",
  "RXDUSE", "RXDDRUG", "RXDDRGID", "RXQSEEN", "RXDDAYS", "RXDCOUNT",
  # Multum Lexicon Therapeutic Classification Scheme
  "PFQ020", "PFQ030", "PFQ035A", "PFQ041", "PFQ049", "PFQ051", "PFQ054",
  "PFQ057", "PFQ058", "PFQ059", "PFQ059A", "PFQ061A", "PFQ061B", "PFQ061C",
  "PFQ061D", "PFQ061E", "PFQ061F", "PFQ061G", "PFQ061H", "PFQ061I", "PFQ061J",
  "PFQ061K", "PFQ061L", "PFQ061M", "PFQ061N", "PFQ061O", "PFQ061P", "PFQ061Q",
  "PFQ061R", "PFQ061S", "PFQ061T", "PFQ066A", "PFQ063A", "PFQ063B", "PFQ063C",
  "PFQ063D", "PFQ063E", "PFQ090",
  # Multum Lexicon Therapeutic Category Variable Names
  "PAQ706", "PAQ605", "PAQ610", "PAD615", "PAQ620", "PAQ625", "PAD630",
  "PAQ635", "PAQ640", "PAD645", "PAQ650", "PAQ655", "PAD660", "PAQ665",
  "PAQ670", "PAD675", "PAD680", "PAQ710", "PAQ715", "PAAQUEX",
  # 牙科相关
  "OHQ030", "OHQ033", "OHQ770", "OHQ780A", "OHQ780B", "OHQ780C", "OHQ780D",
  "OHQ780E", "OHQ780F", "OHQ780G", "OHQ780H", "OHQ780I", "OHQ780J", "OHQ780K",
  "OHQ605", "OHQ610", "OHQ612", "OHQ614", "OHQ616", "OHQ620", "OHQ640",
  "OHQ680", "OHQ835", "OHQ845", "OHQ847", "OHQ850", "OHQ855", "OHQ860",
  "OHQ865", "OHQ870", "OHQ875", "OHQ880", "OHQ885", "OHQ890", "OHQ895",
  "OHQ900",
  # 抑郁/情绪相关
  "DPQ010", "DPQ020", "DPQ030", "DPQ040", "DPQ050", "DPQ060", "DPQ070", "DPQ080",
  "DPQ090", "DPQ100",
  # 杀虫、除草产品相关
  "PUQ100", "PUQ110",
  # 呼吸、过敏及其他健康相关（包含 MCQ 系列）
  "MCQ010", "MCQ025", "MCQ035", "MCQ040", "MCQ050", "MCQ051", "MCQ053",
  "MCQ070", "MCQ075", "MCQ080", "MCQ082", "MCQ084", "MCQ086", "MCQ092",
  "MCD093", "MCQ140", "MCQ149", "MCQ160a", "MCQ180a", "MCQ195", "MCQ160n",
  "MCQ180n", "MCQ160b", "MCQ180b", "MCQ160c", "MCQ180c", "MCQ160d", "MCQ180d",
  "MCQ160e", "MCQ180e", "MCQ160f", "MCQ180f", "MCQ160g", "MCQ180g", "MCQ160m",
  "MCQ170m", "MCQ180m", "MCQ160k", "MCQ170k", "MCQ180k", "MCQ160l", "MCQ170l",
  "MCQ180l", "MCQ220", "MCQ230a", "MCQ230b", "MCQ230c", "MCQ230d", "MCQ240a",
  "MCQ240aa", "MCQ240b", "MCQ240bb", "MCQ240c", "MCQ240cc", "MCQ240d", "MCQ240dd",
  "MCQ240dk", "MCQ240e", "MCQ240f", "MCQ240g", "MCQ240h", "MCQ240i", "MCQ240j",
  "MCQ240k", "MCQ240l", "MCQ240m", "MCQ240n", "MCQ240o", "MCQ240p", "MCQ240q",
  "MCQ240r", "MCQ240s", "MCQ240t", "MCQ240u", "MCQ240v", "MCQ240w", "MCQ240x",
  "MCQ240y", "MCQ240z", "MCQ300a", "MCQ300b", "MCQ300c", "MCQ365a", "MCQ365b",
  "MCQ365c", "MCQ365d", "MCQ370a", "MCQ370b", "MCQ370c", "MCQ370d", "MCQ380",
  # 肾脏、泌尿系统相关（KIQ系列）
  "KIQ022", "KIQ025", "KIQ026", "KID028", "KIQ005", "KIQ010", "KIQ042", "KIQ430",
  "KIQ044", "KIQ450", "KIQ046", "KIQ470", "KIQ048A", "KIQ050", "KIQ052", "KIQ480",
  # 疫苗相关（IMQ系列）
  "IMQ011", "IMQ020", "IMQ040", "IMQ070", "IMQ080", "IMQ090", "IMQ045",
  # 健康状态相关（HCQ/HCASC系列）
  "HCASCST1", "HCASCCT1", "HCQ020", "HCQ030", "HCQ040", "HCQ060", "HCQ070",
  "HCQ080", "HCQ090", "HCQ100", "HCQ110", "HCQ121", "HCQ124", "HCQ126A", "HCQ126B",
  "HCQ126C", "HCQ126D", "HCQ126E", "HCQ130", "HCQ140A", "HCQ140B", "HCQ140C",
  "HCQ140D", "HCQ140E", "HCQ150", "HCQ160", "HCQ170", "HCQ180", "HCQ190", "HCQ200",
  "HCQ210", "HCQ220", "HCQ230", "HCQ240", "HCQ250", "HCQ260", "HCQ270",
  # 毒品使用相关（DUQ系列）
  "DUQ200", "DUQ210", "DUQ211", "DUQ213", "DUQ215Q", "DUQ215U", "DUQ217", "DUQ219",
  "DUQ220Q", "DUQ220U", "DUQ230", "DUQ240", "DUQ250", "DUQ260", "DUQ270Q", "DUQ270U",
  "DUQ272", "DUQ280", "DUQ290", "DUQ300", "DUQ310Q", "DUQ310U", "DUQ320", "DUQ330",
  "DUQ340", "DUQ350Q", "DUQ350U", "DUQ352", "DUQ360", "DUQ370", "DUQ380A", "DUQ380B",
  "DUQ380C", "DUQ380D", "DUQ380E", "DUQ390", "DUQ400Q", "DUQ400U", "DUQ410", "DUQ420",
  "DUQ425", "DUQ430",
  # 家庭食物安全相关（FSD/FSQ系列）
  "FSD032A", "FSD032B", "FSD032C", "FSQBOX1", "FSD041", "FSD052", "FSD061",
  "FSD071", "FSD081", "FSQBOX2", "FSD092", "FSD102", "FSQBOX3", "FSD032D",
  "FSD032E", "FSD032F", "FSQBOX4", "FSD111", "FSD122", "FSD132", "FSD141",
  "FSD146", "FSDHH", "FSDAD", "FSDCH", "FSD151", "FSQBOX5", "FSQ165", "FSQ171",
  "FSD230", "FSD225", "FSQ235", "FSQBOX7", "FSQ162", "FSQBOX8", "FSD650ZC",
  "FSD660ZC", "FSD675", "FSD680", "FSD670ZC", "FSQ690", "FSQ695", "FSQBOX9",
  "FSD650ZW", "FSQBOX10",
  # 母乳/婴幼儿喂养相关（DBQ/DBD系列）
  "DBQ010", "DBD030", "DBD041", "DBD050", "DBD055", "DBD061", "DBQ073A",
  "DBQ073B", "DBQ073C", "DBQ073D", "DBQ073E", "DBQ073U", "DBD085", "DBQ700",
  "DBQ197", "DBQ223A", "DBQ223B", "DBQ223C", "DBQ223D", "DBQ223E", "DBQ223U",
  "DBD225", "DBQ229", "DBQ235A", "DBQ235B", "DBQ235C", "DBD265a",
  # 学校/餐饮相关（DBQ系列）
  "DBQ301", "DBQ330", "DBD355", "DBQ360", "DBQ370", "DBD381", "DBQ390",
  "DBQ400", "DBD411", "DBQ421", "DBQ422", "DBQ424", "DBD715", "DBD895", "DBD900",
  "DBD905", "DBD910", "DBQ715a",
  # 营养健康知识相关（CBQ系列）
  "CBQ595", "CBQ600", "CBQ605", "CBQ610",
  # 糖尿病相关（DIQ/DID系列）
  "DIQ010", "DID040", "DIQ159", "DIQ160", "DIQ170", "DIQ172", "DIQ175A", "DIQ175B",
  "DIQ175C", "DIQ175D", "DIQ175E", "DIQ175F", "DIQ175G", "DIQ175H", "DIQ175I",
  "DIQ175J", "DIQ175K", "DIQ175L", "DIQ175M", "DIQ175N", "DIQ175O", "DIQ175P",
  "DIQ175Q", "DIQ175R", "DIQ175S", "DIQ175T", "DIQ175U", "DIQ175V", "DIQ175W",
  "DIQ180", "DIQ050", "DID060", "DIQ060U", "DIQ065", "DIQ070", "DIQ229",
  "DIQ230", "DIQ240", "DID250", "DID260", "DIQ260U", "DIQ275", "DIQ280",
  "DIQ291", "DIQ295", "DIQ300S", "DIQ300D", "DID310S", "DID310D", "DID320",
  "DID330", "DID341", "DID350", "DIQ350U", "DIQ360", "DIQ080",
  # 日常健康/太阳暴露相关（DED/DEQ系列）
  "DED031", "DEQ034A", "DEQ034C", "DEQ034D", "DEQ038G", "DEQ038Q", "DED120",
  "DED125",
  # 健康状况整体（HSD/HSQ/HSAQUEX系列）
  "HSD010", "HSQ470", "HSQ480", "HSQ490", "HSQ493", "HSQ496", "HSQ500",
  "HSQ510", "HSQ520", "HSQ571", "HSQ580", "HSQ590", "HSAQUEX"
)
# 将所有候选变量取并集（避免重复）
all_candidate_vars <- unique(c(bio_vars, metabolic_vars, blood_vars, body_vars, diet_vars, additional_vars))
# 筛选出 nh_data 中实际存在的变量
all_vars <- intersect(names(nh_data), all_candidate_vars)
cat("最终用于分析的连续变量数目：", length(all_vars), "\n")

###############################################
# Step 9: 定义变量的注释信息 (Annotation 与 Annotation_EN)
###############################################


###############################################
# Step 10: 定义控制协变量（年龄和性别）的统计比较函数
###############################################
compare_var_cov <- function(var, data, ann_dict) {
  # 若变量不存在或非数值，则返回 NULL
  if (!(var %in% names(data))) {
    cat(paste0("警告：变量 ", var, " 不存在，跳过。\n"))
    return(NULL)
  }
  if (!is.numeric(data[[var]])) {
    cat(paste0("警告：变量 ", var, " 非数值型，跳过。\n"))
    return(NULL)
  }
  # 过滤掉缺失值
  sub_data <- data %>% filter(!is.na(.data[[var]]))
  if(nrow(sub_data) == 0){
    cat("警告：变量", var, "在数据中无有效观测值，跳过。\n")
    return(NULL)
  }
  descr_stats <- sub_data %>%
    group_by(PD_flag) %>%
    summarise(
      n      = n(),
      mean   = mean(.data[[var]], na.rm = TRUE),
      sd     = sd(.data[[var]], na.rm = TRUE),
      median = median(.data[[var]], na.rm = TRUE),
      q1     = quantile(.data[[var]], probs = 0.25, na.rm = TRUE),
      q3     = quantile(.data[[var]], probs = 0.75, na.rm = TRUE),
      min    = min(.data[[var]], na.rm = TRUE),
      max    = max(.data[[var]], na.rm = TRUE),
      .groups = "drop"
    )
  
  
  # 计算总样本数和各分组样本数
  Total_N   <- nrow(sub_data)
  N_PD      <- sum(sub_data$PD_flag == TRUE, na.rm = TRUE)
  N_Control <- sum(sub_data$PD_flag == FALSE, na.rm = TRUE)
  
  # 将这些信息添加到描述统计表中
  descr_stats <- descr_stats %>%
    mutate(
      Total_N = Total_N,
      N_PD = N_PD,
      N_Control = N_Control
    )
  
  
  # 构造模型，若存在年龄和性别变量则均纳入；否则降级模型
  has_age <- "RIDAGEYR" %in% names(sub_data)
  has_sex <- "RIAGENDR" %in% names(sub_data)
  fit_lm <- NULL
  if(has_age && has_sex){
    fit_lm <- tryCatch(lm(as.formula(paste0(var, " ~ as.factor(PD_flag) + RIDAGEYR + RIAGENDR")), data = sub_data),
                       error = function(e) NULL)
  } else if(has_age && !has_sex){
    fit_lm <- tryCatch(lm(as.formula(paste0(var, " ~ as.factor(PD_flag) + RIDAGEYR")), data = sub_data),
                       error = function(e) NULL)
    cat("警告：性别变量 (RIAGENDR) 不存在，模型中只纳入年龄协变量。\n")
  } else if(!has_age && has_sex){
    fit_lm <- tryCatch(lm(as.formula(paste0(var, " ~ as.factor(PD_flag) + RIAGENDR")), data = sub_data),
                       error = function(e) NULL)
    cat("警告：年龄变量 (RIDAGEYR) 不存在，模型中只纳入性别协变量。\n")
  } else {
    cat("警告：年龄和性别均不存在，退回至简单模型。\n")
    fit_lm <- tryCatch(lm(as.formula(paste0(var, " ~ as.factor(PD_flag)")), data = sub_data),
                       error = function(e) NULL)
  }
  
  if(is.null(fit_lm)){
    cat("警告：变量", var, "模型构建失败，跳过。\n")
    return(NULL)
  }
  
  # 检查模型残差正态性（Shapiro-Wilk检验）
  shapiro_p <- NA
  if(nrow(sub_data) >= 3 && nrow(sub_data) <= 5000){
    res <- residuals(fit_lm)
    shapiro_p <- tryCatch(shapiro.test(res)$p.value, error = function(e) NA)
  }
  
  # 修改开始：提取模型中 as.factor(PD_flag) 的 p 值及置信区间
  test_used <- ""
  p_value <- NA
  conf_low <- NA
  conf_high <- NA
  if(!is.na(shapiro_p) && shapiro_p > 0.05){
    test_used <- "LM (normal residual)"
    coefs <- summary(fit_lm)$coefficients
    # 注意，此时系数名应为 "as.factor(PD_flag)TRUE"
    row_idx <- which(rownames(coefs) == "as.factor(PD_flag)TRUE")
    if(length(row_idx) == 1){
      p_value <- coefs[row_idx, 4]
      ci_res <- tryCatch(confint(fit_lm, level = 0.95), error = function(e) NULL)
      if(!is.null(ci_res)){
        conf_low <- ci_res[row_idx, 1]
        conf_high <- ci_res[row_idx, 2]
      }
    }
  } else {
    test_used <- "Rank-based LM"
    sub_data <- sub_data %>% mutate(rVar = rank(.data[[var]], ties.method = "average"))
    if(has_age && has_sex){
      fit_rank <- tryCatch(lm(rVar ~ as.factor(PD_flag) + RIDAGEYR + RIAGENDR, data = sub_data),
                           error = function(e) NULL)
    } else if(has_age && !has_sex){
      fit_rank <- tryCatch(lm(rVar ~ as.factor(PD_flag) + RIDAGEYR, data = sub_data),
                           error = function(e) NULL)
    } else if(!has_age && has_sex){
      fit_rank <- tryCatch(lm(rVar ~ as.factor(PD_flag) + RIAGENDR, data = sub_data),
                           error = function(e) NULL)
    } else {
      fit_rank <- tryCatch(lm(rVar ~ as.factor(PD_flag), data = sub_data),
                           error = function(e) NULL)
    }
    if(!is.null(fit_rank)){
      coefs <- summary(fit_rank)$coefficients
      row_idx <- which(rownames(coefs) == "as.factor(PD_flag)TRUE")
      if(length(row_idx) == 1){
        p_value <- coefs[row_idx, 4]
      }
    }
  }
  
  final_df <- descr_stats %>%
    mutate(
      Variable       = var,
      Annotation_EN  = if (var %in% names(ann_dict)) ann_dict[[var]] else paste("Refer to data dictionary:", var),
      Test           = test_used,
      ResidualNormalP= shapiro_p,
      P_Value        = p_value,
      CI_Lower       = conf_low,
      CI_Upper       = conf_high
    )
  return(final_df)
}

###############################################
# Step 11: 对所有候选连续变量进行比较，并输出结果到 CSV
###############################################
cat(">>> Step 11: 连续变量比较并输出...\n")
comp_list_cov <- lapply(all_vars, compare_var_cov, data = nh_data, ann_dict = ann_list_en)

comp_list_cov <- Filter(Negate(is.null), comp_list_cov)
comp_results_cov <- bind_rows(comp_list_cov)
write.csv(comp_results_cov, file = "NHANES_Variables.csv", row.names = FALSE)
cat(">>> 已成功写入 NHANES_Variables.csv\n")



###############################################
# Step 11.5* —— 插入区：提取 P<0.05 的显著变量，写表并做随机森林排序
###############################################

library(randomForest)

# 1) 读取比较结果
comp <- comp_results_cov

# 2) 筛出 P<0.05 并写到 CSV
sig_comp <- comp %>%
  filter(P_Value < 0.05) %>%
  arrange(P_Value)
write.csv(sig_comp, "NHANES_Variables_Significant.csv", row.names = FALSE)
message("✔ 显著变量列表已写入 NHANES_Variables_Significant.csv （共 ", nrow(sig_comp), " 个）")

# 3) 剔除单组全 NA
valid_vars <- sig_comp$Variable[sapply(sig_comp$Variable, function(v) {
  tbl <- table(nh_data$PD_flag, !is.na(nh_data[[v]]))
  all(dim(tbl) == c(2,2)) && all(tbl[,2] > 0)
})]
message("✔ 用于 RF 的变量数：", length(valid_vars))

# 4) 构造 RF 原始数据框
rf_df <- nh_data %>% select(PD_flag, all_of(valid_vars))

# 5) PD_flag → factor，其它列应都是 numeric
rf_df$PD_flag <- factor(rf_df$PD_flag, levels = c(FALSE, TRUE), labels = c("Control", "PD"))

# 6) 简单 impute（median/mode）
rf_df_imp <- randomForest::na.roughfix(rf_df)

# 7) 训练随机森林
set.seed(2025)
rf_mod <- randomForest(
  PD_flag    ~ .,
  data       = rf_df_imp,
  importance = TRUE,
  ntree      = 500
)

# 8) 提取并排序 importance
imp_mat <- importance(rf_mod, type = 2)
imp_df  <- data.frame(
  Variable   = rownames(imp_mat),
  Importance = imp_mat[,1]
)
imp_df <- imp_df[order(-imp_df$Importance), ]
write.csv(imp_df,
          "NHANES_RF_Importance",
          row.names = FALSE)
message("✔ RF 变量重要性已写入 NHANES_RF_Importance")


###############################################
# —— 插入区：生成显著变量的组内描述性统计
###############################################
library(dplyr)
library(tidyr)

# 1) 读取刚才筛出的显著变量和注释表
sig_comp <- read.csv("NHANES_Variables_Significant.csv", stringsAsFactors=FALSE)
ann_df   <- data.frame(Variable = names(ann_list_en),
                       Annotation = unname(ann_list_en),
                       stringsAsFactors = FALSE)




# 2) 对每个变量，按 PD_flag 分组算描述性统计
stat_list <- lapply(sig_comp$Variable, function(v){
  df <- nh_data %>% filter(!is.na(.data[[v]]))
  stats <- df %>% group_by(PD_flag) %>%
    summarise(
      mean   = mean(.data[[v]], na.rm=TRUE),
      sd     = sd(.data[[v]], na.rm=TRUE),
      median = median(.data[[v]], na.rm=TRUE),
      Q1     = quantile(.data[[v]], 0.25, na.rm=TRUE),
      Q3     = quantile(.data[[v]], 0.75, na.rm=TRUE),
      min    = min(.data[[v]], na.rm=TRUE),
      max    = max(.data[[v]], na.rm=TRUE),
      .groups="drop"
    ) %>%
    pivot_wider(
      names_from  = PD_flag,
      values_from = c(mean,sd,median,Q1,Q3,min,max),
      names_glue  = "{.value}_{PD_flag}"
    )
  stats$Variable <- v
  return(stats)
})
descr_df <- bind_rows(stat_list)

# 3) 合并 P-值、注释、描述统计
sig_detailed <- sig_comp %>%
  select(Variable, P_Value) %>%
  left_join(ann_df,    by="Variable") %>%
  left_join(descr_df,  by="Variable")

# 4) 写出 CSV
write.csv(sig_detailed,
          "NHANES_Variables_Significant_Detailed.csv",
          row.names = FALSE)
message("✔ 已写出 NHANES_Variables_Significant_Detailed.csv")

###############################################
# —— 插入区1：给 RF 重要性表加注释和 P‑值
###############################################
imp_df <- read.csv("NHANES_RF_Importance", stringsAsFactors=FALSE)

# 重用上面 sig_comp 和 ann_df
sig_comp <- read.csv("NHANES_Variables_Significant.csv", stringsAsFactors=FALSE)
ann_df   <- data.frame(Variable = names(ann_list_en),
                       Annotation = unname(ann_list_en),
                       stringsAsFactors = FALSE)

imp_df_anno <- imp_df %>%
  left_join(sig_comp %>% select(Variable, P_Value), by="Variable") %>%
  left_join(ann_df, by="Variable")

write.csv(imp_df_anno,
          "NHANES_RF_Importance_Annotated.csv",
          row.names = FALSE)
message("✔ 已写出 NHANES_RF_Importance_Annotated.csv")

###############################################
# —— 插入区2：给 RF 重要性表加注释和 P‑值
###############################################
imp_df <- read.csv("NHANES_RF_Importance", stringsAsFactors=FALSE)

# 重用上面 sig_comp 和 ann_df
sig_comp <- read.csv("NHANES_Variables_Significant.csv", stringsAsFactors=FALSE)
ann_df   <- data.frame(Variable = names(ann_list_en),
                       Annotation = unname(ann_list_en),
                       stringsAsFactors = FALSE)

imp_df_anno <- imp_df %>%
  left_join(sig_comp %>% select(Variable, P_Value), by="Variable") %>%
  left_join(ann_df, by="Variable")

write.csv(imp_df_anno,
          "NHANES_RF_Importance_Annotated.csv",
          row.names = FALSE)
message("✔ 已写出 NHANES_RF_Importance_Annotated.csv")

###############################################
# Step 12: 绘制部分变量的箱线图（示例）
###############################################
cat(">>> Step 12: 绘制部分变量箱线图...\n")
for (v in diet_vars) {
  if (v %in% names(nh_data)) {
    p <- ggplot(nh_data, aes(x = as.factor(PD_flag), y = .data[[v]])) +
      geom_boxplot() +
      labs(x = "Periodontitis (FALSE=Control, TRUE=PD)",
           y = v,
           title = paste("Boxplot of", v, "by PD_flag")) +
      theme_minimal() +
      # 如若标签数量太多，可考虑注释下一行，或设置 max.overlaps 参数
      geom_text_repel(aes(label = round(.data[[v]], 2)), max.overlaps = 50, show.legend = FALSE)
    
    # 使用 tryCatch 捕获绘图错误，避免中断循环
    tryCatch({
      print(p)
    }, error = function(e) {
      cat(paste("绘图变量", v, "时出错：", e$message, "\n"))
    })
    
    test_res <- tryCatch(wilcox.test(nh_data[[v]] ~ nh_data$PD_flag), error = function(e) NULL)
    if(!is.null(test_res)){
      cat(paste("变量", v, "的简单分组检验 p 值为：", test_res$p.value, "\n"))
    }
  }
}


###############################################
# Step 13: 人口学/社会经济和分类变量比较（示例）
###############################################
cat(">>> Step 13: 人口学/社会经济指标比较：\n")
if ("Income" %in% names(nh_data)) {
  cat("Income 比较结果（不含协变量）：\n")
  print(wilcox.test(nh_data$Income ~ nh_data$PD_flag))
}
if ("Education" %in% names(nh_data)) {
  cat("\nEducation 分布比较（卡方检验）：\n")
  edu_table <- table(nh_data$Education, nh_data$PD_flag)
  print(edu_table)
  print(chisq.test(edu_table))
}
if ("AgeGroup" %in% names(nh_data)) {
  cat("\nAgeGroup 分布比较（卡方检验）：\n")
  age_table <- table(nh_data$AgeGroup, nh_data$PD_flag)
  print(age_table)
  print(chisq.test(age_table))
}

###############################################
# Step 14: 分类变量比较 —— 性别示例
###############################################
cat(">>> Step 14: 分类变量比较 —— 性别：\n")
if ("RIAGENDR" %in% names(nh_data)) {
  gender_table <- table(nh_data$RIAGENDR, nh_data$PD_flag)
  cat("性别分布：\n")
  print(gender_table)
  print(chisq.test(gender_table))
} else {
  cat("警告：未找到性别变量 RIAGENDR。\n")
}

###############################################
# Step 15: 检查 PD 与 Control 基线特征的可比性
###############################################
cat(">>> Step 15: 检查 PD 与 Control 基线特征可比性...\n")
if ("RIAGENDR" %in% names(nh_data)) {
  cat("[性别分布 - 卡方检验]\n")
  gender_table <- table(nh_data$RIAGENDR, nh_data$PD_flag)
  print(gender_table)
  print(chisq.test(gender_table))
}
if ("RIDAGEYR" %in% names(nh_data)) {
  cat("\n[年龄比较 - Wilcoxon 检验]\n")
  print(wilcox.test(RIDAGEYR ~ PD_flag, data = nh_data))
  print(nh_data %>% group_by(PD_flag) %>% summarise(MedianAge = median(RIDAGEYR, na.rm = TRUE)))
}
if ("AgeGroup" %in% names(nh_data)) {
  cat("\n[年龄分组比较 - 卡方检验]\n")
  age_table <- table(nh_data$AgeGroup, nh_data$PD_flag)
  print(age_table)
  print(chisq.test(age_table))
}

###############################################
# Step 16: 保存最终合并数据及部分图形示例
###############################################
cat(">>> Step 16: 保存输出...\n")
write.csv(nh_data, file = "NHANES_PD_Analysis_Extended.csv", row.names = FALSE)
cat("合并后的完整数据已保存：NHANES_PD_Analysis_Extended.csv\n")
if ("LBXLYPCT" %in% names(nh_data)) {
  pdf("Lymphocyte_PD_Boxplot.pdf", width = 7, height = 5)
  p_temp <- ggplot(nh_data, aes(x = as.factor(PD_flag), y = LBXLYPCT)) +
    geom_boxplot() +
    labs(x = "Periodontitis", y = "Lymphocyte (%)",
         title = "Lymphocyte Percentage by PD_flag") +
    theme_minimal()
  print(p_temp)
  dev.off()
} else {
  cat("警告：变量 LBXLYPCT 不存在，无法绘图。\n")
}

###############################################
# Step 17: 绘制 Volcano-style 漏斗图（示例）
###############################################
cat(">>> Step 17: 绘制 Volcano-style 漏斗图...\n")
results_df <- data.frame(
  variable    = c("LBXGLU", "LBXHGB", "SMQ680"),
  median_diff = c(10, -1.2, 0.15),
  p_value     = c(1e-4, 0.03, 0.07),
  stringsAsFactors = FALSE
)
results_df$neglog10p <- -log10(results_df$p_value)
results_df$sig <- ifelse(results_df$p_value < 0.05, "Significant", "NS")
p_volcano <- ggplot(results_df, aes(x = median_diff, y = neglog10p, label = variable, color = sig)) +
  geom_point(size = 4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray") +
  geom_text_repel(max.overlaps = 50) +
  scale_color_manual(values = c("Significant" = "red", "NS" = "gray")) +
  labs(x = "Median Difference (PD - Control)",
       y = "-log10(p-value)",
       title = "Volcano-style Plot of PD-related Differences") +
  theme_minimal()
ggsave("Volcano_Funnel_PD_Extended.pdf", plot = p_volcano, width = 8, height = 6)

###############################################
# Step 18: 讨论及总结
###############################################
cat("\n>>> Step 18: 讨论总结\n")
cat("本次综合分析基于 NHANES 数据，整合了多个模块信息，除了原有的生化、代谢、血细胞、膳食和体成分数据外，\n")
cat("还加入了住房、烟草、吸烟历史、女性生殖、处方药、慢性疾病、生活习惯、饮食、健康状况、皮肤、免疫、口腔、心理、认知、运动、牙科及家庭食物安全等众多指标。\n")
cat("分析中采用线性模型（含协变量 RIDAGEYR 与 RIAGENDR），当残差不满足正态时使用秩转换后模型进行比较。\n")
cat("详细描述性统计（均值、SD、四分位数、中位数、最小值与最大值）、p 值以及（适用时）95%置信区间均输出至 CSV 文件中，\n")
cat("供后续进一步分析参考。请根据具体需求补充各新变量的详细注解信息，以便结果解读。\n")

###############################################
# End of Script
###############################################


###############################################
# Step 19: 用所有 *_bin 列 + 年龄/性别 做随机森林排序
###############################################
cat(">>> Step 19: 随机森林排序——使用所有 yes/no 二元变量 (*_bin) 作为特征...\n")

# 1) 找到所有 *_bin 列
bin_vars <- grep("_bin$", names(nh_data), value = TRUE)

# 2) 丢掉那些全都是 NA 的列
bin_vars <- bin_vars[sapply(nh_data[bin_vars], function(x) any(!is.na(x)))]

# 3) 构建 ML 数据集：PD_flag + Age + Sex + 有数据的 bin_vars
ml_df <- nh_data %>%
  select(PD_flag, RIDAGEYR, RIAGENDR, all_of(bin_vars)) %>%
  mutate(
    PD_flag  = factor(PD_flag, levels = c(FALSE, TRUE), labels = c("Control","PD")),
    RIDAGEYR = replace_na(RIDAGEYR, median(RIDAGEYR, na.rm = TRUE)),
    RIAGENDR = replace_na(RIAGENDR, as.numeric(names(sort(table(RIAGENDR), decreasing = TRUE)[1])))
  )

# 4) 再次删除如果存在的全 NA 列（保险起见）
ml_df <- ml_df[, colSums(is.na(ml_df)) < nrow(ml_df)]

# 5) 简单 impute（median/mode）
ml_df_imp <- randomForest::na.roughfix(ml_df)

# 6) 训练随机森林
set.seed(2025)
rf_mod <- randomForest(
  PD_flag    ~ .,
  data       = ml_df_imp,
  importance = TRUE,
  ntree      = 500
)

# 7) 提取并排序 importance
imp_mat <- importance(rf_mod, type = 2)
imp_df  <- data.frame(
  Variable   = rownames(imp_mat),
  Importance = imp_mat[, 1],
  stringsAsFactors = FALSE
)
imp_df <- imp_df[order(-imp_df$Importance), ]

# 8) 合并注释并保存
ann_df <- data.frame(
  Variable   = names(ann_list_en),
  Annotation = unname(ann_list_en),
  stringsAsFactors = FALSE
)
imp_sys_anno <- merge(
  imp_df,
  ann_df,
  by    = "Variable",
  all.x = TRUE,
  sort  = FALSE
)
write.csv(
  imp_sys_anno,
  "PD_Systemic_And_Behavior_Importance_Annotated.csv",
  row.names = FALSE
)
message("✔ 已输出所有 yes/no 二元变量的重要性排序：PD_Systemic_And_Behavior_Importance_Annotated.csv")



###############################################
# Step 19A: 构造系统性疾病二元变量
###############################################
# 这里的 src 是原始问卷里对应的字段
disease_specs <- list(
  Diabetes                   = list(src = "DIQ010",   fun = function(x) x == 1),
  Chronic_Kidney_Disease     = list(src = "KIQ022",   fun = function(x) x == 1),
  Rheumatoid_Arthritis       = list(src = "MCQ195",   fun = function(x) x == 2),
  Coronary_Heart_Disease     = list(src = "MCQ160c",  fun = function(x) x == 1),
  Myocardial_Infarction      = list(src = "MCQ160e",  fun = function(x) x == 1),
  Stroke                     = list(src = "MCQ160f",  fun = function(x) x == 1),
  Emphysema                  = list(src = "MCQ160g",  fun = function(x) x == 1),
  Asthma                     = list(src = "MCQ010",   fun = function(x) x == 1),
  Osteoporosis               = list(src = "DXDTOBMD", fun = function(x) x < 0.75),
  Hypertension               = list(src = "BPQ020",   fun = function(x) x == 1),  # 假设 BPQ020 对应高血压
  Alzheimer                  = list(src = "MCQ380",   fun = function(x) x == 1)
)

for(d in names(disease_specs)){
  spec <- disease_specs[[d]]
  if(spec$src %in% names(nh_data)){
    nh_data[[d]] <- as.integer(spec$fun(nh_data[[ spec$src ]]))
  } else {
    nh_data[[d]] <- 0L
    warning(sprintf("字段 %s 不存在，%s 全部赋 0", spec$src, d))
  }
}
# 把 NA 当作 0（无病）
dvars <- names(disease_specs)
nh_data <- nh_data %>% mutate(across(all_of(dvars), ~ as.integer(replace_na(.x, 0))))

###############################################
# Step 19B: 统计各病在 PD vs Control 中的患病率并输出比较表（修正）
###############################################
library(dplyr)

res_list <- lapply(dvars, function(v) {
  # 1) 先计算每组中的病例数和总人数
  d0_pd    <- sum(nh_data[[v]] == 1 & nh_data$PD_flag == TRUE,  na.rm = TRUE)
  n_pd     <- sum(nh_data$PD_flag == TRUE,                      na.rm = TRUE)
  d0_ctrl  <- sum(nh_data[[v]] == 1 & nh_data$PD_flag == FALSE, na.rm = TRUE)
  n_ctrl   <- sum(nh_data$PD_flag == FALSE,                     na.rm = TRUE)
  
  # 2) 患病率
  pr_pd    <- if (n_pd    > 0) d0_pd   / n_pd   else NA_real_
  pr_ctrl  <- if (n_ctrl  > 0) d0_ctrl / n_ctrl else NA_real_
  
  # 3) 构造 2×2 矩阵用于卡方检验
  tab <- matrix(
    c(d0_ctrl, n_ctrl - d0_ctrl,
      d0_pd,   n_pd   - d0_pd),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      Disease = c("Yes", "No"),
      PD_flag = c("Control", "PD")
    )
  )
  
  # 4) 卡方检验（必要时退成 Fisher）
  p_val <- tryCatch({
    test <- suppressWarnings(chisq.test(tab))
    test$p.value
  }, error = function(e) {
    # 如果卡方检验失败，再尝试 Fisher
    f <- tryCatch(fisher.test(tab), error = function(e2) NULL)
    if (!is.null(f)) f$p.value else NA_real_
  })
  
  data.frame(
    Disease             = v,
    Prevalence_PD       = pr_pd,
    Prevalence_Control  = pr_ctrl,
    P_Value             = p_val,
    stringsAsFactors    = FALSE
  )
})

disease_compare <- bind_rows(res_list)

# 5) 写出 CSV
write.csv(
  disease_compare,
  "PD_vs_Control_Disease_Prevalence.csv",
  row.names = FALSE
)
message("✔ 各系统性疾病在 PD vs Control 中的患病率比较已保存至 PD_vs_Control_Disease_Prevalence.csv")

###############################################
# Step 19C: 用随机森林排序系统性疾病的重要性
###############################################
library(randomForest)

# 构建数据集：PD_flag + 年龄 + 性别 + 各疾病
ml_df_dis <- nh_data %>%
  select(PD_flag, RIDAGEYR, RIAGENDR, all_of(dvars)) %>%
  mutate(
    PD_flag  = factor(PD_flag, levels = c(FALSE, TRUE), labels = c("Control","PD")),
    RIDAGEYR = replace_na(RIDAGEYR, median(RIDAGEYR, na.rm = TRUE)),
    RIAGENDR = replace_na(RIAGENDR, as.integer(names(sort(table(RIAGENDR), TRUE)[1])))
  )

ml_df_imp_dis <- na.roughfix(ml_df_dis)

set.seed(2025)
rf_dis <- randomForest(
  PD_flag    ~ .,
  data       = ml_df_imp_dis,
  importance = TRUE,
  ntree      = 500
)

imp_dis <- importance(rf_dis, type = 2)
imp_dis_df <- data.frame(
  Disease    = rownames(imp_dis),
  Importance = imp_dis[,1],
  row.names  = NULL,
  stringsAsFactors = FALSE
) %>%
  arrange(desc(Importance))

write.csv(imp_dis_df,
          "Systemic_Disease_Importance.csv",
          row.names = FALSE)



###############################################
# Step 20: 因果关系 加载 R 包
###############################################
pkgs <- c("haven","dplyr","ggplot2","ggrepel","openxlsx","tidyr",
          "stats","survey","ipw","glmnet","xgboost","grf","randomForest")
lapply(pkgs, function(p) if(!requireNamespace(p,quietly=TRUE)) install.packages(p))
lapply(pkgs, library, character.only=TRUE)

###############################################
# Step 21/22（重写）: 读取所有模块并合并 + 合并膳食数据
###############################################
library(haven)
library(dplyr)

nh_path <- "NHANES"

# —— 0) 先读人口学 DEMO_G，做主表
demo_fp <- file.path(nh_path, "DEMO_G.XPT")
if(!file.exists(demo_fp)) stop("找不到 DEMO_G.XPT，请检查路径！")
nh_data <- read_xpt(demo_fp) %>% distinct(SEQN, .keep_all=TRUE)
message("✔ 读取 DEMO_G，样本数：", nrow(nh_data))

# 1) 先找出所有 .XPT 文件
xpt_files <- list.files(nh_path, pattern="\\.xpt$", full.names=TRUE, ignore.case=TRUE)

# 2) 找到 DEMO_G.XPT（忽略大小写）
demo_fp <- xpt_files[grepl("DEMO_G\\.xpt$", basename(xpt_files), ignore.case=TRUE)]
if(length(demo_fp)!=1) stop("没找到或找到多个人口学 DEMO_G 文件！")

# 3) 读 DEMO_G，当主表
nh_data <- read_xpt(demo_fp) %>% distinct(SEQN, .keep_all=TRUE)

# 4) 把它从待合并列表里去掉
other_fps <- setdiff(xpt_files, demo_fp)

# 5) 再循环合并 other_fps
for(fp in other_fps){
  tab <- tryCatch(read_xpt(fp), error=function(e) NULL)
  if(is.null(tab) || !"SEQN" %in% names(tab)) next
  tab <- tab %>% distinct(SEQN, .keep_all=TRUE)
  nh_data <- left_join(nh_data, tab, by="SEQN")
}


# —— 3) 再合并膳食（同样先 distinct，再 inner_join ×4，再 left_join）
# （你已经有那段代码，不再重复）


###############################################
# Step 23: 衍生 Demographics 与 PD_flag
###############################################
nh_data <- nh_data %>%
  mutate(
    Income    = INDFMPIR,
    Education = DMDEDUC2,
    AgeGroup  = ifelse(RIDAGEYR>=60,">=60","<60")
  )
# PD_flag：LOS≥4 且 PPD≥5 至少 2 个部位
las <- grep("LAS",names(nh_data),ignore.case=TRUE,value=TRUE)
ppd <- sub("LAS","PCD",las,ignore.case=TRUE)
valid <- which(ppd %in% names(nh_data))
las <- las[valid]; ppd <- ppd[valid]
nh_data$PD_flag <- apply(nh_data[,c(las,ppd)],1,function(r){
  sum(r[1:length(las)]>=4 & r[(length(las)+1):length(r)]>=5,na.rm=TRUE)>=2 })

###############################################
# Step 24: 批量提取所有候选变量
###############################################
# 排除 Demographics、SEQN、PD_flag
all_vars <- setdiff(names(nh_data),
                    c("SEQN","RIDAGEYR","RIAGENDR",
                      "Income","Education","AgeGroup","PD_flag"))

###############################################
# Step 25: 定义带协变量的比较函数
###############################################
compare_cov <- function(var){
  # 只处理数值型
  if(!is.numeric(nh_data[[var]])) return(NULL)
  d <- nh_data %>% 
    select(PD_flag, RIDAGEYR, RIAGENDR, all_of(var)) %>%
    filter(!is.na(.data[[var]]))
  if(nrow(d) < 20) return(NULL)
  
  # 拟合线性模型
  fit <- lm(as.formula(paste0(var, " ~ PD_flag + RIDAGEYR + RIAGENDR")), data = d)
  res <- summary(fit)
  
  # 如果模型里没有 PD_flagTRUE 这一行，就跳过
  coefs <- res$coefficients
  if(!("PD_flagTRUE" %in% rownames(coefs))){
    return(NULL)
  }
  
  # 提取 p 值
  p_val <- coefs["PD_flagTRUE", "Pr(>|t|)"]
  
  # 提取置信区间（失败时用 NA 填充）
  ci_mat <- tryCatch(confint(fit)[ "PD_flagTRUE", ], 
                     error = function(e) c(NA, NA))
  ci_low  <- ci_mat[1]
  ci_high <- ci_mat[2]
  
  # 分组描述统计
  stats <- d %>% group_by(PD_flag) %>%
    summarise(
      N    = n(),
      mean = mean(.data[[var]], na.rm = TRUE),
      sd   = sd(.data[[var]],  na.rm = TRUE),
      .groups = "drop"
    )
  ctrl <- stats[stats$PD_flag==FALSE, ]
  pd   <- stats[stats$PD_flag==TRUE,  ]
  
  data.frame(
    Variable       = var,
    N_Control      = ctrl$N,
    Mean_Control   = ctrl$mean,
    SD_Control     = ctrl$sd,
    N_PD           = pd$N,
    Mean_PD        = pd$mean,
    SD_PD          = pd$sd,
    P_Value        = p_val,
    CI_Low         = ci_low,
    CI_High        = ci_high,
    stringsAsFactors = FALSE
  )
}


###############################################
# Step 26: 批量比较并输出（带注释）
###############################################
res_list <- lapply(all_vars, compare_cov)
res_df   <- do.call(rbind, Filter(Negate(is.null), res_list))

# 合并注释
ann_df <- data.frame(
  Variable   = names(ann_list_en),
  Annotation = unname(ann_list_en),
  stringsAsFactors = FALSE
)
res_df_anno <- merge(
  res_df,
  ann_df,
  by    = "Variable",
  all.x = TRUE,
  sort  = FALSE
)

write.csv(
  res_df_anno,
  "NHANES_all_vars_with_covariates.csv",
  row.names = FALSE
)
message("✔ 已写出带注释的 NHANES_all_vars_with_covariates.csv")

###############################################
# Step 27: LASSO 筛选（带缺失值中位数填补）
###############################################

#（1）加载包
library(glmnet)

#（2）提取所有数值型变量（integer 也算 numeric），并排除响应变量 PD_flag
num_all      <- names(nh_data)[sapply(nh_data, is.numeric)]
numeric_vars <- setdiff(num_all, "PD_flag")

#（3）构造 X、y
X <- as.matrix(nh_data[, numeric_vars])    # 自变量矩阵
y <- as.numeric(nh_data$PD_flag)           # 因变量：FALSE→0, TRUE→1

#（4）可选：删除缺失比例过高的变量（这里示例阈值 50%）
miss_pct <- colMeans(is.na(X))
keep_vars <- names(miss_pct)[ miss_pct < 0.5 ]
X         <- X[, keep_vars]
numeric_vars <- keep_vars

#（5）简单用中位数填补剩余的缺失
X_df <- as.data.frame(X)
for(col in names(X_df)){
  med <- median(X_df[[col]], na.rm = TRUE)
  X_df[[col]][ is.na(X_df[[col]]) ] <- med
}

#（5.5）标准化：对每列减去均值并除以标准差（保证所有特征同量纲）
X_df_std <- as.data.frame(scale(X_df))

# **在此处插入 Step (5.6)：删除零方差变量（避免 scale 后产生 NaN）**
#（5.6）删除标准化后含有 NA 的列（即原始零方差变量）
zero_var_cols <- names(X_df_std)[apply(X_df_std, 2, function(col) any(is.na(col)))]
if(length(zero_var_cols) > 0){
  X_df_std <- X_df_std[, !names(X_df_std) %in% zero_var_cols]
  message("已移除零方差变量：", paste(zero_var_cols, collapse = ", "))
}

# 用处理好的数据做 LASSO
X_imp <- as.matrix(X_df_std)

#（6）交叉验证 LASSO
set.seed(2025)
cvfit <- cv.glmnet(
  x      = X_imp,
  y      = y,
  family = "binomial",
  alpha  = 1,        # L1 penalty
  nfolds = 5
)

#（7）提取 lambda.min 下的系数
coef_min   <- coef(cvfit, s = "lambda.min")
lasso_coefs <- data.frame(
  Variable    = rownames(coef_min),
  Coefficient = as.numeric(coef_min),
  row.names   = NULL,
  stringsAsFactors = FALSE
)

#（8）筛出非零系数（去掉截距）
lasso_selected <- subset(lasso_coefs,
                         Coefficient != 0 & Variable != "(Intercept)")


# 合并注释
lasso_anno <- merge(
  lasso_selected,
  ann_df,
  by    = "Variable",
  all.x = TRUE,
  sort  = FALSE
)

#（9）按绝对值大小排序
lasso_selected <- lasso_selected[order(-abs(lasso_selected$Coefficient )), ]

#（10）保存结果
write.csv(
  lasso_anno,
  "NHANES_LASSO_Selected_Variables.csv",
  row.names = FALSE
)
message("✔ LASSO 筛选完成，共选出 ", nrow(lasso_anno),
        " 个变量，结果已保存至 NHANES_LASSO_Selected_Variables.csv")

###############################################
# Step 28: XGBoost 排序
###############################################

#（1）加载包
library(xgboost)

#（2）确认 X_imp 和 y 都已在全局环境
#     X_imp: matrix，行数 = 样本数，列数 = 填补后特征数
#     y:       0/1 向量，长度 = 样本数
stopifnot(exists("X_imp"), exists("y"))
stopifnot(nrow(X_imp) == length(y))

#（3）构建 DMatrix
dtrain <- xgb.DMatrix(data = X_imp, label = y)

#（4）设置参数（可根据需要调整）
params <- list(
  objective        = "binary:logistic",
  eval_metric      = "auc",       # 也可用 "logloss"
  max_depth        = 6,
  eta              = 0.1,         # 学习率
  subsample        = 0.8,
  colsample_bytree = 0.8
)

#（5）5 折交叉验证，寻找最佳迭代次数
set.seed(2025)
cv_res <- xgb.cv(
  params              = params,
  data                = dtrain,
  nrounds             = 200,        # 最大迭代次数
  nfold               = 5,
  early_stopping_rounds = 10,       # 如果连续10次不提升就停止
  verbose             = 1,
  showsd              = TRUE,
  stratified          = TRUE
)
best_nrounds <- cv_res$best_iteration
message("✔ XGBoost cv 最佳迭代次数：", best_nrounds)

#（6）用最佳迭代次数训练最终模型
bst <- xgb.train(
  params   = params,
  data     = dtrain,
  nrounds  = best_nrounds,
  verbose  = 1
)

#（7）提取特征重要性
imp <- xgb.importance(
  feature_names = colnames(X_imp),
  model         = bst
)

#（8）按 Gain 排序并保存
imp <- imp[order(-imp$Gain), ]

# xgb.importance 输出列名是 Feature
imp_xgb <- data.frame(
  Variable   = imp$Feature,
  Importance = imp$Gain,
  stringsAsFactors = FALSE
)

# 合并注释
imp_xgb_anno <- merge(
  imp_xgb,
  ann_df,
  by    = "Variable",
  all.x = TRUE,
  sort  = FALSE
)

write.csv(
  imp_xgb_anno,
  "NHANES_XGBoost_Variables.csv",
  row.names = FALSE
)
message("✔ XGBoost 特征重要性已保存至 NHANES_XGBoost_Variables.csv（共 ",
        nrow(imp_xgb_anno), " 条记录）")

###############################################
# Step 29 (revised): Causal Forest without tooth presence variables
###############################################
# 1) 加载 grf 包
library(grf)

# 2) 读取 LASSO 筛选结果并选取前100
lasso_anno    <- read.csv("NHANES_LASSO_Selected_Variables.csv", stringsAsFactors=FALSE)
top100        <- head(lasso_anno$Variable, 100)

# —— 插入区：排除“牙位是否在”后果变量 —— 
# 假设所有牙位变量名称包含“OHX”或“TOOTH”关键词，按需替换正则
tooth_vars    <- grep("(OHX|TOOTH)", names(nh_data), value=TRUE)
covariate_names <- setdiff(c("RIDAGEYR", "RIAGENDR", top100), tooth_vars)
# —— 以上完成后果变量剔除 —— 

# 3) 从 nh_data 中提取协变量并填补缺失
Xcf_df <- nh_data[, covariate_names]
for(col in covariate_names) {
  if(is.numeric(Xcf_df[[col]])) {
    Xcf_df[[col]][is.na(Xcf_df[[col]])] <- median(Xcf_df[[col]], na.rm=TRUE)
  } else {
    mode_val <- names(sort(table(Xcf_df[[col]]), decreasing=TRUE))[1]
    Xcf_df[[col]][is.na(Xcf_df[[col]])] <- mode_val
  }
}

# 4) 构造矩阵与响应
Xcf <- as.matrix(Xcf_df)
Y   <- as.numeric(nh_data$PD_flag)  # FALSE→0, TRUE→1

# 5) 训练因果森林
set.seed(2025)
rf_reg <- regression_forest(
  Xcf,
  Y,
  num.trees = 1000
)

# 6) 提取并排序因果重要性
vi   <- grf::variable_importance(rf_reg)
vi_df <- data.frame(
  Variable   = covariate_names,
  Importance = vi,
  stringsAsFactors = FALSE
)
vi_df <- vi_df[order(-vi_df$Importance), ]

# 7) 合并注释并保存
ann_df <- data.frame(
  Variable   = names(ann_list_en),
  Annotation = unname(ann_list_en),
  stringsAsFactors = FALSE
)
imp_causal_anno <- merge(
  vi_df,
  ann_df,
  by    = "Variable",
  all.x = TRUE,
  sort  = FALSE
)
write.csv(
  imp_causal_anno,
  "NHANES_GRF_Variables_NoTooth.csv",
  row.names = FALSE
)
message("✔ CausalForest importance without tooth variables written to NHANES_GRF_Variables_NoTooth.csv")



###############################################
# Step 30: 随机森林全局排序（修正版）
###############################################

library(randomForest)

# 假设 Xcf_df 就是你在 Step 29 构造并补好缺失的 data.frame，
# 包含：RIDAGEYR, RIAGENDR 以及 top100 LASSO 变量，
# 且列名都已经是唯一的。

# （1）把 PD_flag 变成因子，并把 Xcf_df 绑到一起
df_rf <- Xcf_df
df_rf$PD_flag <- factor(nh_data$PD_flag,
                        levels = c(FALSE, TRUE),
                        labels = c("Control", "PD"))

# （2）确保 PD_flag 在第一列（可选）
df_rf <- df_rf[, c("PD_flag", setdiff(names(df_rf), "PD_flag"))]

# （3）训练随机森林
set.seed(2025)
rf_mod <- randomForest(
  PD_flag ~ .,
  data       = df_rf,
  ntree      = 500,
  importance = TRUE
)

# （4）提取并保存重要性
imp_mat <- importance(rf_mod, type = 2)
imp_df  <- data.frame(
  Variable   = rownames(imp_mat),
  Importance = imp_mat[, 1],
  row.names  = NULL
)
imp_df <- imp_df[order(-imp_df$Importance), ]

# 合并注释
imp_global_anno <- merge(
  imp_df,
  ann_df,
  by    = "Variable",
  all.x = TRUE,
  sort  = FALSE
)

# 5) 写出带注释的全局随机森林重要性表
write.csv(
  imp_global_anno,
  "NHANES_RF_Global_Variables.csv",
  row.names = FALSE
)
message("✔ 全局随机森林重要性（含注释）已保存至 NHANES_RF_Global_Variables.csv")


###############################################
# End: 你现在得到了
#  - 带协变量的批量比较结果 CSV
#  - LASSO 选出变量列表
#  - XGB & RF & CausalForest 排序图和 CSV
###############################################

###############################################
# —— 插入区：保存预处理对象，避免重跑前序代码 ——  完整代码 —— 
###############################################
# 跑完所有数据读取与处理后，在脚本末尾插入以下内容：

# 设定工作目录
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

# 保存合并后的 NHANES 数据
saveRDS(nh_data,          file = "nhanes_full_data.rds")

# 保存注释列表
saveRDS(ann_list_en,      file = "nhanes_annotation_list.rds")

# 保存 LASSO 筛选结果
saveRDS(lasso_anno,       file = "nhanes_lasso_selected.rds")

# 保存 RF 注释后的重要性
saveRDS(imp_df_anno,      file = "nhanes_rf_importance_annotated.rds")

# 保存 XGBoost 注释后的重要性
saveRDS(imp_xgb_anno,     file = "nhanes_xgb_importance_annotated.rds")

# （可选）保存因果森林结果
saveRDS(imp_causal_anno,  file = "nhanes_causal_importance_annotated.rds")

# 释放内存
rm(list = setdiff(ls(), c("nhanes_full_data.rds","nhanes_annotation_list.rds",
                          "nhanes_lasso_selected.rds","nhanes_rf_importance_annotated.rds",
                          "nhanes_xgb_importance_annotated.rds","nhanes_causal_importance_annotated.rds")))
gc()
