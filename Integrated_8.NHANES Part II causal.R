###############################################
# —— NHANES 牙周炎因果分析完整脚本（修正版） —— 
###############################################

# —— 0) 清空环境 & 安装、加载必要包 ——
rm(list = ls()); gc()
pkgs <- c("haven","dplyr","pbapply","grf")
invisible(lapply(pkgs, function(p){
  if (!requireNamespace(p, quietly=TRUE)) install.packages(p)
  library(p, character.only=TRUE)
}))

# —— 1) 读取并合并所有 NHANES XPT 模块 ——
nh_path   <- "NHANES"  # 根据实际路径自行修改
xpt_files <- list.files(nh_path, pattern="\\.XPT$", full.names=TRUE, ignore.case=TRUE)

# 1.1 DEMO_G 作主表
demo_fp <- grep("DEMO_G\\.XPT$", xpt_files, ignore.case=TRUE, value=TRUE)
if(length(demo_fp)!=1) stop("找不到唯一的 DEMO_G.XPT！")
nh_data <- read_xpt(demo_fp) %>% distinct(SEQN, .keep_all=TRUE)

# 1.2 其余模块按 SEQN left_join
for(fp in setdiff(xpt_files, demo_fp)){
  tab <- tryCatch(read_xpt(fp), error=function(e) NULL)
  if(is.null(tab) || !"SEQN" %in% names(tab)) next
  tab <- tab %>% distinct(SEQN, .keep_all=TRUE)
  nh_data <- left_join(nh_data, tab, by="SEQN")
}

# —— 2) 提取所有内置注释字典 ——
ann_auto <- list()
for(fp in xpt_files){
  tab <- tryCatch(read_xpt(fp), error=function(e) NULL)
  if(is.null(tab)) next
  for(cl in names(tab)){
    lbl <- attr(tab[[cl]], "label")
    if(!is.null(lbl) && nzchar(lbl)) ann_auto[[cl]] <- lbl
  }
}
ann_dict <- unlist(ann_auto, use.names=TRUE)
get_ann  <- function(v) if(v%in%names(ann_dict)) ann_dict[[v]] else v

# —— 3) 构建 PD_flag（二种牙周炎标准：LOS>=4 & PPD>=5 至少2处） ——
las_vars  <- grep("LAS", names(nh_data), ignore.case=TRUE, value=TRUE)
ppd_vars <- sub("LAS","PCD", las_vars, ignore.case=TRUE)
valid    <- which(ppd_vars %in% names(nh_data))
las_vars <- las_vars[valid]; ppd_vars <- ppd_vars[valid]
nh_data$PD_flag <- apply(
  nh_data[, c(las_vars, ppd_vars)], 1,
  function(r) sum(r[1:length(las_vars)]>=4 & r[-(1:length(las_vars))]>=5, na.rm=TRUE) >= 2
)

# —— 4) 统一重编码所有 Yes/No 题为 0/1，并生成 *_bin 列 ——
yesno_vars <- names(nh_data)[
  sapply(nh_data, function(x){
    is.numeric(x) && all(na.omit(unique(x)) %in% c(1,2,7,9,77,99))
  })
]
nh_data <- nh_data %>% mutate(across(
  all_of(yesno_vars),
  ~ case_when(.==1       ~ 1L,
              .==2       ~ 0L,
              . %in% c(7,9,77,99) ~ NA_integer_,
              TRUE       ~ NA_integer_)
))
for(v in yesno_vars){
  nh_data[[paste0(v,"_bin")]] <- nh_data[[v]]
}

# —— 5) 自动挑选“因”(W)候选变量 ——
n_min    <- 20
uniq_min <- 10
num_cols <- names(nh_data)[sapply(nh_data, is.numeric)]

# 二元 W：所有 *_bin 且两组各 >= n_min
all_bins <- grep("_bin$", num_cols, value=TRUE)
bin_W    <- all_bins[sapply(all_bins, function(v){
  sum(nh_data[[v]]==0, na.rm=TRUE) >= n_min &&
    sum(nh_data[[v]]==1, na.rm=TRUE) >= n_min
})]

# 连续 W：数值、样本>=n_min、方差>0、不同值>=uniq_min，剔除所有 *_bin
cont_W   <- setdiff(num_cols, all_bins)
cont_W   <- cont_W[sapply(cont_W, function(v){
  x <- nh_data[[v]]
  sum(!is.na(x))>=n_min &&
    var(x, na.rm=TRUE)>0 &&
    length(unique(na.omit(x)))>=uniq_min
})]

message("“因”候选：二元 W=",length(bin_W),
        "，连续 W=",length(cont_W))

# —— 6) 构建协变量矩阵 X_conf ——
covars <- setdiff(
  num_cols,
  c("SEQN","PD_flag", bin_W, cont_W, all_bins)
)
X_conf <- nh_data %>%
  select(all_of(covars)) %>%
  mutate(across(everything(), ~ ifelse(is.na(.), median(., na.rm=TRUE), .))) %>%
  as.matrix()

# —— 7) 批量跑 “W → PD_flag”，只保留显著 ——
run_W_to_PD <- function(v, is_bin){
  w   <- as.numeric(nh_data[[v]]); idx <- which(!is.na(w))
  Wv  <- w[idx]; Xv <- X_conf[idx,,drop=FALSE]
  Yv  <- if(is_bin) as.numeric(nh_data$PD_flag[idx]) else as.integer(nh_data$PD_flag[idx])
  if(length(unique(Wv))<2) return(NULL)
  cf  <- causal_forest(Xv, Yv, Wv, num.trees=500)
  ar  <- average_treatment_effect(cf, target.sample="all")
  est <- if(is.list(ar)) ar$estimate else ar[1]
  se  <- if(is.list(ar)) ar$std.err  else ar[2]
  ci_l <- est - 1.96*se; ci_h <- est + 1.96*se
  if(is.na(ci_l) || is.na(ci_h)) return(NULL)
  if(ci_l>0 || ci_h<0) {
    data.frame(
      Variable     = v,
      Annotation   = get_ann(v),
      ATE          = if(is_bin) est else NA_real_,
      ATE_per_unit = if(!is_bin) est else NA_real_,
      SE           = se,
      CI_low       = ci_l,
      CI_high      = ci_h,
      stringsAsFactors=FALSE
    )
  } else {
    NULL
  }
}

# 二元 W→PD
causes_bin  <- pblapply(bin_W, run_W_to_PD, is_bin=TRUE) %>% bind_rows()
write.csv(causes_bin, "causes_binary_W_to_PD_significant.csv", row.names=FALSE)

# 连续 W→PD（分批跑以防卡死）
causes_cont <- split(cont_W, ceiling(seq_along(cont_W)/50)) %>%
  lapply(function(vs) pblapply(vs, run_W_to_PD, is_bin=FALSE)) %>%
  unlist(recursive=FALSE) %>% bind_rows()
write.csv(causes_cont,"causes_continuous_W_to_PD_significant.csv",row.names=FALSE)

# —— 8) 自动挑选“果”(Y)候选变量 ——
# 二元 Y = 所有 *_bin 排除当作 W 的
bin_Y  <- setdiff(all_bins, bin_W)
# 连续 Y = 与 W 相同逻辑，但剔除 *_bin + W + PD_flag
cont_Y <- setdiff(num_cols, c("SEQN","PD_flag", bin_W, cont_W, all_bins))
cont_Y <- cont_Y[sapply(cont_Y, function(v){
  x <- nh_data[[v]]
  sum(!is.na(x))>=n_min &&
    var(x, na.rm=TRUE)>0 &&
    length(unique(na.omit(x)))>=uniq_min
})]

message("“果”候选：二元 Y=",length(bin_Y),
        "，连续 Y=",length(cont_Y))

# —— 9) 批量跑 “PD_flag → Y”，只保留显著 ——
run_PD_to_Y <- function(v, is_bin){
  y_full <- nh_data[[v]]; idx <- which(!is.na(y_full))
  Yv     <- as.numeric(y_full[idx])
  if(length(unique(Yv))<2) return(NULL)
  cf   <- causal_forest(X_conf[idx,,drop=FALSE], Yv,
                        as.integer(nh_data$PD_flag[idx]),
                        num.trees=500)
  ar   <- average_treatment_effect(cf, target.sample="all")
  est  <- if(is.list(ar)) ar$estimate else ar[1]
  se   <- if(is.list(ar)) ar$std.err  else ar[2]
  ci_l <- est - 1.96*se; ci_h <- est + 1.96*se
  if(is.na(ci_l) || is.na(ci_h)) return(NULL)
  if(ci_l>0 || ci_h<0) {
    data.frame(
      Variable        = v,
      Annotation      = get_ann(v),
      ATE_PD_to_binY  = if(is_bin) est else NA_real_,
      ATE_PD_to_contY = if(!is_bin) est else NA_real_,
      SE              = se,
      CI_low          = ci_l,
      CI_high         = ci_h,
      stringsAsFactors=FALSE
    )
  } else {
    NULL
  }
}

# 二元 Y
effects_binY  <- pblapply(bin_Y, run_PD_to_Y, is_bin=TRUE)  %>% bind_rows()
write.csv(effects_binY,"effects_PD_to_binary_Y_significant.csv",row.names=FALSE)

# 连续 Y
effects_contY <- split(cont_Y, ceiling(seq_along(cont_Y)/50)) %>%
  lapply(function(vs) pblapply(vs, run_PD_to_Y, is_bin=FALSE)) %>%
  unlist(recursive=FALSE) %>% bind_rows()
write.csv(effects_contY,"effects_PD_to_continuous_Y_significant.csv",row.names=FALSE)

message("✔ 因果分析完成，四个显著结果表已生成。")
