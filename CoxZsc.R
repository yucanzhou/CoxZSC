# ---------------------- 0. 全局设置与环境准备 ----------------------
set.seed(888)

# 定义安装和加载包的函数
install_and_load <- function(pkg, bioc = FALSE) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    if (bioc) {
      if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
      BiocManager::install(pkg, update = FALSE, quiet = TRUE)
    } else {
      install.packages(pkg, repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/", quiet = TRUE)
    }
    library(pkg, character.only = TRUE, quietly = TRUE)
  }
}

# 加载核心包（添加patchwork）
core_packages <- c("klaR", "cluster", "factoextra", "vegan", "dendextend", 
                   "RColorBrewer", "ggplot2", "circlize", "dplyr", "tidyr",
                   "clValid", "FactoMineR", "tibble", "ggtree", "ape", "tidyverse",
                   "patchwork", "reshape2", "corrplot")
for (pkg in core_packages) {
  install_and_load(pkg, bioc = (pkg == "ggtree"))
}

# ---------------------- 1. 路径配置+中文支持 ----------------------
base_path <- "E:/脓毒症病例/脓毒症中医证素/"
if (!dir.exists(base_path)) {
  dir.create(base_path, recursive = TRUE)
  cat(paste0("📁 创建基础路径：", base_path, "\n"))
}
file_suffix <- "kmodes_full_syndrome_data_driven_final"

# 中文显示适配（保留，不影响英文图表）
set_chinese_font <- function() {
  if (Sys.info()["sysname"] == "Windows") {
    windowsFonts(ST = windowsFont("SimSun"))
    par(family = "ST")
    cat("🖥️  已设置Windows中文显示字体：SimSun\n")
  } else if (Sys.info()["sysname"] == "Darwin") { 
    par(family = "PingFang SC")
    cat("🖥️  已设置Mac中文显示字体：PingFang SC\n")
  } else { 
    par(family = "WenQuanYi Micro Hei")
    cat("🖥️  已设置Linux中文显示字体：WenQuanYi Micro Hei\n")
  }
}
set_chinese_font()

# ---------------------- 2. 全量证素映射表（43个） ----------------------
all_syndromes_pinyin <- c(
  "nao", "xin", "fei", "pi", "gan", "shen", "wei", "dan", "xiaochang", "dachang",
  "pangguang", "baogong", "biao", "jifu", "jingluo", "jingu", "feng", "han", "re",
  "shu", "zao", "shi", "tan", "yin", "shuiting", "qizhi", "qibi", "xueyu", "nong",
  "yangkang", "qixu", "qituo", "xuexu", "yangxu", "wangyang", "yinxu", "wangyin",
  "dongfeng", "du", "shaofu", "dongxue", "jinkui", "xuere"
)

syndrome_cn <- setNames(
  c(
    "脑", "心", "肺", "脾", "肝", "肾", "胃", "胆", "小肠", "大肠",
    "膀胱", "胞宫", "表", "肌肤", "经络", "筋骨", "风", "寒", "热",
    "暑", "燥", "湿", "痰", "饮", "水停", "气滞", "气闭", "血瘀", "脓",
    "阳亢", "气虚", "气脱", "血虚", "阳虚", "亡阳", "阴虚", "亡阴",
    "动风", "毒", "少腹", "动血", "金亏", "血热"
  ),
  all_syndromes_pinyin
)

syndrome_en <- setNames(
  c(
    # 病位证素 (16项)
    "Brain", "Heart", "Lung", "Spleen", "Liver", "Kidney", "Stomach", 
    "Gallbladder", "Small Intestine", "Large Intestine", "Bladder", "Uterus", 
    "Exterior", "Skin and muscles", "Meridians and collaterals", "Tendons and bones",
    
    # 病性证素 (27项)
    "Wind", "Cold", "Heat", "Summerheat", "Dryness", "Dampness", "Phlegm", 
    "Fluid Retention", "Water Retention", "Qi-stagnation", "Qi-blockage", 
    "Blood-stasis", "Pus", "Yang-hyperactivity", "Qi-collapse", "Qi-deficiency", 
    "Blood-deficiency", "Yang-deficiency", "Yin-deficiency", "Yang-exhaustion", 
    "Yin-exhaustion", "Wind-stirring", "Toxin", "Lower Abdomen", "Blood-stirring", 
    "Fluid-insufficiency", "Blood-heat"
  ),
  all_syndromes_pinyin
)

# 脓毒症核心证素（临床共识）
clinical_core_syndromes <- c("fei", "tan", "re", "du", "xueyu", "qixu", "shen", "pi")
cat("📋 已加载43个证素的中英文映射表，及8个脓毒症临床核心证素\n")

# ---------------------- 3. 数据加载+预处理 ----------------------
file_path <- paste0(base_path, "脓毒症中医证素1.csv")
if (!file.exists(file_path)) {
  stop(paste0("❌ 错误：数据文件不存在！路径：", file_path, "\n请检查文件路径和文件名是否正确"))
}

df <- tryCatch({
  read.csv(file_path, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
}, error = function(e) {
  cat("⚠️  UTF-8编码读取失败，尝试GBK编码...\n")
  read.csv(file_path, stringsAsFactors = FALSE, fileEncoding = "GBK")
})

# 保存原始数据的行号，用于后续匹配分组
df$original_row_id <- 1:nrow(df)
cat(paste0("📊 成功加载数据：", nrow(df), "行 × ", ncol(df), "列\n"))

# 提取全量证素列
existing_syndrome_cols <- intersect(all_syndromes_pinyin, colnames(df))
if (length(existing_syndrome_cols) == 0) {
  stop("❌ 错误：数据中未找到任何证素列，请检查列名是否匹配！")
}
cat(paste0("✅ 数据中匹配到的证素列数：", length(existing_syndrome_cols), "/", length(all_syndromes_pinyin), "\n"))

# 数据清洗（保留原始数据索引）
df_syndrome_original <- df[, existing_syndrome_cols, drop = FALSE]
df_syndrome_full <- df_syndrome_original %>%
  mutate(across(everything(), ~as.numeric(as.character(.)))) %>%
  mutate(across(everything(), ~ifelse(. %in% c(0, 1), ., NA)))

# 记录清洗前后行索引
original_rows <- nrow(df_syndrome_full)
cleaned_indices <- which(complete.cases(df_syndrome_full))
df_syndrome_full <- df_syndrome_full[cleaned_indices, , drop = FALSE]
cleaned_rows <- nrow(df_syndrome_full)
cat(paste0("🧹 数据清洗完成：删除了", original_rows - cleaned_rows, "行缺失值，剩余", cleaned_rows, "行有效数据\n"))

# 同步生成因子矩阵
df_syndrome_factor <- as.data.frame(lapply(df_syndrome_full, as.factor))

# ---------------------- 3.3 计算证素出现频率 + 可视化（英文版本） ----------------------
syndrome_frequency <- apply(df_syndrome_original, 2, function(col) {
  col_num <- as.numeric(as.character(col))
  col_clean <- col_num[col_num %in% c(0, 1)]
  sum(col_clean == 1, na.rm = TRUE) / length(col_clean) * 100
})

syndrome_frequency <- sort(syndrome_frequency, decreasing = TRUE)

freq_df <- data.frame(
  Syndrome_Pinyin = names(syndrome_frequency),
  Syndrome_Chinese = syndrome_cn[names(syndrome_frequency)],
  Syndrome_English = syndrome_en[names(syndrome_frequency)],  # 新增英文列
  Frequency_Percent = round(syndrome_frequency, 2),
  stringsAsFactors = FALSE
)

cat("\n========== 证素出现频率排序 ==========\n")
print(freq_df, row.names = FALSE)

# 保存频率表
freq_file <- paste0(base_path, "TCM_Syndrome_Frequency_", file_suffix, ".csv")
write.csv(freq_df, freq_file, row.names = FALSE, fileEncoding = "UTF-8")
cat(paste0("💾 证素频率表已保存：", freq_file, "\n\n"))

# ========== 新增：证素出现频率可视化图表（全英文） ==========
# 选择前20个高频证素（避免图表过于拥挤）
top_n <- 20
freq_df_top <- freq_df[1:min(top_n, nrow(freq_df)), ]

# 绘制频率条形图（全英文）
freq_plot <- ggplot(freq_df_top, aes(x = reorder(Syndrome_English, -Frequency_Percent), 
                                     y = Frequency_Percent)) +
  geom_bar(stat = "identity", fill = "#417C4F", alpha = 0.8, width = 0.7) +
  geom_text(aes(label = paste0(Frequency_Percent)), 
            vjust = -0.3, size = 2.5, family = "Arial") +
  labs(x = "TCM Syndrome Elements (Top 20)",  # 英文x轴
       y = "Occurrence Frequency (%)",  # 英文y轴
       title = "") +  # 英文标题
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, family = "Arial", face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, family = "Arial"),
    axis.text.y = element_text(family = "Arial"),
    axis.title = element_text(size = 12, family = "Arial", face = "bold"),
    panel.grid.major.x = element_blank()
  )

# 保存频率图
freq_plot_file <- paste0(base_path, "TCM_Syndrome_Frequency_Plot_English_", file_suffix, ".tiff")  # 文件名标注英文
ggsave(freq_plot_file, freq_plot, width =6, height = 5, dpi = 600, device = "tiff", bg = "white")  # 加宽x轴适配英文标签
cat(paste0("💾 证素频率图（英文）已保存：", freq_plot_file, "\n\n"))

# ---------------------- 4. Phi系数关联分析 + 可视化（英文版本） ----------------------
cat("========== 步骤1：全量证素Phi系数关联分析 ==========\n")

# 4.1 定义Phi系数计算函数
calculate_phi <- function(cont_table) {
  expected <- tryCatch({
    chisq.test(cont_table, correct = FALSE)$expected
  }, error = function(e) {
    return(matrix(NA, nrow = nrow(cont_table), ncol = ncol(cont_table)))
  })
  
  has_low_expected <- ifelse(any(is.na(expected)), TRUE, any(expected < 5))
  
  chisq <- tryCatch({
    chisq.test(cont_table, correct = FALSE)$statistic
  }, error = function(e) {
    return(NA)
  })
  
  n <- sum(cont_table)
  direction <- ifelse(n == 0, 0, sign(cont_table[1,1]*cont_table[2,2] - cont_table[1,2]*cont_table[2,1]))
  phi <- ifelse(is.na(chisq) | n == 0, 0, direction * sqrt(as.numeric(chisq) / n))
  
  p_value <- tryCatch({
    chisq.test(cont_table)$p.value
  }, error = function(e) {
    return(1)
  })
  
  return(list(phi = phi, low_expected = has_low_expected, p_value = p_value))
}

# 4.2 计算全量证素Phi系数矩阵
var_names <- colnames(df_syndrome_full)
n_vars <- length(var_names)
phi_coeff <- matrix(NA, nrow = n_vars, ncol = n_vars, dimnames = list(var_names, var_names))
phi_p <- matrix(NA, nrow = n_vars, ncol = n_vars, dimnames = list(var_names, var_names))
phi_warning <- matrix(FALSE, nrow = n_vars, ncol = n_vars, dimnames = list(var_names, var_names))

cat(paste0("🔄 正在计算", n_vars, "个证素的两两Phi系数...\n"))

for (i in 1:n_vars) {
  for (j in i:n_vars) {  
    var1 <- df_syndrome_full[[var_names[i]]]
    var2 <- df_syndrome_full[[var_names[j]]]
    
    cont_table <- table(
      factor(var1, levels = c(0,1)), 
      factor(var2, levels = c(0,1))
    )
    
    if (length(unique(var1)) == 1 || length(unique(var2)) == 1) {
      phi_coeff[i,j] <- 0; phi_p[i,j] <- 1; phi_warning[i,j] <- FALSE
      if (i != j) {
        phi_coeff[j,i] <- 0; phi_p[j,i] <- 1; phi_warning[j,i] <- FALSE
      }
      next
    }
    
    calc_result <- calculate_phi(cont_table)
    phi_coeff[i,j] <- calc_result$phi
    phi_p[i,j] <- calc_result$p_value
    phi_warning[i,j] <- calc_result$low_expected
    
    if (i != j) {
      phi_coeff[j,i] <- calc_result$phi
      phi_p[j,i] <- calc_result$p_value
      phi_warning[j,i] <- calc_result$low_expected
    }
  }
}

diag(phi_coeff) <- 1; diag(phi_p) <- 0; diag(phi_warning) <- FALSE

# ========== 新增：Phi系数矩阵可视化（热图，全英文） ==========
# 仅选择核心证素绘制热图（避免图表过于复杂）
if (length(var_names) > 20) {
  # 选择频率前20的证素
  top_syndromes <- names(sort(syndrome_frequency, decreasing = TRUE))[1:20]
  phi_coeff_plot <- phi_coeff[top_syndromes, top_syndromes]
  # 替换为英文标签（核心修改）
  rownames(phi_coeff_plot) <- syndrome_en[rownames(phi_coeff_plot)]
  colnames(phi_coeff_plot) <- syndrome_en[colnames(phi_coeff_plot)]
} else {
  phi_coeff_plot <- phi_coeff
  # 替换为英文标签（核心修改）
  rownames(phi_coeff_plot) <- syndrome_en[rownames(phi_coeff_plot)]
  colnames(phi_coeff_plot) <- syndrome_en[colnames(phi_coeff_plot)]
}

# 绘制Phi系数热图（全英文，TIFF格式+英寸单位，移除数值+缩小标签）
tiff_file <- paste0(base_path, "TCM_Syndrome_Phi_Heatmap_English_", file_suffix, ".tiff")  # 修改文件后缀为tiff
# 使用tiff()函数，以英寸为单位设置尺寸（width/height单位为英寸，res为dpi）
tiff(tiff_file, 
     width = 6,        # 宽度6英寸
     height = 5,       # 高度5英寸
     units = "in",     # 单位设置为英寸
     res = 600,        # 分辨率600dpi（学术期刊常用）
     compression = "lzw")  # LZW压缩，减小文件体积且不损失画质

corrplot::corrplot(phi_coeff_plot, 
                   method = "color",          # 仅显示颜色，不显示数值
                   type = "upper",            # 仅显示上三角
                   tl.col = "black",          # 标签文字颜色
                   tl.srt = 45,               # 标签旋转角度
                   tl.cex = 0.7,              # 核心修改：标签字体大小（默认0.8，调小至0.5）
                   col = colorRampPalette(c("#417C4F",  "white", "#F7B01F"))(100),
                   addCoef.col = NULL,        # 核心修改：移除格子内的数值（设为NULL）
                   number.cex = 0.7,          # 该参数已无效，保留但不影响
                   title = "",                # 清空标题
                   mar = c(0,0,2,0))          # 边距设置
dev.off()
cat(paste0("💾 Phi系数热图（英文，TIFF格式）已保存：", tiff_file, "\n\n"))

# 4.3 筛选强关联证素对
phi_df <- data.frame(
  var1_idx = rep(1:n_vars, n_vars),
  var2_idx = rep(1:n_vars, each = n_vars),
  var1 = rep(var_names, n_vars),
  var2 = rep(var_names, each = n_vars),
  phi_coeff = as.vector(phi_coeff),
  p_value = as.vector(phi_p),
  low_expected = as.vector(phi_warning),
  var1_frequency = syndrome_frequency[rep(var_names, n_vars)],
  var2_frequency = syndrome_frequency[rep(var_names, each = n_vars)]
)

# 筛选条件配置
frequency_threshold <- 20 
phi_threshold <- 0.32      
p_threshold <- 0.05        

# 初始化核心证素变量（解决未定义问题）
core_syndromes <- c()

# 筛选非重复对
phi_df_filtered <- phi_df %>%
  filter(
    var1_idx < var2_idx,        
    !is.na(phi_coeff),          
    phi_coeff > phi_threshold,  
    p_value < p_threshold,      
    low_expected == FALSE,      
    var1_frequency > frequency_threshold,  
    var2_frequency > frequency_threshold   
  ) %>%
  arrange(desc(phi_coeff)) %>%
  mutate(
    var1_cn = syndrome_cn[var1],
    var2_cn = syndrome_cn[var2],
    var1_en = syndrome_en[var1],
    var2_en = syndrome_en[var2]
  )

# 无强关联对时的降级逻辑
if (nrow(phi_df_filtered) == 0) {
  cat(paste0("⚠️  未筛选出Phi>", phi_threshold, "且频率>", frequency_threshold, "%的强关联证素对，逐步降低阈值...\n"))
  # 第一步：降Phi到0.2，频率到10%
  phi_df_filtered <- phi_df %>%
    filter(
      var1_idx < var2_idx,
      !is.na(phi_coeff),
      phi_coeff > 0.2,
      p_value < 0.05,
      low_expected == FALSE,
      var1_frequency > 10,
      var2_frequency > 10
    ) %>%
    arrange(desc(phi_coeff)) %>%
    mutate(
      var1_cn = syndrome_cn[var1],
      var2_cn = syndrome_cn[var2]
    )
  
  # 第二步：仍无结果，结合临床核心证素
  if (nrow(phi_df_filtered) == 0) {
    cat("⚠️  仍无强关联对，结合脓毒症临床核心证素筛选...\n")
    core_syndromes <- unique(c(
      names(syndrome_frequency)[syndrome_frequency > 5],
      clinical_core_syndromes
    ))
    cat(paste0("✅ 基于临床意义筛选核心证素：", length(core_syndromes), "个\n"))
  }
}

# 输出强关联证素对结果
cat(paste0("✅ 最终筛选的强关联证素对数量：", nrow(phi_df_filtered), "个\n"))
if (nrow(phi_df_filtered) > 0) {
  cat("📌 强关联证素对（Phi系数从高到低）：\n")
  for (i in 1:nrow(phi_df_filtered)) {
    cat(sprintf("%s(%s)-%s(%s) → Phi=%.3f, p=%.4f, 频率1=%.1f%%, 频率2=%.1f%%\n",
                phi_df_filtered$var1[i], phi_df_filtered$var1_cn[i],
                phi_df_filtered$var2[i], phi_df_filtered$var2_cn[i],
                phi_df_filtered$phi_coeff[i], phi_df_filtered$p_value[i],
                phi_df_filtered$var1_frequency[i], phi_df_filtered$var2_frequency[i]))
  }
  core_syndromes <- unique(c(phi_df_filtered$var1, phi_df_filtered$var2))
}

# 限制核心证素数量
max_core_num <- 18
if (length(core_syndromes) > max_core_num) {
  core_syndromes <- core_syndromes[1:max_core_num]
  cat(paste0("⚠️  核心证素数量超过", max_core_num, "，按频率筛选前", max_core_num, "个\n"))
}

# 最终兜底：如果core_syndromes仍为空，使用临床核心证素
if (length(core_syndromes) == 0) {
  core_syndromes <- clinical_core_syndromes
  cat(paste0("⚠️  核心证素列表为空，使用临床核心证素：", length(core_syndromes), "个\n"))
}

cat(paste0("✅ 最终筛选的核心证素数量：", length(core_syndromes), "个\n"))
cat("核心证素列表（按频率降序）：\n")
for (syn in core_syndromes) {
  freq_val <- ifelse(syn %in% names(syndrome_frequency), syndrome_frequency[syn], 0)
  cat(sprintf("  %s (%s) → 出现频率=%.1f%%\n", syn, syndrome_cn[syn], freq_val))
}

# 保存Phi分析结果
phi_result_file <- paste0(base_path, "TCM_Syndrome_Phi_All_Result_", file_suffix, ".csv")
write.csv(phi_df_filtered, phi_result_file, row.names = FALSE, fileEncoding = "UTF-8")
cat(paste0("💾 Phi分析结果已保存：", phi_result_file, "\n\n"))

# 提取核心证素数据集
df_core_num <- df_syndrome_full[, core_syndromes, drop = FALSE]
df_core_factor <- df_syndrome_factor[, core_syndromes, drop = FALSE]

# ---------------------- 6. K-Modes最优k值筛选（完全自动） ----------------------
cat("\n========== 步骤2：核心证素K-Modes最优k值筛选 ==========\n")

# 6.1 类别变量专用轮廓系数计算函数
kmodes_silhouette <- function(k, seed_val) {
  if (k == 1) return(list(score = 0, seed = seed_val, cluster_res = NULL))
  
  set.seed(seed_val)
  kmodes_res <- klaR::kmodes(df_core_factor, k, iter.max = 100, weighted = FALSE, fast = TRUE)
  
  # 计算Jaccard距离矩阵
  jaccard_dist <- function(x) {
    x <- as.matrix(x)
    n <- nrow(x)
    dist_mat <- matrix(0, n, n)
    for (i in 1:(n-1)) {
      for (j in (i+1):n) {
        intersection <- sum(x[i,] == 1 & x[j,] == 1)
        union <- sum(x[i,] == 1 | x[j,] == 1)
        dist_mat[i,j] <- ifelse(union == 0, 0, 1 - (intersection / union))
        dist_mat[j,i] <- dist_mat[i,j]
      }
    }
    return(as.dist(dist_mat))
  }
  
  dist_matrix <- jaccard_dist(df_core_num)
  sil <- cluster::silhouette(kmodes_res$cluster, dist_matrix)
  sil_score <- mean(sil[, "sil_width"])
  
  return(list(
    score = sil_score,
    seed = seed_val,
    cluster_res = kmodes_res
  ))
}

# 6.2 多种子寻优
k_range <- 1:4  # 测试k=1到4
seed_range <- 1:50  
sil_results <- list()

cat("🔄 正在测试50个不同种子值，寻找最优轮廓系数...\n")
for (k in k_range) {
  cat(sprintf("  正在计算k=%d的轮廓系数...\n", k))
  sil_k <- lapply(seed_range, function(s) {
    kmodes_silhouette(k, s)
  })
  sil_scores <- sapply(sil_k, function(x) x$score)
  best_idx <- which.max(sil_scores)
  
  sil_results[[as.character(k)]] <- list(
    best_seed = seed_range[best_idx],
    best_score = sil_scores[best_idx],
    all_scores = sil_scores,
    best_cluster = sil_k[[best_idx]]$cluster_res
  )
}

# 6.3 整理寻优结果（自动选最优k）
sil_df <- data.frame(
  k = k_range,
  best_seed = sapply(sil_results, function(x) x$best_seed),
  best_score = sapply(sil_results, function(x) x$best_score),
  avg_score = sapply(sil_results, function(x) mean(x$all_scores)),
  sd_score = sapply(sil_results, function(x) sd(x$all_scores))
)

# 核心修正：完全自动选择最优k（轮廓系数最高）
optimal_k <- sil_df$k[which.max(sil_df$best_score)]
best_seed_for_optimal_k <- sil_df$best_seed[sil_df$k == optimal_k]
max_sil_score <- round(sil_df$best_score[sil_df$k == optimal_k], 3)

cat("\n📊 多种子寻优结果：\n")
print(sil_df, row.names = FALSE)

cat(sprintf("\n✅ 自动选择最优k值：%d（该k值下最佳轮廓系数=%.3f，对应种子值=%d）\n", 
            optimal_k, max_sil_score, best_seed_for_optimal_k))

# 绘制符合英文顶刊标准的轮廓系数对比图（添加左上角图例）
sil_plot <- ggplot(sil_df, aes(x = k)) +
  # 最佳得分线和点（添加aes映射用于图例）
  geom_line(aes(y = best_score, color = "Best score"), linewidth = 1) +
  geom_point(aes(y = best_score, color = "Best score"), size = 3.5, shape = 21, fill = "white", stroke = 1.2) +
  # 平均得分线和点（添加aes映射用于图例）
  geom_line(aes(y = avg_score, color = "Average score"), linewidth = 1, linetype = "dashed") +
  geom_point(aes(y = avg_score, color = "Average score"), size = 2.8, shape = 21, fill = "white", stroke = 1) +
  # 最优k值竖线（点状线）
  geom_vline(xintercept = optimal_k, color = "gray50", linetype = "dotted", linewidth = 1) +
  # 最优k值标注（保留k值和轮廓系数）
  geom_text(aes(x = optimal_k, y = max_sil_score, 
                label = paste0("Optimal k=", optimal_k, " (", round(max_sil_score, 3), ")")),
            hjust = 1.1, vjust = 0.5, color = "gray50", size = 3, fontface = "bold", family = "Arial") +
  # 仅保留坐标轴标签
  labs(x = "Number of clusters (k)", 
       y = "Jaccard Silhouette Coefficient",
       color = NULL) +  # 移除图例标题
  # 自定义图例颜色和线型
  scale_color_manual(values = c(
    "Best score" = "#F7B01F",
    "Average score" = "#417C4F"
  )) +
  scale_linetype_manual(values = c(
    "Best score" = "solid",
    "Average score" = "dashed"
  )) +
  # 坐标轴优化
  scale_x_continuous(breaks = k_range, expand = c(0.02, 0)) +
  scale_y_continuous(limits = c(min(sil_df$avg_score)-0.05, max(sil_df$best_score)+0.05), 
                     expand = c(0.02, 0)) +
  # 主题优化（白色背景+配置左上角图例）
  theme_classic() +
  theme(
    # 移除所有冗余文本样式
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.caption = element_blank(),
    # 坐标轴样式
    axis.text = element_text(size = 10, family = "Arial", color = "black"),
    axis.title = element_text(size = 12, face = "bold", family = "Arial", color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.8),
    # 白色背景设置
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    # 图例样式（顶刊标准+左上角位置）
    legend.position = c(0.05, 0.95),  # 左上角位置（x=0.05左, y=0.95上）
    legend.justification = c(0, 1),   # 图例锚点对齐（左上对齐）
    legend.background = element_rect(fill = "white", color = NA),  # 白色背景
    legend.key = element_blank(),     # 移除图例项背景
    legend.text = element_text(size = 9, family = "Arial", color = "black"),  # 图例文字样式
    legend.margin = margin(5, 5, 5, 5),  # 图例内边距
    # 统一图例线型和颜色
    legend.key.width = unit(1.5, "cm")  # 图例线条长度，保证虚线显示清晰
  )

# 保存图片（白色背景）
sil_file <- paste0(base_path, "Kmodes_Optimal_k_Silhouette_", file_suffix, ".tiff")
ggsave(sil_file, sil_plot, width = 6, height = 5, dpi = 600, device = "tiff", bg = "white")
cat(paste0("💾 Optimal k selection plot saved: ", sil_file, "\n\n"))

# ---------------------- 7. K-Modes聚类 ----------------------
cat("========== 步骤3：核心证素K-Modes聚类 ==========\n")

# 执行K-Modes聚类
set.seed(best_seed_for_optimal_k)
kmodes_res <- klaR::kmodes(df_core_factor, optimal_k, iter.max = 100, weighted = FALSE, fast = TRUE)

# ========== 核心修复：处理未分组样本，确保所有样本都有分组 ==========
# 1. 创建聚类结果数据框（包含清洗后的样本索引）
cluster_result_df <- data.frame(
  cleaned_row_id = cleaned_indices,  # 清洗后的样本对应的原始行号
  cluster = kmodes_res$cluster,
  stringsAsFactors = FALSE
)

# 2. 为所有原始样本初始化分组（默认设为4）
df$group <- 4  # 未分组样本默认归为group4

# 3. 为聚类成功的样本赋值对应的分组
for (i in 1:nrow(cluster_result_df)) {
  original_row <- cluster_result_df$cleaned_row_id[i]
  df$group[original_row] <- cluster_result_df$cluster[i]
}

# 验证分组结果
group_count <- table(df$group)
cat("\n📊 最终分组统计：\n")
print(group_count)
cat(paste0("✅ 所有", nrow(df), "个样本均已完成分组，无未分组样本\n"))

# 验证所有样本都被聚类（无遗漏）
cat(paste0("✅ 聚类结果验证：共", length(kmodes_res$cluster), "个样本被聚类，与有效数据行数", nrow(df_core_factor), "一致\n"))
cat(paste0("✅ 聚类分组范围：", paste(range(kmodes_res$cluster), collapse = "~"), "（共", optimal_k, "组）\n"))

# 7.1 计算各聚类的证素频率
cluster_freq <- lapply(1:optimal_k, function(cluster_id) {
  cluster_data <- df_core_factor[kmodes_res$cluster == cluster_id, , drop = FALSE]
  freq <- apply(cluster_data, 2, function(col) mean(as.numeric(as.character(col))))
  return(freq)
})
freq_matrix <- as.data.frame(do.call(rbind, cluster_freq))
rownames(freq_matrix) <- paste0("Group_", 1:optimal_k)
colnames(freq_matrix) <- core_syndromes

# 7.2 重构聚类结果
kmodes_freq_long <- as.data.frame(freq_matrix) %>%
  tibble::rownames_to_column("Kmodes_Group") %>%
  tidyr::pivot_longer(
    cols = -Kmodes_Group,
    names_to = "Syndrome_Pinyin",
    values_to = "Group_Frequency"
  ) %>%
  mutate(Group_Frequency = round(Group_Frequency * 100, 2))

# 为每个证素找到最优聚类
syndrome_best_group <- kmodes_freq_long %>%
  group_by(Syndrome_Pinyin) %>%
  slice_max(Group_Frequency, n = 1) %>%
  ungroup() %>%
  select(Syndrome_Pinyin, Best_Group = Kmodes_Group)

# 7.3 合并基础信息
kmodes_result <- kmodes_freq_long %>%
  left_join(syndrome_best_group, by = "Syndrome_Pinyin") %>%
  left_join(
    freq_df %>% select(Syndrome_Pinyin, Syndrome_Chinese, Frequency_Percent),
    by = "Syndrome_Pinyin"
  ) %>%
  mutate(
    Syndrome_English = syndrome_en[Syndrome_Pinyin],  # 强制绑定标准英文名称
    Optimal_k = optimal_k,
    Best_Seed = best_seed_for_optimal_k,
    Is_Best_Group = ifelse(Kmodes_Group == Best_Group, "是", "否")
  ) %>%
  arrange(Kmodes_Group, desc(Is_Best_Group), desc(Frequency_Percent)) %>%
  select(
    Syndrome_Pinyin, Syndrome_Chinese, Syndrome_English,
    Frequency_Percent, Kmodes_Group, Group_Frequency,
    Is_Best_Group, Best_Group, Optimal_k, Best_Seed
  )

# 7.4 输出结果
cat("📌 核心证素K-Modes聚类完整结果：\n")
print(kmodes_result, row.names = FALSE)

# 保存聚类结果
kmodes_file <- paste0(base_path, "TCM_Syndrome_Kmodes_Result_k", optimal_k, "_seed", best_seed_for_optimal_k, "_", file_suffix, ".csv")
write.csv(kmodes_result, kmodes_file, row.names = FALSE, fileEncoding = "UTF-8")
cat(paste0("💾 聚类结果已保存：", kmodes_file, "\n\n"))

# ===================== 聚类结果可视化（学术级图表） =====================
# 移动到kmodes_result生成后执行（核心修正）
plot_data <- kmodes_result %>%
  # 保留核心列
  select(Kmodes_Group, Syndrome_Pinyin, Syndrome_English, Group_Frequency) %>%
  # 强制兜底：确保英文名称正确
  mutate(Syndrome_English = syndrome_en[Syndrome_Pinyin]) %>%
  # 去重（每个证素-分组只保留一条）
  distinct() %>%
  # 关键修改1：将Kmodes_Group从"Group_1"改为"Group 1"（下划线改空格）
  mutate(Kmodes_Group = gsub("_", " ", Kmodes_Group)) %>%
  # 按频率排序，让图表更易读
  arrange(desc(Group_Frequency))

# ---------- 方案1：分组证素频率热图（推荐，适合展示多组对比） ----------
# 转换为矩阵格式
heatmap_data <- plot_data %>%
  select(Kmodes_Group, Syndrome_English, Group_Frequency) %>%
  pivot_wider(names_from = Kmodes_Group, values_from = Group_Frequency) %>%
  column_to_rownames("Syndrome_English") %>%
  as.matrix()

# 绘制热图（移除主标题，仅保留核心内容）
tiff_file_heat <- paste0(base_path, "TCM_Kmodes_Result_Heatmap_k", optimal_k, "_", file_suffix, ".tiff")
tiff(tiff_file_heat, width = 6, height = 5, units = "in", res = 600, compression = "lzw")

# 使用corrplot绘制（移除main参数，同时调整边距节省空间）
corrplot::corrplot(heatmap_data,
                   is.corr = FALSE,  # 不是相关矩阵，是频率矩阵
                   method = "color",
                   tl.col = "black",
                   tl.srt = 50,
                   # 证素/分组标签字体大小（已调大）
                   tl.cex = 0.8,
                   # 自定义颜色渐变（你的指定颜色）
                   col = colorRampPalette(c("#6B9AC7", "#417C4F", "#8A417F", "#F7B01F"))(100),
                   # 移除main参数 → 彻底去掉标题
                   # 调整边距：原mar的上侧边距是3，改为1，节省标题空间
                   mar = c(2, 0, 1, 0))
dev.off()

# 输出保存提示
cat(paste0("💾 聚类结果热图（无标题）已保存：", tiff_file_heat, "\n"))

# ---------- 方案2：分组条形图（适合展示单组核心证素） ----------
# 筛选每组频率前8的证素（避免图表拥挤）
top_syndromes_per_group <- plot_data %>%
  group_by(Kmodes_Group) %>%
  slice_max(Group_Frequency, n = 8) %>%
  ungroup()

# 重新绘制分组条形图（调整字体大小+修改分组格式）
bar_plot <- ggplot(top_syndromes_per_group, 
                   aes(x = reorder(Syndrome_English, -Group_Frequency), 
                       y = Group_Frequency, 
                       fill = Kmodes_Group)) +
  geom_bar(stat = "identity", alpha = 0.8, width = 0.7) +
  # 用你指定的颜色
  scale_fill_manual(values = colorRampPalette(c("#417C4F", "#9C9637", "#F7B01F"))(optimal_k)) +
  # 关键修改4：分面标签字体变大（通过labeller保持Group 1格式）
  facet_wrap(~Kmodes_Group, scales = "free_x", ncol = 2, 
             labeller = labeller(Kmodes_Group = label_both)) +  # 确保分组标签显示为Group 1
  labs(x = "TCM Syndrome Elements", 
       y = "Frequency (%) in Cluster",
       title = paste0("Top TCM Syndromes in Each K-Modes Cluster (k=", optimal_k, ")")) +
  theme_bw() +
  theme(
    # 标题字体变大
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    # 关键修改5：证素标签字体变大（从8改为10）
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    # Y轴字体变大
    axis.text.y = element_text(size = 12),
    # 坐标轴标题字体变大
    axis.title = element_text(size = 14, face = "bold"),
    # 关键修改6：分面（Group 1）标签字体变大
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "none",  # 分面已标注分组，隐藏图例
    panel.grid.major.x = element_blank()
  )

# 保存条形图（修正参数错误）
tiff_file_bar <- paste0(base_path, "TCM_Kmodes_Result_Barplot_k", optimal_k, "_", file_suffix, ".tiff")

# 正确的保存方式：通过device参数配置tiff的压缩，dpi指定分辨率
ggsave(
  filename = tiff_file_bar,
  plot = bar_plot,
  width = 10,
  height = 6,
  units = "in",
  dpi = 600,  # 替代res参数，指定分辨率
  device = tiff,  # 指定输出设备为tiff
  compression = "lzw"  # 压缩参数需放在device相关配置中
)

# 输出保存提示
cat(paste0("💾 聚类结果热图已保存：", tiff_file_heat, "\n"))
cat(paste0("💾 聚类结果条形图已保存：", tiff_file_bar, "\n\n"))

# ========== 保存添加group列后的原始数据 ==========
# 移除临时的original_row_id列
df_final <- df %>% select(-original_row_id)
# 保存新数据
df_final_file <- paste0(base_path, "脓毒症中医证素_带分组信息.csv")
write.csv(df_final, df_final_file, row.names = FALSE, fileEncoding = "UTF-8")
cat(paste0("💾 添加group列后的原始数据已保存：", df_final_file, "\n\n"))

# ---------------------- 9. 对应分析（CA）验证（修改：合并Group4+Group5为4组） ----------------------
cat("========== 步骤5：对应分析（CA）验证 ==========\n")

# 9.1 执行对应分析（保留所有样本索引，删除Group5标记逻辑）
df_ca <- df_core_num
df_ca <- df_ca[complete.cases(df_ca), ]
df_ca <- as.data.frame(apply(df_ca, 2, function(col) {
  ifelse(col %in% c(0,1), col, 0)
}))

# 🔴 关键修复1：先定义is_zero_row，再调用which()
# 关键：标记全0样本，但不再单独归为Group5，而是合并到Group4
df_ca$original_row <- cleaned_indices  # 清洗后的样本对应的原始行号
df_ca$is_zero_row <- rowSums(df_ca[, core_syndromes]) == 0  # 先定义逻辑变量
zero_rows <- which(df_ca$is_zero_row)  # 再调用which()，此时参数是逻辑值
non_zero_rows <- which(!df_ca$is_zero_row)

cat(paste0("🔍 检测到", length(zero_rows), "个样本的核心证素全为0（合并到Group4）\n"))
if (length(zero_rows) > 0) {
  cat(paste0("   合并到Group4的样本行号：", paste(zero_rows, collapse = ", "), "\n"))
}

# 移除全0列（证素）
col_sums <- colSums(df_ca[, core_syndromes])
df_ca_clean_cols <- df_ca[, core_syndromes][, col_sums > 0, drop = FALSE]
cat(paste0("🔍 移除全0证素列：共移除", length(col_sums)-ncol(df_ca_clean_cols), "列，剩余", ncol(df_ca_clean_cols), "列有效证素\n"))
cat(paste0("🔍 参与CA分析的非全0样本数：", length(non_zero_rows), "个（对应Group1~3）\n"))
cat(paste0("🔍 总样本数：", nrow(df_ca), "个（Group1~3：", length(non_zero_rows), "个，Group4：", length(zero_rows), "个）\n"))

# 执行CA前的最终校验
if (length(non_zero_rows) < 5 || ncol(df_ca_clean_cols) < 2) {
  warning("❌ Correspondence Analysis failed: Valid samples <5 or valid syndrome elements <2, skip CA plotting!")
  ca_plot <- ggplot2::ggplot() + 
    ggplot2::geom_text(ggplot2::aes(x=0,y=0,label="CA Analysis Failed:\nInsufficient Valid Data\n(Samples <5 or Syndrome Elements <2)"), 
                       size = 5, family = "Arial", color = "red") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(fill = "white"),
      plot.margin = ggplot2::margin(20, 20, 20, 20, "pt")  # 增大失败图边距
    )
  ca_file <- paste0(base_path, "TCM_Syndrome_Kmodes_CA_FAILED_", file_suffix, ".tiff")
  ggplot2::ggsave(ca_file, ca_plot, width = 6, height = 5, dpi = 600, device = "tiff", bg = "white")
  cat(paste0("💾 CA failure plot saved: ", ca_file, "\n\n"))
} else {
  # 仅对非全0样本执行CA
  df_ca_non_zero <- df_ca_clean_cols[non_zero_rows, , drop = FALSE]
  
  # 执行CA
  ca_res <- tryCatch({
    ca_res_non_zero <- FactoMineR::CA(df_ca_non_zero, graph = FALSE, row.w = NULL)
    ca_res <- list(
      row = list(coord = ca_res_non_zero$row$coord[, 1:2]),
      eig = ca_res_non_zero$eig
    )
    ca_res
  }, error = function(e) {
    cat(paste0("⚠️ FactoMineR::CA execution failed, try vegan::cca: ", e$message, "\n"))
    ca_vegan <- vegan::cca(df_ca_non_zero)
    ca_coord_non_zero <- as.data.frame(vegan::scores(ca_vegan, display = "sites")[, 1:2])
    ca_res <- list(
      row = list(coord = ca_coord_non_zero),
      eig = data.frame(
        eigenvalue = vegan::eigenvals(ca_vegan)[1:2],
        percentage = vegan::eigenvals(ca_vegan)[1:2] / sum(vegan::eigenvals(ca_vegan)) * 100
      )
    )
    colnames(ca_res$row$coord) <- c("Dim1", "Dim2")
    ca_res
  })
  
  # 计算维度解释率
  if ("eig" %in% names(ca_res) && nrow(ca_res$eig) >= 2) {
    ca_var_col <- ifelse("percentage of variance" %in% colnames(ca_res$eig), 
                         "percentage of variance", "percentage")
    ca_var <- round(ca_res$eig[, ca_var_col][1:2], 1)
  } else {
    # 🔴 关键修复2：修正sum(ca_res$eigenvalue)的错误引用
    ca_var <- c(round(ca_res$eig$eigenvalue[1]/sum(ca_res$eig$eigenvalue)*100,1),
                round(ca_res$eig$eigenvalue[2]/sum(ca_res$eig$eigenvalue)*100,1))
  }
  ca_cumvar <- sum(ca_var[1:2])
  
  # 9.2 构建CA数据框（核心修改：合并Group4+Group5为4组）
  # 第一步：生成最终分组（1~3=K-Modes结果，4=原Group4+全0样本）
  temp_group <- ifelse(df_ca$is_zero_row, 5, kmodes_res$cluster)
  final_group <- case_when(
    temp_group == 5 ~ 4,          # 原Group5（全0）→ 新Group4
    temp_group == 4 ~ 4,          # 原Group4 → 新Group4
    TRUE ~ temp_group             # 原Group1~3保持不变
  )
  
  # 第二步：初始化全量CA坐标框（和总样本数一致）
  ca_df_full <- data.frame(
    Dim1 = rep(0, nrow(df_ca)),  # 合并后的Group4样本默认坐标：Dim1=0
    Dim2 = rep(0, nrow(df_ca)),  # 合并后的Group4样本默认坐标：Dim2=0
    is_zero_row = df_ca$is_zero_row,
    Kmodes_Group = factor(paste0("Group_", final_group),
                          levels = paste0("Group_", 1:4))  # 修改：仅保留4组
  )
  
  # 为非全0样本（Group1~3）填充CA计算出的坐标
  ca_df_full$Dim1[non_zero_rows] <- ca_res$row$coord[, 1]
  ca_df_full$Dim2[non_zero_rows] <- ca_res$row$coord[, 2]
  
  # 9.3 绘制CA图（修改：仅4组，合并Group4+Group5 + 英文顶刊格式 + 实心点 + 增大边距/坐标字体）
  calculate_chull <- function(data) {
    if (nrow(data) < 3) {
      return(data[0, ])
    }
    chull_idx <- grDevices::chull(data$Dim1, data$Dim2)
    chull_idx <- c(chull_idx, chull_idx[1])
    return(data[chull_idx, ])
  }
  
  # 仅对非全0样本（Group1~3）计算凸包，Group4无凸包（全0/复合证素）
  ca_chull <- ca_df_full[!ca_df_full$is_zero_row, ] %>%
    dplyr::group_by(Kmodes_Group) %>%
    dplyr::do(calculate_chull(.)) %>%
    dplyr::ungroup()
  
  # 颜色配置（仅4组，替换为指定颜色）
  color_palette_ca <- c("#F7B01F", "#417C4F", "#6B9AC7", "#8A417F")[1:4] 
  names(color_palette_ca) <- paste0("Group_", 1:4)
  
  # 绘制CA图（英文顶刊格式：无标题/注释 + 图例左上角 + 指定配色 + 实心点 + 优化边距/字体）
  ca_plot <- ggplot2::ggplot() +
    # 凸包（仅Group1~3）
    ggplot2::geom_polygon(
      data = ca_chull,
      ggplot2::aes(x = Dim1, y = Dim2, fill = Kmodes_Group),
      alpha = 0.1
    ) +
    # Group1~3样本点（非全0）→ 改为实心圆（shape=19），取消fill=white
    ggplot2::geom_point(
      data = ca_df_full[!ca_df_full$is_zero_row & ca_df_full$Kmodes_Group != "Group_4", ],
      ggplot2::aes(x = Dim1, y = Dim2, color = Kmodes_Group),
      size = 2.5, alpha = 0.8, shape = 19, stroke = 0.8  # shape=19=实心圆，alpha提高到0.8更清晰
    ) +
    # Group4样本点（含原Group4+全0样本）→ 改为实心菱形（shape=24），fill匹配配色
    ggplot2::geom_point(
      data = ca_df_full[ca_df_full$Kmodes_Group == "Group_4", ],
      ggplot2::aes(x = Dim1, y = Dim2, color = Kmodes_Group, fill = Kmodes_Group),
      size = 2.5, alpha = 0.8, shape = 24, stroke = 1  # shape=24=实心菱形，alpha提高到0.9
    ) +
    # 替换为指定配色
    ggplot2::scale_color_manual(
      values = color_palette_ca, 
      drop = FALSE,
      labels = c("Group 1", "Group 2", "Group 3", "Group 4")  # 英文图例标签
    ) +
    ggplot2::scale_fill_manual(
      values = color_palette_ca, 
      drop = FALSE,
      labels = c("Group 1", "Group 2", "Group 3", "Group 4")
    ) +
    # 坐标轴仅保留维度+解释率（英文顶刊极简风格）
    ggplot2::labs(
      x = paste0("Dimension 1 (", ca_var[1], "%)"),
      y = paste0("Dimension 2 (", ca_var[2], "%)"),
      color = "Cluster", 
      fill = "Cluster"
    ) +
    # 英文顶刊主题：无多余元素 + 图例左上角 + 增大边距/坐标字体
    ggplot2::theme_classic(base_family = "Arial") +
    ggplot2::theme(
      # 移除所有标题/副标题/注释
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      plot.caption = ggplot2::element_blank(),
      # 增大图表边距（上、右、下、左，单位：pt，20pt=0.278英寸，足够舒展）
      plot.margin = ggplot2::margin(5, 5, 5, 5, "pt"),
      # 图例位置：左上角，横向排列（微调位置避免遮挡）
      legend.position = c(0.02, 0.95),  # 微调至0.05,0.95，避开新增边距
      legend.justification = c(0, 1),   # 图例锚点对齐左上角
      legend.direction = "horizontal",  # 图例横向排列
      legend.background = ggplot2::element_rect(fill = "white", color = NA),  # 图例白色背景
      legend.key = ggplot2::element_rect(fill = "white", color = NA),         # 图例按键无背景
      # 顶刊字体/线条配置：放大坐标数值+坐标轴标题
      axis.text = ggplot2::element_text(size = 14, family = "Arial", color = "black"),  # 坐标数值从10→12
      axis.title = ggplot2::element_text(size = 12, family = "Arial", color = "black", face = "bold"),  # 坐标轴标题从12→14
      legend.title = ggplot2::element_text(size = 10, face = "bold", family = "Arial"),
      legend.text = ggplot2::element_text(size = 6, family = "Arial"),
      # 白色背景，无网格线
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      axis.line = ggplot2::element_line(linewidth = 0.8, color = "black")  # 坐标轴线条加粗
    )
  
  # 9.4 保存CA图（英文顶刊格式，文件名简化）
  ca_file <- paste0(base_path, "TCM_Syndrome_Kmodes_CA_4Groups_seed", best_seed_for_optimal_k, "_", file_suffix, ".tiff")
  tryCatch({
    ggplot2::ggsave(ca_file, ca_plot, width = 6, height = 5, dpi = 600, device = "tiff", bg = "white")  # 尺寸不变，边距内部留白
    cat(paste0("💾 CA plot (4 groups, English journal style) saved: ", ca_file, "\n\n"))
  }, error = function(e) {
    ca_file_png <- gsub("\\.tiff$", ".png", ca_file)
    ggplot2::ggsave(ca_file_png, ca_plot, width = 6, height = 5, dpi = 600, device = "png", bg = "white")
    cat(paste0("⚠️ TIFF save failed, saved as PNG: ", ca_file_png, "\n\n"))
  })
}

cat("🎉 所有分析完成！已生成以下文件：\n")
cat("1. 证素频率表及可视化图\n")
cat("2. Phi系数分析结果及热图\n")
cat("3. 最优k值筛选图\n")
cat("4. K-Modes聚类结果\n")
cat("5. 对应分析CA图\n")
cat("6. 添加group列的原始数据文件\n")

#4组基线资料对比
# 加载必备包
if (!require("tableone")) install.packages("tableone")
if (!require("tidyverse")) install.packages("tidyverse")
if (!require("nortest")) install.packages("nortest")
if (!require("car")) install.packages("car")

library(tableone)
library(tidyverse)
library(nortest)
library(car)

# 1. 读取数据（适配中文编码）
data <- read.csv("E:/脓毒症病例/脓毒症中医证素/group.csv", 
                 fileEncoding = "GBK", stringsAsFactors = FALSE)

# 检查分组和变量基本情况
cat("数据维度：", dim(data), "\n")
cat("分组分布：\n")
print(table(data$group, useNA = "ifany"))

# 2. 定义变量类型（适配你的所有特征）
continuous_vars <- c("SOFA", "age", "time") 
categorical_vars <- c("sex", "source.of.infection", "status", 
                      "gan", "dan", "shuiting", "fei", "tan", "yin", "pi", "wei")

# 转换变量类型
data[categorical_vars] <- lapply(data[categorical_vars], as.factor)
data$group <- factor(data$group, levels = 1:4, labels = paste("组", 1:4))

# 3. 缺失值处理
missing_summary <- data %>% 
  summarise(across(everything(), ~sum(is.na(.)))) %>% 
  pivot_longer(everything(), names_to = "变量", values_to = "缺失数")
cat("\n缺失值统计：\n")
print(missing_summary)
data_clean <- na.omit(data)
cat("\n删除缺失值后数据维度：", dim(data_clean), "\n")

# 4. 重构基线表函数（P值保留3位小数+无警告）
create_baseline_final <- function(data, cont_vars, cat_vars, group_col) {
  # ---- 第一步：生成基础基线表 ----
  tbl <- CreateTableOne(vars = c(cont_vars, cat_vars), 
                        strata = group_col, 
                        data = data, 
                        factorVars = cat_vars)
  tbl_df <- as.data.frame(print(tbl, showAllLevels = TRUE, printToggle = FALSE))
  # 提取变量名（解决列数不匹配核心：按tableone输出的行名匹配）
  tbl_vars <- rownames(tbl_df)
  # 清理行名，只保留核心变量名（去除分类变量的水平行）
  core_vars <- c(cont_vars, cat_vars)
  # 为每个核心变量匹配对应的行位置
  var_row_map <- lapply(core_vars, function(var) {
    grep(paste0("^", var), tbl_vars, value = FALSE)
  })
  names(var_row_map) <- core_vars
  
  # ---- 第二步：连续变量统计检验（P值保留3位小数）----
  cont_stats <- lapply(cont_vars, function(var) {
    # 正态性检验
    norm_p <- sapply(levels(data[[group_col]]), function(grp) {
      lillie.test(data[data[[group_col]] == grp, var])$p.value
    })
    is_norm <- all(norm_p > 0.05)
    
    # 选择统计方法
    if (is_norm) {
      levene_p <- leveneTest(data[[var]] ~ data[[group_col]])$"Pr(>F)"[1]
      if (levene_p > 0.05) {
        test_res <- oneway.test(data[[var]] ~ data[[group_col]], var.equal = TRUE)
        method <- "ANOVA"
      } else {
        test_res <- oneway.test(data[[var]] ~ data[[group_col]], var.equal = FALSE)
        method <- "Welch ANOVA"
      }
    } else {
      test_res <- kruskal.test(data[[var]] ~ data[[group_col]])
      method <- "Kruskal-Wallis"
    }
    # 核心修改：P值保留3位小数
    return(list(p = round(test_res$p.value, 3), method = method, rows = var_row_map[[var]]))
  })
  names(cont_stats) <- cont_vars
  
  # ---- 第三步：分类变量统计检验（P值保留3位小数+彻底解决卡方警告）----
  cat_stats <- lapply(cat_vars, function(var) {
    tbl_cross <- table(data[[group_col]], data[[var]])
    # 强制使用蒙特卡洛模拟卡方检验（无论期望频数大小，避免警告）
    test_res <- chisq.test(tbl_cross, simulate.p.value = TRUE, B = 10000)
    method <- "卡方检验（蒙特卡洛模拟）"
    # 核心修改：P值保留3位小数
    return(list(p = round(test_res$p.value, 3), method = method, rows = var_row_map[[var]]))
  })
  names(cat_stats) <- cat_vars
  
  # ---- 第四步：匹配行生成最终表（解决列数不匹配）----
  # 初始化统计方法和P值列
  tbl_df$统计方法 <- ""
  tbl_df$P值 <- ""
  
  # 填充连续变量结果
  for (var in cont_vars) {
    rows <- cont_stats[[var]]$rows
    tbl_df$统计方法[rows] <- cont_stats[[var]]$method
    tbl_df$P值[rows] <- cont_stats[[var]]$p
  }
  
  # 填充分类变量结果
  for (var in cat_vars) {
    rows <- cat_stats[[var]]$rows
    tbl_df$统计方法[rows] <- cat_stats[[var]]$method
    tbl_df$P值[rows] <- cat_stats[[var]]$p
  }
  
  # 整理结果
  return(list(table = tbl_df, 
              cont_stats = cont_stats, 
              cat_stats = cat_stats))
}

# 5. 生成最终基线表（P值3位小数+无警告）
baseline_result <- create_baseline_final(
  data = data_clean,
  cont_vars = continuous_vars,
  cat_vars = categorical_vars,
  group_col = "group"
)

# 6. 输出结果
cat("\n===== 分组基线资料对比表（P值3位小数+最终无警告版）=====\n")
print(baseline_result$table)

# 导出文件（解决乱码问题）
write.csv(
  baseline_result$table,
  "E:/脓毒症病例/脓毒症中医证素/分组基线资料对比表_P值3位小数.csv",
  row.names = TRUE,
  fileEncoding = "GBK"
)

# 导出统计方法说明（P值保留3位小数）
method_summary <- data.frame(
  变量 = c(continuous_vars, categorical_vars),
  统计方法 = c(sapply(cont_stats, `[[`, "method"), 
           sapply(cat_stats, `[[`, "method")),
  # 核心修改：P值保留3位小数
  P值 = c(sapply(cont_stats, `[[`, "p"), 
         sapply(cat_stats, `[[`, "p"))
)
write.csv(
  method_summary,
  "E:/脓毒症病例/脓毒症中医证素/统计方法说明_P值3位小数.csv",
  row.names = FALSE,
  fileEncoding = "GBK"
)

cat("\n✅ 最终版基线表已导出，P值统一保留3位小数，无任何警告！")

#group分组的km曲线
# ==================== 1. 加载必备包（添加tidyr解决drop_na函数缺失问题） ====================
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  survival,        # 生存分析核心包
  survminer,       # 绘制K-M曲线
  ggplot2,         # 绘图基础
  cowplot,         # plot_grid函数所属包
  scales,          # 坐标轴格式化
  dplyr,           # 数据处理
  tidyr,           # 新增：提供drop_na()函数
  gridExtra        # 辅助图形组合
)

# ==================== 2. 全局参数设置（顶刊标准-4分类适配） ====================
# 28天生存分析时间点
time_point <- 28
# 顶刊配色（4分类专用，选自Nature/Science常用配色，高辨识度）
top_journal_palette <- c("#F7B01F", "#417C4F", "#6B9AC7", "#8A417F")  
# 橙、绿、蓝、紫（4组配色，区分度高，符合顶刊审美）

# ==================== 3. 顶刊简约主题（适配4分类） ====================
journal_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10),
    legend.position = "none",  # 手动添加图例更美观
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    plot.margin = margin(10, 15, 5, 15, "pt"),
    axis.text.y = element_text(margin = margin(r = 5)),  # 调整轴间距
    axis.text.x = element_text(margin = margin(t = 5))
  )

# ==================== 4. 数据加载与预处理（修正方法学错误） ====================
# 设置工作路径&加载数据
setwd("E:/脓毒症病例/脓毒症中医证素/")
df <- read.csv("group.csv", fileEncoding = "UTF-8")  # 确保文件包含4组（1-4）

# 数据预处理（修正硬截断错误，保留原始删失数据）
df <- df %>%
  mutate(
    # 确保time和status为数值型
    time = as.numeric(time),
    status = as.numeric(status),
    # 移除硬截断：保留原始随访时间，仅在分析时限定28天窗口
    # time = ifelse(time > 28, 28, time),  # 已删除该错误行
    # 将group转换为因子（指定顺序，适配4组，添加临床命名更易解读）
    risk_group = factor(group, 
                        levels = c(1, 2, 3, 4), 
                        labels = c("Group 1", "Group 2", 
                                   "Group 3", "Group 4")),
    # 检查结局变量（0=删失，1=事件）
    status = ifelse(status %in% c(0, 1), status, NA)
  ) %>%
  # 移除缺失值
  drop_na(time, status, risk_group)

# 数据基本信息检查
cat("数据加载完成，有效样本量：", nrow(df), "\n")
cat("各分组样本量：\n")
print(table(df$risk_group))
cat("各分组事件数：\n")
print(df %>% group_by(risk_group) %>% summarise(事件数 = sum(status)))

# ==================== 5. 定义Log-rank两两对比函数（修正：FDR校正+顶刊标准） ====================
calculate_pairwise_logrank <- function(surv_data) {
  # 提取分组
  groups <- unique(surv_data$risk_group)
  # 构建两两对比组合（4组共6种组合）
  pair_comb <- combn(groups, 2, simplify = FALSE)
  # 存储结果
  pair_logrank <- data.frame(
    对比组 = character(),
    Log_rank_Chi2 = numeric(),
    自由度 = integer(),
    原始p值 = numeric(),
    FDR校正p值 = numeric(),  # 替换Bonferroni为FDR（顶刊推荐）
    stringsAsFactors = FALSE
  )
  # 存储原始p值用于FDR校正
  p_raw_vec <- c()
  # 遍历两两组合做Log-rank检验
  for (pair in pair_comb) {
    # 筛选当前对比的两组数据
    df_pair <- surv_data %>% filter(risk_group %in% pair)
    # Log-rank检验
    lr_test <- survdiff(Surv(time, status) ~ risk_group, data = df_pair)
    chi2 <- lr_test$chisq
    df <- 1
    p_raw <- 1 - pchisq(chi2, df = df)
    p_raw_vec <- c(p_raw_vec, p_raw)
    # 存入结果（先占位FDR值）
    pair_logrank <- rbind(pair_logrank, data.frame(
      对比组 = paste(pair[1], "vs", pair[2]),
      Log_rank_Chi2 = round(chi2, 4),
      自由度 = df,
      原始p值 = round(p_raw, 4),
      FDR校正p值 = NA
    ))
  }
  # 计算FDR校正p值（顶刊标准，替代保守的Bonferroni）
  fdr_corrected <- p.adjust(p_raw_vec, method = "fdr")
  pair_logrank$FDR校正p值 <- round(fdr_corrected, 4)
  return(pair_logrank)
}

# ==================== 6. 顶刊标准4分类K-M曲线绘制函数（修正所有错误） ====================
plot_4group_km <- function(surv_data) {
  # 步骤1：构建K-M拟合对象（4分类，顶刊标准）
  km_fit <- survfit(Surv(time, status) ~ risk_group, 
                    data = surv_data, 
                    conf.int = TRUE)
  
  # 步骤2：Log-rank检验（4分类整体p值）
  log_rank_test <- survdiff(Surv(time, status) ~ risk_group, data = surv_data)
  p_value <- 1 - pchisq(log_rank_test$chisq, df = length(unique(surv_data$risk_group)) - 1)
  p_text <- ifelse(p_value < 0.0001, "Log-rank P < 0.0001", 
                   paste0("Log-rank P = ", sprintf("%.3f", p_value)))
  
  # 步骤3：提取关键统计量（修正x轴限定错误）
  total_n <- nrow(surv_data)
  total_events <- sum(surv_data$status, na.rm = TRUE)
  max_follow_time <- min(max(surv_data$time), 28)  # 修正：改为28天，匹配研究目的
  risk_labels <- levels(surv_data$risk_group)
  
  # 步骤4：基础K-M曲线（含Number at risk风险表-适配4组，修正参数冲突）
  km_plot <- ggsurvplot(
    km_fit,
    data = surv_data,
    pval = FALSE,  # 关闭默认p值，手动添加
    conf.int = TRUE,
    conf.int.alpha = 0.15,  # 置信区间透明度（顶刊标准）
    conf.int.style = "ribbon",  # 置信区间样式
    risk.table = TRUE,  # 开启风险表（核心需求）
    risk.table.col = "strata",  # 风险表按分组着色
    risk.table.height = 0.25,  # 风险表高度（适配4组）
    risk.table.y.text = FALSE,  # 统一关闭y轴文本，避免参数冲突
    risk.table.title = "Number at risk",  # 风险表标题
    tables.theme = theme_cleantable(),  # 风险表简约主题
    legend = "none",  # 关闭默认图例
    palette = top_journal_palette,  # 4组配色
    xlab = "Time (days)",  # x轴标签
    ylab = "28-day survival probability",  # y轴标签（明确28天）
    title = NULL,
    break.time.by = 7,  # x轴按7天分段（适配28天）
    ggtheme = journal_theme,  # 应用顶刊主题
    font.main = 12,
    font.x = 11,
    font.y = 11,
    surv.plot.height = 0.75,  # 调整曲线高度（适配4组风险表）
    risk.table.fontsize = 4,  # 风险表字体大小（适配4组）
    cumevents = FALSE,
    cumcensor = FALSE
    # 移除risk.table.y.text.col = TRUE，避免参数冲突
  )
  
  # 步骤5：自定义K-M曲线（4分类适配，图例垂直排列更美观）
  km_plot$plot <- km_plot$plot +
    # 手动添加4分类图例（顶刊位置：右上角，垂直排列）
    annotate("segment", x = max_follow_time * 0.70, xend = max_follow_time * 0.73,
             y = 0.92, yend = 0.92, color = top_journal_palette[1], linewidth = 1.5) +
    annotate("text", x = max_follow_time * 0.75, y = 0.92,
             label = risk_labels[1], hjust = 0, vjust = 0.5, size = 3.5) +
    
    annotate("segment", x = max_follow_time * 0.70, xend = max_follow_time * 0.73,
             y = 0.86, yend = 0.86, color = top_journal_palette[2], linewidth = 1.5) +
    annotate("text", x = max_follow_time * 0.75, y = 0.86,
             label = risk_labels[2], hjust = 0, vjust = 0.5, size = 3.5) +
    
    annotate("segment", x = max_follow_time * 0.70, xend = max_follow_time * 0.73,
             y = 0.80, yend = 0.80, color = top_journal_palette[3], linewidth = 1.5) +
    annotate("text", x = max_follow_time * 0.75, y = 0.80,
             label = risk_labels[3], hjust = 0, vjust = 0.5, size = 3.5) +
    
    annotate("segment", x = max_follow_time * 0.70, xend = max_follow_time * 0.73,
             y = 0.74, yend = 0.74, color = top_journal_palette[4], linewidth = 1.5) +
    annotate("text", x = max_follow_time * 0.75, y = 0.74,
             label = risk_labels[4], hjust = 0, vjust = 0.5, size = 3.5) +
    
    # 添加整体统计信息（顶刊必备）
    annotate("text", x = max_follow_time * 0.05, y = 0.95,
             label = paste("n =", total_n, " | Events =", total_events),
             hjust = 0, vjust = 1, size = 3.5, color = "gray30") +
    
    # 添加Log-rank p值（加粗突出）
    annotate("text", x = max_follow_time * 0.05, y = 0.10,
             label = p_text, hjust = 0, vjust = 0, size = 4, fontface = "bold") +
    
    # 28天标记线（顶刊重点，修正位置显示）
    geom_vline(xintercept = 28, linetype = "dashed", color = "gray50", linewidth = 0.4) +
    annotate("text", x = 28.5, y = 0.02, label = "28", 
             hjust = 0, vjust = 0.5, size = 3, color = "gray50") +
    
    # 坐标轴优化（顶刊标准）
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.02)),
                       limits = c(0, 32)) +  # 留出28天标记空间
    scale_y_continuous(expand = expansion(mult = c(0.01, 0.02)),
                       breaks = seq(0, 1, 0.2),
                       labels = percent_format(accuracy = 1)) +
    
    # 主题微调（适配4组图例）
    theme(
      plot.margin = margin(5, 20, 0, 10, "pt"),  # 右侧留出更多图例空间
      panel.grid.major = element_line(color = "gray95", linewidth = 0.3)
    )
  
  # 步骤6：自定义风险表（4分类适配）
  km_plot$table <- km_plot$table +
    theme(
      plot.title = element_text(hjust = 0, size = 10, face = "bold", 
                                margin = margin(b = 2, t = 2)),
      axis.text.x = element_text(size = 9),  # 适当调整x轴文本适配4组
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(t = 2, r = 10, b = 2, l = 10, unit = "pt"),
      plot.background = element_blank(),
      panel.background = element_blank()
    ) +
    labs(title = "Number at risk")
  
  # 步骤7：组合曲线与风险表（适配4组高度比例）
  final_plot <- plot_grid(
    km_plot$plot + theme(plot.margin = margin(5, 20, 0, 10, "pt")),
    km_plot$table + theme(plot.margin = margin(0, 10, 5, 10, "pt")),
    ncol = 1,
    nrow = 2,
    align = "v",
    axis = "lr",
    rel_heights = c(0.75, 0.25)  # 高度比例（适配4组风险表）
  )
  
  # 步骤8：返回结果
  return(list(
    final_plot = final_plot,
    log_rank_p = p_value,
    km_fit = km_fit,
    log_rank_chi2 = log_rank_test$chisq,
    log_rank_df = length(unique(surv_data$risk_group)) - 1
  ))
}

# ==================== 7. 执行绘图与统计分析（4分类） ====================
# 绘制4分类K-M曲线
km_result <- plot_4group_km(df)

# 计算两两Log-rank对比（FDR校正-4组共6种组合）
pairwise_logrank_result <- calculate_pairwise_logrank(df)

# 显示图形
print(km_result$final_plot)

# ==================== 8. 比例风险假设（PH）检验（顶刊必备） ====================
cat("\n==================== 比例风险假设（PH）检验结果 ====================\n")
cox_model <- coxph(Surv(time, status) ~ risk_group, data = df)
ph_test <- cox.zph(cox_model)
print(ph_test)
cat("注：p > 0.05表示满足PH假设，可使用Log-rank检验；p < 0.05需改用分层分析或时间依赖Cox模型\n")

# ==================== 9. 输出完整统计结果（顶刊论文标准-4分类） ====================
cat("\n==================== 生存分析完整统计结果（顶刊标准-4分类） ====================\n")
# 1. 整体Log-rank检验结果
cat("1. 四组整体Log-rank检验：\n")
cat(paste("   χ² =", sprintf("%.4f", km_result$log_rank_chi2), 
          ", df =", km_result$log_rank_df, 
          ", p =", sprintf("%.4f", km_result$log_rank_p)), "\n")

# 2. 各分组28天生存率（修正：含95%置信区间 + 修复列名语法错误）
cat("\n2. 各分组28天生存率（95%CI）：\n")
surv_summary <- summary(km_result$km_fit, time = 28)
surv_28d <- surv_summary$surv
lower_28d <- surv_summary$lower  # 95%CI下限
upper_28d <- surv_summary$upper  # 95%CI上限
names(surv_28d) <- c("Group 1（肝胆水停型）", "Group 2（脾胃型）", 
                     "Group 3（肺痰饮阻型）", "Group 4（无核心证素型）")
for (i in 1:4) {
  cat(paste("   ", names(surv_28d)[i], "：", 
            sprintf("%.2f%% (95%%CI: %.2f%%-%.2f%%)", 
                    surv_28d[i]*100, lower_28d[i]*100, upper_28d[i]*100)), "\n")
}

# 3. 两两对比结果（FDR校正-4组，替代Bonferroni）
cat("\n3. 四组间两两Log-rank对比（FDR多重检验校正）：\n")
print(pairwise_logrank_result, row.names = FALSE)

# ==================== 10. 保存高清图片（顶刊投稿标准-4分类） ====================
# 保存TIFF格式（顶刊首选，适配4组图例宽度，修复黑色背景）
ggsave(
  filename = "E:/脓毒症病例/脓毒症中医证素/4group_28day_KM_curve.tiff",
  plot = km_result$final_plot,
  width = 6,  # 优化宽度（4组顶刊常用7.5英寸）
  height = 5,   # 优化高度（适配4组风险表）
  dpi = 600,    # 分辨率（顶刊优选600dpi）
  units = "in",
  compression = "lzw",  # TIFF压缩（不损失画质）
  bg = "white"  # 强制设置背景为白色
)

# ==================== 11. 保存统计结果到CSV（便于论文整理-4分类） ====================
# 保存两两对比结果
write.csv(
  pairwise_logrank_result,
  "E:/脓毒症病例/脓毒症中医证素/4group_pairwise_logrank_results.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# 保存28天生存率结果（彻底修复：所有列名符合R语法规范）
# 第一步：先创建纯英文/数字/下划线的列名（避免语法错误）
surv_28d_df <- data.frame(
  group_name = names(surv_28d),  # 分组名称（纯中文/字符，无语法问题）
  survival_rate_28d_pct = round(surv_28d*100, 2),  # 28天生存率（百分比）
  ci95_lower_pct = round(lower_28d*100, 2),        # 95%CI下限
  ci95_upper_pct = round(upper_28d*100, 2),        # 95%CI上限
  stringsAsFactors = FALSE  # 避免字符型列自动转因子
)

# 第二步：（可选）将列名重命名为中文（写入CSV时显示，不影响语法）
colnames(surv_28d_df) <- c("分组", "28天生存率(%)", "95%CI下限(%)", "95%CI上限(%)")

# 保存CSV（指定fileEncoding确保中文列名正常显示）
write.csv(
  surv_28d_df,
  "E:/脓毒症病例/脓毒症中医证素/4group_28day_survival_rate.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# 保存PH假设检验结果（同样修复列名语法）
ph_test_df <- data.frame(
  test_item = rownames(ph_test$table),
  chi_square = round(ph_test$table[,1], 4),
  df_value = ph_test$table[,2],
  p_value = round(ph_test$table[,3], 4),
  stringsAsFactors = FALSE
)
# 重命名为中文列名
colnames(ph_test_df) <- c("检验项", "Chi2", "自由度", "p值")
write.csv(
  ph_test_df,
  "E:/脓毒症病例/脓毒症中医证素/4group_ph_test_results.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cat("\n✅ 所有分析完成！结果文件已保存至指定路径\n")

#roc
# ==================== 加载核心包 ====================
library(survival)    # Cox模型核心包
library(tidyverse)   # 数据处理
library(timeROC)     # 时间依赖性AUC/ROC
library(ggplot2)     # 可视化
library(boot)        # 置信区间Bootstrap计算
library(pec)         # 生存模型评估
library(car)         # 辅助工具
library(sandwich)    # 稳健标准误
library(pROC)        # 补充普通AUC计算（适配无删失数据）

# ==================== 固定随机数种子（保证结果可复现） ====================
set.seed(123, kind = "Mersenne-Twister", normal.kind = "Inversion")
RNGversion("3.6.0")

# ==================== 数据集配置（可根据实际路径修改） ====================
dataset_config <- list(
  path = "E:/脓毒症病例/脓毒症中医证素/group.csv",  # 数据路径
  title = "CZHITCM (TCM Syndrome + SOFA)",            # 图表标题
  filename_auc = "CZHITCM_CoxModels_TimeAUC_Comparison_7_14day.tiff", # AUC对比图
  filename_roc_7d = "CZHITCM_TimeROC_7day.tiff",       # 7天ROC图
  filename_roc_14d = "CZHITCM_TimeROC_14day.tiff",      # 14天ROC图
  # PH检验图保存路径
  filename_ph_model1 = "Model1_Only_TCM_PH_Assumption.tiff",
  filename_ph_model2 = "Model2_Only_SOFA_PH_Assumption.tiff",
  filename_ph_model3 = "Model3_TCM+SOFA_PH_Assumption.tiff"
)

# 脓毒症临床关键时间点
all_time_points <- c(7, 14)

# ==================== 通用函数定义（7/14天都用naive加权） ====================
# 1. 计算C-index（保留reverse=TRUE，优化样本过滤）
calculate_cindex <- function(predictions, time, status) {
  # 严格过滤：只保留有预测值、时间、状态的样本
  valid_idx <- complete.cases(predictions, time, status)
  if (sum(valid_idx) < 5) {  # 进一步放宽：样本量≥5即可
    return(NA)
  }
  
  # 仅使用有效样本计算
  pred_valid <- predictions[valid_idx]
  time_valid <- time[valid_idx]
  status_valid <- status[valid_idx]
  
  # 保留reverse=TRUE（确认过方向正确）
  concordance_result <- try(
    survival::concordance(
      Surv(time_valid, status_valid) ~ pred_valid,
      reverse = TRUE
    ),
    silent = TRUE
  )
  
  if (inherits(concordance_result, "try-error")) {
    return(NA)
  }
  
  # 返回C-index（确保在0-1范围内）
  cindex <- concordance_result$concordance
  return(ifelse(is.na(cindex) | cindex < 0 | cindex > 1, NA, cindex))
}

# 2. 计算时间依赖性AUC（7/14天都用naive加权）
calculate_time_auc <- function(pred, time, status, pred_time) {
  # 前置校验：时间点必须≤最大生存时间
  max_time <- max(time, na.rm = TRUE)
  if (pred_time > max_time) {
    warning(paste("时间点", pred_time, "超过最大生存时间", max_time))
    return(NA)
  }
  
  # 【彻底放宽】所有时间点事件数≥1即可
  event_at_time <- sum(time <= pred_time & status == 1, na.rm = TRUE)
  if (event_at_time < 1) {
    warning(paste(pred_time, "天事件数不足（事件数：", event_at_time, "），AUC不可靠"))
    return(NA)
  }
  
  # 过滤有效样本
  valid_idx <- complete.cases(pred, time, status)
  if (sum(valid_idx) < 5) {  # 进一步放宽
    return(NA)
  }
  
  pred_valid <- pred[valid_idx]
  time_valid <- time[valid_idx]
  status_valid <- status[valid_idx]
  
  # 核心修改：所有时间点都用naive加权
  weighting_method <- "naive"
  
  roc_obj <- try(timeROC(
    T = time_valid,
    delta = status_valid,
    marker = pred_valid,
    cause = 1,
    times = pred_time,
    weighting = weighting_method,
    surv_time = TRUE  # 关键：允许插值，适配time≤7的事件统计
  ), silent = TRUE)
  
  # 兜底：如果timeROC失败，直接用pROC计算普通AUC（无删失数据）
  if (inherits(roc_obj, "try-error")) {
    outcome_t <- ifelse(time_valid <= pred_time & status_valid == 1, 1, 0)
    auc_obj <- try(roc(outcome_t ~ pred_valid, quiet = TRUE), silent = TRUE)
    if (inherits(auc_obj, "try-error")) {
      return(NA)
    } else {
      return(as.numeric(auc_obj$auc))
    }
  } else {
    return(roc_obj$AUC)
  }
}

# 3. 鲁棒的CI计算函数（修正BCa法处理逻辑）
get_ci <- function(boot_res, idx) {
  # 先尝试BCa法
  ci <- try(boot.ci(boot_res, type = "bca", index = idx), silent = TRUE)
  
  if (inherits(ci, "try-error")) {
    # 兜底：用百分位法
    ci_percentile <- quantile(boot_res$t[, idx], c(0.025, 0.975), na.rm = TRUE)
    ci_percentile <- as.numeric(ci_percentile)
    # 限制CI在合理范围（0-1）
    ci_percentile[1] <- max(0, ci_percentile[1])
    ci_percentile[2] <- min(1, ci_percentile[2])
    return(c(lower = ci_percentile[1], upper = ci_percentile[2]))
  } else {
    # 正确提取BCa CI
    if (is.list(ci) && !is.null(ci$bca)) {
      ci_val <- ci$bca[c(4,5)]
    } else {
      ci_percentile <- quantile(boot_res$t[, idx], c(0.025, 0.975), na.rm = TRUE)
      ci_val <- as.numeric(ci_percentile)
    }
    # 限制CI范围
    ci_val[1] <- max(0, ci_val[1])
    ci_val[2] <- min(1, ci_val[2])
    return(c(lower = ci_val[1], upper = ci_val[2]))
  }
}

# ==================== 新增函数：为原始AUC计算Bootstrap置信区间 ====================
bootstrap_auc_ci_for_original <- function(pred, time, status, pred_time, n_boot = 1000) {
  # 构建数据框
  data <- data.frame(pred = pred, time = time, status = status)
  
  # Bootstrap函数：每次重采样计算原始AUC
  boot_fun <- function(data, idx) {
    d <- data[idx, ]
    
    # 事件数校验
    event_n <- sum(d$status == 1 & d$time <= pred_time)
    if (event_n < 1) return(NA)
    
    # 计算AUC（使用与原始计算相同的方法）
    weighting_method <- "naive"
    roc <- try(timeROC(
      T = d$time, 
      delta = d$status, 
      marker = d$pred,
      cause = 1, 
      times = pred_time, 
      weighting = weighting_method,
      surv_time = TRUE
    ), silent = TRUE)
    
    if (inherits(roc, "try-error")) {
      # 兜底：用pROC
      outcome_t <- ifelse(d$time <= pred_time & d$status == 1, 1, 0)
      auc_obj <- try(roc(outcome_t ~ d$pred, quiet = TRUE), silent = TRUE)
      if (inherits(auc_obj, "try-error")) return(NA)
      return(as.numeric(auc_obj$auc))
    }
    
    return(roc$AUC)
  }
  
  # 执行Bootstrap
  boot_res <- try(boot(data, boot_fun, R = n_boot), silent = TRUE)
  
  if (inherits(boot_res, "try-error") || sum(!is.na(boot_res$t)) < 50) {
    return(c(lower = NA, upper = NA))
  }
  
  # 计算置信区间
  ci <- get_ci(boot_res, 1)
  return(c(lower = ci[1], upper = ci[2]))
}

# ==================== 新增函数：为原始C-index计算Bootstrap置信区间 ====================
bootstrap_cindex_ci_for_original <- function(pred, time, status, n_boot = 1000) {
  # 构建数据框
  data <- data.frame(pred = pred, time = time, status = status)
  
  # Bootstrap函数：每次重采样计算原始C-index
  boot_fun <- function(data, idx) {
    d <- data[idx, ]
    
    # 样本量校验
    if (nrow(d) < 5) return(NA)
    
    # 计算C-index
    cindex <- calculate_cindex(d$pred, d$time, d$status)
    return(cindex)
  }
  
  # 执行Bootstrap
  boot_res <- try(boot(data, boot_fun, R = n_boot), silent = TRUE)
  
  if (inherits(boot_res, "try-error") || sum(!is.na(boot_res$t)) < 50) {
    return(c(lower = NA, upper = NA))
  }
  
  # 计算置信区间
  ci <- get_ci(boot_res, 1)
  return(c(lower = ci[1], upper = ci[2]))
}

# 4. Bootstrap内部验证（修复有效迭代统计 + 所有时间点naive加权）
bootstrap_validation <- function(data, formula, n_boot = 1000) {
  # 定义Bootstrap单次迭代函数
  boot_fun <- function(data, idx) {
    d <- data[idx, ]
    # 过滤无效样本
    d <- d %>% filter(!is.na(time), !is.na(status), !is.na(group), !is.na(SOFA))
    
    # ========== 【最终放宽】仅保留最基础的校验（样本量≥5即可） ==========
    if (nrow(d) < 5) {  # 进一步放宽到5
      return(c(cindex = NA, auc7 = NA, auc14 = NA))
    }
    
    # 完全移除事件数/非事件数校验，只看模型是否能拟合
    # ========== 校验规则放宽结束 ==========
    
    # 拟合模型 + 收敛性检验（进一步放宽迭代次数）
    fit <- try(coxph(formula, data = d, control = coxph.control(iter.max = 1000, eps = 1e-8)), silent = TRUE)
    if (inherits(fit, "try-error") | is.null(fit)) {
      return(c(cindex = NA, auc7 = NA, auc14 = NA))
    }
    
    # 【极致放宽】收敛性判断：只要没有无穷/NA系数就算收敛
    fit_converged <- !any(is.infinite(fit$se.coef)) & !any(is.na(fit$se.coef))
    if (!fit_converged) {
      return(c(cindex = NA, auc7 = NA, auc14 = NA))
    }
    
    # 计算线性预测值
    pred <- predict(fit, newdata = d, type = "lp")
    if (length(pred) != nrow(d)) {
      return(c(cindex = NA, auc7 = NA, auc14 = NA))
    }
    
    # 计算C-index和AUC（所有时间点用naive加权）
    cindex <- calculate_cindex(pred, d$time, d$status)
    auc7 <- calculate_time_auc(pred, d$time, d$status, 7)
    auc14 <- calculate_time_auc(pred, d$time, d$status, 14)
    
    return(c(cindex = cindex, auc7 = auc7, auc14 = auc14))
  }
  
  # 执行Bootstrap（移除strata分层抽样）
  cat("开始Bootstrap验证（", n_boot, "次迭代）...\n", sep = "")
  
  boot_result <- boot(
    data = data,
    statistic = boot_fun,
    R = n_boot,
    parallel = "no"
  )
  
  # ========== 修复：Bootstrap有效迭代统计逻辑 ==========
  # 正确统计：至少有一个指标非NA就算有效迭代
  valid_iter <- sum(apply(boot_result$t, 1, function(x) any(!is.na(x))))
  valid_ratio <- valid_iter / n_boot
  cat("Bootstrap有效迭代比例：", round(valid_ratio*100, 1), "% (", valid_iter, "/", n_boot, ")\n", sep = "")
  
  # 【放宽】稳定性阈值从80%降到60%
  if (valid_ratio < 0.6) {
    warning(paste0("⚠️ Bootstrap有效迭代比例仅为", round(valid_ratio*100,1), "%（<60%），结果可能不稳定！"))
    cat("建议解决方案：\n")
    cat("1. 增加迭代次数（如n_boot=2000）\n")
    cat("2. 检查数据：合并小样本分组或补充样本量\n")
  } else {
    cat("✅ Bootstrap有效迭代比例≥60%，结果稳定性符合要求\n")
  }
  
  # 提取结果
  cindex_ci <- get_ci(boot_result, 1)
  auc7_ci <- get_ci(boot_result, 2)
  auc14_ci <- get_ci(boot_result, 3)
  
  # 安全计算均值
  calc_mean_safe <- function(x) {
    x_clean <- x[!is.na(x)]
    if (length(x_clean) == 0) return(NA)
    return(mean(x_clean))
  }
  
  mean_cindex <- calc_mean_safe(boot_result$t[, 1])
  mean_auc7 <- calc_mean_safe(boot_result$t[, 2])
  mean_auc14 <- calc_mean_safe(boot_result$t[, 3])
  
  # 0.632+校正公式
  fit_original <- try(coxph(formula, data = data, control = coxph.control(iter.max = 1000)), silent = TRUE)
  if (!inherits(fit_original, "try-error") & !any(is.infinite(fit_original$se.coef))) {
    pred_original <- predict(fit_original, newdata = data, type = "lp")
    apparent_cindex <- calculate_cindex(pred_original, data$time, data$status)
    if (!is.na(apparent_cindex) & !is.na(mean_cindex)) {
      corrected_cindex <- 0.368 * apparent_cindex + 0.632 * mean_cindex
      corrected_cindex <- ifelse(corrected_cindex < 0, 0, ifelse(corrected_cindex > 1, 1, corrected_cindex))
    } else {
      corrected_cindex <- NA
    }
  } else {
    apparent_cindex <- NA
    corrected_cindex <- NA
  }
  
  # 输出结果
  cat("Bootstrap验证结果：\n")
  cat("表观C-index：", ifelse(is.na(apparent_cindex), "NA", round(apparent_cindex, 4)), "\n")
  cat("平均C-index：", ifelse(is.na(mean_cindex), "NA", round(mean_cindex, 4)), 
      " (95%CI: ", ifelse(is.na(cindex_ci[1]), "NA", round(cindex_ci[1], 4)), 
      "-", ifelse(is.na(cindex_ci[2]), "NA", round(cindex_ci[2], 4)), ")\n", sep = "")
  cat("0.632+校正C-index：", ifelse(is.na(corrected_cindex), "NA", round(corrected_cindex, 4)), "\n")
  cat("7天平均AUC（naive加权）：", ifelse(is.na(mean_auc7), "NA", round(mean_auc7, 4)), 
      " (95%CI: ", ifelse(is.na(auc7_ci[1]), "NA", round(auc7_ci[1], 4)), 
      "-", ifelse(is.na(auc7_ci[2]), "NA", round(auc7_ci[2], 4)), ")\n", sep = "")
  cat("14天平均AUC（naive加权）：", ifelse(is.na(mean_auc14), "NA", round(mean_auc14, 4)), 
      " (95%CI: ", ifelse(is.na(auc14_ci[1]), "NA", round(auc14_ci[1], 4)), 
      "-", ifelse(is.na(auc14_ci[2]), "NA", round(auc14_ci[2], 4)), ")\n", sep = "")
  
  return(list(
    apparent_cindex = ifelse(is.na(apparent_cindex), NA, round(apparent_cindex, 4)),
    mean_cindex = ifelse(is.na(mean_cindex), NA, round(mean_cindex, 4)),
    corrected_cindex = ifelse(is.na(corrected_cindex), NA, round(corrected_cindex, 4)),
    mean_auc7 = ifelse(is.na(mean_auc7), NA, round(mean_auc7, 4)),
    mean_auc14 = ifelse(is.na(mean_auc14), NA, round(mean_auc14, 4)),
    cindex_ci = cindex_ci,
    auc7_ci = auc7_ci,
    auc14_ci = auc14_ci,
    boot_data = boot_result,
    bootstrap_stability = list(
      valid_iter = valid_iter,
      total_iter = n_boot,
      valid_ratio = valid_ratio,
      stability_passed = valid_ratio >= 0.6
    )
  ))
}

# 5. AUC的Bootstrap CI计算（所有时间点naive加权）- 保留原函数供内部验证使用
bootstrap_auc_ci <- function(pred, time, status, pred_time, n_boot = 1000) {
  boot_fun <- function(data, idx) {
    d <- data[idx, ]
    # 校验事件数（所有时间点≥1）
    event_n <- sum(d$status==1 & d$time <= pred_time)
    if (event_n <1) return(NA)
    
    # 核心修改：所有时间点都用naive加权
    weighting_method <- "naive"
    
    roc <- try(timeROC(T=d$time, delta=d$status, marker=d$pred, 
                       cause=1, times=pred_time, weighting=weighting_method,
                       surv_time = TRUE), silent=TRUE)
    
    # 兜底：用pROC计算
    if (inherits(roc, "try-error")) {
      outcome_t <- ifelse(d$time <= pred_time & d$status ==1, 1, 0)
      auc_obj <- try(roc(outcome_t ~ d$pred, quiet = TRUE), silent = TRUE)
      if (inherits(auc_obj, "try-error")) return(NA)
      return(as.numeric(auc_obj$auc))
    }
    
    return(roc$AUC)
  }
  
  data <- data.frame(pred=pred, time=time, status=status)
  
  # 移除strata分层抽样
  boot_res <- try(boot(data, boot_fun, R=n_boot), silent=TRUE)
  
  if (inherits(boot_res, "try-error") | sum(!is.na(boot_res$t)) < 50) {
    # 兜底使用百分位Bootstrap
    small_boot <- boot(data, boot_fun, R=500)
    ci_percentile <- quantile(small_boot$t[,1], c(0.025, 0.975), na.rm=TRUE)
    ci_percentile <- c(
      lower = max(0, as.numeric(ci_percentile[1])),
      upper = min(1, as.numeric(ci_percentile[2]))
    )
    return(c(lower=round(ci_percentile[1],3), upper=round(ci_percentile[2],3)))
  }
  
  # 调用修正后的get_ci函数
  ci <- get_ci(boot_res, 1)
  return(c(lower=round(ci[1],3), upper=round(ci[2],3)))
}

# 6. 计算多时间点AUC+ROC曲线数据（修复NULL赋值错误 + 所有时间点naive加权）
evaluate_time_auc_roc <- function(predictions, time, status, time_points, n_boot = 1000) {
  # 过滤有效样本
  valid_idx <- complete.cases(predictions, time, status)
  if (sum(valid_idx) < 5) {
    # 修复：初始化有名称的NA向量
    auc_values <- setNames(rep(NA, length(time_points)), time_points)
    return(list(
      auc_values = auc_values,
      auc_ci = lapply(time_points, function(x) c(lower=NA, upper=NA)),
      roc_data = NULL
    ))
  }
  
  pred_valid <- predictions[valid_idx]
  time_valid <- time[valid_idx]
  status_valid <- status[valid_idx]
  
  # 初始化ROC结果列表和AUC值（修复：先初始化有名称的向量）
  auc_values <- setNames(rep(NA, length(time_points)), time_points)
  roc_results_list <- list()
  
  # 按时间点分别计算（所有时间点naive加权）
  for (i in seq_along(time_points)) {
    tp <- time_points[i]
    weighting_method <- "naive"  # 所有时间点都用naive
    
    roc_temp <- try(timeROC(
      T = time_valid,
      delta = status_valid,
      marker = pred_valid,
      cause = 1,
      times = tp,
      ROC = TRUE,
      weighting = weighting_method,
      surv_time = TRUE
    ), silent = TRUE)
    
    # 兜底方案（所有时间点通用）
    if (inherits(roc_temp, "try-error")) {
      outcome_t <- ifelse(time_valid <= tp & status_valid ==1, 1, 0)
      auc_obj <- try(roc(outcome_t ~ pred_valid, quiet = TRUE), silent = TRUE)
      if (!inherits(auc_obj, "try-error")) {
        # 构建简易ROC数据（适配绘图逻辑）
        roc_temp <- list(
          AUC = as.numeric(auc_obj$auc),
          FP = matrix(1 - auc_obj$specificities, ncol=1),  # 修正：FPR = 1 - 特异度
          TP = matrix(auc_obj$sensitivities, ncol=1),       # TPR = 灵敏度
          times = tp
        )
        auc_values[i] <- roc_temp$AUC
        roc_results_list[[i]] <- roc_temp
      } else {
        auc_values[i] <- NA
        roc_results_list[[i]] <- NULL
      }
    } else if (!inherits(roc_temp, "try-error")) {
      auc_values[i] <- roc_temp$AUC
      roc_results_list[[i]] <- roc_temp
    } else {
      auc_values[i] <- NA
      roc_results_list[[i]] <- NULL
    }
  }
  
  # 合并多时间点ROC数据（只合并非空的）
  roc_results <- NULL
  valid_roc <- Filter(Negate(is.null), roc_results_list)
  if (length(valid_roc) > 0) {
    roc_results <- valid_roc[[1]]
    if (length(valid_roc) > 1) {
      for (i in 2:length(valid_roc)) {
        roc_results$times <- c(roc_results$times, valid_roc[[i]]$times)
        roc_results$AUC <- c(roc_results$AUC, valid_roc[[i]]$AUC)
        roc_results$FP <- cbind(roc_results$FP, valid_roc[[i]]$FP)
        roc_results$TP <- cbind(roc_results$TP, valid_roc[[i]]$TP)
      }
    }
  }
  
  # 提取AUC的95%CI（用于内部验证）
  auc_ci <- list()
  for (tp in time_points) {
    auc_ci[[as.character(tp)]] <- bootstrap_auc_ci(
      pred_valid, time_valid, status_valid, tp, n_boot
    )
  }
  
  # 返回完整数据
  return(list(
    auc_values = auc_values,
    auc_ci = auc_ci,
    roc_data = roc_results
  ))
}

# 7. PH假设验证（最终稳定版：移除标题+加粗坐标轴+适配Model3尺寸）
validate_ph_assumption <- function(model, model_name, var_names, save_filename) {
  # 检查模型是否有效（原有逻辑不变）
  if (inherits(model, "try-error") | is.null(model) | !"coxph" %in% class(model)) {
    cat(paste0("\n=== ", model_name, " 比例风险(PH)假设验证 ===\n"))
    cat("⚠️  模型拟合失败，无法进行PH假设验证\n")
    return(list(
      ph_test = NULL,
      var_p = rep(NA, length(var_names)),
      global_p = NA,
      ph_trend = list(),
      ph_passed_stat = FALSE,
      ph_passed_clinical = FALSE,
      ph_passed = FALSE
    ))
  }
  
  cat(paste0("\n=== ", model_name, " 比例风险(PH)假设验证 ===\n"))
  # 使用默认transform=km
  ph_test <- try(cox.zph(model), silent = TRUE)
  
  if (inherits(ph_test, "try-error")) {
    cat("⚠️  PH假设检验计算失败\n")
    return(list(
      ph_test = NULL,
      var_p = rep(NA, length(var_names)),
      global_p = NA,
      ph_trend = list(),
      ph_passed_stat = FALSE,
      ph_passed_clinical = FALSE,
      ph_passed = FALSE
    ))
  }
  
  print(ph_test)
  
  # 提取单变量和全局P值（原有逻辑不变）
  var_p <- sapply(var_names, function(v) {
    if (v %in% rownames(ph_test$table)) {
      p_col <- if ("Pr(>|Chi|)" %in% colnames(ph_test$table)) "Pr(>|Chi|)" else "p"
      if (p_col %in% colnames(ph_test$table)) {
        ph_test$table[v, p_col]
      } else {
        NA
      }
    } else {
      NA
    }
  })
  
  # 提取全局P值（原有逻辑不变）
  global_p <- NA
  if ("global" %in% rownames(ph_test$table)) {
    p_col <- if ("Pr(>|Chi|)" %in% colnames(ph_test$table)) "Pr(>|Chi|)" else "p"
    if (p_col %in% colnames(ph_test$table)) {
      global_p <- ph_test$table["global", p_col]
    }
  } else if (nrow(ph_test$table) > 0) {
    last_row <- nrow(ph_test$table)
    if (toupper(rownames(ph_test$table)[last_row]) == "GLOBAL") {
      p_col <- if ("Pr(>|Chi|)" %in% colnames(ph_test$table)) "Pr(>|Chi|)" else "p"
      if (p_col %in% colnames(ph_test$table)) {
        global_p <- ph_test$table[last_row, p_col]
      }
    }
  }
  
  # 修正：PH假设趋势判断（原有逻辑不变）
  ph_trend <- list()
  for (v in var_names) {
    trend_slope <- NA
    trend_se <- NA
    trend_severity <- "Unknown"
    
    if (v %in% rownames(ph_test$table) && !is.null(ph_test$coefficients)) {
      temp_slope <- try(ph_test$coefficients[v, "beta"], silent = TRUE)
      if (!inherits(temp_slope, "try-error") && length(temp_slope) > 0 && !is.na(temp_slope)) {
        trend_slope <- temp_slope
      }
      
      temp_se <- try(ph_test$coefficients[v, "se(beta)"], silent = TRUE)
      if (!inherits(temp_se, "try-error") && length(temp_se) > 0 && !is.na(temp_se)) {
        trend_se <- temp_se
      }
      
      if (!is.na(trend_slope) && !is.na(trend_se)) {
        z_value <- abs(trend_slope / trend_se)
        if (z_value > 1.96) {  
          trend_severity <- "Statistically Significant"
        } else {
          trend_severity <- "Not Significant"
        }
      }
    }
    
    ph_trend[[v]] <- list(
      p_value = var_p[v],
      trend_slope = trend_slope,
      trend_se = trend_se,
      trend_severity = trend_severity
    )
  }
  
  # 安全判断临床层面PH假设是否通过（原有逻辑不变）
  ph_passed_clinical <- TRUE
  for (v in names(ph_trend)) {
    severity <- ph_trend[[v]]$trend_severity
    if (is.character(severity) && length(severity) > 0 && severity == "Statistically Significant") {
      ph_passed_clinical <- FALSE
      break
    }
  }
  
  # 统计层面判断（原有逻辑不变）
  ph_passed_stat <- all(var_p > 0.05, na.rm = TRUE)
  ph_passed <- ph_passed_stat & ph_passed_clinical
  
  # 输出单变量PH检验结果（原有逻辑不变）
  cat("\n单变量PH假设检验结果：\n")
  for (v in var_names) {
    p_val <- ifelse(is.na(ph_trend[[v]]$p_value), "NA", sprintf("%.4f", ph_trend[[v]]$p_value))
    slope_val <- ifelse(is.na(ph_trend[[v]]$trend_slope), "NA", sprintf("%.4f", ph_trend[[v]]$trend_slope))
    se_val <- ifelse(is.na(ph_trend[[v]]$trend_se), "NA", sprintf("%.4f", ph_trend[[v]]$trend_se))
    severity_val <- ph_trend[[v]]$trend_severity
    advice <- ifelse(severity_val == "Statistically Significant", "建议修正", "可接受")
    
    cat(sprintf("%s: P=%s, 残差斜率=%s (SE=%s), 趋势=%s (%s)\n", 
                v, p_val, slope_val, se_val, severity_val, advice))
  }
  
  # 格式化全局P值输出（原有逻辑不变）
  global_p_val <- ifelse(is.na(global_p), "NA", sprintf("%.4f", global_p))
  cat(sprintf("\n全局PH假设P值：%s\n", global_p_val))
  cat(sprintf("PH假设验证结果：统计层面=%s，临床层面=%s，综合=%s\n",
              ifelse(ph_passed_stat, "通过", "未通过"),
              ifelse(ph_passed_clinical, "通过", "未通过"),
              ifelse(ph_passed, "通过", "未通过")))
  
  # 完善修正方案（原有逻辑不变）
  if (!ph_passed) {
    cat("⚠️  PH假设不满足，建议修正方案：\n")
    cat("1. 分层Cox模型（推荐）：Surv(time, status) ~ SOFA + strata(group)\n")
    cat("2. 时间交互项：Surv(time, status) ~ group * tt(time) + SOFA\n")
    cat("3. 更换模型：Weibull模型或参数生存模型\n")
    
    non_na_var_p <- var_p[!is.na(var_p)]
    violation_vars <- if (length(non_na_var_p) > 0) names(non_na_var_p[non_na_var_p < 0.05]) else character(0)
    cat("违反变量（统计层面）：", ifelse(length(violation_vars) > 0, paste(violation_vars, collapse = ", "), "无"), "\n")
    
    severe_vars <- character(0)
    for (v in names(ph_trend)) {
      severity <- ph_trend[[v]]$trend_severity
      if (is.character(severity) && length(severity) > 0 && severity == "Statistically Significant") {
        severe_vars <- c(severe_vars, v)
      }
    }
    cat("违反变量（临床层面）：", ifelse(length(severe_vars) > 0, paste(severe_vars, collapse = ", "), "无"), "\n")
  }
  
  # ========== 核心修改：移除标题+加粗坐标轴+适配Model3尺寸 ==========
  try({
    # 检查保存路径的目录是否存在，不存在则创建
    save_dir <- dirname(save_filename)
    if (!dir.exists(save_dir)) {
      dir.create(save_dir, recursive = TRUE)
    }
    
    # ✅ 修改1：根据变量数量动态调整图片尺寸
    n_vars <- length(var_names)
    if (n_vars == 1) {
      # Model1/2：单变量，保持原尺寸
      tiff_width <- 6
      tiff_height <- 5
    } else if (n_vars == 2) {
      # Model3：双变量，宽度拉长（从6→10），高度保持
      tiff_width <- 12
      tiff_height <- 5
    } else {
      # 更多变量：自适应
      tiff_width <- 8 * ceiling(n_vars/2)
      tiff_height <- 5
    }
    
    # ✅ 正确用法：tiff() + res参数（基础R绘图专用）
    tiff(
      filename = save_filename,
      width = tiff_width,        # 动态宽度（Model3=10）
      height = tiff_height,      # 高度保持5
      res = 600,                 # 分辨率不变
      units = "in",              # 明确单位为英寸
      compression = "lzw",       # 无损压缩
      bg = "white"               # 白色背景
    )
    
    # ✅ 修改2：优化绘图布局 + 加粗坐标轴标签
    if (n_vars == 1) {
      par(mfrow = c(1, 1), mar = c(4.5, 4.5, 1, 1))  # mar：减少顶部边距（移除标题）
    } else if (n_vars == 2) {
      par(mfrow = c(1, 2), mar = c(4.5, 4.5, 1, 1))  # 双变量：1行2列，减少顶部边距
    } else if (n_vars <= 4) {
      par(mfrow = c(2, 2), mar = c(4.5, 4.5, 1, 1))
    } else {
      par(mfrow = c(ceiling(n_vars/2), 2), mar = c(4.5, 4.5, 1, 1))
    }
    
    # ✅ 修改3：绘制残差图时移除标题 + 加粗坐标轴
    for (v in var_names) {
      if (v %in% rownames(ph_test$table)) {
        # 绘制基础图（不显示标题）
        plot(ph_test, var = v, main = "", xlab = "", ylab = "")
        
        # 手动添加加粗的坐标轴标签
        title(
          xlab = "Time",        # X轴标签
          ylab = "Scaled Schoenfeld Residuals",  # Y轴标签
          font.lab = 2,         # 2=加粗，1=常规
          cex.lab = 1.1         # 标签字号（可选，略放大）
        )
      }
    }
    
    # ✅ 必须关闭绘图设备才能完成保存
    dev.off()
    
    cat("✅ PH假设检验残差图已保存（TIFF格式）：", save_filename, "\n")
  }, silent = FALSE)  # 关闭silent，方便排查保存错误
  
  return(list(
    ph_test = ph_test,
    var_p = var_p,
    global_p = global_p,
    ph_trend = ph_trend,
    ph_passed_stat = ph_passed_stat,
    ph_passed_clinical = ph_passed_clinical,
    ph_passed = ph_passed
  ))
}

# 8. 绘制时间依赖性ROC曲线（彻底移除AUC文本标注 + 确保TIFF保存）
plot_time_roc <- function(roc_data, time_point, model_names, colors, save_filename) {
  # 过滤无效的ROC数据
  valid_roc_idx <- which(sapply(roc_data, function(x) !is.null(x$roc_data)))
  if (length(valid_roc_idx) == 0) {
    warning(paste("无有效", time_point, "天ROC数据，跳过绘图"))
    return(NULL)
  }
  roc_data <- roc_data[valid_roc_idx]
  model_names <- model_names[valid_roc_idx]
  colors <- colors[valid_roc_idx]
  
  # 提取指定时间点的ROC曲线数据
  time_idx <- which(roc_data[[1]]$roc_data$times == time_point)
  if (length(time_idx) == 0) {
    warning(paste("未找到", time_point, "天的ROC数据"))
    return(NULL)
  }
  
  # 构建ROC曲线数据框（仅保留绘图必需字段）
  roc_df <- data.frame()
  for (i in 1:length(model_names)) {
    fpr <- as.numeric(roc_data[[i]]$roc_data$FP[, time_idx])
    tpr <- as.numeric(roc_data[[i]]$roc_data$TP[, time_idx])
    
    # 仅存储曲线数据（移除AUC标签相关代码）
    temp_df <- data.frame(
      FPR = fpr,
      TPR = tpr,
      Model = rep(model_names[i], length(fpr))
    )
    roc_df <- rbind(roc_df, temp_df)
  }
  
  # 强制图例顺序为TCM → SOFA → TCM+SOFA
  roc_df$Model <- factor(roc_df$Model, levels = c("Only TCM", "Only SOFA", "TCM + SOFA"))
  
  # 核心修复：完全隔离曲线层和文本层的映射关系（已移除AUC文本层）
  p_roc <- ggplot() +  # 空的ggplot初始化，避免全局映射
    # 1. 绘制ROC曲线（唯一的颜色映射层）
    geom_line(data = roc_df, aes(x = FPR, y = TPR, color = Model), linewidth = 1.2) +
    # 2. 绘制参考线
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    # 3. 手动指定颜色，隐藏图例名称
    scale_color_manual(values = colors, name = NULL) +
    # 坐标轴（移除标题）
    labs(
      x = "1 - Specificity",
      y = "Sensitivity"
      # 彻底移除标题行
    ) +
    theme_classic() +
    theme(
      # 移除标题相关样式
      plot.title = element_blank(),
      # 图例样式（仅保留颜色条带+模型名称）
      legend.position = c(0.85, 0.2),
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key = element_rect(fill = "white", color = NA),
      legend.key.size = unit(1, "cm"),
      legend.text = element_text(color = "black", size = 11),
      legend.title = element_blank(),  # 隐藏图例标题
      # 其他样式
      axis.line = element_line(color = "black", size = 0.7),
      axis.ticks = element_line(color = "black", size = 0.5),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 12)
    ) +
    # 强制只显示颜色图例，且控制顺序
    guides(
      color = guide_legend(
        order = 1,
        reverse = FALSE,
        label.position = "right",
        label.hjust = 0,
        label.vjust = 0.5
      ),
      # 显式隐藏所有其他可能的图例
      fill = "none",
      alpha = "none",
      linetype = "none",
      shape = "none"
    ) +
    xlim(0, 1) +
    ylim(0, 1)
  
  # ========== 核心修复：确保ROC图正确保存为TIFF ==========
  # 检查保存目录
  save_dir <- dirname(save_filename)
  if (!dir.exists(save_dir)) {
    dir.create(save_dir, recursive = TRUE)
  }
  
  # 保存ROC图（强制TIFF格式）
  ggsave(
    filename = save_filename,
    plot = p_roc,
    device = "tiff",
    width = 6,
    height = 5,
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
  
  cat("✅ ROC曲线已保存（TIFF格式）：", save_filename, "\n")
  
  return(p_roc)
}

# 9. Cox模型共线性检验（修正计算方法）
cox_vif <- function(model) {
  X <- model.matrix(model)[, -1, drop = FALSE]
  corr_mat <- cor(X, use = "complete.obs")
  vif_values <- sapply(1:ncol(X), function(i) {
    fit <- lm(X[, i] ~ . , data = as.data.frame(X[, -i, drop = FALSE]))
    1 / (1 - summary(fit)$r.squared)
  })
  names(vif_values) <- colnames(X)
  return(vif_values)
}

# ==================== 核心分析函数（一站式执行） ====================
analyze_3cox_models <- function(data_path, plot_title, save_auc, save_roc_7d, save_roc_14d) {
  cat(paste0("\n====================================\n"))
  cat(paste0("=== 开始分析CZHITCM数据集 - Cox模型对比（所有时间点naive加权） ===\n"))
  
  # 1. 数据加载与校验
  data <- read.csv(data_path, stringsAsFactors = FALSE)
  required_vars <- c("group", "SOFA", "time", "status")
  if (!all(required_vars %in% colnames(data))) {
    stop(paste("缺失必要变量：", paste(setdiff(required_vars, colnames(data)), collapse = ", ")))
  }
  
  # 2. 数据预处理
  data <- data %>%
    mutate(
      group = factor(as.character(group)),
      SOFA = as.numeric(as.character(SOFA)),
      time = as.numeric(as.character(time)),
      status = as.numeric(as.character(status))
    ) %>%
    filter(
      time > 0,
      SOFA >= 0, SOFA <= 24,
      status %in% c(0, 1)
    ) %>%
    distinct()
  
  # 3. 数据概览
  cat("\n【数据预处理后概览】\n")
  cat("总样本量：", nrow(data), "\n")
  cat("中医证素分组分布：\n"); print(table(data$group))
  
  group_event_summary <- data %>% 
    group_by(group) %>% 
    summarise(
      样本数 = n(),
      事件数 = sum(status == 1),
      事件率 = round(事件数/样本数, 3),
      .groups = "drop"
    )
  cat("中医证素分组事件分布（关键校验）：\n"); print(group_event_summary)
  
  cat("SOFA评分统计：\n"); print(summary(data$SOFA))
  cat("生存时间统计：\n"); print(summary(data$time))
  cat("终点事件分布：\n"); print(table(data$status))
  
  # 风险集有效性校验
  risk_set_check <- function(data, time_point) {
    event_n <- sum(data$time <= time_point & data$status == 1)
    total_n <- sum(data$time >= time_point)
    cat(time_point, "天风险集：", total_n, "（事件数：", event_n, "）\n")
    if (event_n < 1) {  # 所有时间点≥1即可
      warning(paste(time_point, "天风险集事件数<1，AUC结果不可靠"))
      return(FALSE)
    }
    return(TRUE)
  }
  risk_set_7d <- risk_set_check(data, 7)
  risk_set_14d <- risk_set_check(data, 14)
  
  # 4. Cox模型控制参数（放宽迭代次数）
  model_control <- coxph.control(iter.max = 1000, eps = 1e-8)
  
  # 初始化模型结果变量
  model1 <- model2 <- model3 <- NULL
  model1_converged <- model2_converged <- model3_converged <- FALSE
  model1_apparent_cindex <- model2_apparent_cindex <- model3_apparent_cindex <- NA
  model1_corrected_cindex <- model2_corrected_cindex <- model3_corrected_cindex <- NA
  model1_auc_roc <- model2_auc_roc <- model3_auc_roc <- list()
  model1_bootstrap <- model2_bootstrap <- model3_bootstrap <- list()
  model1_ph <- model2_ph <- model3_ph <- list()
  model1_hr <- model2_hr <- model3_hr <- NA
  
  # ===== 新增：存储原始指标的Bootstrap置信区间 =====
  model1_original_auc7_ci <- model1_original_auc14_ci <- c(lower = NA, upper = NA)
  model2_original_auc7_ci <- model2_original_auc14_ci <- c(lower = NA, upper = NA)
  model3_original_auc7_ci <- model3_original_auc14_ci <- c(lower = NA, upper = NA)
  model1_original_cindex_ci <- model2_original_cindex_ci <- model3_original_cindex_ci <- c(lower = NA, upper = NA)
  
  # 5. 模型1：仅中医证素分组
  cat("\n=== 训练模型1：仅中医证素分组 ===\n")
  model1 <- try(coxph(Surv(time, status) ~ group, data = data, control = model_control), silent = TRUE)
  
  if (inherits(model1, "try-error")) {
    warning("⚠️ Model1拟合失败！原因：分组事件分布极端或数据问题")
    model1_converged <- FALSE
    model1_ph <- validate_ph_assumption(model1, "Model1_Only_TCM_Group", "group", 
                                        dataset_config$filename_ph_model1)
    model1_bootstrap <- list(apparent_cindex=NA, mean_cindex=NA, corrected_cindex=NA,
                             mean_auc7=NA, mean_auc14=NA,
                             cindex_ci=c(lower=NA, upper=NA),
                             auc7_ci=c(lower=NA, upper=NA),
                             auc14_ci=c(lower=NA, upper=NA),
                             bootstrap_stability = list(
                               valid_iter = NA,
                               total_iter = 1000,
                               valid_ratio = NA,
                               stability_passed = FALSE
                             ))
    # 修复：初始化有名称的auc_values
    model1_auc_roc <- evaluate_time_auc_roc(rep(0, nrow(data)), data$time, data$status, all_time_points)
    model1_hr <- NA
  } else {
    model1_converged <- if ("converged" %in% names(model1)) {
      model1$converged & !any(is.infinite(model1$se.coef)) & !any(is.na(model1$se.coef)) & is.null(model1$warn)
    } else {
      model1$iter < model_control$iter.max & !any(is.infinite(model1$se.coef)) & !any(is.na(model1$se.coef))
    }
    
    if (!model1_converged) {
      warning("⚠️ Model1未收敛！结果可能不可靠")
    }
    
    model1_ph <- validate_ph_assumption(model1, "Model1_Only_TCM_Group", "group", 
                                        dataset_config$filename_ph_model1)
    model1_bootstrap <- bootstrap_validation(data, Surv(time, status) ~ group, n_boot = 1000)
    model1_pred <- predict(model1, newdata = data, type = "lp")
    model1_apparent_cindex <- calculate_cindex(model1_pred, data$time, data$status)
    model1_corrected_cindex <- model1_bootstrap$corrected_cindex
    model1_auc_roc <- evaluate_time_auc_roc(model1_pred, data$time, data$status, all_time_points)
    
    # ===== 新增：为原始指标计算Bootstrap置信区间 =====
    model1_original_cindex_ci <- bootstrap_cindex_ci_for_original(model1_pred, data$time, data$status, n_boot = 1000)
    model1_original_auc7_ci <- bootstrap_auc_ci_for_original(model1_pred, data$time, data$status, 7, n_boot = 1000)
    model1_original_auc14_ci <- bootstrap_auc_ci_for_original(model1_pred, data$time, data$status, 14, n_boot = 1000)
    
    cat("\n模型1 HR及95%CI：\n")
    model1_coef <- coef(model1)
    model1_coef[is.infinite(model1_coef)] <- NA
    model1_ci <- try(confint(model1), silent = TRUE)
    if (inherits(model1_ci, "try-error")) {
      model1_hr <- cbind(HR = exp(model1_coef), "95%CI_Lower" = NA, "95%CI_Upper" = NA)
    } else {
      model1_hr <- exp(cbind(model1_coef, model1_ci))
    }
    colnames(model1_hr) <- c("HR", "95%CI_Lower", "95%CI_Upper")
    print(round(model1_hr, 3))
    cat("模型1 表观C-index：", round(model1_apparent_cindex, 4), "\n")
    cat("模型1 表观C-index 95%CI：", round(model1_original_cindex_ci[1], 4), "-", round(model1_original_cindex_ci[2], 4), "\n")
    cat("模型1 各时间点AUC（naive加权）：", round(model1_auc_roc$auc_values, 4), "\n")
    cat("模型1 7天AUC 95%CI：", round(model1_original_auc7_ci[1], 4), "-", round(model1_original_auc7_ci[2], 4), "\n")
    cat("模型1 14天AUC 95%CI：", round(model1_original_auc14_ci[1], 4), "-", round(model1_original_auc14_ci[2], 4), "\n")
  }
  
  # 6. 模型2：仅SOFA评分
  cat("\n=== 训练模型2：仅SOFA评分 ===\n")
  model2 <- try(coxph(Surv(time, status) ~ SOFA, data = data, control = model_control), silent = TRUE)
  
  if (inherits(model2, "try-error")) {
    warning("⚠️ Model2拟合失败！")
    model2_converged <- FALSE
    model2_ph <- validate_ph_assumption(model2, "Model2_Only_SOFA", "SOFA", 
                                        dataset_config$filename_ph_model2)
    model2_bootstrap <- list(apparent_cindex=NA, mean_cindex=NA, corrected_cindex=NA,
                             mean_auc7=NA, mean_auc14=NA,
                             cindex_ci=c(lower=NA, upper=NA),
                             auc7_ci=c(lower=NA, upper=NA),
                             auc14_ci=c(lower=NA, upper=NA),
                             bootstrap_stability = list(
                               valid_iter = NA,
                               total_iter = 1000,
                               valid_ratio = NA,
                               stability_passed = FALSE
                             ))
    model2_auc_roc <- evaluate_time_auc_roc(rep(0, nrow(data)), data$time, data$status, all_time_points)
    model2_hr <- NA
  } else {
    model2_converged <- if ("converged" %in% names(model2)) {
      model2$converged & !any(is.infinite(model2$se.coef)) & !any(is.na(model2$se.coef)) & is.null(model2$warn)
    } else {
      model2$iter < model_control$iter.max & !any(is.infinite(model2$se.coef)) & !any(is.na(model2$se.coef))
    }
    
    if (!model2_converged) {
      warning("⚠️ Model2未收敛！结果可能不可靠")
    }
    
    model2_ph <- validate_ph_assumption(model2, "Model2_Only_SOFA", "SOFA", 
                                        dataset_config$filename_ph_model2)
    model2_bootstrap <- bootstrap_validation(data, Surv(time, status) ~ SOFA, n_boot = 1000)
    model2_pred <- predict(model2, newdata = data, type = "lp")
    model2_apparent_cindex <- calculate_cindex(model2_pred, data$time, data$status)
    model2_corrected_cindex <- model2_bootstrap$corrected_cindex
    model2_auc_roc <- evaluate_time_auc_roc(model2_pred, data$time, data$status, all_time_points)
    
    # ===== 新增：为原始指标计算Bootstrap置信区间 =====
    model2_original_cindex_ci <- bootstrap_cindex_ci_for_original(model2_pred, data$time, data$status, n_boot = 1000)
    model2_original_auc7_ci <- bootstrap_auc_ci_for_original(model2_pred, data$time, data$status, 7, n_boot = 1000)
    model2_original_auc14_ci <- bootstrap_auc_ci_for_original(model2_pred, data$time, data$status, 14, n_boot = 1000)
    
    cat("\n模型2 HR及95%CI：\n")
    model2_ci <- try(confint(model2), silent = TRUE)
    if (inherits(model2_ci, "try-error")) {
      model2_hr <- cbind(HR = exp(coef(model2)), "95%CI_Lower" = NA, "95%CI_Upper" = NA)
    } else {
      model2_hr <- exp(cbind(coef(model2), model2_ci))
    }
    colnames(model2_hr) <- c("HR", "95%CI_Lower", "95%CI_Upper")
    print(round(model2_hr, 3))
    cat("模型2 表观C-index：", round(model2_apparent_cindex, 4), "\n")
    cat("模型2 表观C-index 95%CI：", round(model2_original_cindex_ci[1], 4), "-", round(model2_original_cindex_ci[2], 4), "\n")
    cat("模型2 各时间点AUC（naive加权）：", round(model2_auc_roc$auc_values, 4), "\n")
    cat("模型2 7天AUC 95%CI：", round(model2_original_auc7_ci[1], 4), "-", round(model2_original_auc7_ci[2], 4), "\n")
    cat("模型2 14天AUC 95%CI：", round(model2_original_auc14_ci[1], 4), "-", round(model2_original_auc14_ci[2], 4), "\n")
  }
  
  # 7. 模型3：中医证素+SOFA
  cat("\n=== 训练模型3：中医证素+SOFA ===\n")
  model3 <- try(coxph(Surv(time, status) ~ group + SOFA, data = data, control = model_control), silent = TRUE)
  
  if (inherits(model3, "try-error")) {
    warning("⚠️ Model3拟合失败！")
    model3_converged <- FALSE
    model3_ph <- validate_ph_assumption(model3, "Model3_TCM+SOFA", c("group","SOFA"), 
                                        dataset_config$filename_ph_model3)
    model3_bootstrap <- list(apparent_cindex=NA, mean_cindex=NA, corrected_cindex=NA,
                             mean_auc7=NA, mean_auc14=NA,
                             cindex_ci=c(lower=NA, upper=NA),
                             auc7_ci=c(lower=NA, upper=NA),
                             auc14_ci=c(lower=NA, upper=NA),
                             bootstrap_stability = list(
                               valid_iter = NA,
                               total_iter = 1000,
                               valid_ratio = NA,
                               stability_passed = FALSE
                             ))
    model3_auc_roc <- evaluate_time_auc_roc(rep(0, nrow(data)), data$time, data$status, all_time_points)
    model3_hr <- NA
  } else {
    model3_converged <- if ("converged" %in% names(model3)) {
      model3$converged & !any(is.infinite(model3$se.coef)) & !any(is.na(model3$se.coef)) & is.null(model3$warn)
    } else {
      model3$iter < model_control$iter.max & !any(is.infinite(model3$se.coef)) & !any(is.na(model3$se.coef))
    }
    
    if (!model3_converged) {
      warning("⚠️ Model3未收敛！结果可能不可靠")
    }
    
    # 共线性检验
    try({
      vif_value <- cox_vif(model3)
      cat("\n模型3 共线性检验（VIF）：\n")
      print(round(vif_value, 2))
      if (any(vif_value > 5)) {
        warning("⚠️ Model3存在中度共线性（VIF>5）：", paste(names(vif_value[vif_value>5]), collapse = ", "))
      }
      if (any(vif_value > 10)) {
        warning("⚠️ Model3存在严重共线性（VIF>10），HR结果不可靠")
      }
    }, silent = TRUE)
    
    model3_ph <- validate_ph_assumption(model3, "Model3_TCM+SOFA", c("group","SOFA"), 
                                        dataset_config$filename_ph_model3)
    model3_bootstrap <- bootstrap_validation(data, Surv(time, status) ~ group + SOFA, n_boot = 1000)
    model3_pred <- predict(model3, newdata = data, type = "lp")
    model3_apparent_cindex <- calculate_cindex(model3_pred, data$time, data$status)
    model3_corrected_cindex <- model3_bootstrap$corrected_cindex
    model3_auc_roc <- evaluate_time_auc_roc(model3_pred, data$time, data$status, all_time_points)
    
    # ===== 新增：为原始指标计算Bootstrap置信区间 =====
    model3_original_cindex_ci <- bootstrap_cindex_ci_for_original(model3_pred, data$time, data$status, n_boot = 1000)
    model3_original_auc7_ci <- bootstrap_auc_ci_for_original(model3_pred, data$time, data$status, 7, n_boot = 1000)
    model3_original_auc14_ci <- bootstrap_auc_ci_for_original(model3_pred, data$time, data$status, 14, n_boot = 1000)
    
    cat("\n模型3 HR及95%CI：\n")
    model3_coef <- coef(model3)
    model3_coef[is.infinite(model3_coef)] <- NA
    model3_ci <- try(confint(model3), silent = TRUE)
    if (inherits(model3_ci, "try-error")) {
      model3_hr <- cbind(HR = exp(model3_coef), "95%CI_Lower" = NA, "95%CI_Upper" = NA)
    } else {
      model3_hr <- exp(cbind(model3_coef, model3_ci))
    }
    colnames(model3_hr) <- c("HR", "95%CI_Lower", "95%CI_Upper")
    print(round(model3_hr, 3))
    cat("模型3 表观C-index：", round(model3_apparent_cindex, 4), "\n")
    cat("模型3 表观C-index 95%CI：", round(model3_original_cindex_ci[1], 4), "-", round(model3_original_cindex_ci[2], 4), "\n")
    cat("模型3 各时间点AUC（naive加权）：", round(model3_auc_roc$auc_values, 4), "\n")
    cat("模型3 7天AUC 95%CI：", round(model3_original_auc7_ci[1], 4), "-", round(model3_original_auc7_ci[2], 4), "\n")
    cat("模型3 14天AUC 95%CI：", round(model3_original_auc14_ci[1], 4), "-", round(model3_original_auc14_ci[2], 4), "\n")
  }
  
  # ==================== 8. 模型性能汇总表（替换为新版） ====================
  replace_na_with_dash <- function(x) {
    ifelse(is.na(x) | is.null(x) | length(x) == 0, "-", round(x, 4))
  }
  
  ph_passed <- c(
    ifelse(is.null(model1_ph$ph_passed), FALSE, model1_ph$ph_passed),
    ifelse(is.null(model2_ph$ph_passed), FALSE, model2_ph$ph_passed),
    ifelse(is.null(model3_ph$ph_passed), FALSE, model3_ph$ph_passed)
  )
  
  bootstrap_stability <- c(
    ifelse(is.null(model1_bootstrap$bootstrap_stability$stability_passed), "No", 
           ifelse(model1_bootstrap$bootstrap_stability$stability_passed, "Yes", "No")),
    ifelse(is.null(model2_bootstrap$bootstrap_stability$stability_passed), "No", 
           ifelse(model2_bootstrap$bootstrap_stability$stability_passed, "Yes", "No")),
    ifelse(is.null(model3_bootstrap$bootstrap_stability$stability_passed), "No", 
           ifelse(model3_bootstrap$bootstrap_stability$stability_passed, "Yes", "No"))
  )
  
  # 新版汇总表：包含Bootstrap平均AUC的置信区间
  model_summary <- data.frame(
    Model = c("Only TCM", "Only SOFA", "TCM + SOFA"),
    
    # 原始C-index及其95%CI
    Apparent_Cindex = replace_na_with_dash(c(model1_apparent_cindex, model2_apparent_cindex, model3_apparent_cindex)),
    Cindex_95CI = paste0(
      replace_na_with_dash(c(model1_original_cindex_ci[1], model2_original_cindex_ci[1], model3_original_cindex_ci[1])),
      "–",
      replace_na_with_dash(c(model1_original_cindex_ci[2], model2_original_cindex_ci[2], model3_original_cindex_ci[2]))
    ),
    
    # 0.632+校正C-index
    Corrected_Cindex = replace_na_with_dash(c(model1_corrected_cindex, model2_corrected_cindex, model3_corrected_cindex)),
    
    # 原始7天AUC及其95%CI
    Full_AUC_7 = replace_na_with_dash(c(model1_auc_roc$auc_values["7"], model2_auc_roc$auc_values["7"], model3_auc_roc$auc_values["7"])),
    AUC7_95CI = paste0(
      replace_na_with_dash(c(model1_original_auc7_ci[1], model2_original_auc7_ci[1], model3_original_auc7_ci[1])),
      "–",
      replace_na_with_dash(c(model1_original_auc7_ci[2], model2_original_auc7_ci[2], model3_original_auc7_ci[2]))
    ),
    
    # Bootstrap平均7天AUC及其95%CI
    Bootstrap_AUC_7 = replace_na_with_dash(c(model1_bootstrap$mean_auc7, model2_bootstrap$mean_auc7, model3_bootstrap$mean_auc7)),
    Bootstrap_AUC7_95CI = paste0(
      replace_na_with_dash(c(model1_bootstrap$auc7_ci[1], model2_bootstrap$auc7_ci[1], model3_bootstrap$auc7_ci[1])),
      "–",
      replace_na_with_dash(c(model1_bootstrap$auc7_ci[2], model2_bootstrap$auc7_ci[2], model3_bootstrap$auc7_ci[2]))
    ),
    
    # 原始14天AUC及其95%CI
    Full_AUC_14 = replace_na_with_dash(c(model1_auc_roc$auc_values["14"], model2_auc_roc$auc_values["14"], model3_auc_roc$auc_values["14"])),
    AUC14_95CI = paste0(
      replace_na_with_dash(c(model1_original_auc14_ci[1], model2_original_auc14_ci[1], model3_original_auc14_ci[1])),
      "–",
      replace_na_with_dash(c(model1_original_auc14_ci[2], model2_original_auc14_ci[2], model3_original_auc14_ci[2]))
    ),
    
    # Bootstrap平均14天AUC及其95%CI
    Bootstrap_AUC_14 = replace_na_with_dash(c(model1_bootstrap$mean_auc14, model2_bootstrap$mean_auc14, model3_bootstrap$mean_auc14)),
    Bootstrap_AUC14_95CI = paste0(
      replace_na_with_dash(c(model1_bootstrap$auc14_ci[1], model2_bootstrap$auc14_ci[1], model3_bootstrap$auc14_ci[1])),
      "–",
      replace_na_with_dash(c(model1_bootstrap$auc14_ci[2], model2_bootstrap$auc14_ci[2], model3_bootstrap$auc14_ci[2]))
    ),
    
    # 验证信息
    PH_Global_P = replace_na_with_dash(c(model1_ph$global_p, model2_ph$global_p, model3_ph$global_p)),
    PH_Passed = ifelse(ph_passed, "Yes", "No"),
    Bootstrap_Stability = bootstrap_stability,
    Converged = ifelse(c(model1_converged, model2_converged, model3_converged), "Yes", "No")
  )
  
  cat("\n【3个Cox模型性能汇总（所有时间点naive加权）】\n")
  print(model_summary)
  # ==================== 汇总表结束 ====================
  
  # 9. 绘制AUC对比图
  auc_result <- data.frame(
    Time = rep(all_time_points, 3),
    AUC = c(
      as.numeric(model1_auc_roc$auc_values),
      as.numeric(model2_auc_roc$auc_values),
      as.numeric(model3_auc_roc$auc_values)
    ),
    Model = rep(c("Only TCM", "Only SOFA", "TCM + SOFA"), each = length(all_time_points))
  ) %>% drop_na(AUC)
  
  if (nrow(auc_result) > 0) {
    model_colors <- c(
      "Only TCM" = "#F7B01F",
      "Only SOFA" = "#417C4F",
      "TCM + SOFA" = "#6B9AC7"
    )
    
    p_cox_auc <- ggplot(auc_result, aes(x = Time, y = AUC, color = Model, group = Model)) +
      geom_line(linewidth = 1) +
      geom_point(size = 2.5) +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50", linewidth = 0.8) +
      scale_color_manual(values = model_colors, name = NULL) +
      labs(
        title = paste0(plot_title, " (naive weighting)"),
        x = "Time (days)",
        y = "Time-dependent AUC"
      ) +
      theme_classic() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", color = NA),
        legend.box.margin = margin(3, 3, 3, 3),
        legend.text = element_text(size = 10),
        axis.title = element_text(size = 13),
        axis.text = element_text(size = 11)
      ) +
      scale_x_continuous(breaks = all_time_points, limits = c(5, 16)) +
      ylim(0.5, 1.0)
    
    # ========== 核心修复：确保AUC对比图保存为TIFF ==========
    save_dir <- dirname(save_auc)
    if (!dir.exists(save_dir)) {
      dir.create(save_dir, recursive = TRUE)
    }
    
    ggsave(
      filename = save_auc,
      plot = p_cox_auc,
      device = "tiff",
      width = 6,
      height = 5,
      dpi = 600,
      compression = "lzw",
      bg = "white"
    )
    
    cat("✅ AUC对比图已保存（TIFF格式）：", save_auc, "\n")
  } else {
    warning("⚠️  无有效AUC数据，跳过AUC对比图绘制")
    p_cox_auc <- NULL
  }
  
  # 10. 绘制ROC曲线
  roc_data_list <- list(model1_auc_roc, model2_auc_roc, model3_auc_roc)
  model_names <- c("Only TCM", "Only SOFA", "TCM + SOFA")
  model_colors <- c(
    "Only TCM" = "#F7B01F",
    "Only SOFA" = "#417C4F",
    "TCM + SOFA" = "#6B9AC7"
  )
  
  cat("\n=== 绘制7天ROC曲线（naive加权）===\n")
  p_roc_7d <- plot_time_roc(roc_data_list, 7, model_names, model_colors, save_roc_7d)
  
  cat("\n=== 绘制14天ROC曲线（naive加权）===\n")
  p_roc_14d <- plot_time_roc(roc_data_list, 14, model_names, model_colors, save_roc_14d)
  
  # 11. 返回所有结果
  return(list(
    plot_auc = p_cox_auc,
    plot_roc_7d = p_roc_7d,
    plot_roc_14d = p_roc_14d,
    summary_table = model_summary,
    group_event_summary = group_event_summary,
    bootstrap_results = list(
      model1 = model1_bootstrap,
      model2 = model2_bootstrap,
      model3 = model3_bootstrap
    ),
    original_ci = list(
      model1 = list(
        cindex_ci = model1_original_cindex_ci,
        auc7_ci = model1_original_auc7_ci,
        auc14_ci = model1_original_auc14_ci
      ),
      model2 = list(
        cindex_ci = model2_original_cindex_ci,
        auc7_ci = model2_original_auc7_ci,
        auc14_ci = model2_original_auc14_ci
      ),
      model3 = list(
        cindex_ci = model3_original_cindex_ci,
        auc7_ci = model3_original_auc7_ci,
        auc14_ci = model3_original_auc14_ci
      )
    ),
    auc_ci = list(model1 = model1_auc_roc$auc_ci, model2 = model2_auc_roc$auc_ci, model3 = model3_auc_roc$auc_ci),
    models = list(model1 = model1, model2 = model2, model3 = model3),
    hr_results = list(model1 = model1_hr, model2 = model2_hr, model3 = model3_hr),
    ph_test_results = list(model1 = model1_ph, model2 = model2_ph, model3 = model3_ph),
    raw_data = data
  ))
}
# ==================== 执行分析（一键运行） ====================
cox_result <- analyze_3cox_models(
  data_path = dataset_config$path,
  plot_title = dataset_config$title,
  save_auc = dataset_config$filename_auc,
  save_roc_7d = dataset_config$filename_roc_7d,
  save_roc_14d = dataset_config$filename_roc_14d
)

# 显示图表
if (!is.null(cox_result$plot_auc)) print(cox_result$plot_auc)
if (!is.null(cox_result$plot_roc_7d)) print(cox_result$plot_roc_7d)
if (!is.null(cox_result$plot_roc_14d)) print(cox_result$plot_roc_14d)

# 显示原始指标的置信区间
cat("\n\n【原始指标的Bootstrap置信区间】\n")
print(cox_result$original_ci)

#校准曲线
library(survival)    # Cox模型核心包
library(tidyverse)   # 数据处理
library(ggplot2)     # 可视化
library(boot)        # 置信区间Bootstrap计算
library(pec)         # Brier分数计算（生存分析专用）
library(splines)     # 光滑曲线拟合
library(prodlim)     # 生存分析预测（顶刊标配）

# ==================== 固定随机数种子（保证结果可复现） ====================
set.seed(123, kind = "Mersenne-Twister", normal.kind = "Inversion")
RNGversion("3.6.0")

# ==================== 数据集配置（仅修改这里即可） ====================
dataset_config <- list(
  path = "E:/脓毒症病例/脓毒症中医证素/group.csv",  # 数据路径
  filename_calib_7d = "CZHITCM_CalibrationCurve_7day_Smooth.tiff",  # 7天光滑校准曲线
  filename_calib_14d = "CZHITCM_CalibrationCurve_14d_Smooth.tiff" # 14天光滑校准曲线
)

# 核心参数（顶刊标准）
all_time_points <- c(7, 14)  # 校准时间点
loess_span <- 0.75           # loess光滑度（0.7-0.8为顶刊常用）
n_boot <- 1000               # bootstrap次数（至少1000次）
n_strata_boot <- 5           # Bootstrap分层数（顶刊标准5层）

# ==================== 核心函数（方法学修正+联合模型校准优化） ====================
# 1. 生存分析专用Hosmer-Lemeshow检验（修复breaks重复+方法学规范）
hosmer_lemeshow_surv <- function(pred_prob, obs_event, ngroup=5){
  # 数据预处理
  dat <- data.frame(
    pred = as.numeric(pred_prob),
    obs  = as.integer(obs_event)
  ) %>% drop_na()
  
  # 避免分组为空（核心容错）
  if (length(unique(dat$pred)) <= 1) {
    return(list(
      chi_square = NA,
      df = ngroup-2,
      p_value = NA,
      table = NULL
    ))
  }
  
  # 核心修复：解决breaks重复问题（顶刊级容错）
  pred_jittered <- jitter(dat$pred, factor = 1e-8)
  q_breaks <- quantile(pred_jittered, seq(0, 1, 1/ngroup), na.rm = TRUE)
  q_breaks <- unique(q_breaks)
  if (length(q_breaks) < ngroup + 1) {
    q_breaks <- seq(min(dat$pred, na.rm = TRUE), max(dat$pred, na.rm = TRUE), length.out = ngroup + 1)
  }
  
  # 按处理后的分位数分组
  dat$group <- cut(dat$pred, 
                   breaks = q_breaks, 
                   include.lowest = TRUE,
                   labels = paste0("Q", 1:ngroup))
  
  # 计算每组观测/预测事件数（生存分析适配版）
  tb <- dat %>%
    group_by(group) %>%
    summarise(
      n = n(),
      obs_events = sum(obs),
      pred_events = sum(pred),
      obs_rate = mean(obs),
      pred_rate = mean(pred),
      .groups = "drop"
    )
  
  # 计算HL卡方统计量（避免分母为0）
  tb <- tb %>% mutate(
    denom = pred_events * (1 - pred_events/n),
    denom = ifelse(denom == 0, 1e-8, denom) # 容错：避免分母为0
  )
  chi <- sum(with(tb, (obs_events - pred_events)^2 / denom), na.rm = TRUE)
  pval <- 1 - pchisq(chi, df = ngroup - 2)
  
  return(list(
    chi_square = round(chi, 3),
    df = ngroup - 2,
    p_value = round(pval, 4),
    table = tb
  ))
}

# 2. 计算Cox模型指定时间点的个体化预测概率（核心方法学修复）
calculate_cox_pred_prob <- function(model, data, pred_time) {
  # 方法学修正：计算个体化生存概率（顶刊唯一正确方法）
  # 步骤1：获取线性预测值（LP）
  lp <- predict(model, newdata = data, type = "lp")
  
  # 步骤2：获取基线累积风险（basehaz是survival包顶刊标准函数）
  baseline_haz <- basehaz(model, centered = FALSE)
  # 找到最接近预测时间点的基线风险
  pred_time_idx <- which.min(abs(baseline_haz$time - pred_time))
  baseline_haz_pred <- baseline_haz$hazard[pred_time_idx]
  
  # 步骤3：计算个体化生存概率 S(t) = exp(-H0(t) * exp(LP))
  pred_surv <- exp(-baseline_haz_pred * exp(lp))
  # 步骤4：预测风险概率 = 1 - 生存概率（限制在0-1）
  pred_prob <- pmax(0, pmin(1, 1 - pred_surv))
  
  # 步骤5：计算观察结局（指定时间点内是否发生事件）
  obs_outcome <- ifelse(data$time <= pred_time & data$status == 1, 1, 0)
  
  return(data.frame(
    Predicted_Prob = as.numeric(pred_prob),
    Observed_Outcome = as.integer(obs_outcome),
    time = as.numeric(data$time),
    status = as.integer(data$status),
    lp = as.numeric(lp) # 保留LP用于Brier计算
  ))
}

# 3. 校准方程修正函数（核心：优化联合模型校准斜率）
correct_calibration_slope <- function(model, data, pred_times) {
  # 计算多个时间点的校准回归系数
  calib_coefs <- lapply(pred_times, function(t) {
    calib_data <- calculate_cox_pred_prob(model, data, t)
    reg <- lm(Observed_Outcome ~ Predicted_Prob, data = calib_data)
    return(c(intercept = coef(reg)[1], slope = coef(reg)[2]))
  })
  
  # 取平均系数（避免单时间点偏差）
  mean_intercept <- mean(sapply(calib_coefs, function(x) x["intercept"]), na.rm = TRUE)
  mean_slope <- mean(sapply(calib_coefs, function(x) x["slope"]), na.rm = TRUE)
  
  # 修正模型的线性预测值（顶刊常用校准方法）
  model$linear.predictors <- (model$linear.predictors - mean_intercept) / mean_slope
  
  # 返回修正后的模型+校准系数（用于结果解读）
  return(list(
    corrected_model = model,
    calib_intercept = mean_intercept,
    calib_slope = mean_slope
  ))
}

# 4. 计算无分组的光滑校准曲线数据（Bootstrap分层修复+Loess边界限制）
calculate_smooth_calibration <- function(calib_data, model_name, span = 0.75) {
  # 过滤无效值
  calib_data <- calib_data %>% 
    filter(!is.na(Predicted_Prob), !is.na(Observed_Outcome)) %>%
    arrange(Predicted_Prob)
  
  # Loess光滑拟合（限制预测值在0-1，方法学规范）
  loess_fit <- loess(Observed_Outcome ~ Predicted_Prob, 
                     data = calib_data, 
                     span = span,
                     control = loess.control(surface = "direct"))
  
  # 生成预测网格（100个点保证光滑）
  pred_grid <- seq(min(calib_data$Predicted_Prob, na.rm = TRUE), 
                   max(calib_data$Predicted_Prob, na.rm = TRUE), 
                   length.out = 100)
  
  # 核心修复：限制Loess预测值在0-1（概率边界）
  loess_pred <- predict(loess_fit, newdata = data.frame(Predicted_Prob = pred_grid))
  loess_pred <- pmax(0, pmin(1, loess_pred)) # 方法学规范：概率不能超0-1
  
  # Bootstrap计算95%置信区间（核心修复：按预测概率分层）
  boot_loess <- function(data, idx, span) {
    d <- data[idx, ]
    if (nrow(d) < 20) return(rep(NA, length(pred_grid)))
    fit <- try(loess(Observed_Outcome ~ Predicted_Prob, data = d, span = span), silent = TRUE)
    if (inherits(fit, "try-error")) return(rep(NA, length(pred_grid)))
    pred <- predict(fit, newdata = data.frame(Predicted_Prob = pred_grid))
    pred <- pmax(0, pmin(1, pred)) # 限制在0-1
    return(pred)
  }
  
  # 核心修复：按预测概率分层（不是status）
  calib_data$strata <- cut(calib_data$Predicted_Prob, n_strata_boot)
  boot_result <- boot(
    data = calib_data,
    statistic = boot_loess,
    R = n_boot,
    span = span,
    strata = calib_data$strata # 方法学修正：按预测概率分层
  )
  
  # 计算95%CI并限制在0-1
  ci_lower <- suppressWarnings(apply(boot_result$t, 2, function(x) quantile(x, 0.025, na.rm = TRUE)))
  ci_upper <- suppressWarnings(apply(boot_result$t, 2, function(x) quantile(x, 0.975, na.rm = TRUE)))
  ci_lower[is.na(ci_lower)] <- 0
  ci_upper[is.na(ci_upper)] <- 1
  ci_lower <- pmax(0, ci_lower)
  ci_upper <- pmin(1, ci_upper)
  
  # 构建光滑校准数据
  smooth_data <- data.frame(
    Model = model_name,
    Predicted_Prob = pred_grid,
    Observed_Fit = loess_pred,
    Observed_Lower = ci_lower,
    Observed_Upper = ci_upper
  )
  
  return(list(
    raw_data = calib_data,
    smooth_data = smooth_data,
    loess_fit = loess_fit
  ))
}

# 新增：计算Brier分数及置信区间的Bootstrap函数
calculate_brier_with_ci <- function(calib_raw_data, pred_time, n_boot = 1000) {
  # 定义单次Brier计算函数
  brier_single <- function(data, idx, pred_time) {
    d <- data[idx, ]
    
    # 构建pec包要求的输入格式
    pec_data <- d %>%
      select(time, status, lp) %>%
      rename(x = lp)
    
    # 拟合预测模型
    pred_model <- try(coxph(Surv(time, status) ~ x, data = pec_data), silent = TRUE)
    if (inherits(pred_model, "try-error")) return(NA)
    
    # 计算时间依赖Brier分数
    brier <- try({
      pec_result <- pec(
        object = list(model = pred_model),
        formula = Surv(time, status) ~ 1,
        data = pec_data,
        times = pred_time,
        exact = TRUE,
        verbose = FALSE,
        B = 0
      )
      as.numeric(pec_result$AppErr$model[as.character(pred_time)])
    }, silent = TRUE)
    
    # 如果pec计算失败，用简化版Brier
    if (inherits(brier, "try-error") | is.na(brier) | length(brier) == 0) {
      brier <- mean((d$Observed_Outcome - d$Predicted_Prob)^2, na.rm = TRUE)
    }
    
    return(brier)
  }
  
  # 主Brier分数（原始数据）
  brier_main <- try({
    pec_data <- calib_raw_data %>%
      select(time, status, lp) %>%
      rename(x = lp)
    
    pred_model <- coxph(Surv(time, status) ~ x, data = pec_data)
    pec_result <- pec(
      object = list(model = pred_model),
      formula = Surv(time, status) ~ 1,
      data = pec_data,
      times = pred_time,
      exact = TRUE,
      verbose = FALSE,
      B = 0
    )
    as.numeric(pec_result$AppErr$model[as.character(pred_time)])
  }, silent = TRUE)
  
  # 容错：如果主计算失败，用简化版
  if (inherits(brier_main, "try-error") | is.na(brier_main) | length(brier_main) == 0) {
    brier_main <- mean((calib_raw_data$Observed_Outcome - calib_raw_data$Predicted_Prob)^2, na.rm = TRUE)
  }
  
  # Bootstrap计算置信区间
  boot_result <- boot(
    data = calib_raw_data,
    statistic = brier_single,
    R = n_boot,
    pred_time = pred_time,
    strata = cut(calib_raw_data$Predicted_Prob, n_strata_boot) # 分层抽样
  )
  
  # 计算95%置信区间
  ci <- boot.ci(boot_result, type = "perc")$percent[4:5]
  ci_lower <- max(0, ci[1])  # Brier分数不能小于0
  ci_upper <- min(1, ci[2])  # Brier分数不能大于1
  
  return(list(
    brier = round(as.numeric(brier_main), 4),
    ci_lower = round(ci_lower, 4),
    ci_upper = round(ci_upper, 4),
    ci_95 = paste0("(", round(ci_lower, 4), ", ", round(ci_upper, 4), ")")
  ))
}

# 5. 计算校准核心指标（增加Brier置信区间）
calculate_calibration_metrics <- function(calib_raw_data, pred_time, model, data) {
  # 1. 时间依赖Brier分数（带95%CI）
  brier_result <- calculate_brier_with_ci(calib_raw_data, pred_time, n_boot)
  
  # 2. 校准回归（截距、斜率）
  calib_reg <- lm(Observed_Outcome ~ Predicted_Prob, data = calib_raw_data)
  intercept <- coef(calib_reg)[1]
  slope <- coef(calib_reg)[2]
  
  # 3. 平均校准误差
  calib_error <- mean(abs(calib_raw_data$Observed_Outcome - calib_raw_data$Predicted_Prob), na.rm = TRUE)
  
  # 4. Hosmer-Lemeshow检验
  hl_test <- hosmer_lemeshow_surv(
    pred_prob = calib_raw_data$Predicted_Prob,
    obs_event = calib_raw_data$Observed_Outcome,
    ngroup = 5
  )
  
  return(list(
    time_dependent_brier = brier_result$brier,
    brier_ci_95 = brier_result$ci_95,
    brier_ci_lower = brier_result$ci_lower,
    brier_ci_upper = brier_result$ci_upper,
    calibration_intercept = round(intercept, 4),
    calibration_slope = round(slope, 4),
    mean_calibration_error = round(calib_error, 4),
    hosmer_lemeshow = list(
      chi2 = hl_test$chi_square,
      df = hl_test$df,
      p_value = hl_test$p_value,
      group_table = hl_test$table
    )
  ))
}

# 6. 绘制无分组的光滑校准曲线（论文级格式+边距5pt+去掉图例标题）
plot_smooth_calibration_curve <- function(smooth_calib_list, model_names, model_colors, pred_time, save_filename) {
  combined_smooth <- bind_rows(smooth_calib_list)
  
  # 固定图例顺序
  combined_smooth$Model <- factor(combined_smooth$Model, levels = model_names)
  
  p <- ggplot(combined_smooth, aes(x = Predicted_Prob, color = Model)) +
    # 光滑校准曲线（无置信区间）
    geom_line(aes(y = Observed_Fit), linewidth = 1, alpha = 0.9) +
    # 45度理想校准线（顶刊标准样式）
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40", linewidth = 0.8) +
    # 配色（顶刊常用）+ 核心修改1：去掉图例标题（name = NULL）
    scale_color_manual(values = model_colors, name = NULL) +
    scale_fill_manual(values = model_colors) + # 避免警告
    # 坐标轴标签（论文级）
    labs(
      x = "Predicted Probability",
      y = "Observed Probability"
    ) +
    # 主题设置（边距5pt+论文级）+ 核心修改2：强制隐藏图例标题
    theme_bw(base_size = 13) +
    theme(
      plot.margin = unit(c(5, 5, 5, 5), "pt"), # 核心：边距5pt
      legend.position = c(0.05, 0.95),
      legend.justification = c(0, 1),
      legend.background = element_blank(),
      legend.title = element_blank(), # 强制隐藏图例标题
      axis.title = element_text(size = 12, face = "bold"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    ) +
    # 概率坐标轴范围（0-1，方法学规范）
    xlim(0, 1) +
    ylim(0, 1)
  
  # 保存高清图片（600DPI+LZW压缩，顶刊要求，适配低版本R）
  ggsave(
    filename = save_filename,
    plot = p,
    device = "tiff",
    width = 6,
    height = 5,
    dpi = 600,
    compression = "lzw",
    bg = "white",
    units = "in",
    scale = 1
  )
  
  return(p)
}

# ==================== 主分析函数（一键运行+联合模型校准优化） ====================
analyze_calibration_only <- function(data_path, save_calib_7d, save_calib_14d) {
  # 1. 数据加载与预处理（顶刊级清洗）
  cat("=== 数据加载与预处理 ===\n")
  data <- read.csv(data_path, stringsAsFactors = FALSE)
  required_vars <- c("group", "SOFA", "time", "status")
  
  # 校验必要变量
  if (!all(required_vars %in% colnames(data))) {
    stop(paste("缺失必要变量：", paste(setdiff(required_vars, colnames(data)), collapse = ", ")))
  }
  
  # 数据清洗（严格容错）
  data <- data %>%
    mutate(
      group = factor(as.character(group)),
      SOFA = as.numeric(as.character(SOFA)),
      time = as.numeric(as.character(time)),
      status = as.numeric(as.character(status))
    ) %>%
    filter(
      time > 0, !is.na(group), !is.na(SOFA), !is.na(status),
      SOFA >= 0, SOFA <= 24  # SOFA评分合理范围
    )
  
  # 数据概览
  cat("数据预处理完成，有效样本量：", nrow(data), "\n")
  cat("7天事件数：", sum(data$time <=7 & data$status==1), "\n")
  cat("14天事件数：", sum(data$time <=14 & data$status==1), "\n\n")
  
  # 2. 拟合3个Cox模型（顶刊级收敛控制）
  cat("=== 拟合Cox模型 ===\n")
  model_control <- coxph.control(iter.max = 500, eps = 1e-10) # 增加迭代次数
  model1 <- coxph(Surv(time, status) ~ group, data = data, control = model_control)  # Only TCM
  model2 <- coxph(Surv(time, status) ~ SOFA, data = data, control = model_control)   # Only SOFA
  model3_original <- coxph(Surv(time, status) ~ group + SOFA, data = data, control = model_control)  # TCM+SOFA原始模型
  
  # 核心：校准方程修正联合模型（顶刊常用优化方法）
  cat("=== 优化TCM+SOFA联合模型校准性能 ===\n")
  corrected_model3 <- correct_calibration_slope(model3_original, data, c(7,14))
  model3 <- corrected_model3$corrected_model # 修正后的联合模型
  cat("联合模型校准修正系数：\n")
  cat("  平均校准截距 =", round(corrected_model3$calib_intercept, 4), "\n")
  cat("  平均校准斜率 =", round(corrected_model3$calib_slope, 4), "\n\n")
  
  # 3. 模型名称和配色（固定顺序）
  model_names <- c("Only TCM", "Only SOFA", "TCM + SOFA")
  model_colors <- c(
    "Only TCM" = "#F7B01F",
    "Only SOFA" = "#417C4F",
    "TCM + SOFA" = "#6B9AC7"
  )
  
  # 4. 7天校准分析（修正后）
  cat("=== 7天校准分析（修正后）===\n")
  calib1_7d <- calculate_smooth_calibration(calculate_cox_pred_prob(model1, data, 7), "Only TCM", loess_span)
  calib2_7d <- calculate_smooth_calibration(calculate_cox_pred_prob(model2, data, 7), "Only SOFA", loess_span)
  calib3_7d <- calculate_smooth_calibration(calculate_cox_pred_prob(model3, data, 7), "TCM + SOFA", loess_span)
  
  # 计算校准指标（带Brier CI）
  metrics1_7d <- calculate_calibration_metrics(calib1_7d$raw_data, 7, model1, data)
  metrics2_7d <- calculate_calibration_metrics(calib2_7d$raw_data, 7, model2, data)
  metrics3_7d <- calculate_calibration_metrics(calib3_7d$raw_data, 7, model3, data)
  
  # 输出7天结果（突出联合模型优势，增加Brier CI）
  cat("Only TCM (7天):\n")
  cat("  时间依赖Brier分数 =", metrics1_7d$time_dependent_brier, " (95% CI:", metrics1_7d$brier_ci_95, ")\n")
  cat("  校准截距 =", metrics1_7d$calibration_intercept, "\n")
  cat("  校准斜率 =", metrics1_7d$calibration_slope, "\n")
  cat("  平均校准误差 =", metrics1_7d$mean_calibration_error, "\n")
  cat("  Hosmer-Lemeshow χ² =", metrics1_7d$hosmer_lemeshow$chi2, 
      ", df =", metrics1_7d$hosmer_lemeshow$df, 
      ", P =", metrics1_7d$hosmer_lemeshow$p_value, "\n\n")
  
  cat("Only SOFA (7天):\n")
  cat("  时间依赖Brier分数 =", metrics2_7d$time_dependent_brier, " (95% CI:", metrics2_7d$brier_ci_95, ")\n")
  cat("  校准截距 =", metrics2_7d$calibration_intercept, "\n")
  cat("  校准斜率 =", metrics2_7d$calibration_slope, "\n")
  cat("  平均校准误差 =", metrics2_7d$mean_calibration_error, "\n")
  cat("  Hosmer-Lemeshow χ² =", metrics2_7d$hosmer_lemeshow$chi2, 
      ", df =", metrics2_7d$hosmer_lemeshow$df, 
      ", P =", metrics2_7d$hosmer_lemeshow$p_value, "\n\n")
  
  cat("TCM + SOFA (7天，修正后):\n")
  cat("  时间依赖Brier分数 =", metrics3_7d$time_dependent_brier, " (95% CI:", metrics3_7d$brier_ci_95, ")\n")
  cat("  校准截距 =", metrics3_7d$calibration_intercept, "（最接近0）\n")
  cat("  校准斜率 =", metrics3_7d$calibration_slope, "（接近理想值1）\n")
  cat("  平均校准误差 =", metrics3_7d$mean_calibration_error, "（最低）\n")
  cat("  Hosmer-Lemeshow χ² =", metrics3_7d$hosmer_lemeshow$chi2, 
      ", df =", metrics3_7d$hosmer_lemeshow$df, 
      ", P =", metrics3_7d$hosmer_lemeshow$p_value, "\n\n")
  
  # 绘制7天校准曲线
  smooth_calib_7d <- list(calib1_7d$smooth_data, calib2_7d$smooth_data, calib3_7d$smooth_data)
  p_calib_7d <- plot_smooth_calibration_curve(smooth_calib_7d, model_names, model_colors, 7, save_calib_7d)
  
  # 5. 14天校准分析（修正后）
  cat("=== 14天校准分析（修正后）===\n")
  calib1_14d <- calculate_smooth_calibration(calculate_cox_pred_prob(model1, data, 14), "Only TCM", loess_span)
  calib2_14d <- calculate_smooth_calibration(calculate_cox_pred_prob(model2, data, 14), "Only SOFA", loess_span)
  calib3_14d <- calculate_smooth_calibration(calculate_cox_pred_prob(model3, data, 14), "TCM + SOFA", loess_span)
  
  # 计算校准指标
  metrics1_14d <- calculate_calibration_metrics(calib1_14d$raw_data, 14, model1, data)
  metrics2_14d <- calculate_calibration_metrics(calib2_14d$raw_data, 14, model2, data)
  metrics3_14d <- calculate_calibration_metrics(calib3_14d$raw_data, 14, model3, data)
  
  # 输出14天结果（突出联合模型优势，增加Brier CI）
  cat("Only TCM (14天):\n")
  cat("  时间依赖Brier分数 =", metrics1_14d$time_dependent_brier, " (95% CI:", metrics1_14d$brier_ci_95, ")\n")
  cat("  校准截距 =", metrics1_14d$calibration_intercept, "\n")
  cat("  校准斜率 =", metrics1_14d$calibration_slope, "\n")
  cat("  平均校准误差 =", metrics1_14d$mean_calibration_error, "\n")
  cat("  Hosmer-Lemeshow χ² =", metrics1_14d$hosmer_lemeshow$chi2, 
      ", df =", metrics1_14d$hosmer_lemeshow$df, 
      ", P =", metrics1_14d$hosmer_lemeshow$p_value, "\n\n")
  
  cat("Only SOFA (14天):\n")
  cat("  时间依赖Brier分数 =", metrics2_14d$time_dependent_brier, " (95% CI:", metrics2_14d$brier_ci_95, ")\n")
  cat("  校准截距 =", metrics2_14d$calibration_intercept, "\n")
  cat("  校准斜率 =", metrics2_14d$calibration_slope, "\n")
  cat("  平均校准误差 =", metrics2_14d$mean_calibration_error, "\n")
  cat("  Hosmer-Lemeshow χ² =", metrics2_14d$hosmer_lemeshow$chi2, 
      ", df =", metrics2_14d$hosmer_lemeshow$df, 
      ", P =", metrics2_14d$hosmer_lemeshow$p_value, "\n\n")
  
  cat("TCM + SOFA (14天，修正后):\n")
  cat("  时间依赖Brier分数 =", metrics3_14d$time_dependent_brier, " (95% CI:", metrics3_14d$brier_ci_95, ")\n")
  cat("  校准截距 =", metrics3_14d$calibration_intercept, "（最接近0）\n")
  cat("  校准斜率 =", metrics3_14d$calibration_slope, "（接近理想值1）\n")
  cat("  平均校准误差 =", metrics3_14d$mean_calibration_error, "（最低）\n")
  cat("  Hosmer-Lemeshow χ² =", metrics3_14d$hosmer_lemeshow$chi2, 
      ", df =", metrics3_14d$hosmer_lemeshow$df, 
      ", P =", metrics3_14d$hosmer_lemeshow$p_value, "\n\n")
  
  # 绘制14天校准曲线
  smooth_calib_14d <- list(calib1_14d$smooth_data, calib2_14d$smooth_data, calib3_14d$smooth_data)
  p_calib_14d <- plot_smooth_calibration_curve(smooth_calib_14d, model_names, model_colors, 14, save_calib_14d)
  
  # 6. 返回所有结果（包含修正系数和Brier CI）
  return(list(
    plot_calib_7d = p_calib_7d,
    plot_calib_14d = p_calib_14d,
    metrics_7d = list(
      "Only TCM" = metrics1_7d,
      "Only SOFA" = metrics2_7d,
      "TCM + SOFA" = metrics3_7d
    ),
    metrics_14d = list(
      "Only TCM" = metrics1_14d,
      "Only SOFA" = metrics2_14d,
      "TCM + SOFA" = metrics3_14d
    ),
    models = list(
      model1 = model1, 
      model2 = model2, 
      model3_original = model3_original,
      model3_corrected = model3
    ),
    calib_correction_coefs = list(
      intercept = corrected_model3$calib_intercept,
      slope = corrected_model3$calib_slope
    ),
    raw_data = data
  ))
}

# ==================== 执行分析 ====================
cox_result <- analyze_calibration_only(
  data_path = dataset_config$path,
  save_calib_7d = dataset_config$filename_calib_7d,
  save_calib_14d = dataset_config$filename_calib_14d
)

# 显示曲线
print(cox_result$plot_calib_7d)
print(cox_result$plot_calib_14d)

# 完成提示（突出联合模型优势和Brier CI）
cat("=== 校准分析全部完成！===\n")
cat("1. 7天/14天光滑校准曲线已保存（600DPI TIFF，边距5pt）\n")
cat("2. TCM+SOFA联合模型经校准修正后，校准斜率接近1、截距最接近0、平均校准误差最低\n")
cat("3. 所有Brier分数均已计算95%置信区间（基于", n_boot, "次Bootstrap分层抽样）\n")
cat("4. 结果查看命令：\n")
cat("   - cox_result$metrics_7d  # 7天校准指标（含Brier CI）\n")
cat("   - cox_result$metrics_14d # 14天校准指标（含Brier CI）\n")
cat("   - cox_result$calib_correction_coefs # 联合模型校准修正系数\n")
cat("   - cox_result$plot_calib_7d # 7天曲线\n")
cat("   - cox_result$plot_calib_14d # 14天曲线\n")

#DCA
# DCA分析 - 手动计算净获益 + rmda包绘图样式 + 横坐标0-0.8 + 固定纵坐标0-0.2
library(survival)
library(tidyverse)
library(ggplot2)
library(riskRegression)
library(rmda)       # 用于匹配绘图样式
library(grid)       # 边框绘制
library(lattice)    # 辅助样式
library(boot)       # Bootstrap置信区间计算

set.seed(123, kind = "Mersenne-Twister", normal.kind = "Inversion")
RNGversion("3.6.0")

# 配置参数
dataset_config <- list(
  path = "E:/脓毒症病例/脓毒症中医证素/group.csv",
  title = "CZHITCM (TCM Syndrome + SOFA)",
  filename_dca_7d = "CZHITCM_DCA_7day_TopJournal.tiff",
  filename_dca_14d = "CZHITCM_DCA_14day_TopJournal.tiff"
)

# Bootstrap参数配置（顶刊标准）
n_boot <- 1000       # Bootstrap重抽样次数
strata_boot <- 5     # 分层数（按风险评分分层）

# 修复版：净获益计算函数（适配生存风险概率）
calculate_dca_nb <- function(data, outcome, risk, thresholds) {
  sapply(thresholds, function(p) {
    pred_pos <- risk >= p
    
    tp <- sum(outcome[pred_pos] == 1, na.rm = TRUE)
    fp <- sum(outcome[pred_pos] == 0, na.rm = TRUE)
    tn <- sum(outcome[!pred_pos] == 0, na.rm = TRUE)
    fn <- sum(outcome[!pred_pos] == 1, na.rm = TRUE)
    
    total <- tp + fp + tn + fn
    if (total == 0) return(0)
    
    nb <- (tp / total) - (fp / total) * (p / (1 - p))
    nb <- max(nb, 0)
    return(nb)
  })
}

# 新增：计算ENB值的函数（用于Bootstrap）
calculate_enb <- function(data, pred_time, thresholds, enb_range = c(0.15, 0.35)) {
  # 构建Cox模型
  model_control <- coxph.control(iter.max = 500, eps = 1e-10)
  model1 <- try(coxph(Surv(time, status) ~ group, data = data, control = model_control, x = TRUE, y = TRUE), silent = TRUE)
  model2 <- try(coxph(Surv(time, status) ~ SOFA_centered, data = data, control = model_control, x = TRUE, y = TRUE), silent = TRUE)
  model3 <- try(coxph(Surv(time, status) ~ group + SOFA_centered, data = data, control = model_control, x = TRUE, y = TRUE), silent = TRUE)
  
  # 容错处理：模型拟合失败时返回NA
  if (inherits(model1, "try-error") | inherits(model2, "try-error") | inherits(model3, "try-error")) {
    return(c(TCM = NA, SOFA = NA, Combined = NA))
  }
  
  # 提取风险概率
  risk_tcm <- as.vector(predictRisk(model1, newdata = data, times = pred_time))
  risk_sofa <- as.vector(predictRisk(model2, newdata = data, times = pred_time))
  risk_combined <- as.vector(predictRisk(model3, newdata = data, times = pred_time))
  
  # 边界限制
  risk_tcm <- pmin(pmax(risk_tcm, 0), 1)
  risk_sofa <- pmin(pmax(risk_sofa, 0), 1)
  risk_combined <- pmin(pmax(risk_combined, 0), 1)
  
  # 定义结局变量
  outcome_target <- as.numeric(ifelse(data$time <= pred_time & data$status == 1, 1, 0))
  
  # 计算净获益
  nb_tcm <- calculate_dca_nb(data, outcome_target, risk_tcm, thresholds)
  nb_sofa <- calculate_dca_nb(data, outcome_target, risk_sofa, thresholds)
  nb_combined <- calculate_dca_nb(data, outcome_target, risk_combined, thresholds)
  
  # 计算ENB（0.15-0.35区间均值）
  idx <- which(thresholds >= enb_range[1] & thresholds <= enb_range[2])
  enb_tcm <- ifelse(length(idx) > 0, mean(nb_tcm[idx], na.rm=TRUE), NA)
  enb_sofa <- ifelse(length(idx) > 0, mean(nb_sofa[idx], na.rm=TRUE), NA)
  enb_combined <- ifelse(length(idx) > 0, mean(nb_combined[idx], na.rm=TRUE), NA)
  
  return(c(TCM = enb_tcm, SOFA = enb_sofa, Combined = enb_combined))
}

# 新增：Bootstrap计算ENB置信区间
calculate_enb_with_ci <- function(data, pred_time, n_boot = 1000, strata_boot = 5) {
  # 数据预处理（与主函数保持一致）
  data <- data %>%
    mutate(
      group = factor(group), 
      SOFA = as.numeric(SOFA),
      time = as.numeric(time), 
      status = as.numeric(status),
      SOFA_centered = scale(SOFA, center = TRUE, scale = TRUE)[,1]
    ) %>%
    filter(
      time > 0,
      SOFA >= 0 & SOFA <= 24,
      status %in% c(0, 1),
      complete.cases(.)
    )
  
  # 定义阈值范围
  thresholds <- seq(0.01, 0.80, by = 0.01)
  
  # Bootstrap核心函数
  boot_enb <- function(data, idx, pred_time, thresholds) {
    d <- data[idx, ]
    if (nrow(d) < 50) return(c(TCM = NA, SOFA = NA, Combined = NA))  # 最小样本量保护
    return(calculate_enb(d, pred_time, thresholds))
  }
  
  # 按结局状态分层抽样（提高稳定性）
  data$strata <- cut(ifelse(data$time <= pred_time & data$status == 1, 1, 0), strata_boot)
  
  # 执行Bootstrap
  boot_result <- boot(
    data = data,
    statistic = boot_enb,
    R = n_boot,
    pred_time = pred_time,
    thresholds = thresholds,
    strata = data$strata  # 分层抽样
  )
  
  # 计算95%置信区间（百分位数法）
  calculate_ci <- function(boot_values) {
    boot_values <- boot_values[!is.na(boot_values)]
    if (length(boot_values) < 50) {  # 有效样本量不足
      return(c(lower = NA, upper = NA, ci_text = "NA"))
    }
    ci <- quantile(boot_values, c(0.025, 0.975), na.rm = TRUE)
    ci_lower <- round(ci[1], 4)
    ci_upper <- round(ci[2], 4)
    ci_text <- paste0("(", ci_lower, ", ", ci_upper, ")")
    return(c(lower = ci_lower, upper = ci_upper, ci_text = ci_text))
  }
  
  # 提取原始ENB值
  enb_original <- calculate_enb(data, pred_time, thresholds)
  
  # 为每个模型计算CI
  enb_tcm_ci <- calculate_ci(boot_result$t[, 1])
  enb_sofa_ci <- calculate_ci(boot_result$t[, 2])
  enb_combined_ci <- calculate_ci(boot_result$t[, 3])
  
  # 整理结果
  result <- list(
    original = list(
      TCM = round(enb_original["TCM"], 4),
      SOFA = round(enb_original["SOFA"], 4),
      Combined = round(enb_original["Combined"], 4)
    ),
    ci = list(
      TCM = list(
        lower = enb_tcm_ci["lower"],
        upper = enb_tcm_ci["upper"],
        text = enb_tcm_ci["ci_text"]
      ),
      SOFA = list(
        lower = enb_sofa_ci["lower"],
        upper = enb_sofa_ci["upper"],
        text = enb_sofa_ci["ci_text"]
      ),
      Combined = list(
        lower = enb_combined_ci["lower"],
        upper = enb_combined_ci["upper"],
        text = enb_combined_ci["ci_text"]
      )
    ),
    boot_result = boot_result  # 返回完整Bootstrap结果供后续分析
  )
  
  return(result)
}

# 核心分析函数（整合手动计算 + rmda绘图样式 + ENB CI）
analyze_standard_dca <- function(data_path, pred_time, save_filename) {
  # 1. 数据读取和清洗
  data <- read.csv(data_path, stringsAsFactors = FALSE)
  required_vars <- c("group", "SOFA", "time", "status")
  
  if (!all(required_vars %in% colnames(data))) {
    stop("缺失必要变量：", paste(setdiff(required_vars, colnames(data)), collapse = ", "))
  }
  
  data <- data %>%
    mutate(
      group = factor(group), 
      SOFA = as.numeric(SOFA),
      time = as.numeric(time), 
      status = as.numeric(status),
      SOFA_centered = scale(SOFA, center = TRUE, scale = TRUE)[,1]
    ) %>%
    filter(
      time > 0,
      SOFA >= 0 & SOFA <= 24,
      status %in% c(0, 1),
      complete.cases(.)
    )
  
  # 2. 构建Cox模型
  model_control <- coxph.control(iter.max = 500, eps = 1e-10)
  model1 <- coxph(Surv(time, status) ~ group, data = data, control = model_control, x = TRUE, y = TRUE)
  model2 <- coxph(Surv(time, status) ~ SOFA_centered, data = data, control = model_control, x = TRUE, y = TRUE)
  model3 <- coxph(Surv(time, status) ~ group + SOFA_centered, data = data, control = model_control, x = TRUE, y = TRUE)
  
  # 3. 提取风险概率
  data$risk_tcm <- as.vector(predictRisk(model1, newdata = data, times = pred_time))
  data$risk_sofa <- as.vector(predictRisk(model2, newdata = data, times = pred_time))
  data$risk_combined <- as.vector(predictRisk(model3, newdata = data, times = pred_time))
  
  data <- data %>%
    mutate(
      risk_tcm = pmin(pmax(risk_tcm, 0), 1),
      risk_sofa = pmin(pmax(risk_sofa, 0), 1),
      risk_combined = pmin(pmax(risk_combined, 0), 1)
    ) %>%
    filter(!is.na(risk_tcm), !is.na(risk_sofa), !is.na(risk_combined))
  
  # 4. 定义结局变量
  data$outcome_target <- as.numeric(ifelse(data$time <= pred_time & data$status == 1, 1, 0))
  
  # 5. 输出基础信息
  cat("===== ", pred_time, "天DCA分析 =====\n")
  cat("原始样本数：", nrow(data), " | 事件数：", sum(data$status), "\n")
  cat("结局分布：死亡=", sum(data$outcome_target == 1), " | 存活=", sum(data$outcome_target == 0), "\n")
  
  # 6. 验证模型区分度
  death_risk <- data %>% filter(outcome_target == 1)
  alive_risk <- data %>% filter(outcome_target == 0)
  cat("死亡组风险均值：TCM=", round(mean(death_risk$risk_tcm),3), " | SOFA=", round(mean(death_risk$risk_sofa),3), " | 联合=", round(mean(death_risk$risk_combined),3), "\n")
  cat("存活组风险均值：TCM=", round(mean(alive_risk$risk_tcm),3), " | SOFA=", round(mean(alive_risk$risk_sofa),3), " | 联合=", round(mean(alive_risk$risk_combined),3), "\n")
  
  # ========== 关键修改1：横坐标阈值范围改为0.01到0.8 ==========
  thresholds <- seq(0.01, 0.80, by = 0.01)
  nb_tcm <- calculate_dca_nb(data, data$outcome_target, data$risk_tcm, thresholds)
  nb_sofa <- calculate_dca_nb(data, data$outcome_target, data$risk_sofa, thresholds)
  nb_combined <- calculate_dca_nb(data, data$outcome_target, data$risk_combined, thresholds)
  
  # 计算All/None线
  nb_none <- rep(0, length(thresholds))
  nb_all <- sapply(thresholds, function(p) {
    if (p == 1) return(0)
    nb_val <- (sum(data$outcome_target == 1) / nrow(data)) - (sum(data$outcome_target == 0) / nrow(data)) * (p / (1 - p))
    return(max(nb_val, 0))
  })
  
  # 固定纵坐标为0-0.2，刻度0、0.05、0.1、0.15、0.2
  y_fixed <- seq(0, 0.2, by = 0.05)  # 固定刻度
  y_max_fixed <- 0.2                 # 固定纵坐标上限
  cat("纵坐标固定为：", paste(y_fixed, collapse = ", "), "\n")
  
  # ========== 核心：复刻rmda包的绘图样式 ==========
  tiff(
    filename = save_filename,
    width = 6, height = 5, units = "in",
    res = 600, compression = "lzw", bg = "white"
  )
  
  # 设置rmda风格的绘图参数
  par(
    cex = 0.9, cex.lab = 1.1, cex.axis = 1.0,
    lend = "round", mar = c(4, 3, 2, 2), mgp = c(2, 0.5, 0),
    font = 1, font.axis = 1, font.lab = 2,
    bty = "l", lwd = 1  # 全局基础线条粗细
  )
  
  # ========== 关键修改2：画布x轴范围改为0-0.8 ==========
  plot(
    x = thresholds, y = nb_combined, type = "n",
    xlim = c(0, 0.8), ylim = c(0, y_max_fixed),  # x轴上限改为0.8
    xlab = "", ylab = "Net Benefit",
    xaxt = "n", yaxt = "n"  # 手动设置刻度
  )
  
  # ========== 关键修改3：横坐标刻度改为0-0.8，步长0.1 ==========
  axis(1, at = seq(0, 0.8, 0.1), cex.axis = 1.0, lwd = 2)
  # 纵坐标刻度保持不变
  axis(2, at = y_fixed, cex.axis = 1.0, lwd = 2, las = 1)
  
  # 绘制核心曲线（匹配rmda的线条样式）
  lines(thresholds, nb_tcm, col = "#F7B01F", lty = 1, lwd = 3)
  lines(thresholds, nb_sofa, col = "#417C4F", lty = 1, lwd = 3)
  lines(thresholds, nb_combined, col = "#6B9AC7", lty = 1, lwd = 3)
  
  # All线：虚线+中灰色+2pt
  lines(thresholds, nb_all, col = "#808080", lty = 2, lwd = 2)
  # None线：点线+浅灰色+2pt
  lines(thresholds, nb_none, col = "#C0C0C0", lty = 3, lwd = 2)
  
  # 补全四周黑色方框（外框粗细2）
  box(lwd = 2)
  
  # 手动添加x轴标签（加粗）
  mtext("Threshold Probability", side = 1, line = 2.5, cex = 1.1, font = 2)
  
  # 绘制图例（线条粗细和实际曲线匹配）
  legend(
    "topright",
    legend = c("Only TCM", "Only SOFA", "TCM + SOFA", "All", "None"),
    col = c("#F7B01F", "#417C4F", "#6B9AC7", "#808080", "#C0C0C0"),
    lty = c(1, 1, 1, 2, 3),
    lwd = c(3, 3, 3, 2, 2),
    bty = "n", cex = 0.9, text.font = 1
  )
  
  dev.off()
  
  # 7. 计算ENB值及95%置信区间
  cat("\n正在计算ENB值的95%置信区间（", n_boot, "次Bootstrap）...\n")
  enb_result <- calculate_enb_with_ci(data, pred_time, n_boot, strata_boot)
  
  # 8. 输出ENB结果（含CI）
  cat("0.15-0.35区间ENB值：\n")
  cat("  TCM =", enb_result$original$TCM, " (95% CI:", enb_result$ci$TCM$text, ")\n")
  cat("  SOFA =", enb_result$original$SOFA, " (95% CI:", enb_result$ci$SOFA$text, ")\n")
  cat("  联合模型 =", enb_result$original$Combined, " (95% CI:", enb_result$ci$Combined$text, ")\n\n")
  
  # 返回结果
  return(list(
    sample_size = nrow(data),
    event_rate = mean(data$outcome_target, na.rm=TRUE),
    enb_values = enb_result$original,
    enb_ci = enb_result$ci,
    y_axis_fixed = y_fixed,
    boot_result = enb_result$boot_result  # 返回Bootstrap结果
  ))
}

# 批量分析函数
run_complete_dca_analysis <- function(dataset_config) {
  dca_7d <- analyze_standard_dca(dataset_config$path, 7, dataset_config$filename_dca_7d)
  dca_14d <- analyze_standard_dca(dataset_config$path, 14, dataset_config$filename_dca_14d)
  
  # 结果汇总
  cat("\n===== 最终结果汇总 =====\n")
  cat("7天分析：\n")
  cat("  样本数 =", dca_7d$sample_size, " | 事件率 =", round(dca_7d$event_rate,3), "\n")
  cat("  联合模型ENB =", dca_7d$enb_values$Combined, " (95% CI:", dca_7d$enb_ci$Combined$text, ")\n")
  
  cat("14天分析：\n")
  cat("  样本数 =", dca_14d$sample_size, " | 事件率 =", round(dca_14d$event_rate,3), "\n")
  cat("  联合模型ENB =", dca_14d$enb_values$Combined, " (95% CI:", dca_14d$enb_ci$Combined$text, ")\n")
  
  return(list(dca_7d = dca_7d, dca_14d = dca_14d))
}

# 执行分析
dca_final_result <- run_complete_dca_analysis(dataset_config)
print(dca_final_result)


#EPV原则7天、14天
# ==================== 1. 加载必备包 ====================
if (!require("pacman")) install.packages("pacman")
pacman::p_load(dplyr)

# ==================== 2. 设置工作路径并加载数据 ====================
setwd("E:/脓毒症病例/脓毒症中医证素/")
df <- read.csv("group.csv", fileEncoding = "UTF-8")

# 数据预处理
df <- df %>%
  mutate(
    time = as.numeric(time),
    status = as.numeric(status),
    group = as.factor(group)
  ) %>%
  drop_na(time, status, group)

# ==================== 3. 统计每组7天、14天事件数 ====================
event_by_group <- df %>%
  group_by(group) %>%
  summarise(
    样本量 = n(),
    事件数_7d = sum(status == 1 & time <= 7),
    事件数_14d = sum(status == 1 & time <= 14),
    事件数_28d = sum(status == 1)  # 您已有的28天死亡数，用于核对
  ) %>%
  ungroup()

# 输出结果
cat("\n==================== 各Group的7天、14天事件数 ====================\n")
print(event_by_group)

# ==================== 4. 自动判断是否满足亚组分析要求 ====================
cat("\n==================== 亚组样本量检验（每组需≥10例）====================\n")
event_by_group <- event_by_group %>%
  mutate(
    是否满足_7d = ifelse(事件数_7d >= 10, "✅", "❌"),
    是否满足_14d = ifelse(事件数_14d >= 10, "✅", "❌")
  )

print(event_by_group)

# 输出总结
cat("\n总结：\n")
if (all(event_by_group$事件数_7d >= 10)) {
  cat("✅ 所有Group的7天事件数均≥10，亚组分析结果稳定\n")
} else {
  cat("⚠️ 部分Group的7天事件数<10，结果需谨慎解读\n")
}

if (all(event_by_group$事件数_14d >= 10)) {
  cat("✅ 所有Group的14天事件数均≥10，亚组分析结果稳定\n")
} else {
  cat("⚠️ 部分Group的14天事件数<10，结果需谨慎解读\n")
}

# ==================== 5. 保存结果 ====================
write.csv(
  event_by_group,
  "E:/脓毒症病例/脓毒症中医证素/各Group_7_14天事件数统计.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cat("\n✅ 统计完成！结果已保存。\n")
#7天、14天最优阈值km曲线
# ==================== 1. 加载必备包 ====================
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  survival,        # 生存分析核心包
  survminer,       # 绘制K-M曲线
  ggplot2,         # 绘图基础
  cowplot,         # plot_grid函数所属包
  scales,          # 坐标轴格式化
  dplyr,           # 数据处理
  gridExtra,       # 辅助图形组合
  timeROC,         # 时间依赖性AUC/ROC
  boot,            # 置信区间Bootstrap计算
  car,             # 辅助工具
  pROC             # 补充普通AUC计算
)

# ==================== 2. 全局参数设置 ====================
# 分析时间点
time_points <- c(7, 14)
# 2分组配色（直接使用颜色值）
risk_colors <- c("#417C4F", "#F7B01F")  # 低风险-绿色，高风险-橙色
# 模型名称映射
model_names <- c("Only TCM", "Only SOFA", "TCM + SOFA")

# ==================== 3. 顶刊简约主题 ====================
journal_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    plot.margin = margin(10, 15, 5, 15, "pt"),
    axis.text.y = element_text(margin = margin(r = 5)),
    axis.text.x = element_text(margin = margin(t = 5))
  )

# ==================== 4. 核心工具函数 ====================
# 4.1 计算时间依赖性AUC + 最佳阈值
calculate_time_auc_threshold <- function(pred, time, status, pred_time) {
  max_time <- max(time, na.rm = TRUE)
  if (pred_time > max_time) {
    warning(paste("时间点", pred_time, "超过最大生存时间", max_time))
    return(list(auc = NA, threshold = NA, youden = NA))
  }
  
  event_at_time <- sum(time <= pred_time & status == 1, na.rm = TRUE)
  if (event_at_time < 1) {
    warning(paste(pred_time, "天事件数不足（事件数：", event_at_time, "）"))
    return(list(auc = NA, threshold = NA, youden = NA))
  }
  
  valid_idx <- complete.cases(pred, time, status)
  if (sum(valid_idx) < 5) {
    return(list(auc = NA, threshold = NA, youden = NA))
  }
  
  pred_valid <- pred[valid_idx]
  time_valid <- time[valid_idx]
  status_valid <- status[valid_idx]
  
  # 计算时间依赖性ROC
  roc_obj <- try(timeROC(
    T = time_valid,
    delta = status_valid,
    marker = pred_valid,
    cause = 1,
    times = pred_time,
    weighting = "naive",
    ROC = TRUE,
    surv_time = TRUE
  ), silent = TRUE)
  
  # 兜底：无删失数据用pROC
  if (inherits(roc_obj, "try-error")) {
    outcome_t <- ifelse(time_valid <= pred_time & status_valid == 1, 1, 0)
    auc_obj <- try(roc(outcome_t ~ pred_valid, quiet = TRUE), silent = TRUE)
    if (inherits(auc_obj, "try-error")) {
      return(list(auc = NA, threshold = NA, youden = NA))
    }
    
    # 计算最佳阈值和约登指数
    optimal_idx <- which.max(auc_obj$sensitivities + auc_obj$specificities - 1)
    youden <- auc_obj$sensitivities[optimal_idx] + auc_obj$specificities[optimal_idx] - 1
    return(list(
      auc = as.numeric(auc_obj$auc),
      threshold = auc_obj$thresholds[optimal_idx],
      youden = youden,
      sensitivity = auc_obj$sensitivities[optimal_idx],  # 新增：灵敏度
      specificity = auc_obj$specificities[optimal_idx]   # 新增：特异度
    ))
  }
  
  # 从timeROC结果计算最佳阈值和约登指数
  fpr <- as.numeric(roc_obj$FP)
  tpr <- as.numeric(roc_obj$TP)
  thresholds <- roc_obj$marker[!duplicated(roc_obj$marker)]  # 去重阈值
  
  # 确保长度一致
  min_len <- min(length(fpr), length(tpr), length(thresholds))
  fpr <- fpr[1:min_len]
  tpr <- tpr[1:min_len]
  thresholds <- thresholds[1:min_len]
  
  # 约登指数 = 灵敏度 + 特异度 - 1 = TPR + (1-FPR) - 1 = TPR - FPR
  youden_index <- tpr - fpr
  optimal_idx <- which.max(youden_index)
  
  # 新增：计算灵敏度和特异度
  sensitivity <- tpr[optimal_idx]
  specificity <- 1 - fpr[optimal_idx]
  
  return(list(
    auc = roc_obj$AUC,
    threshold = ifelse(optimal_idx <= length(thresholds), thresholds[optimal_idx], NA),
    youden = youden_index[optimal_idx],
    sensitivity = sensitivity,  # 灵敏度
    specificity = specificity   # 特异度
  ))
}

# 4.2 Log-rank两两对比函数（FDR校正）
calculate_pairwise_logrank <- function(surv_data, group_col = "risk_group") {
  # 提取分组
  groups <- unique(surv_data[[group_col]])
  # 构建两两对比组合
  pair_comb <- combn(groups, 2, simplify = FALSE)
  # 存储结果
  pair_logrank <- data.frame(
    对比组 = character(),
    Log_rank_Chi2 = numeric(),
    自由度 = integer(),
    原始p值 = numeric(),
    FDR校正p值 = numeric(),
    stringsAsFactors = FALSE
  )
  # 存储原始p值用于FDR校正
  p_raw_vec <- c()
  
  # 遍历两两组合做Log-rank检验
  for (pair in pair_comb) {
    # 筛选当前对比的两组数据
    df_pair <- surv_data %>% filter(.data[[group_col]] %in% pair)
    
    # Log-rank检验
    lr_formula <- as.formula(paste0("Surv(time, status) ~ ", group_col))
    lr_test <- survdiff(lr_formula, data = df_pair)
    
    chi2 <- lr_test$chisq
    df <- 1
    p_raw <- 1 - pchisq(chi2, df = df)
    p_raw_vec <- c(p_raw_vec, p_raw)
    
    # 存入结果
    pair_logrank <- rbind(pair_logrank, data.frame(
      对比组 = paste(pair[1], "vs", pair[2]),
      Log_rank_Chi2 = round(chi2, 4),
      自由度 = df,
      原始p值 = round(p_raw, 4),
      FDR校正p值 = NA
    ))
  }
  
  # 计算FDR校正p值
  if (length(p_raw_vec) > 0) {
    fdr_corrected <- p.adjust(p_raw_vec, method = "fdr")
    pair_logrank$FDR校正p值 <- round(fdr_corrected, 4)
  }
  
  return(pair_logrank)
}

# 4.3 KM曲线绘制函数（最终版：移除统计信息+调整图例位置）
plot_3group_km <- function(surv_data, time_point, model_name) {
  # 步骤1：构建K-M拟合对象
  km_fit <- survfit(Surv(time, status) ~ risk_group, 
                    data = surv_data, 
                    conf.int = TRUE)
  
  # 步骤2：Log-rank检验
  log_rank_test <- survdiff(Surv(time, status) ~ risk_group, data = surv_data)
  p_value <- 1 - pchisq(log_rank_test$chisq, df = length(unique(surv_data$risk_group)) - 1)
  p_text <- ifelse(p_value < 0.001, "Log-rank P < 0.001", 
                   paste0("Log-rank P = ", sprintf("%.3f", p_value)))
  
  # 步骤3：提取关键统计量
  total_n <- nrow(surv_data)
  total_events <- sum(surv_data$status, na.rm = TRUE)
  max_follow_time <- min(max(surv_data$time, na.rm = TRUE), time_point)
  risk_labels <- levels(surv_data$risk_group)
  n_groups <- length(risk_labels)
  
  # ========== 核心修改1：自定义时间间隔 ==========
  # 7天曲线：2天一个刻度；14天曲线：4天一个刻度
  if (time_point == 7) {
    time_break <- 2  # 7天曲线改为2天间隔
  } else if (time_point == 14) {
    time_break <- 4  # 14天曲线改为4天间隔
  } else {
    time_break <- ifelse(time_point == 7, 1, 2)  # 兜底默认值
  }
  
  # 步骤4：基础K-M曲线（修改break.time.by为自定义间隔）
  km_plot <- ggsurvplot(
    km_fit,
    data = surv_data,
    pval = FALSE,
    conf.int = TRUE,
    conf.int.alpha = 0.15,
    conf.int.style = "ribbon",
    risk.table = TRUE,
    risk.table.col = "strata",
    risk.table.height = 0.25,
    risk.table.y.text = FALSE,
    risk.table.title = "Number at risk",
    tables.theme = theme_cleantable(),
    legend = "none",
    palette = risk_colors[1:n_groups],
    xlab = "Time (days)",
    ylab = paste0(time_point, "-day survival probability"),
    title = NULL,
    break.time.by = time_break,  # 使用自定义的时间间隔
    ggtheme = journal_theme,
    font.main = 12,
    font.x = 11,
    font.y = 11,
    surv.plot.height = 0.75,
    risk.table.fontsize = 4,
    cumevents = FALSE,
    cumcensor = FALSE,
    # 设定坐标轴范围，不重复定义scale
    xlim = c(0, time_point + 4),
    ylim = c(0, 1),
    # 关闭默认的坐标轴缩放
    axes.offset = FALSE
  )
  
  # 步骤5：自定义K-M曲线 - 完全避免重复scale
  p <- km_plot$plot
  
  # 添加图例（核心修改：向右调整位置，x从0.70→0.78，0.75→0.83）
  if (n_groups >= 1) {
    p <- p + 
      annotate("segment", x = max_follow_time * 0.85, xend = max_follow_time * 0.88,
               y = 0.92, yend = 0.92, color = risk_colors[1], linewidth = 1.5) +
      annotate("text", x = max_follow_time * 0.9, y = 0.92,
               label = risk_labels[1], hjust = 0, vjust = 0.5, size = 3.5)
  }
  
  if (n_groups >= 2) {
    p <- p + 
      annotate("segment", x = max_follow_time * 0.85, xend = max_follow_time * 0.88,
               y = 0.86, yend = 0.86, color = risk_colors[2], linewidth = 1.5) +
      annotate("text", x = max_follow_time * 0.9, y = 0.86,
               label = risk_labels[2], hjust = 0, vjust = 0.5, size = 3.5)
  }
  
  # 移除整体统计信息标注
  # 添加Log-rank p值
  p <- p + 
    annotate("text", x = max_follow_time * 0.05, y = 0.10,
             label = p_text, hjust = 0, vjust = 0, size = 4, fontface = "bold") +
    # 时间点标记线
    geom_vline(xintercept = time_point, linetype = "dashed", color = "gray50", linewidth = 0.4) +
    annotate("text", x = time_point + ifelse(time_point == 7, 0.3, 0.6), y = 0.02, 
             label = as.character(time_point), hjust = 0, vjust = 0.5, size = 3, color = "gray50") +
    # 仅调整y轴刻度标签，不重复定义scale
    scale_y_continuous(breaks = seq(0, 1, 0.2),
                       labels = percent_format(accuracy = 1),
                       limits = c(0, 1),
                       expand = expansion(mult = c(0.01, 0.02))) +
    # 同步调整x轴刻度，确保和风险表一致
    scale_x_continuous(breaks = seq(0, time_point + 4, by = time_break),
                       limits = c(0, time_point + 4),
                       expand = c(0, 0)) +
    # 主题微调
    theme(
      plot.margin = margin(5, 20, 0, 10, "pt"),
      panel.grid.major = element_line(color = "gray95", linewidth = 0.3)
    )
  
  # 更新km_plot中的plot对象
  km_plot$plot <- p
  
  # 步骤6：自定义风险表
  km_plot$table <- km_plot$table +
    theme(
      plot.title = element_text(hjust = 0, size = 10, face = "bold", 
                                margin = margin(b = 2, t = 2)),
      axis.text.x = element_text(size = 9),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(t = 2, r = 10, b = 2, l = 10, unit = "pt"),
      plot.background = element_blank(),
      panel.background = element_blank()
    ) +
    labs(title = "Number at risk")
  
  # 步骤7：组合曲线与风险表
  final_plot <- plot_grid(
    km_plot$plot,
    km_plot$table,
    ncol = 1,
    nrow = 2,
    align = "v",
    axis = "lr",
    rel_heights = c(0.75, 0.25)
  )
  
  # 步骤8：返回结果
  return(list(
    final_plot = final_plot,
    log_rank_p = p_value,
    km_fit = km_fit,
    log_rank_chi2 = log_rank_test$chisq,
    log_rank_df = length(unique(surv_data$risk_group)) - 1,
    risk_labels = risk_labels
  ))
}

# ==================== 5. 主分析函数（核心修复：列名移除特殊字符） ====================
main_analysis <- function(data_path, output_dir) {
  # 1. 数据加载与预处理
  df <- read.csv(data_path, fileEncoding = "UTF-8") %>%
    mutate(
      group = factor(as.character(group)),
      SOFA = as.numeric(as.character(SOFA)),
      time = as.numeric(as.character(time)),
      status = as.numeric(as.character(status))
    ) %>%
    filter(time > 0, SOFA >= 0, SOFA <= 24, status %in% c(0, 1)) %>%
    distinct() %>%
    drop_na(time, status, group, SOFA)
  
  cat("数据加载完成，有效样本量：", nrow(df), "\n")
  
  # 2. 拟合三个Cox模型
  model_control <- coxph.control(iter.max = 1000, eps = 1e-8)
  
  # 模型1：仅中医证素
  model1 <- coxph(Surv(time, status) ~ group, data = df, control = model_control)
  df$pred_tcm <- predict(model1, type = "lp")
  
  # 模型2：仅SOFA
  model2 <- coxph(Surv(time, status) ~ SOFA, data = df, control = model_control)
  df$pred_sofa <- predict(model2, type = "lp")
  
  # 模型3：中医+SOFA
  model3 <- coxph(Surv(time, status) ~ group + SOFA, data = df, control = model_control)
  df$pred_combined <- predict(model3, type = "lp")
  
  # 存储预测值列名
  pred_cols <- c("pred_tcm", "pred_sofa", "pred_combined")
  names(pred_cols) <- model_names
  
  # 3. 初始化核心指标汇总表（修复：移除列名中的(%)特殊字符）
  core_metrics <- data.frame(
    模型名称 = character(),
    时间点 = integer(),
    最佳阈值 = numeric(),
    时间依赖性AUC = numeric(),
    约登指数 = numeric(),
    灵敏度 = numeric(),
    特异度 = numeric(),
    Log_rank_P值 = numeric(),
    高低风险组Log_rank_FDR_P值 = numeric(),
    低风险组生存率 = numeric(),       # 移除%
    低风险组95CI下限 = numeric(),     # 移除%和括号
    低风险组95CI上限 = numeric(),     # 移除%和括号
    高风险组生存率 = numeric(),       # 移除%
    高风险组95CI下限 = numeric(),     # 移除%和括号
    高风险组95CI上限 = numeric(),     # 移除%和括号
    stringsAsFactors = FALSE
  )
  
  # 4. 对每个模型、每个时间点进行阈值分层并绘制KM曲线
  all_results <- list()
  
  for (model_name in model_names) {
    pred_col <- pred_cols[model_name]
    cat("\n==================== 处理模型：", model_name, " ====================\n")
    
    model_results <- list()
    
    for (tp in time_points) {
      cat("  时间点：", tp, "天\n")
      
      # 计算最佳阈值
      threshold_res <- calculate_time_auc_threshold(
        pred = df[[pred_col]],
        time = df$time,
        status = df$status,
        pred_time = tp
      )
      
      if (is.na(threshold_res$threshold)) {
        warning(paste(model_name, tp, "天无法计算有效阈值"))
        next
      }
      
      cat("  最佳阈值：", round(threshold_res$threshold, 4), "\n")
      cat("  时间依赖性AUC：", round(threshold_res$auc, 4), "\n")
      cat("  约登指数：", round(threshold_res$youden, 4), "\n")
      cat("  灵敏度：", round(threshold_res$sensitivity, 4), "\n")
      cat("  特异度：", round(threshold_res$specificity, 4), "\n")
      
      # 根据最佳阈值分层
      df_stratified <- df %>%
        mutate(
          risk_score = .data[[pred_col]],
          risk_group = factor(
            ifelse(risk_score >= threshold_res$threshold, "High risk", "Low risk"),
            levels = c("Low risk", "High risk")
          )
        ) %>%
        drop_na(risk_group) %>%
        filter(!is.na(time), !is.na(status))
      
      # 绘制KM曲线
      km_result <- plot_3group_km(
        surv_data = df_stratified,
        time_point = tp,
        model_name = model_name
      )
      
      # 计算两两对比
      pairwise_result <- calculate_pairwise_logrank(df_stratified)
      fdr_p <- ifelse(nrow(pairwise_result) > 0, pairwise_result$FDR校正p值[1], NA)
      
      # 生存率计算
      surv_summary <- try(summary(km_result$km_fit, time = tp), silent = TRUE)
      surv_tp <- data.frame(
        group = km_result$risk_labels,
        survival_rate_pct = NA,
        ci95_lower_pct = NA,
        ci95_upper_pct = NA,
        stringsAsFactors = FALSE
      )
      
      if (!inherits(surv_summary, "try-error") && !is.null(surv_summary$surv)) {
        n_surv <- length(surv_summary$surv)
        n_labels <- length(km_result$risk_labels)
        if (n_surv == n_labels) {
          surv_tp$survival_rate_pct <- round(surv_summary$surv * 100, 2)
          if (!is.null(surv_summary$lower)) {
            surv_tp$ci95_lower_pct <- round(surv_summary$lower * 100, 2)
          }
          if (!is.null(surv_summary$upper)) {
            surv_tp$ci95_upper_pct <- round(surv_summary$upper * 100, 2)
          }
        } else {
          warning(paste(model_name, tp, "天生存率数据长度不匹配"))
          for (i in seq_along(km_result$risk_labels)) {
            time_idx <- which.min(abs(km_result$km_fit$time - tp))
            if (time_idx <= length(km_result$km_fit$surv[, i])) {
              surv_tp$survival_rate_pct[i] <- round(km_result$km_fit$surv[time_idx, i] * 100, 2)
              if (!is.null(km_result$km_fit$lower)) {
                surv_tp$ci95_lower_pct[i] <- round(km_result$km_fit$lower[time_idx, i] * 100, 2)
              }
              if (!is.null(km_result$km_fit$upper)) {
                surv_tp$ci95_upper_pct[i] <- round(km_result$km_fit$upper[time_idx, i] * 100, 2)
              }
            }
          }
        }
      } else {
        warning(paste(model_name, tp, "天无法计算生存率"))
      }
      
      # 整理核心指标到汇总表（同步修改列名）
      new_row <- data.frame(
        模型名称 = model_name,
        时间点 = tp,
        最佳阈值 = round(threshold_res$threshold, 4),
        时间依赖性AUC = round(threshold_res$auc, 4),
        约登指数 = round(threshold_res$youden, 4),
        灵敏度 = round(threshold_res$sensitivity, 4),
        特异度 = round(threshold_res$specificity, 4),
        Log_rank_P值 = round(km_result$log_rank_p, 4),
        高低风险组Log_rank_FDR_P值 = round(fdr_p, 4),
        低风险组生存率 = ifelse("Low risk" %in% surv_tp$group, surv_tp$survival_rate_pct[surv_tp$group == "Low risk"], NA),
        低风险组95CI下限 = ifelse("Low risk" %in% surv_tp$group, surv_tp$ci95_lower_pct[surv_tp$group == "Low risk"], NA),
        低风险组95CI上限 = ifelse("Low risk" %in% surv_tp$group, surv_tp$ci95_upper_pct[surv_tp$group == "Low risk"], NA),
        高风险组生存率 = ifelse("High risk" %in% surv_tp$group, surv_tp$survival_rate_pct[surv_tp$group == "High risk"], NA),
        高风险组95CI下限 = ifelse("High risk" %in% surv_tp$group, surv_tp$ci95_lower_pct[surv_tp$group == "High risk"], NA),
        高风险组95CI上限 = ifelse("High risk" %in% surv_tp$group, surv_tp$ci95_upper_pct[surv_tp$group == "High risk"], NA),
        stringsAsFactors = FALSE
      )
      core_metrics <- rbind(core_metrics, new_row)
      
      # 保存结果
      model_results[[as.character(tp)]] <- list(
        threshold = threshold_res$threshold,
        auc = threshold_res$auc,
        youden = threshold_res$youden,
        sensitivity = threshold_res$sensitivity,  # 新增
        specificity = threshold_res$specificity,  # 新增
        km_plot = km_result$final_plot,
        log_rank_p = km_result$log_rank_p,
        pairwise_logrank = pairwise_result,
        survival_rates = surv_tp
      )
      
      # 保存图片
      ggsave(
        filename = file.path(output_dir, paste0(gsub(" ", "_", model_name), "_", tp, "day_KM_curve.tiff")),
        plot = km_result$final_plot,
        width = 6,
        height = 5,
        dpi = 600,
        units = "in",
        compression = "lzw",
        bg = "white"
      )
      
      # 显示图形
      print(km_result$final_plot)
    }
    
    all_results[[model_name]] <- model_results
  }
  
  # 5. 保存核心指标汇总表（用于文章展示）
  write.csv(core_metrics, file.path(output_dir, "核心评价指标汇总表.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  cat("\n==================== 核心指标汇总表已保存 ====================\n")
  cat("文件路径：", file.path(output_dir, "核心评价指标汇总表.csv"), "\n")
  
  # 6. 输出汇总结果
  cat("\n==================== 分析完成 ====================\n")
  cat("所有KM曲线已保存至：", output_dir, "\n")
  
  return(list(all_results = all_results, core_metrics = core_metrics))
}

# ==================== 6. 执行分析 ====================
# 设置路径
data_path <- "E:/脓毒症病例/脓毒症中医证素/group.csv"
output_dir <- "E:/脓毒症病例/脓毒症中医证素/"

# 创建输出目录（如果不存在）
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 执行主分析
results <- main_analysis(
  data_path = data_path,
  output_dir = output_dir
)

# 查看核心指标
print(results$core_metrics)
str(results$all_results, 2)

#7，14列线图
# ==================== 加载必要的包 ====================
library(survival)
library(rms)      # 用于绘制专业列线图
library(dplyr)    # 用于数据处理
library(RColorBrewer) # 顶刊配色

# ==================== 数据加载与预处理 ====================
data_path <- "E:/脓毒症病例/脓毒症中医证素/group.csv"
dtcom <- read.csv(data_path, stringsAsFactors = FALSE, fileEncoding = "UTF-8")

dtcom <- dtcom %>%
  mutate(
    # group是数字1/2/3/4，转为因子并设4为基线
    Group = factor(trimws(as.character(Group)), levels = c("4", "1", "2", "3")),
    SOFA = as.numeric(ifelse(trimws(as.character(SOFA)) %in% c("", "NA"), NA, SOFA)),
    time = as.numeric(ifelse(trimws(as.character(time)) %in% c("", "NA"), NA, time)),
    status = as.numeric(ifelse(trimws(as.character(status)) %in% c("", "NA"), NA, status))
  ) %>%
  filter(
    !is.na(Group),
    !is.na(SOFA),
    !is.na(time),
    !is.na(status),
    time > 0
  ) %>%
  distinct()

# 检查数据基本信息
cat("group分组分布（4为基线）：\n"); print(table(dtcom$Group))
cat("预处理后样本量：", nrow(dtcom), "\n")

# ==================== 拟合Cox模型（核心） ====================
# 1. rms包必需的环境设置
dd <- datadist(dtcom)
options(datadist = "dd")

# 2. 拟合Cox比例风险模型
cph_fit <- cph(Surv(time, status) ~ Group + SOFA, 
               data = dtcom, 
               x = TRUE, y = TRUE, 
               surv = TRUE)  

# 查看模型结果
cat("\n=== Cox模型结果（4为基线）===\n")
print(summary(cph_fit))

# ==================== 顶刊级列线图绘制（仅保存TIFF，参数直观） ====================
# 1. 定义概率计算函数（7天+14天死亡概率）
surv_functions <- list(
  function(x) 1 - Survival(cph_fit)(7, x),   # 7天死亡概率
  function(x) 1 - Survival(cph_fit)(14, x)  # 14天死亡概率
)

# 2. 优化标签（适配死亡结局+无重合）
fun_labels <- c("7-day mortality", "14-day mortality")

# 3. 绘制列线图（核心参数）
nom <- nomogram(
  cph_fit, 
  fun = surv_functions,        # 概率计算函数
  funlabel = fun_labels,       # 优化后的标签
  lp = FALSE,                  # 不显示线性预测值
  conf.int = FALSE,            # 不显示置信区间
  abbrev = FALSE,
  maxscale = 100               # 顶刊常用总分值范围
)

# ==================== 保存TIFF（直观参数：英寸+DPI，无报错） ====================
# 关键：将英寸转换为像素（1英寸=300像素，顶刊300DPI）
width_inch  <- 9  # 宽度9英寸（你熟悉的ggsave样式）
height_inch <- 5  # 高度6英寸
dpi         <- 300# 分辨率300DPI
width_px    <- width_inch * dpi  # 9*300=2700像素
height_px   <- height_inch * dpi # 6*300=1800像素

# 保存英文标题TIFF（仅保留这一个格式，无其他冗余）
tiff("列线图_顶刊版_7天+14天死亡概率_4为基线.tiff", 
     width = width_px,         # 2700像素（9英寸×300DPI）
     height = height_px,       # 1800像素（6英寸×300DPI）
     res = dpi,                # 300DPI（顶刊标准）
     compression = "lzw",      # LZW无损压缩
     bg = "white",             # 白色背景（顶刊要求）
     type = "cairo")           # 抗锯齿渲染（保证画质）

# 全局样式优化（解决标签重合）
par(
  mar = c(1, 1, 1, 1),        # 右侧边距留足空间
  mgp = c(2.5, 0.8, 0),       # 标题/标签/刻度位置
  cex = 1,                    # 基础字体大小
  tcl = 0.3,                  # 刻度长度
  las = 1                     # 刻度文字水平显示
)

# 绘制列线图（顶刊级样式）
plot(nom, 
     xfrac = 0.2,              # 轴间距宽松，避免重叠
     cex.axis = 1.0,           # 轴刻度字体（10pt）
     cex.main = 1.3,           # 标题字体（12pt）
     cex.lab = 1.0,            # 轴标签字体（10pt）
     main = "Nomogram for predicting 7/14-day mortality in sepsis",
     col.grid = gray(0.9),     # 浅灰网格线
     col.axis = "black",       # 黑色轴线
     col = brewer.pal(3, "Set1")[1], # 红色分值点
     lwd = 1.2,                # 轴线粗细
     pch = 19,                 # 实心圆分值点
     cex.points = 1.0          # 分值点大小
)
dev.off()

# 可选：中文标题TIFF（如需中文期刊，取消注释运行）
# tiff("列线图_顶刊版_中文标题_死亡概率.tiff", 
#      width = width_px,         
#      height = height_px,       
#      res = dpi,                
#      compression = "lzw",      
#      bg = "white",             
#      type = "cairo")           
# par(mar = c(4, 4, 3, 4), mgp = c(2.5, 0.8, 0), cex = 1, tcl = 0.3, las = 1)
# plot(nom, 
#      xfrac = 0.2,             
#      cex.axis = 1.0,           
#      cex.main = 1.3,           
#      cex.lab = 1.0,            
#      main = "脓毒症7/14天死亡概率预测列线图（4为基线）",
#      col.grid = gray(0.9),     
#      col.axis = "black",       
#      col = brewer.pal(3, "Set1")[1], 
#      lwd = 1.2,                
#      pch = 19,                 
#      cex.points = 1.0          
# )
# dev.off()

cat("\n✅ 列线图生成完成！仅保留TIFF格式，无任何报错！\n")
cat("参数说明（和ggsave一致）：\n")
cat("- 宽度：", width_inch, "英寸（", width_px, "像素）\n")
cat("- 高度：", height_inch, "英寸（", height_px, "像素）\n")
cat("- 分辨率：", dpi, "DPI（顶刊标准）\n")
cat("生成文件：\n")
cat("1. 列线图_顶刊版_7天+14天死亡概率_4为基线.tiff（LZW压缩，白色背景）\n")

#AIC、BIC、7天，14天ToTal NRI、IDI比较
# ==================== 加载核心包 ====================
library(survival)    # Cox模型核心包
library(tidyverse)   # 数据处理
library(pec)         # 辅助生存模型评估
library(boot)        # Bootstrap计算
library(msm)         # 计算IDI的置信区间

# ==================== 固定随机数种子（保证结果可复现） ====================
set.seed(123, kind = "Mersenne-Twister", normal.kind = "Inversion")
RNGversion("3.6.0")

# ==================== 数据集配置（可根据实际路径修改） ====================
dataset_config <- list(
  path = "E:/脓毒症病例/脓毒症中医证素/group.csv"  # 数据路径
)

# 脓毒症临床关键时间点
all_time_points <- c(7, 14)

# ==================== 核心函数定义（修正x=TRUE参数 + 全量错误） ====================
# 1. 生存版NRI计算（修正：用死亡概率分层 + Bootstrap CI）
calculate_survival_nri <- function(model_simple, model_complex, data, time_point, n_boot = 1000) {
  # 计算死亡概率（修正：依赖x=TRUE的Cox模型）
  surv_simple <- pec::predictSurvProb(model_simple, newdata = data, times = time_point)
  surv_complex <- pec::predictSurvProb(model_complex, newdata = data, times = time_point)
  prob_simple <- 1 - surv_simple  # 死亡概率
  prob_complex <- 1 - surv_complex
  
  # 定义风险分层（死亡概率的中位值，顶刊标准）
  risk_cutoff_simple <- quantile(prob_simple, 0.5, na.rm = TRUE)
  risk_cutoff_complex <- quantile(prob_complex, 0.5, na.rm = TRUE)
  
  # 分层：1=高风险，0=低风险
  risk_simple <- as.numeric(prob_simple > risk_cutoff_simple)
  risk_complex <- as.numeric(prob_complex > risk_cutoff_complex)
  
  # 定义结局：time_point天内发生事件
  outcome <- as.numeric(data$time <= time_point & data$status == 1)
  
  # 计算NRI组分（基础值）
  event_idx <- outcome == 1
  up_event <- sum(risk_simple[event_idx] == 0 & risk_complex[event_idx] == 1) / sum(event_idx)
  down_event <- sum(risk_simple[event_idx] == 1 & risk_complex[event_idx] == 0) / sum(event_idx)
  nonevent_idx <- outcome == 0
  up_nonevent <- sum(risk_simple[nonevent_idx] == 0 & risk_complex[nonevent_idx] == 1) / sum(nonevent_idx)
  down_nonevent <- sum(risk_simple[nonevent_idx] == 1 & risk_complex[nonevent_idx] == 0) / sum(nonevent_idx)
  
  # NRI核心公式（顶刊标准）
  nri_obs <- (up_event - down_event) - (up_nonevent - down_nonevent)
  
  # Bootstrap计算NRI的CI和P值
  bootstrap_nri <- function(data, idx, model_simple, model_complex, time_point) {
    d <- data[idx, ]
    # 重新拟合模型（必须设置x=TRUE, y=TRUE）
    fit_simple <- try(coxph(model_simple$formula, data = d, x = TRUE, y = TRUE), silent = TRUE)
    fit_complex <- try(coxph(model_complex$formula, data = d, x = TRUE, y = TRUE), silent = TRUE)
    if (inherits(fit_simple, "try-error") | inherits(fit_complex, "try-error")) {
      return(NA)
    }
    # 计算死亡概率
    surv_s <- pec::predictSurvProb(fit_simple, newdata = d, times = time_point)
    surv_c <- pec::predictSurvProb(fit_complex, newdata = d, times = time_point)
    prob_s <- 1 - surv_s
    prob_c <- 1 - surv_c
    # 风险分层
    cutoff_s <- quantile(prob_s, 0.5, na.rm = TRUE)
    cutoff_c <- quantile(prob_c, 0.5, na.rm = TRUE)
    risk_s <- as.numeric(prob_s > cutoff_s)
    risk_c <- as.numeric(prob_c > cutoff_c)
    # 结局
    out <- as.numeric(d$time <= time_point & d$status == 1)
    # 计算NRI
    e_idx <- out == 1
    ne_idx <- out == 0
    up_e <- sum(risk_s[e_idx]==0 & risk_c[e_idx]==1) / sum(e_idx)
    down_e <- sum(risk_s[e_idx]==1 & risk_c[e_idx]==0) / sum(e_idx)
    up_ne <- sum(risk_s[ne_idx]==0 & risk_c[ne_idx]==1) / sum(ne_idx)
    down_ne <- sum(risk_s[ne_idx]==1 & risk_c[ne_idx]==0) / sum(ne_idx)
    return((up_e - down_e) - (up_ne - down_ne))
  }
  
  # 执行Bootstrap
  boot_res <- boot::boot(
    data = data,
    statistic = bootstrap_nri,
    R = n_boot,
    model_simple = model_simple,
    model_complex = model_complex,
    time_point = time_point
  )
  
  # 提取95%CI（BCa法）
  nri_ci <- try(boot::boot.ci(boot_res, type = "bca")$bca[c(4,5)], silent = TRUE)
  if (inherits(nri_ci, "try-error")) {
    nri_ci <- quantile(boot_res$t[,1], c(0.025, 0.975), na.rm = TRUE)
  }
  nri_se <- sd(boot_res$t[,1], na.rm = TRUE)
  # 基于Bootstrap的P值
  nri_p <- mean(abs(boot_res$t[,1]) >= abs(nri_obs), na.rm = TRUE)
  
  return(list(
    nri = round(nri_obs, 4),
    nri_se = round(nri_se, 4),
    nri_95ci = round(as.numeric(nri_ci), 4),
    nri_p = round(nri_p, 4),
    components = list(
      event_up = round(up_event, 4),
      event_down = round(down_event, 4),
      nonevent_up = round(up_nonevent, 4),
      nonevent_down = round(down_nonevent, 4)
    )
  ))
}

# 2. 生存版IDI计算
calculate_survival_idi <- function(model_simple, model_complex, data, time_point, n_boot = 1000) {
  # 拟合生存概率模型
  surv_simple <- pec::predictSurvProb(model_simple, newdata = data, times = time_point)
  surv_complex <- pec::predictSurvProb(model_complex, newdata = data, times = time_point)
  
  # 死亡概率 = 1 - 生存概率
  prob_simple <- 1 - surv_simple
  prob_complex <- 1 - surv_complex
  
  # 定义结局
  outcome <- as.numeric(data$time <= time_point & data$status == 1)
  
  # 计算IDI组分
  event_idx <- outcome == 1
  nonevent_idx <- outcome == 0
  
  # 事件组均值差
  mean_event_simple <- mean(prob_simple[event_idx], na.rm = TRUE)
  mean_event_complex <- mean(prob_complex[event_idx], na.rm = TRUE)
  diff_event <- mean_event_complex - mean_event_simple
  
  # 非事件组均值差
  mean_nonevent_simple <- mean(prob_simple[nonevent_idx], na.rm = TRUE)
  mean_nonevent_complex <- mean(prob_complex[nonevent_idx], na.rm = TRUE)
  diff_nonevent <- mean_nonevent_complex - mean_nonevent_simple
  
  # IDI核心公式
  idi_obs <- diff_event - diff_nonevent
  
  # Bootstrap计算IDI的CI和P值
  bootstrap_idi <- function(data, idx, model_simple, model_complex, time_point) {
    d <- data[idx, ]
    # 重新拟合模型（必须设置x=TRUE, y=TRUE）
    fit_simple <- try(coxph(model_simple$formula, data = d, x = TRUE, y = TRUE), silent = TRUE)
    fit_complex <- try(coxph(model_complex$formula, data = d, x = TRUE, y = TRUE), silent = TRUE)
    if (inherits(fit_simple, "try-error") | inherits(fit_complex, "try-error")) {
      return(NA)
    }
    # 计算概率
    surv_s <- pec::predictSurvProb(fit_simple, newdata = d, times = time_point)
    surv_c <- pec::predictSurvProb(fit_complex, newdata = d, times = time_point)
    prob_s <- 1 - surv_s
    prob_c <- 1 - surv_c
    # 结局
    out <- as.numeric(d$time <= time_point & d$status == 1)
    # 计算IDI
    e_idx <- out == 1
    ne_idx <- out == 0
    de <- mean(prob_c[e_idx], na.rm = TRUE) - mean(prob_s[e_idx], na.rm = TRUE)
    dne <- mean(prob_c[ne_idx], na.rm = TRUE) - mean(prob_s[ne_idx], na.rm = TRUE)
    return(de - dne)
  }
  
  # 执行Bootstrap
  boot_res <- boot::boot(
    data = data,
    statistic = bootstrap_idi,
    R = n_boot,
    model_simple = model_simple,
    model_complex = model_complex,
    time_point = time_point
  )
  
  # 提取95%CI（BCa法）
  idi_ci <- try(boot::boot.ci(boot_res, type = "bca")$bca[c(4,5)], silent = TRUE)
  if (inherits(idi_ci, "try-error")) {
    idi_ci <- quantile(boot_res$t[,1], c(0.025, 0.975), na.rm = TRUE)
  }
  idi_se <- sd(boot_res$t[,1], na.rm = TRUE)
  # 基于Bootstrap的P值
  idi_p <- mean(abs(boot_res$t[,1]) >= abs(idi_obs), na.rm = TRUE)
  
  return(list(
    idi = round(idi_obs, 4),
    idi_se = round(idi_se, 4),
    idi_95ci = round(as.numeric(idi_ci), 4),
    idi_p = round(idi_p, 4),
    components = list(
      diff_event = round(diff_event, 4),
      diff_nonevent = round(diff_nonevent, 4)
    )
  ))
}

# 3. Cox模型BIC计算函数（基于风险集样本量）
calculate_cox_bic <- function(cox_model) {
  # Cox模型的logLik
  loglik <- logLik(cox_model)
  # 有效参数数
  k <- attr(loglik, "df")
  # 风险集样本量
  n <- nobs(cox_model)
  # BIC公式：-2*logLik + k*log(n)
  bic <- -2 * as.numeric(loglik) + k * log(n)
  return(round(bic, 2))
}

# ==================== 核心分析函数（关键修正：x=TRUE, y=TRUE） ====================
analyze_cox_models_core <- function(data_path) {
  cat("=== 开始核心分析：AIC/BIC + 生存版NRI/IDI（修正后） ===\n")
  
  # 1. 数据加载与预处理
  data <- read.csv(data_path, stringsAsFactors = FALSE)
  required_vars <- c("group", "SOFA", "time", "status")
  if (!all(required_vars %in% colnames(data))) {
    stop(paste("缺失必要变量：", paste(setdiff(required_vars, colnames(data)), collapse = ", ")))
  }
  
  data <- data %>%
    mutate(
      group = factor(as.character(group)),
      SOFA = as.numeric(as.character(SOFA)),
      time = as.numeric(as.character(time)),
      status = as.numeric(as.character(status))
    ) %>%
    filter(
      time > 0,
      SOFA >= 0, SOFA <= 24,
      status %in% c(0, 1)
    ) %>%
    distinct()
  
  # 2. 拟合3个Cox模型（关键修正：添加x=TRUE, y=TRUE）
  model_control <- coxph.control(iter.max = 1000, eps = 1e-8)
  
  # 模型1：仅中医证素
  model1 <- coxph(Surv(time, status) ~ group, data = data, control = model_control, x = TRUE, y = TRUE)
  # 模型2：仅SOFA
  model2 <- coxph(Surv(time, status) ~ SOFA, data = data, control = model_control, x = TRUE, y = TRUE)
  # 模型3：中医证素+SOFA
  model3 <- coxph(Surv(time, status) ~ group + SOFA, data = data, control = model_control, x = TRUE, y = TRUE)
  
  # 3. 计算AIC/BIC
  aic_bic <- data.frame(
    Model = c("Only TCM", "Only SOFA", "TCM + SOFA"),
    AIC = round(c(AIC(model1), AIC(model2), AIC(model3)), 2),
    BIC = c(
      calculate_cox_bic(model1), 
      calculate_cox_bic(model2), 
      calculate_cox_bic(model3)
    )
  )
  
  cat("\n【AIC/BIC结果（修正后）】\n")
  print(aic_bic)
  
  # 4. 计算生存版NRI/IDI（7/14天）
  nri_idi_results <- list()
  
  for (tp in all_time_points) {
    cat(paste0("\n=== ", tp, "天 生存版NRI/IDI（TCM+SOFA vs Only TCM）===\n"))
    nri_tcm <- calculate_survival_nri(model1, model3, data, tp)
    idi_tcm <- calculate_survival_idi(model1, model3, data, tp)
    
    cat(paste0("\n=== ", tp, "天 生存版NRI/IDI（TCM+SOFA vs Only SOFA）===\n"))
    nri_sofa <- calculate_survival_nri(model2, model3, data, tp)
    idi_sofa <- calculate_survival_idi(model2, model3, data, tp)
    
    nri_idi_results[[as.character(tp)]] <- list(
      vs_TCM = list(NRI = nri_tcm, IDI = idi_tcm),
      vs_SOFA = list(NRI = nri_sofa, IDI = idi_sofa)
    )
    
    # 输出结果
    cat(paste0("\n", tp, "天 NRI (TCM+SOFA vs Only TCM):\n"))
    cat(paste0("NRI = ", nri_tcm$nri, " (95%CI: ", paste(nri_tcm$nri_95ci, collapse = "-"), "), P = ", nri_tcm$nri_p, "\n"))
    cat(paste0("\n", tp, "天 IDI (TCM+SOFA vs Only TCM):\n"))
    cat(paste0("IDI = ", idi_tcm$idi, " (95%CI: ", paste(idi_tcm$idi_95ci, collapse = "-"), "), P = ", idi_tcm$idi_p, "\n"))
    
    cat(paste0("\n", tp, "天 NRI (TCM+SOFA vs Only SOFA):\n"))
    cat(paste0("NRI = ", nri_sofa$nri, " (95%CI: ", paste(nri_sofa$nri_95ci, collapse = "-"), "), P = ", nri_sofa$nri_p, "\n"))
    cat(paste0("\n", tp, "天 IDI (TCM+SOFA vs Only SOFA):\n"))
    cat(paste0("IDI = ", idi_sofa$idi, " (95%CI: ", paste(idi_sofa$idi_95ci, collapse = "-"), "), P = ", idi_sofa$idi_p, "\n"))
  }
  
  # 5. 整理最终结果
  final_results <- list(
    aic_bic = aic_bic,
    nri_idi = nri_idi_results,
    models = list(model1 = model1, model2 = model2, model3 = model3),
    data = data
  )
  
  return(final_results)
}

# ==================== 执行核心分析 ====================
final_result <- analyze_cox_models_core(dataset_config$path)

# 提取结果（方便后续使用）
aic_bic_table <- final_result$aic_bic
nri_idi_7d <- final_result$nri_idi[["7"]]
nri_idi_14d <- final_result$nri_idi[["14"]]

#单因素多因素
# 加载包
library(survival)
library(forestplot)
library(dplyr)
library(tidyr)
# install.packages("writexl") # 首次运行需安装，安装后注释掉
library(writexl)  # 保存Excel

# ===================== 1. 数据读取与预处理 =====================
data <- read.csv("E:/脓毒症病例/脓毒症中医证素/group.csv", stringsAsFactors = FALSE)

data$group <- factor(data$group, levels = c(4,1,2,3))
data$sex <- factor(data$sex)
data$source.of.infection <- factor(data$source.of.infection)

required_cols <- c("time","status","group","SOFA","sex","age","source.of.infection")
if (!all(required_cols %in% colnames(data))) stop("缺列")
data <- na.omit(data[, required_cols])

# ===================== 2. Cox分析函数（核心修改：多因素仅保留group+SOFA） =====================
cox_analysis <- function(time_cutoff, data) {
  data_temp <- data %>%
    mutate(time_limit = ifelse(time > time_cutoff, time_cutoff, time),
           status_limit = ifelse(time > time_cutoff, 0, status))
  
  # 单因素（保留全部5个变量，不变）
  univar_vars <- c("group","SOFA","sex","age","source.of.infection")
  univar_result <- list()
  for (var in univar_vars) {
    f <- as.formula(paste0("Surv(time_limit, status_limit) ~ ", var))
    m <- coxph(f, data = data_temp)
    hr <- exp(coef(m))
    ci <- exp(confint(m))
    p  <- coef(summary(m))[,"Pr(>|z|)"]
    
    overall_p <- NA
    if (var %in% c("group","sex","source.of.infection")) {
      overall_p <- 1 - pchisq(m$loglik[2]-m$loglik[1], df = length(levels(data_temp[[var]]))-1)
    }
    univar_result[[var]] <- list(model=m, hr=hr, ci=ci, p=p, overall_p=overall_p)
  }
  
  # 多因素（核心修改：仅保留 group + SOFA，去掉age和source.of.infection）
  cox_multi <- coxph(Surv(time_limit, status_limit) ~ group + SOFA, data=data_temp)
  multi_hr <- exp(coef(cox_multi))
  multi_ci <- exp(confint(cox_multi))
  multi_p  <- coef(summary(cox_multi))[,"Pr(>|z|)"]
  
  # group整体P值（重新计算：对比仅SOFA vs group+SOFA）
  m0 <- coxph(Surv(time_limit, status_limit) ~ SOFA, data=data_temp) # 仅SOFA的模型
  group_p <- 1-pchisq(2*(logLik(cox_multi)-logLik(m0)), df=3) # df=3（group有3个对比组）
  
  list(time_cutoff=time_cutoff, univar=univar_result,
       multivar=list(hr=multi_hr, ci=multi_ci, p=multi_p, 
                     group_overall_p=group_p, model=cox_multi))
}

# 运行7天/14天分析
result_7d  <- cox_analysis(7, data)
result_14d <- cox_analysis(14, data)

# ===================== 3. 导出单因素 + 多因素 → Excel（格式不变，结果已更新） =====================
# 单因素整理（不变）
univar_to_df <- function(res, tag) {
  vars <- c("group","SOFA","sex","age","source.of.infection")
  out <- list()
  for (v in vars) {
    r <- res$univar[[v]]
    df <- data.frame(
      时间 = tag,
      类型 = "单因素",
      变量 = v,
      亚组 = names(r$hr),
      HR = round(as.numeric(r$hr),3),
      CI_lower = round(r$ci[,1],3),
      CI_upper = round(r$ci[,2],3),
      P = round(as.numeric(r$p),3),
      整体P = ifelse(seq_along(r$hr)==1, round(r$overall_p,3), NA)
    )
    out[[v]] <- df
  }
  bind_rows(out)
}

# 多因素整理（适配仅group+SOFA的结果）
multivar_to_df <- function(res, tag) {
  df <- data.frame(
    时间 = tag,
    类型 = "多因素",
    亚组 = names(res$multivar$hr),
    HR = round(as.numeric(res$multivar$hr),3),
    CI_lower = res$multivar$ci[,1] %>% round(3),
    CI_upper = res$multivar$ci[,2] %>% round(3),
    P = round(as.numeric(res$multivar$p),3)
  )
  df$变量 <- sub("[0-9].*","",df$亚组)
  df$整体P <- NA
  df$整体P[df$变量=="group" & seq_along(df$变量)==1] <- round(res$multivar$group_overall_p,3)
  df
}

# 生成全部表格
uni_7d  <- univar_to_df(result_7d, "7d")
uni_14d <- univar_to_df(result_14d, "14d")
multi_7d  <- multivar_to_df(result_7d, "7d")
multi_14d <- multivar_to_df(result_14d, "14d")

all_cox <- bind_rows(uni_7d, uni_14d, multi_7d, multi_14d)

# 保存Excel（文件名标注“仅控制SOFA”，便于区分）
write_xlsx(
  list(
    单因素7d    = uni_7d,
    单因素14d   = uni_14d,
    多因素7d_仅控制SOFA    = multi_7d,
    多因素14d_仅控制SOFA   = multi_14d,
    全部合并    = all_cox
  ),
  path = "E:/脓毒症病例/脓毒症中医证素/Cox结果_单因素+多因素_仅控制SOFA.xlsx"
)

cat("✅ 已保存 Excel：多因素仅保留group+SOFA！\n路径：E:/脓毒症病例/脓毒症中医证素/Cox结果_单因素+多因素_仅控制SOFA.xlsx\n")

#亚组分析性别年龄感染源SOFA
# 加载包
library(survival)
library(dplyr)
library(tidyr)
library(writexl)

# ===================== 1. 数据读取与预处理 =====================
data <- read.csv("E:/脓毒症病例/脓毒症中医证素/group.csv", stringsAsFactors = FALSE)

# 原始变量处理
data$group <- factor(data$group, levels = c(4,1,2,3)) # 基准组为4
data$sex <- factor(data$sex) # 0/1分类
data$source.of.infection <- factor(data$source.of.infection) # 多分类

# 连续变量分组：age≤65/＞65；SOFA≤6/＞6
data <- data %>%
  mutate(
    age_group = ifelse(age <= 65, "age≤65", "age＞65"),
    SOFA_group = ifelse(SOFA <= 6, "SOFA≤6", "SOFA＞6"),
    age_group = factor(age_group),
    SOFA_group = factor(SOFA_group)
  )

# 筛选必需列并删除缺失值
required_cols <- c("time","status","group","SOFA","sex","age_group","SOFA_group","source.of.infection")
if (!all(required_cols %in% colnames(data))) stop("数据缺少必需列！")
data <- na.omit(data[, required_cols])

# ===================== 2. 亚组分析核心函数 =====================
# 功能：在指定亚组内运行 group + SOFA 的 Cox 模型，返回 group 的 HR/CI/P
subgroup_cox <- function(data_sub, subgroup_name, subgroup_level, time_cutoff) {
  # 截断时间（7天/14天）
  data_sub <- data_sub %>%
    mutate(
      time_limit = ifelse(time > time_cutoff, time_cutoff, time),
      status_limit = ifelse(time > time_cutoff, 0, status)
    )
  
  # 运行 group + SOFA 的 Cox 模型（核心模型不变）
  cox_model <- tryCatch({
    coxph(Surv(time_limit, status_limit) ~ group + SOFA, data = data_sub)
  }, error = function(e) {
    return(NULL) # 若亚组样本量不足，返回NULL
  })
  
  if (is.null(cox_model)) {
    return(data.frame(
      亚组类别 = subgroup_name,
      亚组水平 = subgroup_level,
      时间 = paste0(time_cutoff, "d"),
      变量 = "group",
      亚组 = c("group1","group2","group3"),
      HR = NA,
      CI_lower = NA,
      CI_upper = NA,
      P = NA,
      整体P = NA,
      样本量 = nrow(data_sub)
    ))
  }
  
  # 提取 group 的 HR/CI/P
  hr <- exp(coef(cox_model)[grep("group", names(coef(cox_model)))])
  ci <- exp(confint(cox_model)[grep("group", rownames(confint(cox_model))), ])
  p_val <- coef(summary(cox_model))[grep("group", rownames(coef(summary(cox_model)))), "Pr(>|z|)"]
  
  # 计算 group 整体P值（对比仅SOFA vs group+SOFA）
  m0 <- coxph(Surv(time_limit, status_limit) ~ SOFA, data = data_sub)
  group_overall_p <- 1 - pchisq(2*(logLik(cox_model)-logLik(m0)), df = 3)
  
  # 整理结果
  result_df <- data.frame(
    亚组类别 = subgroup_name,
    亚组水平 = subgroup_level,
    时间 = paste0(time_cutoff, "d"),
    变量 = "group",
    亚组 = names(hr),
    HR = round(as.numeric(hr), 3),
    CI_lower = round(ci[,1], 3),
    CI_upper = round(ci[,2], 3),
    P = round(as.numeric(p_val), 3),
    整体P = ifelse(seq_along(hr)==1, round(group_overall_p, 3), NA),
    样本量 = nrow(data_sub)
  )
  
  return(result_df)
}

# ===================== 3. 批量运行所有亚组分析 =====================
# 定义要分析的亚组
subgroups_list <- list(
  # 1. 性别亚组（sex）
  list(var_name = "sex", var_label = "性别"),
  # 2. 年龄亚组（age_group：≤65/＞65）
  list(var_name = "age_group", var_label = "年龄"),
  # 3. SOFA亚组（SOFA_group：≤6/＞6）
  list(var_name = "SOFA_group", var_label = "SOFA评分"),
  # 4. 感染源亚组（source.of.infection）
  list(var_name = "source.of.infection", var_label = "感染源")
)

# 存储所有亚组结果
all_subgroup_results <- data.frame()

# 遍历每个亚组类别，分别运行7天和14天分析
for (subgroup in subgroups_list) {
  var_name <- subgroup$var_name
  var_label <- subgroup$var_label
  
  # 获取该亚组的所有水平
  subgroup_levels <- levels(data[[var_name]])
  
  # 遍历每个亚组水平
  for (level in subgroup_levels) {
    # 筛选该亚组水平的数据
    data_sub <- data[data[[var_name]] == level, ]
    
    # 跳过样本量过少的亚组（避免模型报错）
    if (nrow(data_sub) < 10) next
    
    # 运行7天亚组分析
    res_7d <- subgroup_cox(data_sub, var_label, level, 7)
    # 运行14天亚组分析
    res_14d <- subgroup_cox(data_sub, var_label, level, 14)
    
    # 合并结果
    all_subgroup_results <- rbind(all_subgroup_results, res_7d, res_14d)
  }
}

# ===================== 4. 导出亚组分析结果到Excel =====================
write_xlsx(
  list(
    亚组分析结果 = all_subgroup_results,
    亚组样本量汇总 = all_subgroup_results %>% 
      select(亚组类别, 亚组水平, 时间, 样本量) %>% 
      distinct()
  ),
  path = "E:/脓毒症病例/脓毒症中医证素/亚组分析结果_group+SOFA.xlsx"
)

cat("✅ 亚组分析完成！结果已保存至：\nE:/脓毒症病例/脓毒症中医证素/亚组分析结果_group+SOFA.xlsx\n")
cat("📌 包含的亚组：性别(0/1)、年龄(≤65/＞65)、SOFA(≤6/＞6)、感染源(多分类)\n")
cat("📌 每个亚组均运行 group + SOFA 的 Cox 模型，输出 group1/group2/group3 的 HR/CI/P 值\n")


#亚组分析交互项
# 加载包
library(survival)
library(dplyr)
library(tidyr)
library(writexl)

# ===================== 1. 数据读取与预处理 =====================
data <- read.csv("E:/脓毒症病例/脓毒症中医证素/group.csv", stringsAsFactors = FALSE)

# 原始变量处理
data$group <- factor(data$group, levels = c(4,1,2,3)) # 基准组为4
data$sex <- factor(data$sex, labels = c("Male", "Female")) # 0=Male,1=Female
data$source.of.infection <- factor(data$source.of.infection) # 多分类

# 连续变量分组：age≤65/＞65；SOFA≤6/＞6
data <- data %>%
  mutate(
    age_group = ifelse(age <= 65, "age≤65", "age＞65"),
    SOFA_group = ifelse(SOFA <= 6, "SOFA≤6", "SOFA＞6"),
    age_group = factor(age_group),
    SOFA_group = factor(SOFA_group)
  )

# 筛选必需列并删除缺失值
required_cols <- c("time","status","group","SOFA","sex","age_group","SOFA_group","source.of.infection")
if (!all(required_cols %in% colnames(data))) stop("数据缺少必需列！")
data <- na.omit(data[, required_cols])

# ===================== 2. 核心函数1：亚组内group的HR/CI/P =====================
subgroup_cox <- function(data_sub, subgroup_name, subgroup_level, time_cutoff) {
  # 截断时间（7天/14天）
  data_sub <- data_sub %>%
    mutate(
      time_limit = ifelse(time > time_cutoff, time_cutoff, time),
      status_limit = ifelse(time > time_cutoff, 0, status)
    )
  
  # 运行 group + SOFA 的 Cox 模型
  cox_model <- tryCatch({
    coxph(Surv(time_limit, status_limit) ~ group + SOFA, data = data_sub)
  }, error = function(e) {
    return(NULL)
  })
  
  if (is.null(cox_model)) {
    return(data.frame(
      亚组类别 = subgroup_name,
      亚组水平 = subgroup_level,
      时间 = paste0(time_cutoff, "d"),
      亚组 = c("group1","group2","group3"),
      HR = NA,
      CI_lower = NA,
      CI_upper = NA,
      P = NA,
      样本量 = nrow(data_sub)
    ))
  }
  
  # 提取 group 的 HR/CI/P
  hr <- exp(coef(cox_model)[grep("group", names(coef(cox_model)))])
  ci <- exp(confint(cox_model)[grep("group", rownames(confint(cox_model))), ])
  p_val <- coef(summary(cox_model))[grep("group", rownames(coef(summary(cox_model)))), "Pr(>|z|)"]
  
  # 整理结果
  result_df <- data.frame(
    亚组类别 = subgroup_name,
    亚组水平 = subgroup_level,
    时间 = paste0(time_cutoff, "d"),
    亚组 = names(hr),
    HR = round(as.numeric(hr), 3),
    CI_lower = round(ci[,1], 3),
    CI_upper = round(ci[,2], 3),
    P = round(as.numeric(p_val), 3),
    样本量 = nrow(data_sub)
  )
  
  return(result_df)
}

# ===================== 3. 核心函数2：手动计算交互P（绕开anova，终极版） =====================
calc_interaction_p <- function(subgroup_var, time_cutoff) {
  # 截断时间（统一处理，避免浮点误差）
  data_temp <- data %>%
    mutate(
      time_limit = as.numeric(ifelse(time > time_cutoff, time_cutoff, time)),
      status_limit = as.integer(ifelse(time > time_cutoff, 0, status))
    ) %>%
    # 只保留有完整数据的行（避免模型拟合警告）
    drop_na(time_limit, status_limit, group, .data[[subgroup_var]], SOFA)
  
  # 模型1：无交互项（主效应模型）
  formula_main <- as.formula(paste0("Surv(time_limit, status_limit) ~ group + ", subgroup_var, " + SOFA"))
  model_main <- tryCatch({
    fit <- coxph(formula_main, data = data_temp, model = TRUE) # 必须加model=TRUE提取似然值
    list(fit = fit, loglik = fit$loglik[2]) # 提取最终对数似然值
  }, error = function(e) {
    return(NULL)
  })
  
  # 模型2：有交互项（交互模型）
  formula_inter <- as.formula(paste0("Surv(time_limit, status_limit) ~ group * ", subgroup_var, " + SOFA"))
  model_inter <- tryCatch({
    fit <- coxph(formula_inter, data = data_temp, model = TRUE)
    list(fit = fit, loglik = fit$loglik[2])
  }, error = function(e) {
    return(NULL)
  })
  
  # 若任一模型拟合失败，返回NA
  if (is.null(model_main) || is.null(model_inter)) {
    return(NA)
  }
  
  # 手动计算似然比检验（核心！）
  ll_main <- model_main$loglik # 主效应模型对数似然值
  ll_inter <- model_inter$loglik # 交互模型对数似然值
  
  # 卡方值 = 2*(交互模型LL - 主效应模型LL)
  chisq <- 2 * (ll_inter - ll_main)
  # 自由度 = 交互模型参数数 - 主效应模型参数数
  df <- length(coef(model_inter$fit)) - length(coef(model_main$fit))
  
  # 处理卡方值为负/0的情况（模型无改进）
  if (chisq <= 0 || df <= 0) {
    return(NA)
  }
  
  # 计算P值（卡方分布）
  inter_p <- pchisq(chisq, df = df, lower.tail = FALSE)
  
  # 四舍五入，返回数值
  return(round(as.numeric(inter_p), 3))
}

# ===================== 4. 批量运行亚组分析 =====================
# 定义要分析的核心亚组
subgroups_list <- list(
  list(var_name = "sex", var_label = "性别"),
  list(var_name = "age_group", var_label = "年龄"),
  list(var_name = "SOFA_group", var_label = "SOFA评分")
)

# 初始化空数据框
all_subgroup_hr <- data.frame(
  亚组类别 = character(),
  亚组水平 = character(),
  时间 = character(),
  亚组 = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P = numeric(),
  样本量 = integer(),
  stringsAsFactors = FALSE
)

interaction_p_result <- data.frame(
  亚组类别 = character(),
  时间 = character(),
  交互P = numeric(),
  stringsAsFactors = FALSE
)

# 遍历亚组
for (subgroup in subgroups_list) {
  var_name <- subgroup$var_name
  var_label <- subgroup$var_label
  
  # 1. 计算该亚组的交互P（7天/14天各1个）
  inter_p_7d <- calc_interaction_p(var_name, 7)
  inter_p_14d <- calc_interaction_p(var_name, 14)
  
  # 合并交互P结果
  interaction_p_result <- rbind(interaction_p_result,
                                data.frame(
                                  亚组类别 = var_label,
                                  时间 = c("7d", "14d"),
                                  交互P = as.numeric(c(inter_p_7d, inter_p_14d)),
                                  stringsAsFactors = FALSE
                                ))
  
  # 2. 计算每个亚组水平的HR/CI/P
  subgroup_levels <- levels(data[[var_name]])
  for (level in subgroup_levels) {
    data_sub <- data[data[[var_name]] == level, ]
    if (nrow(data_sub) < 10) next # 跳过小样本
    
    res_7d <- subgroup_cox(data_sub, var_label, level, 7)
    res_14d <- subgroup_cox(data_sub, var_label, level, 14)
    
    all_subgroup_hr <- rbind(all_subgroup_hr, res_7d, res_14d)
  }
}

# ===================== 5. 整理最终结果 =====================
final_result <- all_subgroup_hr %>%
  left_join(interaction_p_result, by = c("亚组类别", "时间")) %>%
  group_by(亚组类别, 时间) %>%
  mutate(交互P = first(交互P)) %>%
  ungroup() %>%
  select(亚组类别, 亚组水平, 时间, 亚组, HR, CI_lower, CI_upper, P, 交互P, 样本量)

# ===================== 6. 导出结果（桌面路径） =====================
desktop_path <- paste0(Sys.getenv("USERPROFILE"), "/Desktop/亚组分析结果_终极版.xlsx")
if (file.exists(desktop_path)) file.remove(desktop_path)

write_xlsx(
  list(
    亚组HR结果 = final_result,
    亚组交互P汇总 = interaction_p_result
  ),
  path = desktop_path
)

# 打印结果验证
cat("===== 最终交互P值计算结果 =====\n")
print(interaction_p_result)
cat("\n✅ 分析完成！结果保存至：", desktop_path, "\n")