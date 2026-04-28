#!/usr/bin/env Rscript
# =========================================================
# plot1cell circular UMAP template
# =========================================================
# 功能：
#   1) 从表达矩阵 H5AD 和注释 H5AD 中读取细胞 × 基因数据与 metadata；
#   2) 按细胞 barcode 对齐两个对象，并把注释信息合并到表达对象；
#   3) 构建 Seurat 对象，筛选指定分组和指定细胞类型；
#   4) 重新计算 PCA / UMAP，确保与 plot1cell 兼容；
#   5) 输出 plot1cell circular UMAP 图，包括 PDF、PNG 和中间 Seurat RDS。
#
# 适合上传 GitHub 的原因：
#   - 不包含个人姓名、服务器用户名、课题组路径等隐私信息；
#   - 输入、输出、分组列名、细胞类型列名、作图参数都集中在 CONFIG 区；
#   - 既可以直接修改脚本顶部参数，也可以通过命令行 key=value 方式覆盖。
#
# 最常用运行方式：
#   Rscript plot1cell_circular_umap_template_annotated.R \
#     expr_h5ad=data/merged.processed.h5ad \
#     annot_h5ad=data/annotated.final.h5ad \
#     outdir=results/plot1cell \
#     group_key=group \
#     celltype_raw=celltypist_global_label_certain \
#     target_groups=HC,UC,CD \
#     target_celltypes="CD4 T,CD8T,Treg,Monocytes"
#
# 依赖 R 包：
#   zellkonverter, SingleCellExperiment, SummarizedExperiment, S4Vectors,
#   Seurat, plot1cell, RColorBrewer, circlize
#
# 安装提示：
#   BiocManager::install(c("zellkonverter", "SingleCellExperiment", "SummarizedExperiment", "S4Vectors"))
#   install.packages(c("Seurat", "RColorBrewer", "circlize"))
#   remotes::install_github("TheHumphreysLab/plot1cell")
# =========================================================

suppressPackageStartupMessages({
  library(zellkonverter)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(S4Vectors)
  library(Seurat)
  library(plot1cell)
  library(RColorBrewer)
  library(circlize)
})

# =========================================================
# 0. Helper functions
# =========================================================
# parse_args(): 解析命令行参数。
# 支持格式：key=value
# 示例：
#   Rscript script.R expr_h5ad=data/a.h5ad outdir=results/test
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  kv <- list()
  for (arg in args) {
    if (grepl("=", arg, fixed = TRUE)) {
      x <- strsplit(arg, "=", fixed = TRUE)[[1]]
      key <- x[1]
      value <- paste(x[-1], collapse = "=")
      kv[[key]] <- value
    }
  }
  kv
}

# get_arg(): 如果命令行传了某个参数，就用命令行参数；否则用脚本默认值。
get_arg <- function(args, key, default = NULL) {
  if (!is.null(args[[key]]) && nzchar(args[[key]])) args[[key]] else default
}

# split_csv(): 把逗号分隔的字符串转成向量。
# 例如："HC,UC,CD" -> c("HC", "UC", "CD")
split_csv <- function(x) {
  x <- trimws(x)
  if (!nzchar(x)) return(character(0))
  trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

# 读取命令行参数。
args <- parse_args()

# =========================================================
# 1. CONFIG: 需要根据自己项目调整的参数都集中在这里
# =========================================================

# ---------- 1.1 输入文件 ----------
# expr_h5ad:
#   表达矩阵文件，通常是经过 QC / 标准流程处理后的 AnnData。
#   要求：细胞 barcode 在 colnames / obs_names 中。
# annot_h5ad:
#   注释文件，通常包含细胞类型、分组、样本信息等 metadata。
#   如果表达和注释在同一个 h5ad，可以把 expr_h5ad 和 annot_h5ad 设成同一个文件。
expr_h5ad  <- get_arg(args, "expr_h5ad",  "data/merged.processed.h5ad")
annot_h5ad <- get_arg(args, "annot_h5ad", "data/annotated.final.h5ad")

# ---------- 1.2 输出目录 ----------
# 所有结果会输出到这里，包括 PDF、PNG、RDS。
outdir <- get_arg(args, "outdir", "results/plot1cell_circular_umap")

# ---------- 1.3 metadata 列名 ----------
# group_key:
#   表示疾病组 / 处理组 / 实验组的列名。
#   常见例子：group, condition, disease, treatment。
# celltype_raw:
#   原始细胞类型注释列名。
#   常见例子：celltype, annotation, final_celltype_annotation, celltypist_global_label_certain。
group_key    <- get_arg(args, "group_key",    "group")
celltype_raw <- get_arg(args, "celltype_raw", "celltypist_global_label_certain")

# ---------- 1.4 需要展示的分组和细胞类型 ----------
# target_groups:
#   只保留这些实验分组。默认适合人 IBD 数据：HC / UC / CD。
#   如果是小鼠 DSS 模型，可以改成：control,DSS
# target_celltypes:
#   只保留这些细胞类型。
#   名称必须和后面“细胞类型标准化”之后的名称一致。
# 命令行覆盖示例：
#   target_groups=control,DSS
#   target_celltypes="Epithelial,Fibroblast,Macrophage"
target_groups <- split_csv(get_arg(args, "target_groups", "HC,UC,CD"))
target_celltypes <- split_csv(get_arg(args, "target_celltypes", "CD4 T,CD8T,Treg,Monocytes"))

# ---------- 1.5 输出文件名 ----------
# 一般不需要改。如果一个项目里画多张图，可以修改文件名前缀。
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
pdf_file <- file.path(outdir, "plot1cell_circular_umap.pdf")
png_file <- file.path(outdir, "plot1cell_circular_umap.png")
rds_file <- file.path(outdir, "plot1cell_input_seurat.rds")

# ---------- 1.6 过滤参数 ----------
# min_cells_per_type:
#   每个细胞类型至少保留多少个细胞。
#   太小的群会让 plot1cell sector 很窄，容易报错或图形不好看。
#   如果你的数据量较小，可以调低到 10 或 20；数据量大可以调高到 50 / 100。
min_cells_per_type <- as.integer(get_arg(args, "min_cells_per_type", "30"))

# ---------- 1.7 Seurat 降维参数 ----------
# n_hvg:
#   高变基因数量。常用 2000 或 3000。
# n_pcs:
#   PCA 计算的主成分数量。
# dims_use:
#   用于邻居图和 UMAP 的 PCA 维度，例如 1:20。
n_hvg <- as.integer(get_arg(args, "n_hvg", "2000"))
n_pcs <- as.integer(get_arg(args, "n_pcs", "30"))
dims_use <- seq_len(as.integer(get_arg(args, "dims_use", "20")))

# ---------- 1.8 plot1cell / circlize 图形参数 ----------
# circlize_scale:
#   控制 circular UMAP 整体缩放。
#   如果中间图形被切掉/挤压，可尝试 0.6、0.7、0.8、1.0、1.2。
# cell_padding:
#   sector 间距。第 1 和第 3 个值常用于调整 sector 之间的空隙。
# plot_pt_size:
#   点大小。细胞很多时建议 0.05-0.15；细胞较少可用 0.2-0.4。
# plot_kde2d_n:
#   密度估计网格精度。数值越大越细，但可能更慢。
# plot_repel:
#   是否用 repel 避免标签重叠。TRUE 更美观但可能更慢。
# plot_label_cex:
#   标签字体大小。
# legend_cex:
#   图例字体大小。
circlize_scale <- as.numeric(get_arg(args, "circlize_scale", "0.7"))
cell_padding <- c(0.003, 0, 0.003, 0)

plot_do_label  <- TRUE
plot_pt_size   <- as.numeric(get_arg(args, "plot_pt_size", "0.20"))
plot_kde2d_n   <- as.integer(get_arg(args, "plot_kde2d_n", "50"))
plot_repel     <- as.logical(get_arg(args, "plot_repel", "FALSE"))
plot_label_cex <- as.numeric(get_arg(args, "plot_label_cex", "0.45"))
plot_bg_color  <- get_arg(args, "plot_bg_color", "white")

# ---------- 1.9 输出图片尺寸 ----------
# 如果图被截断，优先增大 pdf_width / pdf_height 或 png_width / png_height。
pdf_width  <- as.numeric(get_arg(args, "pdf_width", "9"))
pdf_height <- as.numeric(get_arg(args, "pdf_height", "9"))
png_width  <- as.integer(get_arg(args, "png_width", "1800"))
png_height <- as.integer(get_arg(args, "png_height", "1800"))
png_res    <- as.integer(get_arg(args, "png_res", "220"))
legend_cex <- as.numeric(get_arg(args, "legend_cex", "0.75"))

# =========================================================
# 2. Color palettes: 颜色参数
# =========================================================
# 这里可以手动指定细胞类型和分组颜色。
# 注意：名字必须和 celltype_plot1cell / group_plot1cell 中的类别完全一致。
# 如果某些类别没有指定颜色，脚本会自动补色。
celltype_palette <- c(
  "CD4 T"     = "#E64B35",
  "CD8T"      = "#4DBBD5",
  "Treg"      = "#00A087",
  "Monocytes" = "#3C5488"
)

group_palette <- c(
  "HC" = "#FC8D62",
  "UC" = "#8DA0CB",
  "CD" = "#66C2A5",
  "control" = "#66C2A5",
  "DSS" = "#E64B35"
)

# 自动生成颜色。类别数量超过给定 palette 时，用 colorRampPalette 补色。
make_colors <- function(n, palette) {
  if (n <= length(palette)) {
    palette[seq_len(n)]
  } else {
    grDevices::colorRampPalette(palette)(n)
  }
}

# =========================================================
# 3. Environment and input checks
# =========================================================
# 打印运行环境，方便 GitHub issue / 复现实验时排查版本问题。
cat("===== R ENV CHECK =====\n")
cat("R.home: ", R.home(), "\n")
cat("Rscript: ", Sys.which("Rscript"), "\n")
cat("Seurat version: ", as.character(packageVersion("Seurat")), "\n")
cat("plot1cell version: ", as.character(packageVersion("plot1cell")), "\n")
cat("=======================\n")

# 检查输入文件是否存在。
if (!file.exists(expr_h5ad)) {
  stop("Expression H5AD file not found: ", expr_h5ad)
}
if (!file.exists(annot_h5ad)) {
  stop("Annotation H5AD file not found: ", annot_h5ad)
}

# =========================================================
# 4. Read H5AD files
# =========================================================
# 使用 zellkonverter 的 R reader 读取 h5ad，避免部分 reticulate / Python 环境问题。
message("Reading H5AD files with native R reader ...")
expr  <- suppressWarnings(zellkonverter::readH5AD(expr_h5ad, reader = "R"))
annot <- suppressWarnings(zellkonverter::readH5AD(annot_h5ad, reader = "R"))

# 取两个 h5ad 的共同细胞，确保表达矩阵和注释 metadata 一一对应。
common_cells <- intersect(colnames(expr), colnames(annot))
if (length(common_cells) == 0) {
  stop("No overlapping cells between expression and annotation H5AD files.")
}

expr  <- expr[, common_cells]
annot <- annot[, common_cells]
annot <- annot[, colnames(expr)]

# =========================================================
# 5. Merge metadata
# =========================================================
# cd_expr: 表达对象自带 metadata
# cd_annot: 注释对象 metadata
# 后者会覆盖/补充前者同名列。
message("Merging metadata ...")
cd_expr  <- as.data.frame(SummarizedExperiment::colData(expr))
cd_annot <- as.data.frame(SummarizedExperiment::colData(annot))
cd_expr[colnames(cd_annot)] <- cd_annot

# =========================================================
# 6. Force unique cell names
# =========================================================
# Seurat 要求细胞名唯一。这里用 make.unique 防止 barcode 重复。
cells_unique <- make.unique(as.character(colnames(expr)))

colnames(expr)  <- cells_unique
colnames(annot) <- cells_unique
rownames(cd_expr) <- cells_unique

mat <- SummarizedExperiment::assay(expr)
colnames(mat) <- cells_unique

# 对齐检查：表达矩阵列名必须和 metadata 行名完全一致。
stopifnot(sum(duplicated(colnames(mat))) == 0)
stopifnot(sum(duplicated(rownames(cd_expr))) == 0)
stopifnot(identical(colnames(mat), rownames(cd_expr)))

# =========================================================
# 7. Build Seurat object
# =========================================================
message("Building Seurat object ...")
obj <- CreateSeuratObject(
  counts = mat,
  meta.data = cd_expr,
  assay = "RNA"
)

# =========================================================
# 8. Standardize cell type annotation
# =========================================================
# 这一段是最需要根据自己数据修改的地方。
# 目的：把不同来源/不同注释工具的细胞类型名称合并成统一名称，方便画图。
#
# 例如原始注释可能有：Activated CD4 T、Th1、Th17、Tfh
# 这里统一成：CD4 T
#
# 如果你不想合并细胞类型，可以删除或注释掉下面 ct[...] <- ... 这些行。
if (!(celltype_raw %in% colnames(obj@meta.data))) {
  stop("Cell type metadata column not found: ", celltype_raw)
}
if (!(group_key %in% colnames(obj@meta.data))) {
  stop("Group metadata column not found: ", group_key)
}

ct <- as.character(obj@meta.data[[celltype_raw]])

# ---------- 按需修改：细胞类型名称合并规则 ----------
ct[ct %in% c("Activated CD4 T", "Th1", "Th17", "Tfh")] <- "CD4 T"
ct[ct %in% c("Activated CD8 T", "CD8 Tmem")] <- "CD8T"
ct[ct %in% c("Treg", "Regulatory T")] <- "Treg"
ct[ct %in% c("Monocytes", "Macrophages", "Classical monocytes")] <- "Monocytes"

# 保存标准化后的作图列。
obj$celltype_plot1cell <- ct
obj$group_plot1cell    <- as.character(obj@meta.data[[group_key]])

# =========================================================
# 9. Filter target groups and cell types
# =========================================================
# 只保留 CONFIG 中指定的 target_groups 和 target_celltypes。
message("Filtering target groups and cell types ...")
obj <- subset(
  obj,
  subset = group_plot1cell %in% target_groups &
    celltype_plot1cell %in% target_celltypes
)

if (ncol(obj) == 0) {
  stop("No cells left after filtering target groups and cell types. Check target_groups and target_celltypes.")
}

cat("\n===== AFTER FILTER =====\n")
print(table(obj$group_plot1cell))
print(table(obj$celltype_plot1cell))

# 去除细胞数过少的细胞类型，避免 circlize sector 太小导致图形异常。
tab <- sort(table(obj$celltype_plot1cell), decreasing = TRUE)
keep_types <- names(tab)[tab >= min_cells_per_type]
obj <- subset(obj, subset = celltype_plot1cell %in% keep_types)

if (ncol(obj) == 0) {
  stop("No cells left after min_cells_per_type filtering. Lower min_cells_per_type or check annotations.")
}

obj$celltype_plot1cell <- droplevels(factor(obj$celltype_plot1cell))
obj$group_plot1cell    <- as.character(obj$group_plot1cell)
Idents(obj) <- "celltype_plot1cell"

cat("\n===== AFTER MIN CELL FILTER =====\n")
print(table(obj$group_plot1cell))
print(table(obj$celltype_plot1cell))

# =========================================================
# 10. Recompute PCA/UMAP inside Seurat
# =========================================================
# plot1cell 对 Seurat 对象中的 reduction 和细胞顺序比较敏感。
# 这里重新计算 NormalizeData / HVG / ScaleData / PCA / UMAP，保证 reduction 与当前筛选后的细胞一致。
message("Recomputing PCA/UMAP inside Seurat for plot1cell compatibility ...")
DefaultAssay(obj) <- "RNA"

obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = n_hvg, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = n_pcs, verbose = FALSE)
obj <- FindNeighbors(obj, dims = dims_use, verbose = FALSE)
obj <- RunUMAP(obj, dims = dims_use, reduction = "pca", reduction.name = "umap", verbose = FALSE)

if (!("umap" %in% names(obj@reductions))) {
  stop("Failed to create Seurat UMAP reduction.")
}

cat("\n===== UMAP CHECK =====\n")
cat("duplicated UMAP rownames: ", sum(duplicated(rownames(Embeddings(obj, "umap")))), "\n")
cat("UMAP rownames identical to object cells: ",
    identical(rownames(Embeddings(obj, "umap")), colnames(obj)), "\n")

# =========================================================
# 11. Prepare plot1cell data
# =========================================================
# prepare_circlize_data 会把 Seurat UMAP 坐标转换为 plot_circlize 所需格式。
# scale 参数会影响圆形布局大小。
message("Preparing circlize data with plot1cell ...")
circ_data <- plot1cell::prepare_circlize_data(obj, scale = circlize_scale)

# plot1cell 默认会使用 Cluster 列。这里指定 Cluster 为标准化后的细胞类型。
circ_data$Cluster <- circ_data$celltype_plot1cell

# =========================================================
# 12. Colors
# =========================================================
# 根据实际保留下来的细胞类型/分组生成颜色向量。
celltypes <- levels(obj$celltype_plot1cell)
groups    <- sort(unique(obj$group_plot1cell))

cluster_colors <- celltype_palette[celltypes]
missing_ct <- setdiff(celltypes, names(cluster_colors))
if (length(missing_ct) > 0) {
  extra_cols <- make_colors(length(missing_ct), palette = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488"))
  names(extra_cols) <- missing_ct
  cluster_colors <- c(cluster_colors, extra_cols)
}
cluster_colors <- cluster_colors[celltypes]

group_colors <- group_palette[groups]
missing_groups <- setdiff(groups, names(group_palette))
if (length(missing_groups) > 0) {
  extra_cols <- make_colors(length(missing_groups), palette = c("#FC8D62", "#8DA0CB", "#66C2A5", "#E78AC3"))
  names(extra_cols) <- missing_groups
  group_colors <- c(group_colors, extra_cols)
}
group_colors <- group_colors[groups]

# =========================================================
# 13. Save intermediate object
# =========================================================
# 保存筛选和降维后的 Seurat 对象，方便后续复查或重新作图。
saveRDS(obj, rds_file)

# =========================================================
# 14. Plot function
# =========================================================
# device:
#   pdf 或 png。
# outfile:
#   输出文件路径。
plot_one <- function(device = c("pdf", "png"), outfile) {
  device <- match.arg(device)

  # 每次画 circlize 图前清空旧布局，避免多个图相互影响。
  circlize::circos.clear()
  circlize::circos.par(cell.padding = cell_padding)

  if (device == "pdf") {
    grDevices::pdf(outfile, width = pdf_width, height = pdf_height)
  } else {
    grDevices::png(outfile, width = png_width, height = png_height, res = png_res)
  }

  on.exit({
    grDevices::dev.off()
    circlize::circos.clear()
  }, add = TRUE)

  # 主图：circular UMAP，颜色按细胞类型。
  plot1cell::plot_circlize(
    circ_data,
    do.label  = plot_do_label,
    pt.size   = plot_pt_size,
    col.use   = cluster_colors,
    bg.color  = plot_bg_color,
    kde2d.n   = plot_kde2d_n,
    repel     = plot_repel,
    label.cex = plot_label_cex
  )

  # 外圈 track 1：实验分组。
  plot1cell::add_track(
    circ_data,
    group = "group_plot1cell",
    colors = group_colors,
    track_num = 2
  )

  # 外圈 track 2：细胞类型。
  plot1cell::add_track(
    circ_data,
    group = "celltype_plot1cell",
    colors = cluster_colors,
    track_num = 3
  )

  # 图例：默认只显示 group 图例。细胞类型颜色已经在图中和标签中体现。
  graphics::legend(
    "topright",
    legend = names(group_colors),
    fill   = group_colors,
    title  = "Group",
    cex    = legend_cex,
    bty    = "n"
  )
}

# =========================================================
# 15. Run plots
# =========================================================
message("Plotting PDF ...")
plot_one(device = "pdf", outfile = pdf_file)

message("Plotting PNG ...")
plot_one(device = "png", outfile = png_file)

message("Done.")
message("PDF: ", pdf_file)
message("PNG: ", png_file)
message("RDS: ", rds_file)
