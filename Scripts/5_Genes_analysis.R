####################################################################################################
###################################### Libraries and helper ########################################
####################################################################################################
print("Loading packages...")
requireNamespace("utils")
min_seurat <- package_version("5.0.0")

if (!requireNamespace("Seurat", quietly = TRUE)) {
  stop("Seurat is not installed. Please install Seurat ≥ 5.0.0.", call. = FALSE)
}
if (packageVersion("Seurat") < min_seurat) {
  stop(sprintf("Seurat %s found, but ≥ %s required.",
               as.character(packageVersion("Seurat")), min_seurat),
       call. = FALSE)
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Seurat)        
  library(grid)         
  library(VennDiagram)   
})

options(readr.show_col_types = FALSE)

getenv_any <- function(keys, default) {
  for (k in keys) {
    v <- Sys.getenv(k, unset = "")
    if (nzchar(v)) return(v)
  }
  default
}

####################################################################################################
############### Use Local fallbacks only used if env is not used ###################################
####################################################################################################

LOCAL_BASE            <- "to_be_filled"        # Project base location / output root for developed directories
LOCAL_SURFACEOME_DIR  <- "to_be_filled"	       # Folder with Zurich CSPA surfaceome CSVs
LOCAL_SEURAT_OBJ      <- "to_be_filled"        # e.g. "/path/to/object.rds"
LOCAL_GROUPING        <- "to_be_filled"        # seurat_obj@meta.data column used for Idents
LOCAL_DEFAULT_ASSAY   <- "to_be_filled"        # Set default assay, e.g. "SCT"
LOCAL_POP_0           <- "to_be_filled"        # Ident name for class 0 (must match Idents) (base pop, like WT or Control)
LOCAL_POP_1           <- "to_be_filled"        # Ident name for class 1 (must match Idents) (target pop, or mutant pop...)
LOCAL_POP_0_official  <- "to_be_filled"	       # Pretty label for figures/files
LOCAL_POP_1_official  <- "to_be_filled"	       # Pretty label for figures/files
LOCAL_SPECIES_STUDY   <- "to_be_filled"	       # Used to pick: zurich_CSPA_surfaceome_<species>.csv, e.g. "human" or "mouse"

####################################################################################################
######################## Arguements (Do not change) ################################################
####################################################################################################

SEURAT_OBJ_PATH <- path.expand(getenv_any("SEURAT_OBJ", LOCAL_SEURAT_OBJ))
SURFACEOME_DIR  <- path.expand(getenv_any("SURFACEOME_DIR", LOCAL_SURFACEOME_DIR))
GROUPING 	<- getenv_any("GROUPING", LOCAL_GROUPING)
BASE 		<- getenv_any("BASE", LOCAL_BASE)
POP_0 		<- getenv_any("POP_0", LOCAL_POP_0)
POP_1 		<- getenv_any("POP_1", LOCAL_POP_1)
POP_0_official  <- getenv_any("POP_0_official", LOCAL_POP_0_official)
POP_1_official  <- getenv_any("POP_1_official", LOCAL_POP_1_official)
SPECIES_STUDY 	<- getenv_any("SPECIES_STUDY", LOCAL_SPECIES_STUDY)
DEFAULT_ASSAY 	<- getenv_any("DEFAULT_ASSAY", LOCAL_DEFAULT_ASSAY)

####################################################################################################
############################## Create directories ##################################################
####################################################################################################

analysis_dir <- file.path(BASE, "Analysis")
save_integrated_gradients_numbers <- file.path(analysis_dir, "Integrated_gradients")
save_integrated_gradients_numbers_surfaceome <- file.path(save_integrated_gradients_numbers, "surfaceome_only")
save_DEGs <- file.path(analysis_dir, "DEGs")
save_DEGs_surfaceome_only <- file.path(save_DEGs, "surfaceome_only")
save_common <- file.path(analysis_dir, "Common_DEGs_IG")
save_common_surfaceome_only <- file.path(save_common, "surfaceome_only")
save_Venn <- file.path(analysis_dir, "Venn_diagrams")

dirs_to_create <- unique(c(
  analysis_dir,
  save_integrated_gradients_numbers,
  save_integrated_gradients_numbers_surfaceome,
  save_DEGs,
  save_DEGs_surfaceome_only,
  save_common,
  save_common_surfaceome_only,
  save_Venn
))
invisible(lapply(dirs_to_create, dir.create, recursive = TRUE, showWarnings = FALSE))

####################################################################################################
################ Main analysis: Integrated Gradients (single pops) #################################
####################################################################################################
print("Loading Seurat file...")
seurat_obj <- readRDS(SEURAT_OBJ_PATH)
mat <- suppressWarnings(GetAssayData(seurat_obj, slot = "data"))

print("Loading test dataset IG importance...")
IG0 <- read_csv(file.path(analysis_dir, "pop_0_Integrated_Gradients.csv"), col_names = FALSE)
IG1 <- read_csv(file.path(analysis_dir, "pop_1_Integrated_Gradients.csv"), col_names = FALSE)

colnames(IG0)[1:2] <- c("gene", "coefficient")
colnames(IG1)[1:2] <- c("gene", "coefficient")

IG0$coefficient <- as.numeric(IG0$coefficient)
IG1$coefficient <- as.numeric(IG1$coefficient)

IG0 <- IG0 %>% arrange(desc(coefficient))
IG1 <- IG1 %>% arrange(desc(coefficient))

top_2p5_POP_0 <- IG0 %>% slice_max(order_by = coefficient, prop = 0.025, with_ties = TRUE)
top_2p5_POP_1 <- IG1 %>% slice_max(order_by = coefficient, prop = 0.025, with_ties = TRUE)

bottom_2p5_POP_0 <- IG0 %>% slice_min(order_by = coefficient, prop = 0.025, with_ties = TRUE)
bottom_2p5_POP_1 <- IG1 %>% slice_min(order_by = coefficient, prop = 0.025, with_ties = TRUE)

####################################################################################################
################ Apply surfaceome on single pops analysis ##########################################
####################################################################################################

file_name <- paste0("zurich_CSPA_surfaceome_", SPECIES_STUDY, ".csv")
file_path <- file.path(SURFACEOME_DIR, file_name)
surfaceome <- read_csv(file_path, col_names = FALSE)$X1

top_2p5_POP_0  <- top_2p5_POP_0  %>% mutate(Surface_marker = if_else(gene %in% surfaceome, "yes", "no"))
bottom_2p5_POP_0 <- bottom_2p5_POP_0 %>% mutate(Surface_marker = if_else(gene %in% surfaceome, "yes", "no"))
top_2p5_POP_1  <- top_2p5_POP_1  %>% mutate(Surface_marker = if_else(gene %in% surfaceome, "yes", "no"))
bottom_2p5_POP_1 <- bottom_2p5_POP_1 %>% mutate(Surface_marker = if_else(gene %in% surfaceome, "yes", "no"))

top_2p5_POP_0_sur     <- subset(top_2p5_POP_0,     Surface_marker == "yes")
top_2p5_POP_1_sur     <- subset(top_2p5_POP_1,     Surface_marker == "yes")
bottom_2p5_POP_0_sur  <- subset(bottom_2p5_POP_0,  Surface_marker == "yes")
bottom_2p5_POP_1_sur  <- subset(bottom_2p5_POP_1,  Surface_marker == "yes")

####################################################################################################
######################## Main analysis: Integrated Gradients (both pops) ###########################
####################################################################################################

IG_both <- inner_join(
  IG0 %>% select(gene, coef0 = coefficient),
  IG1 %>% select(gene, coef1 = coefficient),
  by = "gene"
) %>%
  mutate(coefficient = coef0 + coef1) %>%
  select(gene, coefficient) %>%
  arrange(desc(coefficient))

IG_POP_1_up_2p5 <- IG_both %>% slice_max(order_by = coefficient, prop = 0.025, with_ties = TRUE)   # up in POP_1
IG_POP_0_up_2p5 <- IG_both %>% slice_min(order_by = coefficient, prop = 0.025, with_ties = TRUE)   # up in POP_0 (more negative)

print("Saving top 2.5% and bottom 2.5 genes with most extreme IG importance...")
readr::write_lines(IG_POP_1_up_2p5$gene, file.path(save_integrated_gradients_numbers, paste0("top_2p5_up_", POP_1, "_vs_", POP_0, ".csv")))
readr::write_lines(IG_POP_0_up_2p5$gene, file.path(save_integrated_gradients_numbers, paste0("top_2p5_up_", POP_0, "_vs_", POP_1, ".csv")))

######################################################################################
################ Apply surfaceome on both pops analysis ##############################
######################################################################################

IG_POP_1_up_2p5 <- IG_POP_1_up_2p5 %>% mutate(Surface_marker = if_else(gene %in% surfaceome, "yes", "no"))
IG_POP_0_up_2p5 <- IG_POP_0_up_2p5 %>% mutate(Surface_marker = if_else(gene %in% surfaceome, "yes", "no"))

IG_POP_1_up_2p5_sur <- subset(IG_POP_1_up_2p5, Surface_marker == "yes")
IG_POP_0_up_2p5_sur <- subset(IG_POP_0_up_2p5, Surface_marker == "yes")

print("Saving surfaceome-only top 2.5% and bottom 2.5 genes with most extreme IG importance...")
readr::write_lines(IG_POP_1_up_2p5_sur$gene, file.path(save_integrated_gradients_numbers_surfaceome, paste0("top_2p5_up_", POP_1, "_vs_", POP_0, "_surfaceome.csv")))
readr::write_lines(IG_POP_0_up_2p5_sur$gene, file.path(save_integrated_gradients_numbers_surfaceome, paste0("top_2p5_up_", POP_0, "_vs_", POP_1, "_surfaceome.csv")))

#######################################################################################
############################ FindMarkers implementation ###############################
#######################################################################################
print("Performing univariate analysis with FindMarkers Seurat function...")
DefaultAssay(seurat_obj) <- DEFAULT_ASSAY

if (!GROUPING %in% colnames(seurat_obj[[]])) {
  stop(sprintf("GROUPING column '%s' not found in SEURAT_OBJ@meta.data.", GROUPING), call. = FALSE)}

Idents(seurat_obj) <- seurat_obj[[GROUPING, drop = TRUE]]

markers_POP_1_vs_POP_0 <- FindMarkers(
  seurat_obj,
  ident.1 = POP_1,
  ident.2 = POP_0,
  assay = DEFAULT_ASSAY,
  logfc.threshold = 0,
  min.pct = 0,
  recorrect_umi = FALSE
)

markers_POP_1_vs_POP_0$gene <- rownames(markers_POP_1_vs_POP_0)

markers_POP_1_vs_POP_0 <- markers_POP_1_vs_POP_0 %>%
  mutate(Surface_marker = if_else(gene %in% surfaceome, "yes", "no")) %>%
  arrange(p_val_adj)

# Keeps top 5% by adjusted p-value
print("Keeping top 5% genes with lowest p-value adjusted...")
top_k_fm <- ceiling(0.05 * nrow(markers_POP_1_vs_POP_0))
markers_POP_1_vs_POP_0_top <- markers_POP_1_vs_POP_0[seq_len(top_k_fm), ]

FM_up_POP_0 <- subset(markers_POP_1_vs_POP_0_top, avg_log2FC < 0 & p_val_adj <= 0.05)  # up in POP_0
FM_up_POP_1 <- subset(markers_POP_1_vs_POP_0_top, avg_log2FC > 0 & p_val_adj <= 0.05)  # up in POP_1

# Saves full tables (CSV) and gene lists (TXT)
print("Saving up- and down-regulated top 5% genes with lowest p-value adjusted...")
readr::write_csv(FM_up_POP_0, file.path(save_DEGs, paste0("FM_top5pct_up_", POP_0, "_vs_", POP_1, ".csv")))
readr::write_csv(FM_up_POP_1, file.path(save_DEGs, paste0("FM_top5pct_up_", POP_1, "_vs_", POP_0, ".csv")))

FM_up_POP_0_surfaceome <- subset(FM_up_POP_0, Surface_marker == "yes")
FM_up_POP_1_surfaceome <- subset(FM_up_POP_1, Surface_marker == "yes")

print("Saving surfaceome only up- and down-regulated top 5% genes with lowest p-value adjusted...")
readr::write_csv(FM_up_POP_0_surfaceome, file.path(save_DEGs_surfaceome_only, paste0("FM_top5pct_up_", POP_0, "_vs_", POP_1, "_surfaceome.csv")))
readr::write_csv(FM_up_POP_1_surfaceome, file.path(save_DEGs_surfaceome_only, paste0("FM_top5pct_up_", POP_1, "_vs_", POP_0, "_surfaceome.csv")))

#######################################################################################
######################### IG and FindMarkers common markers ###########################
#######################################################################################
print("Finding and saving common markers between up-IG importance and up-FindMarkers genes...")
print("Finding and saving common markers between down-IG importance and down-FindMarkers genes...")
POP_0_up_common <- intersect(IG_POP_0_up_2p5$gene, FM_up_POP_0$gene)
POP_1_up_common <- intersect(IG_POP_1_up_2p5$gene, FM_up_POP_1$gene)

readr::write_lines(POP_0_up_common, file.path(save_common, paste0("common_up_", POP_0, "_vs_", POP_1, ".txt")))
readr::write_lines(POP_1_up_common, file.path(save_common, paste0("common_up_", POP_1, "_vs_", POP_0, ".txt")))

POP_0_up_common_surfaceome <- intersect(IG_POP_0_up_2p5_sur$gene, FM_up_POP_0_surfaceome$gene)
POP_1_up_common_surfaceome <- intersect(IG_POP_1_up_2p5_sur$gene, FM_up_POP_1_surfaceome$gene)
print("Finding and saving surfaceome-only common markers...")
readr::write_lines(POP_0_up_common_surfaceome, file.path(save_common_surfaceome_only, paste0("common_up_", POP_0, "_vs_", POP_1, "_surfaceome.txt")))
readr::write_lines(POP_1_up_common_surfaceome, file.path(save_common_surfaceome_only, paste0("common_up_", POP_1, "_vs_", POP_0, "_surfaceome.txt")))

#######################################################################################
################################## Venn Diagrams ######################################
#######################################################################################
print("Saving results of common markers as Venn diagrams...")
## (A) Up in POP_0 (i.e., down in POP_1)
fills   <- grDevices::adjustcolor(c("#b5a11d","#1eb3b0"), alpha.f = 0.5)
borders <- c("#4a4105","#034746")

area1 <- length(IG_POP_0_up_2p5$gene)
area2 <- length(FM_up_POP_0$gene)
cross <- length(POP_0_up_common)

pdf(file = file.path(save_Venn, paste0(POP_0_official, " up vs ", POP_1_official, ".pdf")), width = 8.3, height = 9.8)
grid.newpage()
invisible(grid.text(
  label = paste0("Common upregulated markers - ", POP_0_official),
  x = 0.5, y = 0.77, gp = gpar(fontsize = 20, fontface = "plain")
))
pushViewport(viewport(x = 0.5, y = 0.45, width = unit(1, "npc"), height = unit(0.8, "npc"), name = "venn_vp"))
rot <- if (area1 < area2) 180 else 0
invisible(draw.pairwise.venn(
  area1, area2, cross,
  category = c("Deep learning", "Univariate"),
  fill = fills, col = borders, scaled = FALSE, euler.d = FALSE,
  rotation.degree = rot, lwd = 2, lty = "solid",
  cex = 1.5, cat.cex = 1.5, cat.col = borders,
  cat.pos = c(-20, 20), cat.dist = c(-0.06, -0.06)
))
popViewport()
invisible(dev.off())

## (B) Up in POP_1
fills   <- grDevices::adjustcolor(c("#d4742a","#a32496"), alpha.f = 0.5)
borders <- c("#733f17","#591a53")

area1 <- length(IG_POP_1_up_2p5$gene)
area2 <- length(FM_up_POP_1$gene)
cross <- length(POP_1_up_common)

pdf(file = file.path(save_Venn, paste0(POP_1_official, " up vs ", POP_0_official, ".pdf")), width = 8.3, height = 9.8)
grid.newpage()
invisible(grid.text(
  label = paste0("Common upregulated markers - ", POP_1_official),
  x = 0.5, y = 0.77, gp = gpar(fontsize = 20, fontface = "plain")
))
pushViewport(viewport(x = 0.5, y = 0.45, width = unit(1, "npc"), height = unit(0.8, "npc"), name = "venn_vp"))
rot <- if (area1 < area2) 180 else 0
invisible(draw.pairwise.venn(
  area1, area2, cross,
  category = c("Deep learning", "Univariate"),
  fill = fills, col = borders, scaled = FALSE, euler.d = FALSE,
  rotation.degree = rot, lwd = 2, lty = "solid",
  cex = 1.5, cat.cex = 1.5, cat.col = borders,
  cat.pos = c(-20, 20), cat.dist = c(-0.06, -0.06)
))
popViewport()
invisible(dev.off())

## (C) Surfaceome - Up in POP_0
fills   <- grDevices::adjustcolor(c("#b5a11d","#1eb3b0"), alpha.f = 0.5)
borders <- c("#4a4105","#034746")

area1 <- length(IG_POP_0_up_2p5_sur$gene)
area2 <- length(FM_up_POP_0_surfaceome$gene)
cross <- length(POP_0_up_common_surfaceome)

pdf(file = file.path(save_Venn, paste0("Surfaceome - ", POP_0_official, " up vs ", POP_1_official, ".pdf")), width = 8.3, height = 9.8)
grid.newpage()
invisible(grid.text(
  label = paste0("Common upregulated surface markers - ", POP_0_official),
  x = 0.5, y = 0.77, gp = gpar(fontsize = 20, fontface = "plain")
))
pushViewport(viewport(x = 0.5, y = 0.45, width = unit(1, "npc"), height = unit(0.8, "npc"), name = "venn_vp"))
rot <- if (area1 < area2) 180 else 0
invisible(draw.pairwise.venn(
  area1, area2, cross,
  category = c("Deep learning", "Univariate"),
  fill = fills, col = borders, scaled = FALSE, euler.d = FALSE,
  rotation.degree = rot, lwd = 2, lty = "solid",
  cex = 1.5, cat.cex = 1.5, cat.col = borders,
  cat.pos = c(-20, 20), cat.dist = c(-0.06, -0.06)
))
popViewport()
invisible(dev.off())

## (D) Surfaceome - Up in POP_1
fills   <- grDevices::adjustcolor(c("#d4742a","#a32496"), alpha.f = 0.5)
borders <- c("#733f17","#591a53")

area1 <- length(IG_POP_1_up_2p5_sur$gene)
area2 <- length(FM_up_POP_1_surfaceome$gene)
cross <- length(POP_1_up_common_surfaceome)

pdf(file = file.path(save_Venn, paste0("Surfaceome - ", POP_1_official, " up vs ", POP_0_official, ".pdf")), width = 8.3, height = 9.8)
grid.newpage()
invisible(grid.text(
  label = paste0("Common upregulated surface markers - ", POP_1_official),
  x = 0.5, y = 0.77, gp = gpar(fontsize = 20, fontface = "plain")
))
pushViewport(viewport(x = 0.5, y = 0.45, width = unit(1, "npc"), height = unit(0.8, "npc"), name = "venn_vp"))
rot <- if (area1 < area2) 180 else 0
invisible(draw.pairwise.venn(
  area1, area2, cross,
  category = c("Deep learning", "Univariate"),
  fill = fills, col = borders, scaled = FALSE, euler.d = FALSE,
  rotation.degree = rot, lwd = 2, lty = "solid",
  cex = 1.5, cat.cex = 1.5, cat.col = borders,
  cat.pos = c(-20, 20), cat.dist = c(-0.06, -0.06)
))
popViewport()
invisible(dev.off())

#############################################################################
############################ Delete leftovers files #########################
#############################################################################

targets <- file.path(analysis_dir, c("pop_0_Integrated_Gradients.csv", "pop_1_Integrated_Gradients.csv"))
to_delete <- targets[file.exists(targets)]
res <- file.remove(to_delete)

