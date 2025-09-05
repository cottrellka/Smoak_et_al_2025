# Load necessary libraries

#library(edgeR)
library(ggplot2)
library(dplyr)
library(extrafont)
library(gridExtra)
#library(RGraphics)
library(data.table)
#library(limma)
#library(Biobase)
#library(DESeq2)
#library(biomaRt)
#library(randomForest)
library(ggpubr)
library(ggrepel)
library(ggbeeswarm)
library(forcats)
library(gridExtra)
library(cowplot)
library(patchwork)
library(biomaRt)
library(matrixStats)
library(purrr)
library(boot)

# Load fonts
#extrafont::loadfonts(device="win")
#fonts()

#library(systemfonts)

library(showtext)

font_add(family = "Arial", regular = "C:\\WINDOWS\\Fonts\\arial.ttf")

showtext.auto()
showtext_opts(dpi = 300)



# Define a custom theme for ggplot2
theme_science <- function (base_size = 7, base_family = "Arial") 
{
  theme_bw(base_size = base_size, base_family = base_family) %+replace% 
    theme(panel.border = element_blank(), axis.line = element_line(colour = "black", size=0.3), axis.text = element_text(colour = "black", size = base_size),
          panel.grid.major = element_line(), panel.grid.major.x = element_blank(), plot.title = element_text(size = base_size),
          #axis.line.x = element_line(colour= "black", size=0.7),  axis.line.y = element_line(colour= "black", size=0.7),
          panel.grid.major.y = element_blank(), panel.grid.minor = element_line(), 
          panel.grid.minor.x = element_blank(), panel.grid.minor.y = element_blank(), 
          strip.background = element_rect(colour = "black", 
                                          size = 0.5), legend.key = element_blank())
}





# Define a function for formatting numeric values
scaleFUN <- function(x) sprintf("%.2f", x)

# Set color palette
cbPalette <- c("#440154FF", "#31688EFF", "#35B779FF", "#E69F00", "#CC79A7")
palette2 <- c(cbPalette[1], cbPalette[2])

# Set working directory
setwd("/Users/kacottre/Desktop/DepMap")

# Read cell line annotations
#cell line annotations from Marcotte et al., 2016, https://github.com/neellab/bfg/tree/gh-pages/data/annotations
cell_line_subtypes <- read.delim("cell_line_subtypes_corrected.txt")

#read depmap cell line information
cell_line_info <- fread("DepMap_24Q2/Model.csv")

cell_line_ids <- cell_line_info[,c("ModelID", "CCLEName")]

# Read DEMETER2 scores
#read in DEMETER2 scores from DepMap portal
demeter2 <- fread("DepMap_24Q4/RNAi_(Achilles+DRIVE+Marcotte,_DEMETER2)_subsetted.csv")

str(demeter2)

demeter2 <- data.frame(demeter2)

#read in CHRONOS scores from DepMap portal, get just ADAR scores
CHRONOS <- fread("DepMap_24Q4/CRISPR_(DepMap_Public_24Q4+Score,_Chronos)_subsetted.csv")

str(CHRONOS)

CHRONOS <- data.frame(CHRONOS)

# Merge DEMETER2 and CHRONOS scores
Dependency <- merge(CHRONOS, demeter2, by = "V1", all = TRUE)
CHRONOS_long <- tidyr::gather(CHRONOS, "Gene", "CHRONOS", -V1)
demeter2_long <- tidyr::gather(demeter2, "Gene", "DEMETER2", -V1)

CHRONOS_long$ID <- paste(CHRONOS_long$V1, CHRONOS_long$Gene, sep = "_")
demeter2_long$ID <- paste(demeter2_long$V1, demeter2_long$Gene, sep = "_")

Dependency_all <- merge(CHRONOS_long, demeter2_long, by = "ID", all = TRUE)

#split row.names by '_' and make new columns with cell_line and Site
out <- strsplit(Dependency_all$ID, "_", fixed = TRUE)
out <- do.call(rbind, out)
out <- as.data.frame(out)

Dependency_all$DepMap_ID <- out$V1

Dependency_all$Gene <- out$V2

Dependency_all$ID <- NULL

Dependency_all$V1.x <- NULL
Dependency_all$V1.y <- NULL
Dependency_all$Gene.x <- NULL
Dependency_all$Gene.y <- NULL


Dependency_adar <- subset(Dependency_all, Gene == "ADAR")

Dependency_adar <- merge(Dependency_adar, cell_line_ids, by.x = "DepMap_ID", by.y = "ModelID")

Dependency_adar$CCLEName <- gsub("_BREAST", "", Dependency_adar$CCLEName)

Dependency_adar_sub <- subset(Dependency_adar, CCLEName %in% c("HCC1806", "BT549", "MDAMB453", "MDAMB468"))

Dependency_adar_sub_long <- tidyr::gather(Dependency_adar_sub, "Type", "score", 2:3)

ggplot(Dependency_adar_sub_long, aes(score, reorder(CCLEName, -score), colour = Type, group = Type)) + 
  geom_point(alpha = 0.7, position = position_dodge(width = 0.5)) +  theme_science() + 
  geom_vline(xintercept = -0.5, linetype = "dashed", colour = "grey") + geom_vline(xintercept = 0, colour = "black") +
  labs(x = "Dependency Score", colour = "") + theme(axis.title.y = element_blank(), legend.position = "bottom", legend.key.size = unit(0.3, "cm")) + 
  scale_colour_manual(values = c("black", "grey")) + geom_hline(yintercept = c(1.5,2.5,3.5), colour = "grey")
ggsave("adar1_dependency.tiff", height = 2, width = 2, units = "in", dpi = 300)
ggsave("adar1_dependency.eps", height = 2, width = 2, units = "in", dpi = 300, device = cairo_ps)

