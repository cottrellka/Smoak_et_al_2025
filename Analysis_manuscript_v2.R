library(ggplot2)
library(drc)
library(dplyr)
library(extrafont)
library(gridExtra)
library(RGraphics)
library(data.table)
library(ggpubr)
library(viridis)
library(scales)
library(showtext)
library(DescTools)
library(ggh4x)

font_add(family = "Arial", regular = "C:\\WINDOWS\\Fonts\\arial.ttf")

showtext.auto()
showtext_opts(dpi = 300)

#Theme Information
#windowsFonts("Arial Black" = windowsFont("Arial Black"))

theme_science <- function (base_size = 7, base_family = "Arial") 
{
  theme_bw(base_size = base_size, base_family = base_family) %+replace% 
    theme(panel.border = element_blank(), axis.line = element_line(colour = "black", size=0.3), axis.text = element_text(colour = "black", size = base_size),
          panel.grid.major = element_line(), panel.grid.major.x = element_blank(), plot.title = element_text(size = base_size),
          #axis.line.x = element_line(colour= "black", size=0.7),  axis.line.y = element_line(colour= "black", size=0.7),
          panel.grid.major.y = element_blank(), panel.grid.minor = element_line(), strip.text = element_text(size = base_size), 
          panel.grid.minor.x = element_blank(), panel.grid.minor.y = element_blank(), legend.background=element_blank(),  
          strip.background = element_rect(colour = "black", size = 0.5), legend.key = element_blank())
}

makeStars <- function(x){
  stars <- c("***", "**", "*", "ns")
  vec <- c(0, 0.001, 0.01, 0.05, 1)
  i <- findInterval(x, vec)
  stars[i]
}


scaleFUN <- function(x) sprintf("%.2f", x)

cbPalette <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
cbviridis <- c("#440154FF", "#31688EFF", "#35B779FF", "#E69F00")


q_colors =  4 # for no particular reason
v_colors =  viridis(q_colors, option = "D")

#Define dataframe and omit blank values  
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))


####cell viability dose response ----
#read in viability data for zys-1
combined_zys <- fread("combined_cellline.csv")

#fit ll.4 model to data
zys <- drm(Viability ~ Concentration, Cell_line, data = combined_zys, fct = LL.4(),
           pmodels = data.frame(Cell_line, Cell_line, 100, Cell_line))
summary(zys)
#find EC50 from model
ed_cell_lines <- as.data.frame(ED(zys, 50))

#group viability data by cell line and concentration
combined_zys <- dplyr::group_by(combined_zys, Cell_line, Concentration)

#summarise data
combined_zys_sum <- dplyr::summarise(combined_zys, Viability_mean = mean(Viability), SD = sd(Viability))

#plot dose response curves and save
ggplot(combined_zys,aes(Concentration, Viability, colour = Cell_line)) + geom_point(size = 0.1) + 
  geom_smooth(method = drm, method.args = list(fct = L.4()), se = FALSE, size = 0.3, alpha = 0.5) +
  scale_x_log10(breaks = unique(combined_zys$Concentration), labels = c(0, 0.01, 0.1, 0.5, 1, 2, 5, 10)) + theme_science() + 
  geom_hline(yintercept = 100, size = 1, colour = "grey", linetype = "dashed", linewidth = 0.3) +
  geom_linerange(data = combined_zys_sum, aes(x = Concentration, y = Viability_mean, ymin = Viability_mean - SD, ymax = Viability_mean + SD), size = 0.2, alpha = 0.5) +
  theme(legend.position = c(0.8, 0.53), legend.title = element_blank()) + xlab(expression(paste("ZYS-1 (", mu, "M)"))) + ylab("Relative Viability") +
  scale_y_continuous(breaks = c(0,25,50,75,100)) +
  scale_colour_manual(values = cbviridis, limits = c("HCC1806", "MDA-MB-468", "BT-549", "MDA-MB-453"), 
                      labels = c(paste("HCC1806\n", round(ed_cell_lines["e:HCC1806:50",1], digits = 2), 
                                       "+/-", round(ed_cell_lines["e:HCC1806:50",2], digits = 2), sep = " "),
                                 paste("MDA-MB-468\n", round(ed_cell_lines["e:MDA-MB-468:50",1], digits = 2), 
                                                           "+/-", round(ed_cell_lines["e:MDA-MB-468:50",2], digits = 2), sep = " "),
                                                     paste("BT-549\n", round(ed_cell_lines["e:BT-549:50",1], digits = 2), 
                                                           "+/-", round(ed_cell_lines["e:BT-549:50",2], digits = 2), sep = " "),
                                                    paste("MDA-MB-453\n", round(ed_cell_lines["e:MDA-MB-453:50",1], digits = 2), 
                                                            "+/-", round(ed_cell_lines["e:MDA-MB-453:50",2], digits = 2), sep = " ")))
ggsave("dose_response.tiff", height = 2, width = 2.5, units = "in", dpi = 300)
ggsave("dose_response.eps", height = 2, width = 2.5, units = "in", dpi = 300, device = cairo_ps)

zys <- NULL

#####dose response in ADAR KO
#read in viability data for zys-1
adarko_zys <- fread("adar_ko_dose.csv")

#fit ll.4 model to data
zys <- drm(Viability ~ Concentration, Condition, data = adarko_zys, fct = LL.4(),
           pmodels = data.frame(Condition, Condition, 100, Condition))
summary(zys)
#find EC50 from model
ed_ko <- as.data.frame(ED(zys, 50))

#group viability data by cell line and concentration
adarko_zys <- dplyr::group_by(adarko_zys, Condition, Concentration)

#summarise data
adarko_zys_sum <- dplyr::summarise(adarko_zys, Viability_mean = mean(Viability), SD = sd(Viability))

#plot dose response curves and save
ggplot(adarko_zys,aes(Concentration, Viability, colour = Condition)) + geom_point(size = 0.1) +
  geom_smooth(method = drm, method.args = list(fct = L.4()), se = FALSE, size = 0.5, alpha = 0.5) +
  scale_x_log10(breaks = unique(adarko_zys$Concentration), labels = c(0, 0.01, 0.1, 0.5, 1, 2, 5, 10)) + theme_science() +
  geom_hline(yintercept = 100, size = 1, colour = "grey", linetype = "dashed", linewidth = 0.3) +
  geom_pointrange(data = adarko_zys_sum, aes(x = Concentration, y = Viability_mean, ymin = Viability_mean - SD, ymax = Viability_mean + SD), size = 0.2, alpha = 0.5) +
  theme(legend.position = c(0.8, 0.53), legend.title = element_blank()) + xlab(expression(paste("ZYS-1 (", mu, "M)"))) + ylab("Relative Viability") +
  scale_y_continuous(breaks = c(0,25,50,75,100)) +
  scale_colour_manual(values = cbviridis[c(2,3)], limits = c("WT", "KO"),
                      labels = c(paste("WT\nEC50", round(ed_ko["e:WT:50",1], digits = 2),
                                                           "+/-", round(ed_ko["e:WT:50",2], digits = 2), sep = " "),
                                                     paste("KO\nEC50", round(ed_ko["e:KO:50",1], digits = 2),
                                                           "+/-", round(ed_ko["e:KO:50",2], digits = 2), sep = " ")))
ggsave("ko_zys_dose.tiff", height = 2, width = 2.5, units = "in", dpi = 300)
ggsave("ko_zys_dose.eps", height = 2, width = 2.5, units = "in", dpi = 300, device = cairo_ps)






####in vitro data ----

invitro <- fread("in_vitro_editing.csv")

invitro <- subset(invitro, !Replicate == 1)

invitro_sum <- dplyr::group_by(invitro, Condition)

invitro_sum<- dplyr::summarise(invitro_sum, mean_editing = mean(PercentEditing), sd_editing = sd(PercentEditing))


ggplot(invitro, aes(Condition, PercentEditing)) +
  geom_jitter(aes(shape = as.factor(Replicate)), width = 0.12, size = 0.3) + theme_science(base_size = 7) +
  scale_x_discrete(limits = c("DMSO", "0.01", "0.1", "0.5", "1", "2", "5", "10")) + labs(x = expression(paste("ZYS-1 (", mu, "M)")), y = "Percent Editing", colour = "", fill = "") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + xlab(expression(paste("ZYS-1 (", mu, "M)"))) +
  theme(legend.key.size = unit(0.3, "cm"), legend.position = "bottom", axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  guides(shape = "none") + geom_col(data = invitro_sum, aes(Condition, mean_editing), width = 0.5, fill = "white", alpha = 0, linewidth = 0.3, colour = "black") +
  geom_errorbar(data = invitro_sum, aes(x = Condition, ymax = mean_editing + sd_editing, ymin = mean_editing - sd_editing, y = mean_editing), width=0.2, linewidth = 0.3) 
ggsave("invitro_editing.tiff", height =2, width = 2, units = "in")
ggsave("invitro_editing.eps", height =2, width = 2, units = "in", device = cairo_ps)


invitro <- fread("in_vitro_editing.csv")

invitro <- subset(invitro, Replicate == 1)

invitro_sum <- dplyr::group_by(invitro, Condition)

invitro_sum<- dplyr::summarise(invitro_sum, mean_editing = mean(PercentEditing), sd_editing = sd(PercentEditing))


ggplot(invitro, aes(Condition, PercentEditing)) +
  geom_jitter(aes(shape = as.factor(Replicate)), width = 0.12, size = 0.3, alpha = 0) + theme_science(base_size = 7) +
  scale_x_discrete(limits = c("DMSO", "0.01", "0.1", "0.5", "1", "2", "5", "10")) + labs(x = expression(paste("ZYS-1 (", mu, "M)")), y = "Percent Editing", colour = "", fill = "") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + xlab(expression(paste("ZYS-1 (", mu, "M)"))) +
  theme(legend.key.size = unit(0.3, "cm"), legend.position = "bottom", axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  guides(shape = "none") + geom_col(data = invitro_sum, aes(Condition, mean_editing), width = 0.5, fill = "white", alpha = 0, linewidth = 0.3, colour = "black") +
  geom_errorbar(data = invitro_sum, aes(x = Condition, ymax = mean_editing + sd_editing, ymin = mean_editing - sd_editing, y = mean_editing), width=0.2, linewidth = 0.3) 
ggsave("invitro_editing_r1.tiff", height =2, width = 2, units = "in")
ggsave("invitro_editing_r1.eps", height =2, width = 2, units = "in", device = cairo_ps)




###qPCR zys1 ----

qPCR_zys1 <- fread("qpcr_relative_zys1.csv")
qPCR_zys1$Cell_line <- gsub("MB468", "MDA-MB-468", qPCR_zys1$Cell_line)
qPCR_zys1$Cell_line <- factor(qPCR_zys1$Cell_line, levels = c("HCC1806", "MDA-MB-468"))


#group and summarise data
qPCR_zys1_sum <- dplyr::group_by(qPCR_zys1, Cell_line, Gene, Sample)

qPCR_zys1_sum<- dplyr::summarise(qPCR_zys1_sum, mean_expression = mean(Fold_Change), sd_expression = sd(Fold_Change))



ggplot(subset(qPCR_zys1, Gene %in% c("IRF1", "IFIT2", "IFIH1", "PARP14")), aes(Sample, 2^-(Fold_Change), colour = Gene, group = Gene)) +
  geom_point(aes(shape = as.factor(Replicate)), size = 0.3, 
             position = position_jitterdodge(dodge.width = 0.7)) + theme_science() + 
  scale_x_discrete(limits = c("DMSO", "X0.5", "X1"), labels = c("DMSO", "0.5", "1.0")) + 
  labs(x = expression(paste("ZYS-1 (", mu, "M)")), y = "Relative Expression", colour = "", fill = "", title  =  "IFN Stimulated Genes") + 
  scale_y_continuous(limits = c(0,2.5), breaks = c(0,0.5,1,1.5,2.0,2.5), expand = expansion(mult = c(0, 0.1))) +
  geom_hline(yintercept = 1, size = 0.3, colour = "grey", linetype = "dashed") +
  theme(legend.key.size = unit(0.3, "cm"), legend.position = c(0.15,0.8),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), strip.background = element_blank()) +
  guides(shape = "none") + facet_grid2(cols = vars(Cell_line)) + facet_grid2(cols = vars(Cell_line)) +
  scale_colour_manual(values = cbPalette) + scale_fill_manual(values = cbPalette) +
  geom_col(data = subset(qPCR_zys1_sum, Gene %in% c("IRF1", "IFIT2", "IFIH1", "PARP14")), aes(Sample, 2^-(mean_expression), colour = Gene, fill = Gene),
           width = 0.5, alpha = 0.2, linewidth = 0.3, position = position_dodge(width = 0.7)) +
  geom_errorbar(data = subset(qPCR_zys1_sum, Gene %in% c("IRF1", "IFIT2", "IFIH1", "PARP14")), 
                aes(x = Sample, colour = Gene, ymax = 2^-(mean_expression + sd_expression), 
                    ymin = 2^-(mean_expression - sd_expression), y = 2^-(mean_expression)), width=0.2, linewidth = 0.3,
                position = position_dodge(width = 0.7)) 
ggsave("qPCR_zys1.tiff", height = 2.2, width = 2.5, units = "in", dpi = 300)
ggsave("qPCR_zys1.eps", height = 2.2, width = 2.5, units = "in", dpi = 300, device = cairo_ps)


####ff zys1 #####
ff_zys1 <- fread("ff_zys1_summarized.csv")
ff_zys1$Cell_line <- factor(ff_zys1$Cell_line, levels = c("HCC1806", "MDA-MB-468", "BT-549", "MDA-MB-453"))

ff_zys1 <- na.omit(ff_zys1)

ff_zys1$PercentArea <- 100*ff_zys1$PercentArea

#group and summarise data
ff_zys1_sum <- dplyr::group_by(ff_zys1, Cell_line, Condition)

ff_zys1_sum<- dplyr::summarise(ff_zys1_sum, mean_area = mean(PercentArea), sd_area = sd(PercentArea))

ff_zys1_hcc1806 <-subset(ff_zys1, Cell_line == "HCC1806")

ff_zys1_hcc1806$Condition <- factor(as.factor(ff_zys1_hcc1806$Condition), levels = c("DMSO", "0.1", "1"))

hcc1806 <- aov(PercentArea ~ Condition, data = ff_zys1_hcc1806)
summary(hcc1806)

hcc1806ff <- DunnettTest(PercentArea ~ Condition, data = ff_zys1_hcc1806)
hcc1806ff <- as.data.frame(hcc1806ff$DMSO[,1:4])

out <- strsplit(as.character(row.names(hcc1806ff)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

hcc1806ff$group1 <- out$V1
hcc1806ff$group2 <- out$V2
hcc1806ff$pval <- makeStars(hcc1806ff$pval)
hcc1806ff$y.position <- 1.1*max(ff_zys1_hcc1806$PercentArea)
hcc1806ff$Cell_line = "HCC1806"

####bt549

ff_zys1_bt549 <-subset(ff_zys1, Cell_line == "BT-549")

ff_zys1_bt549$Condition <- factor(as.factor(ff_zys1_bt549$Condition), levels = c("DMSO", "0.1", "1"))

bt549 <- aov(PercentArea ~ Condition, data = ff_zys1_bt549)
summary(bt549)

bt549ff <- DunnettTest(PercentArea ~ Condition, data = ff_zys1_bt549)
bt549ff <- as.data.frame(bt549ff$DMSO[,1:4])

out <- strsplit(as.character(row.names(bt549ff)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

bt549ff$group1 <- out$V1
bt549ff$group2 <- out$V2
bt549ff$pval <- makeStars(bt549ff$pval)
bt549ff$y.position <- 1.1*max(ff_zys1_bt549$PercentArea)
bt549ff$Cell_line = "BT-549"


####mb468
ff_zys1_mb468 <-subset(ff_zys1, Cell_line == "MDA-MB-468")

ff_zys1_mb468$Condition <- factor(as.factor(ff_zys1_mb468$Condition), levels = c("DMSO", "0.1", "1"))

mb468 <- aov(PercentArea ~ Condition, data = ff_zys1_mb468)
summary(mb468)

mb468ff <- DunnettTest(PercentArea ~ Condition, data = ff_zys1_mb468)
mb468ff <- as.data.frame(mb468ff$DMSO[,1:4])

out <- strsplit(as.character(row.names(mb468ff)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

mb468ff$group1 <- out$V1
mb468ff$group2 <- out$V2
mb468ff$pval <- makeStars(mb468ff$pval)
mb468ff$y.position <- 1.1*max(ff_zys1_mb468$PercentArea)
mb468ff$Cell_line = "MDA-MB-468"

#####mb453
ff_zys1_mb453 <-subset(ff_zys1, Cell_line == "MDA-MB-453")

ff_zys1_mb453$Condition <- factor(as.factor(ff_zys1_mb453$Condition), levels = c("DMSO", "0.1", "1"))

mb453 <- aov(PercentArea ~ Condition, data = ff_zys1_mb453)
summary(mb453)

mb453ff <- DunnettTest(PercentArea ~ Condition, data = ff_zys1_mb453)
mb453ff <- as.data.frame(mb453ff$DMSO[,1:4])

out <- strsplit(as.character(row.names(mb453ff)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

mb453ff$group1 <- out$V1
mb453ff$group2 <- out$V2
mb453ff$pval <- makeStars(mb453ff$pval)
mb453ff$y.position <- 1.1*max(ff_zys1_mb453$PercentArea)
mb453ff$Cell_line = "MDA-MB-453"


tnbcff <- rbind(mb468ff, hcc1806ff, bt549ff, mb453ff)
tnbcff <- subset(tnbcff, !pval == "ns")
tnbcff$Cell_line <- factor(tnbcff$Cell_line, levels = c("HCC1806", "MDA-MB-468", "BT-549", "MDA-MB-453"))

strip <- strip_themed(text_x = elem_list_text(colour = cbviridis))


ggplot(ff_zys1, aes(Condition, PercentArea, colour = Cell_line)) +
  geom_jitter(aes(shape = as.factor(Replicate)), width = 0.12, size = 0.3) + theme_science() + 
  scale_x_discrete(limits = c("DMSO", "0.1", "1"), labels = c("DMSO", "0.1", "1")) + 
  geom_hline(yintercept = 100, size = 1, colour = "grey", linetype = "dashed", linewidth = 0.3) +
  labs(x = expression(paste("ZYS-1 (", mu, "M)")), y = "Relative Area", colour = "", fill = "") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))  +
  theme(legend.key.size = unit(0.3, "cm"), legend.position = "bottom", 
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), strip.background = element_blank()) +
  guides(shape = "none", colour = "none", fill = "none") + facet_grid2(cols = vars(Cell_line), strip = strip) +
  scale_colour_manual(values = cbviridis) +
  geom_col(data = ff_zys1_sum, aes(Condition, mean_area, fill = Cell_line), width = 0.5, alpha = 0.2, linewidth = 0.3) +
  geom_errorbar(data = ff_zys1_sum, aes(x = Condition, ymax = mean_area + sd_area, ymin = mean_area - sd_area, y = mean_area, colour = Cell_line), width=0.2, linewidth = 0.3) +
  scale_fill_manual(values = cbviridis) +
  stat_pvalue_manual(data = tnbcff, step.increase = 0.1, color = "Cell_line", step.group.by = "Cell_line", label = "pval", y.position = "y.position", label.size = 3, linewidth = 0.3)
ggsave("ff_zys1_facet.tiff", height =2, width = 3, units = "in", dpi = 300)
ggsave("ff_zys1_facet.eps", height =2, width = 3, units = "in", dpi = 300, device = cairo_ps)


####Immunoblot zys1 ----
immunoblot_zys <- fread("combined_cellline_immunoblot.csv")
immunoblot_zys$Cell_line <- factor(immunoblot_zys$Cell_line, levels = c("HCC1806", "MDA-MB-468"))


#group and summarise data
immunoblot_zys_sum <- dplyr::group_by(immunoblot_zys, Cell_line, Protein, Concentration)

immunoblot_zys_sum<- dplyr::summarise(immunoblot_zys_sum, mean_expression = mean(Relative_abundance), sd_expression = sd(Relative_abundance))


ppkr_zys1_hcc1806 <-subset(immunoblot_zys, Cell_line == "HCC1806" & Protein == "pPKR/PKR")

ppkr_zys1_hcc1806$Concentration <- factor(as.factor(ppkr_zys1_hcc1806$Concentration), levels = c("DMSO", "0.5", "1"))

hcc1806 <- aov(Relative_abundance ~ Concentration, data = ppkr_zys1_hcc1806)
summary(hcc1806)

hcc1806ppkr <- DunnettTest(Relative_abundance ~ Concentration, data = ppkr_zys1_hcc1806)
hcc1806ppkr <- as.data.frame(hcc1806ppkr$DMSO[,1:4])

out <- strsplit(as.character(row.names(hcc1806ppkr)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

hcc1806ppkr$group1 <- out$V1
hcc1806ppkr$group2 <- out$V2
hcc1806ppkr$pval <- makeStars(hcc1806ppkr$pval)
hcc1806ppkr$y.position <- 1.1*max(ppkr_zys1_hcc1806$Relative_abundance)
hcc1806ppkr$Cell_line = "HCC1806"

####mb468
ppkr_zys1_mb468 <-subset(immunoblot_zys, Cell_line == "MDA-MB-468" & Protein == "pPKR/PKR")

ppkr_zys1_mb468$Concentration <- factor(as.factor(ppkr_zys1_mb468$Concentration), levels = c("DMSO", "0.5", "1"))

mb468 <- aov(Relative_abundance ~ Concentration, data = ppkr_zys1_mb468)
summary(mb468)

mb468ppkr <- DunnettTest(Relative_abundance ~ Concentration, data = ppkr_zys1_mb468)
mb468ppkr <- as.data.frame(mb468ppkr$DMSO[,1:4])

out <- strsplit(as.character(row.names(mb468ppkr)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

mb468ppkr$group1 <- out$V1
mb468ppkr$group2 <- out$V2
mb468ppkr$pval <- makeStars(mb468ppkr$pval)
mb468ppkr$y.position <- 1.1*max(ppkr_zys1_mb468$Relative_abundance)
mb468ppkr$Cell_line = "MDA-MB-468"


tnbcppkr <- rbind(mb468ppkr, hcc1806ppkr)
tnbcppkr <- subset(tnbcppkr, !pval == "ns")
tnbcppkr$Cell_line <- factor(tnbcppkr$Cell_line, levels = c("HCC1806", "MDA-MB-468"))

strip <- strip_themed(text_x = elem_list_text(colour = cbviridis))

ggplot(subset(immunoblot_zys, Protein == "pPKR/PKR"), aes(Concentration, Relative_abundance, colour = Cell_line)) +
  geom_jitter(aes(shape = as.factor(Replicate)), width = 0.12, size = 0.3) + theme_science() + 
  scale_x_discrete(limits = c("DMSO", "0.5", "1"), labels = c("DMSO", "0.5", "1")) + 
  labs(x = expression(paste("ZYS-1 (", mu, "M)")), y = "Fold Change P-PKR/PKR", colour = "", fill = "") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + geom_hline(yintercept = 1, size = 0.3, colour = "grey", linetype = "dashed") +
  theme(legend.key.size = unit(0.3, "cm"), legend.position = "bottom", 
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), strip.background = element_blank()) +
  guides(shape = "none", colour = "none", fill = "none") + facet_grid2(cols = vars(Cell_line), strip = strip) +
  scale_colour_manual(values = cbviridis) +
  geom_col(data = subset(immunoblot_zys_sum, Protein == "pPKR/PKR"), aes(Concentration, mean_expression, fill = Cell_line), width = 0.5, alpha = 0.2, linewidth = 0.3) +
  geom_errorbar(data = subset(immunoblot_zys_sum, Protein == "pPKR/PKR"), aes(x = Concentration, ymax = mean_expression + sd_expression, ymin = mean_expression - sd_expression, y = mean_expression), width=0.2, linewidth = 0.3) +
  scale_fill_manual(values = cbviridis) 
ggsave("ppkr_zys_facet.tiff", height =2.2, width = 1.6, units = "in", dpi = 300)
ggsave("ppkr_zys_facet.eps", height =2.2, width = 1.6, units = "in", dpi = 300, device = cairo_ps)

adar1_zys1_hcc1806 <-subset(immunoblot_zys, Cell_line == "HCC1806" & Protein == "ADAR1")

adar1_zys1_hcc1806$Concentration <- factor(as.factor(adar1_zys1_hcc1806$Concentration), levels = c("DMSO", "0.5", "1"))

hcc1806 <- aov(Relative_abundance ~ Concentration, data = adar1_zys1_hcc1806)
summary(hcc1806)

hcc1806adar1 <- DunnettTest(Relative_abundance ~ Concentration, data = adar1_zys1_hcc1806)
hcc1806adar1 <- as.data.frame(hcc1806adar1$DMSO[,1:4])

out <- strsplit(as.character(row.names(hcc1806adar1)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

hcc1806adar1$group1 <- out$V1
hcc1806adar1$group2 <- out$V2
hcc1806adar1$pval <- makeStars(hcc1806adar1$pval)
hcc1806adar1$y.position <- 1.1*max(adar1_zys1_hcc1806$Relative_abundance)
hcc1806adar1$Cell_line = "HCC1806"

####mb468
adar1_zys1_mb468 <-subset(immunoblot_zys, Cell_line == "MDA-MB-468" & Protein == "ADAR1")

adar1_zys1_mb468$Concentration <- factor(as.factor(adar1_zys1_mb468$Concentration), levels = c("DMSO", "0.5", "1"))

mb468 <- aov(Relative_abundance ~ Concentration, data = adar1_zys1_mb468)
summary(mb468)

mb468adar1 <- DunnettTest(Relative_abundance ~ Concentration, data = adar1_zys1_mb468)
mb468adar1 <- as.data.frame(mb468adar1$DMSO[,1:4])

out <- strsplit(as.character(row.names(mb468adar1)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

mb468adar1$group1 <- out$V1
mb468adar1$group2 <- out$V2
mb468adar1$pval <- makeStars(mb468adar1$pval)
mb468adar1$y.position <- 1.1*max(adar1_zys1_mb468$Relative_abundance)
mb468adar1$Cell_line = "MDA-MB-468"


tnbcadar1 <- rbind(mb468adar1, hcc1806adar1)
tnbcadar1 <- subset(tnbcadar1, !pval == "ns")
tnbcadar1$Cell_line <- factor(tnbcadar1$Cell_line, levels = c("HCC1806", "MDA-MB-468"))

strip <- strip_themed(text_x = elem_list_text(colour = cbviridis))

ggplot(subset(immunoblot_zys, Protein == "ADAR1"), aes(Concentration, Relative_abundance, colour = Cell_line)) +
  geom_jitter(aes(shape = as.factor(Replicate)), width = 0.12, size = 0.3) + theme_science() + 
  scale_x_discrete(limits = c("DMSO", "0.5", "1"), labels = c("DMSO", "0.5", "1")) + 
  labs(x = expression(paste("ZYS-1 (", mu, "M)")), y = "Fold Change ADAR1", colour = "", fill = "") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + geom_hline(yintercept = 1, size = 0.3, colour = "grey", linetype = "dashed") +
  theme(legend.key.size = unit(0.3, "cm"), legend.position = "bottom", 
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), strip.background = element_blank()) +
  guides(shape = "none", colour = "none", fill = "none") + facet_grid2(cols = vars(Cell_line), strip = strip) +
  scale_colour_manual(values = cbviridis) +
  geom_col(data = subset(immunoblot_zys_sum, Protein == "ADAR1"), aes(Concentration, mean_expression, fill = Cell_line), width = 0.5, alpha = 0.2, linewidth = 0.3) +
  geom_errorbar(data = subset(immunoblot_zys_sum, Protein == "ADAR1"), aes(x = Concentration, ymax = mean_expression + sd_expression, ymin = mean_expression - sd_expression, y = mean_expression), width=0.2, linewidth = 0.3) +
  scale_fill_manual(values = cbviridis) 
ggsave("adar1_zys_facet.tiff", height =2.2, width = 1.6, units = "in", dpi = 300)
ggsave("adar1_zys_facet.eps", height =2.2, width = 1.6, units = "in", dpi = 300, device = cairo_ps)



####editing zys1 ----
editing_zys <- fread("combined_cellline_editing.csv")
editing_zys$Cell_line <- factor(editing_zys$Cell_line, levels = c("HCC1806", "MDA-MB-468", "BT-549", "MDA-MB-453"))


#group and summarise data
editing_zys_sum <- dplyr::group_by(editing_zys, Cell_line, Site_ID, Concentration)

editing_zys_sum<- dplyr::summarise(editing_zys_sum, mean_expression = mean(Percent_editing), sd_expression = sd(Percent_editing))


mrps16_zys1_hcc1806 <-subset(editing_zys, Cell_line == "HCC1806" & Site_ID == "MRPS16")

mrps16_zys1_hcc1806$Concentration <- factor(as.factor(mrps16_zys1_hcc1806$Concentration), levels = c("DMSO", "0.5", "1"))

hcc1806 <- aov(Percent_editing ~ Concentration, data = mrps16_zys1_hcc1806)
summary(hcc1806)

hcc1806mrps16 <- DunnettTest(Percent_editing ~ Concentration, data = mrps16_zys1_hcc1806)
hcc1806mrps16 <- as.data.frame(hcc1806mrps16$DMSO[,1:4])

out <- strsplit(as.character(row.names(hcc1806mrps16)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

hcc1806mrps16$group1 <- out$V1
hcc1806mrps16$group2 <- out$V2
hcc1806mrps16$pval <- makeStars(hcc1806mrps16$pval)
hcc1806mrps16$y.position <- 1.1*max(mrps16_zys1_hcc1806$Percent_editing)
hcc1806mrps16$Cell_line = "HCC1806"

####bt549

mrps16_zys1_bt549 <-subset(editing_zys, Cell_line == "BT-549" & Site_ID == "MRPS16")

mrps16_zys1_bt549$Concentration <- factor(as.factor(mrps16_zys1_bt549$Concentration), levels = c("DMSO", "0.5", "1"))

bt549 <- aov(Percent_editing ~ Concentration, data = mrps16_zys1_bt549)
summary(bt549)

bt549mrps16 <- DunnettTest(Percent_editing ~ Concentration, data = mrps16_zys1_bt549)
bt549mrps16 <- as.data.frame(bt549mrps16$DMSO[,1:4])

out <- strsplit(as.character(row.names(bt549mrps16)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

bt549mrps16$group1 <- out$V1
bt549mrps16$group2 <- out$V2
bt549mrps16$pval <- makeStars(bt549mrps16$pval)
bt549mrps16$y.position <- 1.1*max(mrps16_zys1_bt549$Percent_editing)
bt549mrps16$Cell_line = "BT-549"


####mb468
mrps16_zys1_mb468 <-subset(editing_zys, Cell_line == "MDA-MB-468" & Site_ID == "MRPS16")

mrps16_zys1_mb468$Concentration <- factor(as.factor(mrps16_zys1_mb468$Concentration), levels = c("DMSO", "0.5", "1"))

mb468 <- aov(Percent_editing ~ Concentration, data = mrps16_zys1_mb468)
summary(mb468)

mb468mrps16 <- DunnettTest(Percent_editing ~ Concentration, data = mrps16_zys1_mb468)
mb468mrps16 <- as.data.frame(mb468mrps16$DMSO[,1:4])

out <- strsplit(as.character(row.names(mb468mrps16)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

mb468mrps16$group1 <- out$V1
mb468mrps16$group2 <- out$V2
mb468mrps16$pval <- makeStars(mb468mrps16$pval)
mb468mrps16$y.position <- 1.1*max(mrps16_zys1_mb468$Percent_editing)
mb468mrps16$Cell_line = "MDA-MB-468"

#####mb453
mrps16_zys1_mb453 <-subset(editing_zys, Cell_line == "MDA-MB-453" & Site_ID == "MRPS16")

mrps16_zys1_mb453$Concentration <- factor(as.factor(mrps16_zys1_mb453$Concentration), levels = c("DMSO", "0.5", "1"))

mb453 <- aov(Percent_editing ~ Concentration, data = mrps16_zys1_mb453)
summary(mb453)

mb453mrps16 <- DunnettTest(Percent_editing ~ Concentration, data = mrps16_zys1_mb453)
mb453mrps16 <- as.data.frame(mb453mrps16$DMSO[,1:4])

out <- strsplit(as.character(row.names(mb453mrps16)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

mb453mrps16$group1 <- out$V1
mb453mrps16$group2 <- out$V2
mb453mrps16$pval <- makeStars(mb453mrps16$pval)
mb453mrps16$y.position <- 1.1*max(mrps16_zys1_mb453$Percent_editing)
mb453mrps16$Cell_line = "MDA-MB-453"


tnbcmrps16 <- rbind(mb468mrps16, hcc1806mrps16, bt549mrps16, mb453mrps16)
tnbcmrps16 <- subset(tnbcmrps16, !pval == "ns")
tnbcmrps16$Cell_line <- factor(tnbcmrps16$Cell_line, levels = c("HCC1806", "MDA-MB-468", "BT-549", "MDA-MB-453"))

strip <- strip_themed(text_x = elem_list_text(colour = cbviridis))

ggplot(subset(editing_zys, Site_ID == "MRPS16"), aes(Concentration, Percent_editing, colour = Cell_line)) +
  geom_jitter(aes(shape = as.factor(Replicate)), width = 0.12, size = 0.3) + theme_science() + 
  scale_x_discrete(limits = c("DMSO", "0.5", "1"), labels = c("DMSO", "0.5", "1")) + 
  labs(x = expression(paste("ZYS-1 (", mu, "M)")), y = "Percent Editing of MRPS16", colour = "", fill = "") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme(legend.key.size = unit(0.3, "cm"), legend.position = "bottom", 
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), strip.background = element_blank()) +
  guides(shape = "none", colour = "none", fill = "none") + facet_grid2(cols = vars(Cell_line), strip = strip) +
  scale_colour_manual(values = cbviridis) +
  geom_col(data = subset(editing_zys_sum, Site_ID == "MRPS16"), aes(Concentration, mean_expression, fill = Cell_line), width = 0.5, alpha = 0.2, linewidth = 0.3) +
  geom_errorbar(data = subset(editing_zys_sum, Site_ID == "MRPS16"), aes(x = Concentration, ymax = mean_expression + sd_expression, ymin = mean_expression - sd_expression, y = mean_expression), width=0.2, linewidth = 0.3) +
  scale_fill_manual(values = cbviridis) +
  stat_pvalue_manual(data = tnbcmrps16, step.increase = 0.1, color = "Cell_line", step.group.by = "Cell_line", label = "pval", y.position = "y.position", label.size = 3, linewidth = 0.3)
ggsave("MRPS16_zys_facet.tiff", height =2, width = 3, units = "in", dpi = 300)
ggsave("MRPS16_zys_facet.eps", height =2, width = 3, units = "in", dpi = 300, , device=cairo_ps)


ZDHHC20_zys1_hcc1806 <-subset(editing_zys, Cell_line == "HCC1806" & Site_ID == "ZDHHC20")

ZDHHC20_zys1_hcc1806$Concentration <- factor(as.factor(ZDHHC20_zys1_hcc1806$Concentration), levels = c("DMSO", "0.5", "1"))

hcc1806 <- aov(Percent_editing ~ Concentration, data = ZDHHC20_zys1_hcc1806)
summary(hcc1806)

hcc1806ZDHHC20 <- DunnettTest(Percent_editing ~ Concentration, data = ZDHHC20_zys1_hcc1806)
hcc1806ZDHHC20 <- as.data.frame(hcc1806ZDHHC20$DMSO[,1:4])

out <- strsplit(as.character(row.names(hcc1806ZDHHC20)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

hcc1806ZDHHC20$group1 <- out$V1
hcc1806ZDHHC20$group2 <- out$V2
hcc1806ZDHHC20$pval <- makeStars(hcc1806ZDHHC20$pval)
hcc1806ZDHHC20$y.position <- 1.1*max(ZDHHC20_zys1_hcc1806$Percent_editing)
hcc1806ZDHHC20$Cell_line = "HCC1806"

####bt549

ZDHHC20_zys1_bt549 <-subset(editing_zys, Cell_line == "BT-549" & Site_ID == "ZDHHC20")

ZDHHC20_zys1_bt549$Concentration <- factor(as.factor(ZDHHC20_zys1_bt549$Concentration), levels = c("DMSO", "0.5", "1"))

bt549 <- aov(Percent_editing ~ Concentration, data = ZDHHC20_zys1_bt549)
summary(bt549)

bt549ZDHHC20 <- DunnettTest(Percent_editing ~ Concentration, data = ZDHHC20_zys1_bt549)
bt549ZDHHC20 <- as.data.frame(bt549ZDHHC20$DMSO[,1:4])

out <- strsplit(as.character(row.names(bt549ZDHHC20)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

bt549ZDHHC20$group1 <- out$V1
bt549ZDHHC20$group2 <- out$V2
bt549ZDHHC20$pval <- makeStars(bt549ZDHHC20$pval)
bt549ZDHHC20$y.position <- 1.1*max(ZDHHC20_zys1_bt549$Percent_editing)
bt549ZDHHC20$Cell_line = "BT-549"


####mb468
ZDHHC20_zys1_mb468 <-subset(editing_zys, Cell_line == "MDA-MB-468" & Site_ID == "ZDHHC20")

ZDHHC20_zys1_mb468$Concentration <- factor(as.factor(ZDHHC20_zys1_mb468$Concentration), levels = c("DMSO", "0.5", "1"))

mb468 <- aov(Percent_editing ~ Concentration, data = ZDHHC20_zys1_mb468)
summary(mb468)

mb468ZDHHC20 <- DunnettTest(Percent_editing ~ Concentration, data = ZDHHC20_zys1_mb468)
mb468ZDHHC20 <- as.data.frame(mb468ZDHHC20$DMSO[,1:4])

out <- strsplit(as.character(row.names(mb468ZDHHC20)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

mb468ZDHHC20$group1 <- out$V1
mb468ZDHHC20$group2 <- out$V2
mb468ZDHHC20$pval <- makeStars(mb468ZDHHC20$pval)
mb468ZDHHC20$y.position <- 1.1*max(ZDHHC20_zys1_mb468$Percent_editing)
mb468ZDHHC20$Cell_line = "MDA-MB-468"

#####mb453
ZDHHC20_zys1_mb453 <-subset(editing_zys, Cell_line == "MDA-MB-453" & Site_ID == "ZDHHC20")

ZDHHC20_zys1_mb453$Concentration <- factor(as.factor(ZDHHC20_zys1_mb453$Concentration), levels = c("DMSO", "0.5", "1"))

mb453 <- aov(Percent_editing ~ Concentration, data = ZDHHC20_zys1_mb453)
summary(mb453)

mb453ZDHHC20 <- DunnettTest(Percent_editing ~ Concentration, data = ZDHHC20_zys1_mb453)
mb453ZDHHC20 <- as.data.frame(mb453ZDHHC20$DMSO[,1:4])

out <- strsplit(as.character(row.names(mb453ZDHHC20)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

mb453ZDHHC20$group1 <- out$V1
mb453ZDHHC20$group2 <- out$V2
mb453ZDHHC20$pval <- makeStars(mb453ZDHHC20$pval)
mb453ZDHHC20$y.position <- 1.1*max(ZDHHC20_zys1_mb453$Percent_editing)
mb453ZDHHC20$Cell_line = "MDA-MB-453"


tnbcZDHHC20 <- rbind(mb468ZDHHC20, hcc1806ZDHHC20, bt549ZDHHC20, mb453ZDHHC20)
tnbcZDHHC20 <- subset(tnbcZDHHC20, !pval == "ns")
tnbcZDHHC20$Cell_line <- factor(tnbcZDHHC20$Cell_line, levels = c("HCC1806", "MDA-MB-468", "BT-549", "MDA-MB-453"))

strip <- strip_themed(text_x = elem_list_text(colour = cbviridis))

ggplot(subset(editing_zys, Site_ID == "ZDHHC20"), aes(Concentration, Percent_editing, colour = Cell_line)) +
  geom_jitter(aes(shape = as.factor(Replicate)), width = 0.12, size = 0.3) + theme_science() + 
  scale_x_discrete(limits = c("DMSO", "0.5", "1"), labels = c("DMSO", "0.5", "1")) + 
  labs(x = expression(paste("ZYS-1 (", mu, "M)")), y = "Percent Editing of ZDHHC20", colour = "", fill = "") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme(legend.key.size = unit(0.3, "cm"), legend.position = "bottom", 
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), strip.background = element_blank()) +
  guides(shape = "none", colour = "none", fill = "none") + facet_grid2(cols = vars(Cell_line), strip = strip) +
  scale_colour_manual(values = cbviridis) +
  geom_col(data = subset(editing_zys_sum, Site_ID == "ZDHHC20"), aes(Concentration, mean_expression, fill = Cell_line), width = 0.5, alpha = 0.2, linewidth = 0.3) +
  geom_errorbar(data = subset(editing_zys_sum, Site_ID == "ZDHHC20"), aes(x = Concentration, ymax = mean_expression + sd_expression, ymin = mean_expression - sd_expression, y = mean_expression), width=0.2, linewidth = 0.3) +
  scale_fill_manual(values = cbviridis) +
  stat_pvalue_manual(data = tnbcZDHHC20, step.increase = 0.1, color = "Cell_line", step.group.by = "Cell_line", label = "pval", y.position = "y.position", label.size = 3, linewidth = 0.3)
ggsave("ZDHHC20_zys_facet.tiff", height =2, width = 3, units = "in", dpi = 300)
ggsave("ZDHHC20_zys_facet.eps", height =2, width = 3, units = "in", dpi = 300, , device=cairo_ps)

BPNT1_zys1_hcc1806 <-subset(editing_zys, Cell_line == "HCC1806" & Site_ID == "BPNT1")

BPNT1_zys1_hcc1806$Concentration <- factor(as.factor(BPNT1_zys1_hcc1806$Concentration), levels = c("DMSO", "0.5", "1"))

hcc1806 <- aov(Percent_editing ~ Concentration, data = BPNT1_zys1_hcc1806)
summary(hcc1806)

hcc1806BPNT1 <- DunnettTest(Percent_editing ~ Concentration, data = BPNT1_zys1_hcc1806)
hcc1806BPNT1 <- as.data.frame(hcc1806BPNT1$DMSO[,1:4])

out <- strsplit(as.character(row.names(hcc1806BPNT1)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

hcc1806BPNT1$group1 <- out$V1
hcc1806BPNT1$group2 <- out$V2
hcc1806BPNT1$pval <- makeStars(hcc1806BPNT1$pval)
hcc1806BPNT1$y.position <- 1.1*max(BPNT1_zys1_hcc1806$Percent_editing)
hcc1806BPNT1$Cell_line = "HCC1806"

####bt549

BPNT1_zys1_bt549 <-subset(editing_zys, Cell_line == "BT-549" & Site_ID == "BPNT1")

BPNT1_zys1_bt549$Concentration <- factor(as.factor(BPNT1_zys1_bt549$Concentration), levels = c("DMSO", "0.5", "1"))

bt549 <- aov(Percent_editing ~ Concentration, data = BPNT1_zys1_bt549)
summary(bt549)

bt549BPNT1 <- DunnettTest(Percent_editing ~ Concentration, data = BPNT1_zys1_bt549)
bt549BPNT1 <- as.data.frame(bt549BPNT1$DMSO[,1:4])

out <- strsplit(as.character(row.names(bt549BPNT1)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

bt549BPNT1$group1 <- out$V1
bt549BPNT1$group2 <- out$V2
bt549BPNT1$pval <- makeStars(bt549BPNT1$pval)
bt549BPNT1$y.position <- 1.1*max(BPNT1_zys1_bt549$Percent_editing)
bt549BPNT1$Cell_line = "BT-549"


####mb468
BPNT1_zys1_mb468 <-subset(editing_zys, Cell_line == "MDA-MB-468" & Site_ID == "BPNT1")

BPNT1_zys1_mb468$Concentration <- factor(as.factor(BPNT1_zys1_mb468$Concentration), levels = c("DMSO", "0.5", "1"))

mb468 <- aov(Percent_editing ~ Concentration, data = BPNT1_zys1_mb468)
summary(mb468)

mb468BPNT1 <- DunnettTest(Percent_editing ~ Concentration, data = BPNT1_zys1_mb468)
mb468BPNT1 <- as.data.frame(mb468BPNT1$DMSO[,1:4])

out <- strsplit(as.character(row.names(mb468BPNT1)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

mb468BPNT1$group1 <- out$V1
mb468BPNT1$group2 <- out$V2
mb468BPNT1$pval <- makeStars(mb468BPNT1$pval)
mb468BPNT1$y.position <- 1.1*max(BPNT1_zys1_mb468$Percent_editing)
mb468BPNT1$Cell_line = "MDA-MB-468"

#####mb453
BPNT1_zys1_mb453 <-subset(editing_zys, Cell_line == "MDA-MB-453" & Site_ID == "BPNT1")

BPNT1_zys1_mb453$Concentration <- factor(as.factor(BPNT1_zys1_mb453$Concentration), levels = c("DMSO", "0.5", "1"))

mb453 <- aov(Percent_editing ~ Concentration, data = BPNT1_zys1_mb453)
summary(mb453)

mb453BPNT1 <- DunnettTest(Percent_editing ~ Concentration, data = BPNT1_zys1_mb453)
mb453BPNT1 <- as.data.frame(mb453BPNT1$DMSO[,1:4])

out <- strsplit(as.character(row.names(mb453BPNT1)), "-", fixed = TRUE)
out <- as.data.frame(do.call(rbind, out))

mb453BPNT1$group1 <- out$V1
mb453BPNT1$group2 <- out$V2
mb453BPNT1$pval <- makeStars(mb453BPNT1$pval)
mb453BPNT1$y.position <- 1.1*max(BPNT1_zys1_mb453$Percent_editing)
mb453BPNT1$Cell_line = "MDA-MB-453"


tnbcBPNT1 <- rbind(mb468BPNT1, hcc1806BPNT1, bt549BPNT1, mb453BPNT1)
tnbcBPNT1 <- subset(tnbcBPNT1, !pval == "ns")
tnbcBPNT1$Cell_line <- factor(tnbcBPNT1$Cell_line, levels = c("HCC1806", "MDA-MB-468", "BT-549", "MDA-MB-453"))

strip <- strip_themed(text_x = elem_list_text(colour = cbviridis))

ggplot(subset(editing_zys, Site_ID == "BPNT1"), aes(Concentration, Percent_editing, colour = Cell_line)) +
  geom_jitter(aes(shape = as.factor(Replicate)), width = 0.12, size = 0.3) + theme_science() + 
  scale_x_discrete(limits = c("DMSO", "0.5", "1"), labels = c("DMSO", "0.5", "1")) + 
  labs(x = expression(paste("ZYS-1 (", mu, "M)")), y = "Percent Editing of BPNT1", colour = "", fill = "") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme(legend.key.size = unit(0.3, "cm"), legend.position = "bottom", 
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), strip.background = element_blank()) +
  guides(shape = "none", colour = "none", fill = "none") + facet_grid2(cols = vars(Cell_line), strip = strip) +
  scale_colour_manual(values = cbviridis) +
  geom_col(data = subset(editing_zys_sum, Site_ID == "BPNT1"), aes(Concentration, mean_expression, fill = Cell_line), width = 0.5, alpha = 0.2, linewidth = 0.3) +
  geom_errorbar(data = subset(editing_zys_sum, Site_ID == "BPNT1"), aes(x = Concentration, ymax = mean_expression + sd_expression, ymin = mean_expression - sd_expression, y = mean_expression), width=0.2, linewidth = 0.3) +
  scale_fill_manual(values = cbviridis) +
  stat_pvalue_manual(data = tnbcBPNT1, step.increase = 0.1, color = "Cell_line", step.group.by = "Cell_line", label = "pval", y.position = "y.position", label.size = 3, linewidth = 0.3)
ggsave("BPNT1_zys_facet.tiff", height =2, width = 3, units = "in", dpi = 300)
ggsave("BPNT1_zys_facet.eps", height =2, width = 3, units = "in", dpi = 300, , device=cairo_ps)


###editing knockdown ----
knockdown_editing <- fread("knockdown_editing.csv")

#group and summarise data
knockdown_editing_sum <- dplyr::group_by(knockdown_editing, Site_ID, Condition)

knockdown_editing_sum<- dplyr::summarise(knockdown_editing_sum, mean_expression = mean(Percent_editing), sd_expression = sd(Percent_editing))

aikd <- knockdown_editing %>% group_by(Site_ID) %>% 
  do(w = t.test(Percent_editing ~ Condition, data=.)) %>% 
  summarise(Site_ID, p.value = w$p.value)
aikd$padj <- p.adjust(aikd$p.value, method = "fdr")


#add additional information needed for annotating plots
aikd$stars <- makeStars(aikd$padj)
aikd$group1 <- "shSCR"
aikd$group2 <- "shADAR1"
aikd$Site_ID <- factor(aikd$Site_ID, levels = c("BPNT1", "MRPS16", "ZDHHC20"))
aikd <- subset(aikd, padj < 0.05)
aikd <-  aikd[order(aikd$Site_ID),]
aikd$y <- 95
  
strip <- strip_themed(text_x = elem_list_text(colour = cbviridis))

ggplot(knockdown_editing, aes(Condition, Percent_editing, colour = Site_ID)) +
  geom_jitter(aes(shape = as.factor(Replicate)), width = 0.12, size = 0.3) + theme_science() + 
  scale_x_discrete(limits = c("shSCR", "shADAR1")) + 
  labs(y = "Percent Editing", colour = "", fill = "") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme(legend.key.size = unit(0.3, "cm"), legend.position = "bottom", 
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), strip.background = element_blank(), axis.title.x = element_blank()) +
  guides(shape = "none", colour = "none", fill = "none") + facet_grid2(cols = vars(Site_ID), strip = strip) +
  scale_colour_manual(values = cbviridis) +
  geom_col(data = knockdown_editing_sum, aes(Condition, mean_expression, fill = Site_ID), width = 0.5, alpha = 0.2, linewidth = 0.3) +
  geom_errorbar(data = knockdown_editing_sum, aes(x = Condition, ymax = mean_expression + sd_expression, ymin = mean_expression - sd_expression, y = mean_expression), width=0.2, linewidth = 0.3) +
  scale_fill_manual(values = cbviridis) +
  stat_pvalue_manual(data = aikd, step.increase = 0.1, color = "Site_ID", step.group.by = "Site_ID", label = "stars", y.position = "y", label.size = 3, linewidth = 0.3)
ggsave("knockdown_editing_facet.tiff", height =2, width = 2, units = "in", dpi = 300)
ggsave("knockdown_editing_facet.eps", height =2, width = 2, units = "in", dpi = 300, , device=cairo_ps)


####cell viability knockout
ctg_ko <- fread("wt_v_ko_ctg.csv")
ctg_ko <- na.omit(ctg_ko)


#group and summarise data
ctg_ko_sum <- dplyr::group_by(ctg_ko, Sample)

ctg_ko_sum<- dplyr::summarise(ctg_ko_sum, mean_rlu = mean(Luminescence), sd_rlu = sd(Luminescence))

ggplot(ctg_ko, aes(Sample, Luminescence)) +
  geom_jitter(aes(shape = as.factor(Replicate)), width = 0.12, size = 0.3) + theme_science() + 
  scale_x_discrete(limits = c("WT", "KO"), labels = c("WT", "ADAR1-KO")) + 
  geom_hline(yintercept = 100, size = 1, colour = "grey", linetype = "dashed", linewidth = 0.3) +
  labs(y = "Luminescence", colour = "", fill = "") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))  +
  theme(legend.key.size = unit(0.3, "cm"), axis.title.x = element_blank()) +
  guides(shape = "none", colour = "none", fill = "none") + 
  geom_col(data = ctg_ko_sum, aes(Sample, mean_rlu), width = 0.5, alpha = 0.2, linewidth = 0.3) +
  geom_errorbar(data = ctg_ko_sum, aes(x = Sample, ymax = mean_rlu + sd_rlu, ymin = mean_rlu - sd_rlu, y = mean_rlu), width=0.2, linewidth = 0.3) 
ggsave("ctg_ko.tiff", height =2, width = 1.5, units = "in", dpi = 300)
ggsave("ctg_ko.eps", height =2, width = 1.5, units = "in", dpi = 300, device = cairo_ps)
