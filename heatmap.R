######################3 Loading Packages ###################################

library(Seurat)
library(ggplot2)
library(tidyverse)
library(pheatmap)
####################### Loading data ########################################

## BMD
Bx346<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx346_otherseq/outs")
Bx177<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx177_otherseq/outs")
Bx003<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx003_otherseq/outs")
Bx159<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx159_otherseqandslide/outs")

## DMD
Bx150<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx150_otherseq/outs")
Bx137<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx137_otherseq/outs")
Bx128<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx128_otherseq/outs")
DMD<-Load10X_Spatial("/exports/humgen/lheezen/visium/human/manspaceranger_DMD/outs/")

## HC
Bx435<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx435_otherseq/outs")
MD18<-Load10X_Spatial("/exports/humgen/lheezen/visium/MD18/outs")
MD14<-Load10X_Spatial("/exports/humgen/lheezen/visium/MD14/outs")
HC<-Load10X_Spatial("/exports/humgen/lheezen/visium/human/manspaceranger_HC2/outs/")

## IBM
SpTr011<-Load10X_Spatial("/exports/humgen/lheezen/visium/SpTr011/outs")
SpTr014<-Load10X_Spatial("/exports/humgen/lheezen/visium/SpTr014/outs")
IBM<-Load10X_Spatial("/exports/humgen/lheezen/visium/human/manspaceranger_IBM/outs/")

## MG
MG061<-Load10X_Spatial("/exports/humgen/lheezen/visium/MG061/outs")
MG079<-Load10X_Spatial("/exports/humgen/lheezen/visium/MG079/outs")

## LGMD
SpTr015<-Load10X_Spatial("/exports/humgen/lheezen/visium/SpTr015/outs")

## CM
SpTr016<-Load10X_Spatial("/exports/humgen/lheezen/visium/SpTr016/outs")

## Apoe/mdx
MD116<-Load10X_Spatial("/exports/humgen/lheezen/visium/MD116/outs")

## FSHD
FSHD<-Load10X_Spatial("/exports/humgen/lheezen/visium/human/manspaceranger_FSHD/outs/")


sampleNames<-c("Bx346","Bx177","Bx003","Bx159","Bx150","Bx137","Bx128","Bx435","MD18","MD14","SpTr011","SpTr014","MG061","MG079","SpTr015","SpTr016","MD116","HC","DMD","IBM","FSHD")
seuratObjList <- list(Bx346,Bx177,Bx003,Bx159,Bx150,Bx137,Bx128,Bx435,MD18,MD14,SpTr011,SpTr014,MG061,MG079,SpTr015,SpTr016,MD116,HC,DMD,IBM,FSHD)


############################### Genarating pheatmap ##################################

correlation_matrix_ribo <- data_frame()
correlation_matrix_mt <- data_frame()

colnames(correlation_matrix_ribo)<-c('nCount_Spatial','nFeature_Spatial','percent.mt','percent.ribo')

for (i in seq_along(seuratObjList)) {
  seuratObj <- seuratObjList[[i]]
  seuratObj[["percent.mt"]] <- PercentageFeatureSet(seuratObj, pattern = "^MT-")
  seuratObj[["percent.ribo"]] <- PercentageFeatureSet(seuratObj, "^RP[SL]")
  result_ribo=cor(seuratObj@meta.data[,2:5] %>% filter(!is.na(percent.mt)|!is.na(percent.ribo)),method = "pearson")["percent.ribo",]
  result_mt=cor(seuratObj@meta.data[,2:5] %>% filter(!is.na(percent.mt)|!is.na(percent.ribo)),method = "pearson")["percent.mt",]
  correlation_matrix_ribo <- rbind(correlation_matrix_ribo,t(result_ribo))
  correlation_matrix_mt <- rbind(correlation_matrix_mt,t(result_mt))
}

## Removing the correlation for the same identical col (mt~mt, ribo~ribo)
correlation_matrix_ribo<-correlation_matrix_ribo[,-4]
correlation_matrix_mt<-correlation_matrix_mt[,-3]

rownames(correlation_matrix_ribo)<-sampleNames
rownames(correlation_matrix_mt)<-sampleNames

## Removing samples with NA value
correlation_matrix_ribo <- correlation_matrix_ribo %>% drop_na()
correlation_matrix_mt <- correlation_matrix_mt %>% drop_na()

## Generating heatmap
correlation_heatmap_ribo <- pheatmap(correlation_matrix_ribo,color=colorRampPalette(c("blue", "white", "red"))(50),display_numbers = round(correlation_matrix,2),fontsize = 12,angle_col ="45",main="Heatmap of correlation between Ribosomal percentage and other variables (pearson)")

correlation_heatmap_mt <-pheatmap(correlation_matrix_mt,color=colorRampPalette(c("blue", "white", "red"))(50),display_numbers = round(correlation_matrix,2),fontsize = 12,angle_col ="45",main="Heatmap of correlation between Mitochondrial percentage and other variables (pearson)")

## Saving heatmap
save_pheatmap_png <- function(x, filename, width=1500, height=1000, res = 150) {
  png(filename, width = width, height = height, res = res)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}

save_pheatmap_png(correlation_heatmap_ribo, "correlation_heatmap_ribo.png")
save_pheatmap_png(correlation_heatmap_mt, "correlation_heatmap_mt.png")
