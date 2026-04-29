######################3 Loading Packages ###################################
library(Seurat)
library(patchwork)
library(gridExtra)
library(ggplot2)
library(dplyr)
library(limma)
library(muscat)
library(purrr)
library(scater)
library(EnhancedVolcano)
library(ComplexHeatmap)
library(openxlsx)
####################### Loading data ########################################

## BMD
Bx346<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/Bx346.rds")
Bx177<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/Bx177.rds")
Bx003<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/Bx003.rds")
Bx159<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/Bx159.rds")

## DMD
Bx150<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/Bx150.rds")
Bx137<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/Bx137.rds")
Bx128<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/Bx128.rds")
DMD<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/DMD.rds")

## HC
Bx435<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/Bx435.rds")
MD18<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/MD18.rds")
MD14<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/MD14.rds")
HC<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/HC.rds")


## Switch NMD Annotation

Bx346$NMD<-as.factor("Dys")
Bx177$NMD<-as.factor("Dys")
Bx003$NMD<-as.factor("Dys")
Bx159$NMD<-as.factor("Dys")
Bx150$NMD<-as.factor("Dys")
Bx137$NMD<-as.factor("Dys")
Bx128$NMD<-as.factor("Dys")
DMD$NMD<-as.factor("Dys")


sampleNames<-c("Bx346","Bx177","Bx003","Bx159","Bx150","Bx137","Bx128","DMD","Bx435","MD18","MD14","HC")
seuratObjList <- list(Bx346,Bx177,Bx003,Bx159,Bx150,Bx137,Bx128,DMD,Bx435,MD18,MD14,HC)


for (i in seq_along(seuratObjList)) {
  seuratObj <- seuratObjList[[i]]
  ## Removing mitochrondrial genes
  rp_genes <- grep("^RPL|^RPS", rownames(seuratObj@assays$Spatial))
  mt_genes <- grep("^MT-", rownames(seuratObj@assays$Spatial))
  features=rownames(seuratObj@assays$Spatial)[-c(rp_genes,mt_genes)]
  seuratObj<- seuratObj[features,]
  seuratObj<-NormalizeData(seuratObj)
  counts <- LayerData(seuratObj, assay = "Spatial", layer = "counts")
  data <- LayerData(seuratObj, assay = "Spatial", layer = "data")
  metadata <- seuratObj@meta.data[,c("Annotation","NMD","Slide","Sample")]
  sce<- SingleCellExperiment(assays = list(counts = counts,data=data), colData = metadata)
  result_name <- paste0(sampleNames[i],".sce")
  assign(result_name,sce)
  rm(sce)
  rm(genes_to_keep,gene_cell_counts)
}


### HC vs DYS (Cluster Level) #####

sce_list=cbind(Bx346.sce,Bx177.sce,Bx003.sce,Bx159.sce,Bx150.sce,Bx137.sce,Bx128.sce,DMD.sce,Bx435.sce,MD18.sce,MD14.sce,HC.sce)

sce_list$NMD<-droplevels(sce_list$NMD)

##sce_list$Annotation<- "Whole Sample" ## Whole sample analysis


sce_list <- prepSCE(sce_list,
                    kid="Annotation", # Cluster IDs
                    gid = "NMD",  # group IDs (ctrl/stim)
                    sid = "Sample",   # sample IDs (ctrl/stim.1234)
                    drop = TRUE)

##mm <- mmDS(sce_list, method = "dream", n_cells=3, n_samples = 2) ## Single cell

pb <- aggregateData(sce_list,assay = "counts", fun = "sum",by = c("cluster_id","sample_id")) 

ei <- metadata(sce_list)$experiment_info
mm <- model.matrix(~ 0 + ei$group_id)
dimnames(mm) <- list(ei$sample_id, levels(ei$group_id))
contrast <- makeContrasts("Dys-HC", levels = mm)

# run DS analysis
res_2<- pbDS(pb, method="edgeR",design = mm, filter="genes",contrast = contrast)

tbl <- res_2$table[[1]]

##tbl<- mm ## single cell

for (name in names(tbl)) {
  gene_matrix=tbl[[name]]
  name_with_underscores <- gsub(" ", "_", name)
  
  # Define folder path and output file
  output_dir <- "/exports/humgen/qmao/human_muscle/Differential Expression/Cluster_level/HC_DYS"
  
  # Create the folder if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  write.csv(gene_matrix,paste0("/exports/humgen/qmao/human_muscle/Differential Expression/Cluster_level/HC_DYS/",name_with_underscores,".csv"))
}







### HC vs DYS (Sample Level) #####

sce_list=cbind(Bx346.sce,Bx177.sce,Bx003.sce,Bx159.sce,Bx150.sce,Bx137.sce,Bx128.sce,DMD.sce,Bx435.sce,MD18.sce,MD14.sce,HC.sce)

sce_list$NMD<-droplevels(sce_list$NMD)

sce_list$Annotation<- "Whole Sample" ## Whole sample analysis


sce_list <- prepSCE(sce_list,
                    kid="Annotation", # Cluster IDs
                    gid = "NMD",  # group IDs (ctrl/stim)
                    sid = "Sample",   # sample IDs (ctrl/stim.1234)
                    drop = TRUE)

##mm <- mmDS(sce_list, method = "dream", n_cells=3, n_samples = 2) ## Single cell

pb <- aggregateData(sce_list,assay = "counts", fun = "sum",by = c("cluster_id","sample_id")) 

ei <- metadata(sce_list)$experiment_info
mm <- model.matrix(~ 0 + ei$group_id)
dimnames(mm) <- list(ei$sample_id, levels(ei$group_id))
contrast <- makeContrasts("Dys-HC", levels = mm)

# run DS analysis
res_2<- pbDS(pb, method="edgeR",design = mm, filter="genes",contrast = contrast)

tbl_2 <- res_2$table[[1]]

##tbl<- mm ## single cell

for (name in names(tbl)) {
  gene_matrix=tbl_2[[name]]
  name_with_underscores <- gsub(" ", "_", name)
  
  # Define folder path and output file
  output_dir <- "/exports/humgen/qmao/human_muscle/Differential Expression/Sample_level/HC_DYS"
  
  # Create the folder if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  write.csv(gene_matrix,paste0("/exports/humgen/qmao/human_muscle/Differential Expression/Sample_level/HC_DYS/",name_with_underscores,".csv"))
}

