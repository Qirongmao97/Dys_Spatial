library("Seurat")
library(dplyr)
library(RColorBrewer)
########## Spatial transcriptomics data #####################

## BMD
Bx346<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/Bx346.rds")
Bx177<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/Bx177.rds")
Bx003<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/Bx003.rds")
Bx159<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/Bx159.rds")

## DMD
Bx150<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/Bx150.rds")
Bx137<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/Bx137.rds")
Bx128<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/Bx128.rds")
DMD<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/DMD.rds")

## HC
Bx435<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/Bx435.rds")
MD18<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/MD18.rds")
MD14<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/MD14.rds")
HC<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/HC.rds")


sampleNames<-c(
  "Bx346",
  "Bx177",
  "Bx003",
  "Bx159",
  "Bx150",
  "Bx137",
  "Bx128",
  "DMD",
  "Bx435",
  "MD18",
  "MD14",
  "HC"
)

seuratObjList <- list(
  Bx346,
  Bx177,
  Bx003,
  Bx159,
  Bx150,
  Bx137,
  Bx128,
  DMD,
  Bx435,
  MD18,
  MD14,
  HC
)


result_list <- list()

for (i in seq_along(seuratObjList)) {
  
  SeuratObj=seuratObjList[[i]]
  
  if ("Gap" %in% SeuratObj$mergedmask) {
    # Get the index of cells with the "gap" annotation
    gap_cells <- which(SeuratObj$mergedmask == "Gap")
    
    # Remove cells with the "gap" annotation
    SeuratObj <- subset(SeuratObj, cells = -gap_cells)
  }
  
  
  spatial_count=SeuratObj[["Spatial"]]$counts
  rownames(spatial_count)=Features(SeuratObj)
  colnames(spatial_count)=rownames(SeuratObj@meta.data)
  spatial_location=cbind(SeuratObj@images$slice1@coordinates[,2],SeuratObj@images$slice1@coordinates[,3])
  colnames(spatial_location)<-c("x","y")
  rownames(spatial_location)<-rownames(SeuratObj@images$slice1@coordinates)
  spatial_location<-as.data.frame(spatial_location)
  
  
  CARD_obj = createCARDObject(
    sc_count = sc_count,
    sc_meta = sc_meta,
    spatial_count = spatial_count,
    spatial_location = spatial_location,
    ct.varname = "annotation",
    ct.select = unique(sc_meta$annotation),
    sample.varname = "orig.ident", 
    minCountGene = 0,
    minCountSpot = 0)
  
  CARD_obj = CARD_deconvolution(CARD_object = CARD_obj,custom_gene_list = top_50_per_cluster$gene)
  
  proportions <- colSums(CARD_obj@Proportion_CARD) / sum(CARD_obj@Proportion_CARD) * 100
  data <- data.frame(cluster = names(proportions), proportions = proportions)
  data$sample<-sampleNames[i]
  
  spatialFilename <- paste0("/exports/humgen/qmao/human_muscle/mixtool_classfication/",sampleNames[i], ".rds")
  saveRDS(filtered_data,spatialFilename)   
}

