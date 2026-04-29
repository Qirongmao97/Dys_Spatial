library(Seurat)
library(ggplot2)
library(dplyr)
library(mixtools)
library(EnhancedVolcano)
library(patchwork)
set.seed(111)

##### Demo Dataset #######

## Rawdata
Bx346<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx346_combined/outs/")
Bx137<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx137_combined/outs/")
Bx128<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx128_combined/outs/")
Bx003<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx003_combined/outs/")
Bx159<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx159_combined/outs/")
Bx150<-Load10X_Spatial("/exports/humgen/lheezen/visium/Bx150_combined/outs/")


## olddata
Bx346_old<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Bx346.rds")
Bx003_old<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Bx003.rds")
Bx159_old<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Bx159.rds")
Bx150_old<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Bx150.rds")
Bx137_old<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Bx137.rds")
Bx128_old<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Bx128.rds")

## Remove the gaps

Bx346<-Bx346[,colnames(Bx346_old)]
Bx003<-Bx003[,colnames(Bx003_old)]
Bx159<-Bx159[,colnames(Bx159_old)]
Bx150<-Bx150[,colnames(Bx150_old)]
Bx137<-Bx137[,colnames(Bx137_old)]
Bx128<-Bx128[,colnames(Bx128_old)]

## Transfer the fatmask

Bx346<-AddMetaData(Bx346,Bx346_old@meta.data["fatmask"])
Bx003<-AddMetaData(Bx003,Bx003_old@meta.data["fatmask"])
Bx159<-AddMetaData(Bx159,Bx159_old@meta.data["fatmask"])
Bx150<-AddMetaData(Bx150,Bx150_old@meta.data["fatmask"])
Bx137<-AddMetaData(Bx137,Bx137_old@meta.data["fatmask"])
Bx128<-AddMetaData(Bx128,Bx128_old@meta.data["fatmask"])

## Spatial location and counts

sampleNames<-c(
  "Bx346",
  "Bx003",
  "Bx159",
  "Bx150",
  "Bx137",
  "Bx128",
)

seuratObjList <- list(
  Bx346,
  Bx003,
  Bx159,
  Bx150,
  Bx137,
  Bx128,
)



## Level 1
muscle_fiber <- c("CKM", "TNNT3", "TPM1", "TPM2", "TNNT1", "MYH1", "MYH2", "MYH7", "ATP2A1", "TNNI2", "ENO3", "PFKM", "PKM", "TNNI1", "MYH7B")
connective_tissue <- c("COL1A1", "COL1A2","THBS4",  "COL3A1","FN1","COL6A6", "DCN", "GSN", "BGN")
Erythrocytes <- c("HBA1", "HBA2", "HBB")
Neuromuscular_junction <- c("CHRNE", "MPZ", "PMP22", "MBP", "CHRNA", "ACHE")



## Level 2

### Fibrotic tissue (Under Connective tissue)
Fibrotic_tissue<-c("PDGFRA", "FN1", "BGN", "DCN", "DPP4", "IGFBP5", "ATXN1", "FBN1", "MFAP5", "GSN", "CD55")


## Level 3
### Inflammation

Inflammation<-c(
  "SPP1", "CD3D", "PRF1",
  "PTPRC", "IL17A", "NKG7",
  "TNF", "IL17RA", "CCL4",
  "TNFA", "CD4", "GZMA",
  "IL6", "CD8A", "KIR2DL4",
  "IL7R", "CD86", "IRF7",
  "IL1R", "CD80", "MS4A1",
  "DOCK8", "CD68", "CD19",
  "CTSB", "CD74", "CD79A",
  "CD209", "S100A9", "S100A12",
  "KLRD1", "CCR2", "CTSB",
  "XCR1", "CXCL10", "FCGR3A",
  "CLEC9A", "CD163", "LILRA4",
  "CD1C", "MRC1", "IL3RA",
  "CLEC10A", "CD68", "CCR7"
)

## Level 4
### T cells
T_cells <- c("IL7R", "CD3D", "IL17A", "IL17RA", "CD4", "CD8A")
M1_macrophages <-  c("CD86", "CD80", "CD68", "CD74", "S100A9", "CCR2", "CXCL10")
M2_macrophages <- c("CD163", "MRC1", "CD68", "CD74", "CTSB", "FCGR3A")
B_cells <- c("MS4A1", "CD19", "CD79A")
NK_cells <- c("PRF1", "NKG7", "CCL4", "GZMA", "KIR2DL4")
monocytes <- c("CTSB", "FCGR3A", "CCR2", "CXCL10", "S100A12")


# Function to find missing genes in a sample
find_missing_genes <- function(gene_list, sample_genes) {
  return(setdiff(gene_list, intersect(sample_genes, gene_list)))
}

# Function to find intersection genes in a sample
find_intersection_genes <- function(gene_list,sample_genes) {
  return(intersect(gene_list, sample_genes))
}


# Print the nested list to see its structure


for (i in seq_along(seuratObjList)) {
  
  SeuratObj=seuratObjList[[i]]
  
  SeuratObj <- NormalizeData(SeuratObj, normalization.method = "LogNormalize")
  
  if ("mergedmask" %in% names(SeuratObj@meta.data)){
    print ("mergedmask already existed in the meta.data")
  } else {
    SeuratObj$mergedmask <- NA
  }
  
  spatialPlot=SpatialFeaturePlot(SeuratObj,features = c("COL1A1","COL1A2"))
  spatialFilename <- paste0("/exports/humgen/qmao/human_muscle/mixtool_classfication/remapping/",sampleNames[i], "_Collagen_markers_lognormalized.tiff")
  ggsave(filename = spatialFilename, plot = spatialPlot, width = 12, height = 12)
  
  spatialPlot=SpatialFeaturePlot(SeuratObj,features = c("MYH7", "MYH2", "MYH1"))
  spatialFilename <- paste0("/exports/humgen/qmao/human_muscle/mixtool_classfication/remapping/",sampleNames[i], "_Fiber_types_markers_lognormalized.tiff")
  ggsave(filename = spatialFilename, plot = spatialPlot, width = 12, height = 12)
  
  
  
  ## 1st Round: Connective tissue
  
  selected_cells_1round <- SeuratObj[,which(is.na(SeuratObj$mergedmask))]
  
  intersection_genes <- find_intersection_genes(connective_tissue,rownames(selected_cells_1round))
  
  selected_cells_1round <- AddModuleScore(object = selected_cells_1round,features = intersection_genes,ctrl = 100,name = "Connective_tissue_ModuleScore",search=TRUE)
  
  Dist_Connective<-selected_cells_1round$Connective_tissue_ModuleScore1
  
  num_data_points_connective <- length(Dist_Connective)
  
  classifications_connective <- matrix(nrow = num_data_points_connective, ncol = 500)
  
  for(j in 1:500) {
    snoq.k2 <- normalmixEM(Dist_Connective, k = 3, maxit = 300, epsilon = 0.01,maxrestarts=50)
    posterior_probabilities <- snoq.k2$posterior
    # Classify data based on the posterior probabilities
    classified_data_indices <- apply(posterior_probabilities, 1, which.max)
    classified_data <- ifelse(classified_data_indices == 3, "Connective_tissue", "Non_Connective_tissue")
    # Store the classification results
    classifications_connective[, j] <- classified_data
  }
  
  # Analyze the most frequent classification for each data point
  most_frequent_classifications <- apply(classifications_connective, 1, function(x) {
    names(sort(table(x), decreasing = TRUE))[1]
  })
  
  
  selected_cells_1round$mergedmask<-most_frequent_classifications 
  
  updated_merge_annotations <- selected_cells_1round$mergedmask
  
  SeuratObj$mergedmask[rownames(selected_cells_1round@meta.data)] <- updated_merge_annotations
  
  
  ## 2nd Round: Muscle fibers
  
  selected_cells_2round <- SeuratObj[,which(SeuratObj$mergedmask %in% "Non_Connective_tissue")]
  
  intersection_genes <- find_intersection_genes(muscle_fiber,rownames(selected_cells_2round))
  
  selected_cells_2round <- AddModuleScore(object = selected_cells_2round,features = intersection_genes,ctrl = 100,name = "Muscle_Fiber_ModuleScore",search=TRUE)
  
  Dist_muscle<-selected_cells_2round$Muscle_Fiber_ModuleScore1
  
  num_data_points_muscle <- length(Dist_muscle)
  
  classifications_muscle <- matrix(nrow = num_data_points_muscle, ncol = 500)
  
  # Iterate 500 times
  for(j in 1:500) {
    snoq.k2 <- normalmixEM(Dist_muscle, k = 2, maxit = 300, epsilon = 0.01,maxrestarts=50)
    posterior_probabilities <- snoq.k2$posterior
    # Classify data based on the posterior probabilities
    classified_data_indices <- apply(posterior_probabilities, 1, which.max)
    classified_data <- ifelse(classified_data_indices == 1, "Non_Muscle_fibers", "Muscle_fibers")
    # Store the classification results
    classifications_muscle[, j] <- classified_data
  }
  
  # Analyze the most frequent classification for each data point
  most_frequent_classifications <- apply(classifications_muscle, 1, function(x) {
    names(sort(table(x), decreasing = TRUE))[1]
  })
  
  
  selected_cells_2round$mergedmask<-most_frequent_classifications 
  
  updated_merge_annotations <- selected_cells_2round$mergedmask
  
  SeuratObj$mergedmask[rownames(selected_cells_2round@meta.data)] <- updated_merge_annotations
  
  ### 3rd round: Muscle fiber types
  
  selected_cells_3round <- SeuratObj[,which(SeuratObj$mergedmask %in% "Muscle_fibers")]
  
  
  gene_data <- FetchData(selected_cells_3round, vars=c("MYH7", "MYH2", "MYH1"))
  
  # Determine the maximum gene expression for each cell
  max_gene <- apply(gene_data, 1, function(x) names(which.max(x)))
  
  # Create a new column with muscle fiber types based on the gene with the highest expression
  selected_cells_3round$mergedmask <- ifelse(max_gene == "MYH7", "Type 1",
                                             ifelse(max_gene == "MYH2", "Type 2A", "Type 2X"))
  
  
  
  updated_merge_annotations <- selected_cells_3round$mergedmask
  
  SeuratObj$mergedmask[rownames(selected_cells_3round@meta.data)] <- updated_merge_annotations
  
  Idents(SeuratObj)<-"mergedmask"
  
  plot_list <- list()
  
  for(cluster in unique(SeuratObj$mergedmask)) {
    # Subset Seurat object for the current cluster
    sub_seurat_obj <- SeuratObj[,which(SeuratObj$mergedmask %in% cluster)]
    
    # Generate SpatialDimPlot for the subsetted Seurat object
    p <- SpatialDimPlot(sub_seurat_obj) + 
      ggtitle(paste("Cluster", cluster,"_",sampleNames[i]))
    
    # Add the plot to the list
    plot_list[[cluster]] <- p
  }
  
  composite_plot <- wrap_plots(plot_list)
  spatialFilename <- paste0("/exports/humgen/qmao/human_muscle/mixtool_classfication/remapping/",sampleNames[i], "_module_score_classfication.tiff")
  ggsave(filename = spatialFilename, plot = composite_plot, width = 12, height = 12)
  spatialFilename <- paste0("/exports/humgen/qmao/human_muscle/mixtool_classfication/remapping/",sampleNames[i], ".rds")
  saveRDS(SeuratObj,spatialFilename)                                    
  
}

