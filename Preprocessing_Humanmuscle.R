######################3 Loading Packages ###################################
library(Seurat)
library(patchwork)
library(gridExtra)
library(ggplot2)
        
####################### Loading data ########################################

## BMD
Bx346<-Load10X_Spatial("Bx346_otherseq/outs")
Bx177<-Load10X_Spatial("Bx177_otherseq/outs")
Bx003<-Load10X_Spatial("Bx003_otherseq/outs")
Bx159<-Load10X_Spatial("Bx159_otherseqandslide/outs")

## DMD
Bx150<-Load10X_Spatial("Bx150_otherseq/outs")
Bx137<-Load10X_Spatial("Bx137_otherseq/outs")
Bx128<-Load10X_Spatial("Bx128_otherseq/outs")
DMD<-Load10X_Spatial("manspaceranger_DMD/outs/")

## HC
Bx435<-Load10X_Spatial("Bx435_otherseq/outs")
MD18<-Load10X_Spatial("MD18/outs")
MD14<-Load10X_Spatial("MD14/outs")
HC<-Load10X_Spatial("manspaceranger_HC2/outs/")



sampleNames<-c("Bx346","Bx177","Bx003","Bx159","Bx150","Bx137","Bx128","Bx435","MD18","MD14","HC")
seuratObjList <- list(Bx346,Bx177,Bx003,Bx159,Bx150,Bx137,Bx128,Bx435,MD18,MD14,HC)

###################### Quality Control #########################################

### Plots of violin plot and spatial feature plot

for (i in seq_along(seuratObjList)) {
  seuratObj <- seuratObjList[[i]]
  seuratObj[["percent.mt"]] <- PercentageFeatureSet(seuratObj, pattern = "^MT-")
  seuratObj[["percent.ribo"]] <- PercentageFeatureSet(seuratObj, "^RP[SL]")

## Generate violin plot for a specific gene (e.g., "GeneA")
  violinPlot <- VlnPlot(object = seuratObj, features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt","percent.ribo"), ncol = 4)
  
## Save the violin plot as an image with a dynamic filename
  violinFilename <- paste0(sampleNames[i], "_violin_plot.png")
  ggsave(filename = violinFilename, plot = violinPlot, width = 15, height = 8)
  
## Generate spatial feature plot
  spatialPlot <- SpatialFeaturePlot(object = seuratObj,features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt","percent.ribo"),ncol=2)
  
## Save the spatial feature plot as an image with a dynamic filename
  spatialFilename <- paste0(sampleNames[i], "_spatial_plot.png")
  ggsave(filename = spatialFilename, plot = spatialPlot, width = 12, height = 8)
}

################# Using manual threshold for filtering (max Gene and Feature) ###################

################# Pre-processing and clustering ###################

## Normalization - Clustering - UMAP/SpatialFeature/Violin plot 

for (i in seq_along(seuratObjList)) {
  seuratObj <- seuratObjList[[i]]
  seuratObj[["percent.mt"]] <- PercentageFeatureSet(seuratObj, pattern = "^MT-")
  seuratObj[["percent.ribo"]] <- PercentageFeatureSet(seuratObj, "^RP[SL]")
  seuratObj <- SCTransform(seuratObj, assay = "Spatial", vst.flavor = "v2",vars.to.regress=c("nFeature_Spatial","nCount_Spatial"),verbose = FALSE)
  seuratObj <- RunPCA(seuratObj,assay="SCT",verbose = FALSE)
  seuratObj <- FindNeighbors(seuratObj, reduction = "pca", dims = 1:30)
  seuratObj <- FindClusters(seuratObj, verbose = FALSE)
  seuratObj <- RunUMAP(seuratObj, reduction = "pca", dims = 1:30)
  
  
  ## Generate spatial feature plot after filtering
  spatialPlot <- SpatialFeaturePlot(object = seuratObj,features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt","percent.ribo"),ncol=2)
  spatialFilename <- paste0(sampleNames[i], "_spatialplot.png")
  ggsave(filename = spatialFilename, plot = spatialPlot, width = 18, height = 10)
  
  for (num in seq(0.2,1.6,by=0.2)){ ## 0.2 0.4 0.6 0.8 1.0 1.2 1.4 1.6 
    ## Clustering spots in different resolution
    seuratObj <- FindClusters(seuratObj, resolution = num, verbose = FALSE)
    
    ## Violin plot of clusters in different resolution
    violinPlot <- VlnPlot(object = seuratObj, features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt","percent.ribo"), group.by = "seurat_clusters", ncol = 2)
    violinFilename <- paste0(sampleNames[i], "_violin_plot_afterclustering_",num,"_resolution.png")
    ggsave(filename = violinFilename, plot = violinPlot, width = 15, height = 8)
    
    ## Spatial plot of clustering in different resolution
    SpatialclusteringPlot <- SpatialDimPlot(seuratObj, label = TRUE, label.size = 3)
    spatialFilename <- paste0(sampleNames[i], "_spatial_clusteringplot_",num,"_resolution.png")
    ggsave(filename = spatialFilename, plot = SpatialclusteringPlot, width = 12, height = 8)
    
    ## Generate UMAP
    UMAP<-DimPlot(seuratObj, reduction = "umap", label = TRUE)
    UMAPFilename <- paste0(sampleNames[i], "_UMAP_",num,"_resolution.png")
    ggsave(filename = UMAPFilename, plot = UMAP, width = 12, height = 8)
    
    ## Marker files in different resolution
    markers <- FindAllMarkers(seuratObj, logfc.threshold = 0.1,only.pos = TRUE)
    write.table(markers,paste0(sampleNames[i], "_markers_",num,"_resolution.csv"), sep=",")
  }
}
