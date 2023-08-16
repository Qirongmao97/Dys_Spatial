######################3 Loading Packages ###################################
library(Seurat)
library(patchwork)
library(gridExtra)
library(ggplot2)
        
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

### HC
##Bx435 <- subset(Bx435, subset = nFeature_Spatial < 215 & nCount_Spatial < 400)
##MD14 <- subset(MD14, subset = nFeature_Spatial < 950 & nCount_Spatial < 4000)
##MD18 <- subset(MD18, subset = nFeature_Spatial < 1000 & nCount_Spatial < 2800)

### DMD
##Bx128 <- subset(Bx128, subset = nFeature_Spatial < 3300 & nCount_Spatial < 20000)
##Bx137 <- subset(Bx137, subset = nFeature_Spatial < 500 & nCount_Spatial < 1100)
##Bx150 <- subset(Bx150, subset = nFeature_Spatial < 3000 & nCount_Spatial < 20000)

### BMD
##Bx003 <- subset(Bx003, subset = nFeature_Spatial < 3000 & nCount_Spatial < 10000)
##Bx159 <- subset(Bx159, subset = nFeature_Spatial < 2000 & nCount_Spatial < 10000)
##Bx177 <- subset(Bx177, subset = nFeature_Spatial < 2000 & nCount_Spatial < 10000)
##Bx346 <- subset(Bx346, subset = nFeature_Spatial < 2000 & nCount_Spatial < 7500)

### IBM
##SpTr011 <- subset(SpTr011, subset = nFeature_Spatial < 1450 & nCount_Spatial < 4000)
##SpTr014 <- subset(SpTr014, subset = nFeature_Spatial < 2000 & nCount_Spatial < 5000)

### MG
##MG061 <- subset(MG061, subset = nFeature_Spatial < 400)
##MG079 <- subset(MG079, subset = nFeature_Spatial < 400 & nCount_Spatial < 900)

## CM
##SpTr016 <- subset(SpTr016, subset = nFeature_Spatial < 300 & nCount_Spatial < 600)

## LGMD
##SpTr015 <- subset(SpTr015, subset = nFeature_Spatial < 400 & nCount_Spatial < 1000)

## FSHD2 (not sure)


## Update the object list after filtering

##seuratObjList <- list(Bx346,Bx177,Bx003,Bx159,Bx150,Bx137,Bx128,Bx435,MD18,MD14,SpTr011,SpTr014,MG061,MG079,SpTr015,SpTr016,MD116,HC,DMD,IBM,FSHD)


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
