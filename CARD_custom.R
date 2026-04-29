library("Seurat")
library("CARD")
library(dplyr)
library(tidyr)
library(RColorBrewer)

set.seed(2024)

########## Spatial transcriptomics data #####################

## BMD
Bx346<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Remapping/Bx346.rds")
Bx177<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Bx177.rds")
Bx003<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Remapping/Bx003.rds")
Bx159<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Remapping/Bx159.rds")

## DMD
Bx150<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Remapping/Bx150.rds")
Bx137<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Remapping/Bx137.rds")
Bx128<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Remapping/Bx128.rds")
DMD<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/DMD.rds")

## HC
Bx435<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Bx435.rds")
MD18<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/MD18.rds")
MD14<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/MD14.rds")
HC<-readRDS("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/HC.rds")






integrated<-readRDS("/exports/archive/hg-exon-skip/Qirong/Human_muscle_snRNAseq/Newcastle_snRNAseq/Integrated.rds")
integrated@meta.data$annotation<-Idents(integrated)
integrated=subset(x=integrated,subset= annotation == "B/T cells",invert=TRUE)
DimPlot(integrated)

integrated$annotation<-factor(integrated$annotation,levels = c("Fast fibers","Slow fibers","FAPs","Regenerative fibers","Endothelial cells","Smooth muscle cells","Monocytic cells","Satellite cells","Adipocytes"))


df_markers <- FindAllMarkers(object = integrated,min.pct = 0.1,logfc.threshold = 2.5,only.pos = TRUE)

df_markers<-df_markers[df_markers$p_val_adj<0.05,]


## Remove Ribosomal genes
genes.use <- grep(pattern = "^RP[SL][[:digit:]]|^RP[[:digit:]]|^RPSA",
                  rownames(df_markers),
                  value=TRUE, invert=TRUE) 

df_markers=df_markers[genes.use,]

top_50_per_cluster <- df_markers%>%
  group_by(cluster) %>%
  top_n(50, avg_log2FC) %>%
  ungroup()

write.csv(top_50_per_cluster,"/exports/humgen/Top50_marker_noBT.csv")

########### Loading marker genes ##############


df_markers_50=read.csv("/exports/humgen/Top50_marker_noBT.csv")

sc_count =integrated@assays$RNA@counts
sc_meta=integrated@meta.data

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

deconvolution_colors <- c(
  "Slow fibers" = "#2078B4",
  "Regenerative fibers" = "#33A02B",
  "Endothelial cells" = "#FDBF6E",
  "Smooth muscle cells" = "#FC9A99",
  "FAPs" = "#B15828",
  "Satellite cells" = "#FF7F03",
  "Fast fibers" = "#276419",
  "Monocytic cells" = "#CBB2D6",
  "Adipocytes" = "#543005"
)



result_list <- list()

for (i in seq_along(seuratObjList)) {
  
  SeuratObj=seuratObjList[[i]]
  
  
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
  
  CARD_obj = CARD_deconvolution(CARD_object = CARD_obj,custom_gene_list = df_markers_50$gene)
  
  spot_proportions<-as.data.frame(CARD_obj@Proportion_CARD)
  total_proportions <- colSums(CARD_obj@Proportion_CARD) / sum(CARD_obj@Proportion_CARD) * 100
  data <- data.frame(cluster = names(total_proportions), proportions = total_proportions)
  data$sample<-sampleNames[i]
  
  
  result_list[[i]]<- data
  
  spot_proportions$Deconv_annotation<-colnames(spot_proportions)[apply(spot_proportions,1,which.max)]
  SeuratObj<- AddMetaData(object=SeuratObj, metadata=spot_proportions["Deconv_annotation"])
  write.csv(spot_proportions,paste0("/exports/humgen/qmao/human_muscle/CARD/CARD_custom/Result_Top50_marker/Remapping/",sampleNames[i], "_proportion.csv"))
  
  
  assign(sampleNames[[i]], SeuratObj)
  
  SeuratObj<- AddMetaData(object=SeuratObj, metadata=CARD_obj@Proportion_CARD)
  SeuratObj=subset(SeuratObj,cells=rownames(CARD_obj@Proportion_CARD))
  
  saveRDS(SeuratObj,paste0("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/deconvolution_label/Remapping/",sampleNames[i], ".rds"))
  ##spatialPlot_allscaled=SpatialFeaturePlot(SeuratObj,features = unique(sc_meta$annotation),keep.scale = "all")
  ##spatialFilename_allscaled <- paste0("/exports/humgen/qmao/human_muscle/CARD/CARD_custom/Result_Top50_marker/all_scaled/",sampleNames[i], "_spatial_deconvolution.tiff")
  ##ggsave(filename = spatialFilename_allscaled, plot = spatialPlot_allscaled, width = 14, height = 12, dpi = 300)
  
  ##spatialPlot_noscaled=SpatialFeaturePlot(SeuratObj,features = unique(sc_meta$annotation))
  ##spatialFilename_noscaled <- paste0("/exports/humgen/qmao/human_muscle/CARD/CARD_custom/Result_Top50_marker/no_scaled/",sampleNames[i], "_spatial_deconvolution.tiff")
  ##ggsave(filename = spatialFilename_noscaled, plot = spatialPlot_noscaled, width = 14, height = 12)
  
  
  for (feature in names(deconvolution_colors)) {
    color <- deconvolution_colors[feature]
    p <- SpatialFeaturePlot(SeuratObj, features = feature, crop = FALSE, image.alpha = 0, pt.size.factor = 1.4) +
      scale_fill_gradient2(low = "#FFFFFF", high = color, limits = c(0, 1),breaks=seq(0,1,0.5)) +
      theme(
        legend.title = element_text(size = 13),
        legend.text = element_text(size = 10),
        legend.key.size = unit(0.6, "cm")
      ) 
    
    # Save the plot
    plot_directory<-paste0("/exports/humgen/qmao/human_muscle/CARD/CARD_custom/deconvolution_result/Remapping/",sampleNames[i],"/")
    
    if (!dir.exists(plot_directory)) {
      dir.create(plot_directory)
    }
    
    ggsave(paste0(plot_directory, feature, ".tiff"), plot = p, width = 18.42, height = 10.14, dpi = 300)
  }
}


percentage=bind_rows(result_list)

percentage$sample  <- factor(x =percentage$sample, levels = c(
  "HC",
  "Bx435",
  "MD14",
  "MD18",
  "Bx003",
  "Bx159",
  "Bx177",
  "Bx346",
  "DMD",
  "Bx128",
  "Bx137",
  "Bx150"
))

percentage$cluster  <- factor(x =percentage$cluster, levels = c(
  "Slow fibers",
  "Regenerative fibers" ,
  "Endothelial cells",
  "Smooth muscle cells",
  "FAPs",
  "Satellite cells",
  "Fast fibers" ,
  "Monocytic cells" ,
  "Adipocytes"
)
)

colnames(percentage)<-c("Annotation","Percentage","Sample")

# Define custom colors based on your cluster information


Percentage_plot= ggplot(percentage, aes(x = Sample, y = Percentage,fill= Annotation)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = deconvolution_colors) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_minimal() +
  labs(x = "Sample", y = "Percentages") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

spatialFilename <- paste0("/exports/humgen/qmao/human_muscle/mixtool_classfication/gap_filtered/low_count_filtered/Remapping/Deconvolution_Percentage_plot.tiff")
ggsave(filename = spatialFilename, plot = Percentage_plot,width = 18.42, height = 10.14, dpi = 300) 



# Pivot the dataframe to wide format
percentage_wide <- pivot_wider(percentage, names_from = Annotation, values_from = Percentage)

# View the wide format dataframe
print(percentage_wide)
