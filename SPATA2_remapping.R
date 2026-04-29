###################### Loading Packages ###################################
library(Seurat)
library(SPATA2)
library(tidyverse)


###################### Loading data with fatmask #########################

Bx003_fatmask<-loadSpataObject(paste0("/exports/humgen/qmao/human_muscle/SPATA2/result/Bx003.rds"), verbose = TRUE, update = TRUE)
Bx150_fatmask<-loadSpataObject(paste0("/exports/humgen/qmao/human_muscle/SPATA2/result/Bx150.rds"), verbose = TRUE, update = TRUE)
Bx159_fatmask<-loadSpataObject(paste0("/exports/humgen/qmao/human_muscle/SPATA2/result/Bx159.rds"), verbose = TRUE, update = TRUE)
Bx177_fatmask<-loadSpataObject(paste0("/exports/humgen/qmao/human_muscle/SPATA2/result/Bx177.rds"), verbose = TRUE, update = TRUE)
Bx128_fatmask<-loadSpataObject(paste0("/exports/humgen/qmao/human_muscle/SPATA2/result/Bx128.rds"), verbose = TRUE, update = TRUE)

##################### Loading the remapped data #########################


object_Bx003 <-
  initiateSpataObjectVisium(
    directory_visium = "/exports/humgen/lheezen/visium/Bx003_combined/outs/", # the directory of Sample_to_annotate
    sample_name = "Bx003" ## name will change based on the Sample_to_annotate name
  )

object_Bx150 <-
  initiateSpataObjectVisium(
    directory_visium = "/exports/humgen/lheezen/visium/Bx150_combined/outs/", # the directory of Sample_to_annotate
    sample_name = "Bx150" ## name will change based on the Sample_to_annotate name
  )

object_Bx159 <-
  initiateSpataObjectVisium(
    directory_visium = "/exports/humgen/lheezen/visium/Bx159_combined/outs/", # the directory of Sample_to_annotate
    sample_name = "Bx159" ## name will change based on the Sample_to_annotate name
  )


object_Bx128 <-
  initiateSpataObjectVisium(
    directory_visium = "/exports/humgen/lheezen/visium/Bx128_combined/outs/", # the directory of Sample_to_annotate
    sample_name = "Bx128" ## name will change based on the Sample_to_annotate name
  )


#################### Flipping the slides ################################

object_Bx003<-flipAll(object_Bx003,axis="h")

object_Bx003<-identifyTissueOutline(object_Bx003,method="obs")


object_Bx150<-flipAll(object_Bx150,axis="h")

object_Bx150<-identifyTissueOutline(object_Bx150,method="obs")


object_Bx159<-flipAll(object_Bx159,axis="h")

object_Bx159<-identifyTissueOutline(object_Bx159,method="obs")


object_Bx128<-flipAll(object_Bx128,axis="h")

object_Bx128<-identifyTissueOutline(object_Bx128,method="obs")


#################### Transfer the fatmask ###############################

object_Bx003@spatial@annotations <-Bx003_fatmask@spatial@annotations
object_Bx150@spatial@annotations <-Bx150_fatmask@spatial@annotations
object_Bx159@spatial@annotations <-Bx159_fatmask@spatial@annotations
object_Bx128@spatial@annotations <-Bx128_fatmask@spatial@annotations


#################### Saving objects #####################################

saveSpataObject(object_Bx003,directory_spata = paste0("/exports/humgen/qmao/human_muscle/SPATA2/result_remapping/Bx003.rds"))
saveSpataObject(object_Bx150,directory_spata = paste0("/exports/humgen/qmao/human_muscle/SPATA2/result_remapping/Bx150.rds"))
saveSpataObject(object_Bx159,directory_spata = paste0("/exports/humgen/qmao/human_muscle/SPATA2/result_remapping/Bx159.rds"))
saveSpataObject(object_Bx128,directory_spata = paste0("/exports/humgen/qmao/human_muscle/SPATA2/result_remapping/Bx128.rds"))
saveSpataObject(Bx177_fatmask,directory_spata = paste0("/exports/humgen/qmao/human_muscle/SPATA2/result_remapping/Bx177.rds"))
