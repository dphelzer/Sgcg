# guided from https://stuartlab.org/signac/articles/pbmc_multiomic 

# if for some reason packges won't download, use
chooseCRANmirror() # choose closest regionally

### installing and loading necessary packages ####
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

install.packages('Seurat')
install.packages('Signac')
install.packages('clustree')
install.packages('hdf5r')
install.packages("qlcMatrix")
install.packages('Matrix')
install.packages("wordcloud")
install.packages('metap')
install.packages('ggseqlogo')
install.packages("msigdbr")
BiocManager::install('EnsDb.Mmusculus.v79')
BiocManager::install('BSgenome.Mmusculus.UCSC.mm10')
BiocManager::install('biovizBase')
BiocManager::install("JASPAR2020")
BiocManager::install('TFBSTools')
BiocManager::install("motifmatchr")
BiocManager::install('multtest')
BiocManager::install("GenomicRanges")
BiocManager::install("chromVAR")
BiocManager::install("fgsea")
BiocManager::install("reactome.db")

if (!requireNamespace("remotes",)) {
  install.packages("remotes")
  }
if (!require("devtools")) install.packages("devtools")

remotes::install_github("mojaveazure/seurat-disk")
remotes::install_github('satijalab/seurat-wrappers')
devtools::install_github('satijalab/seurat-data')
devtools::install_github('cole-trapnell-lab/monocle3')
devtools::install_github('immunogenomics/presto')
devtools::install_github("jokergoo/ComplexHeatmap")
devtools::install_github("jinworks/CellChat")
reticulate::py_install('numpy')
reticulate::py_install('pandas')
reticulate::py_install('leidenalg')
reticulate::py_install(packages = 'umap-learn')

library(Seurat)
library(Signac)
library(tidyverse)
library(ggplot2)
library(patchwork)
library(viridis)
library(EnsDb.Mmusculus.v79)
library(BSgenome.Mmusculus.UCSC.mm10)
library(GenomicRanges)
library(SeuratDisk)
library(SeuratData)
library(clustree)
library(SeuratWrappers)
library(Matrix)
library(monocle3)
library(CellChat)
library(ggalluvial)
library(ComplexHeatmap)
library(circlize)
library(wordcloud)
library(qlcMatrix)
library(JASPAR2020)
library(TFBSTools)
library(enrichR)
library(msigdbr)
library(fgsea)
library(motifmatchr)

setwd("D:/Young Sgcg multiome")

### loading in data ####
# load in RNA and ATAC data feature by cell matrix
counts <- Read10X_h5('WT/filtered_feature_bc_matrix.h5')
counts

# load fragment data
# do not unzip the tsv.gz file, the downstream analyses will fail
# the Seurat software is enabled to read the compressed files
# make sure the .tsv.gz  and the .tsv.gz.tbi file are in the same directory
fragpath <- 'WT/atac_fragments.tsv.gz'

file.exists(fragpath) # checking to ensure the file actually exists

# obtain gene annotations for mus musculus 
annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79) # input the correct reference database for mouse or human
# apparently, warning messages here can be ignored
annotation

seqlevels(annotation) <- paste0('chr', seqlevels(annotation))
seqlevelsStyle(annotation) <- 'UCSC'
genome(annotation) <- 'mm10'

#### data processing and organization ####
# create a Seurat object containing the RNA data
WT <- CreateSeuratObject(
  counts = counts$`Gene Expression`,
  assay = "RNA")
head(WT@meta.data,3)

# create ATAC assay and add it to the object
# this will take some time and will indicate "computing hash"
# wait for analysis to be complete
WT[['ATAC']] <- CreateChromatinAssay(counts = counts$Peaks,
                                    sep = c(':','-'),
                                    fragments = fragpath,
                                    annotation = annotation)
# check the new object to make sure the ATAC was added
WT
head(WT@meta.data,3)

#### Quality control ####
# make the default assay ATAC seq data
DefaultAssay(WT) <- "ATAC"

# calculate fragment ratio of those 147-294 bp (mononucleosome) to those <147 bp (nucleosome-free)
# this will take some time
WT <- NucleosomeSignal(WT)

# Compute the transcription start site (TSS) enrichment score for each cell, as defined by ENCODE
# may get a warning saying "The index file is older than the data file"
# this is ok to ignore, it just checks the timestamps of the .tsv.gz versus the .tsv.gz.tbi files
# as long as the files are correct, there is nothing to worry about
WT <- TSSEnrichment(WT)

head(WT@meta.data,3)

# generate violin plot for visual QC
VlnPlot(object = WT,
  features = c("nCount_RNA", 
               "nCount_ATAC", 
               "TSS.enrichment", 
               "nucleosome_signal"),
  ncol = 4,
  pt.size = 1e-8
  )

# goal is filter outliers
# look at plots and keep the majority of the data
# this filters out "low quality" cells
# can look visually and set thresholds, or can do manual calculations using the quantile function 
# may need to specify na.rm = T if function does not work
# this function produces sample quantiles corresponding to the given probabilities
?quantile
low_RNAcount <- quantile(WT[['nCount_RNA']]$nCount_RNA, probs = 0.02)
high_RNAcount <- quantile(WT[['nCount_RNA']]$nCount_RNA, probs = 0.98)
low_ATACcount <- quantile(WT[['nCount_ATAC']]$nCount_ATAC, probs = 0.02)
high_ATACcount <- quantile(WT[['nCount_ATAC']]$nCount_ATAC, probs = 0.98)
high_nucsig <- quantile(WT[['nucleosome_signal']]$nucleosome_signal, probs = 0.98, na.rm = T)
low_tss <- quantile(WT[['TSS.enrichment']]$TSS.enrichment, probs = 0.02)

thresholds <- data.frame(Variable = c('Low RNA',
                                     'High RNA',
                                     'Low ATAC',
                                     'High ATAC',
                                     'High NS',
                                     'Low TSS'),
                        Value = c(low_RNAcount,
                                  high_RNAcount,
                                  low_ATACcount,
                                  high_ATACcount,
                                  high_nucsig,
                                  low_tss))
View(thresholds)

# manually input threshold values to filter data
WT <- subset(x = WT,
            subset = nCount_ATAC < high_ATACcount &
              nCount_RNA < high_RNAcount &
              nCount_ATAC > low_ATACcount &
              nCount_RNA > low_RNAcount &
              nucleosome_signal < high_nucsig &
              TSS.enrichment > low_tss)
WT # check the number of cells/nuclei filtered out

# look at the plot again to see changes after filtering
# can go back to adjust if needed
VlnPlot(object = WT,
        features = c("nCount_RNA", 
                     "nCount_ATAC", 
                     "TSS.enrichment", 
                     "nucleosome_signal"),
        ncol = 4,
        pt.size = 1e-8)

#### Peak Calling ####
# CellRanger often merges distinct peaks together if they are too close
# more accurately identify peaks now
# call peaks using MACS2
# install python and macs2 in the subsystem
# save the seurat object and load in R from ubuntu terminal
# macs2 package can only be used from python on mac or linux
# save the file again in ubuntu then load in back to windows after peak calling is done
# save the object as h5
SaveH5Seurat(WT, overwrite = T, filename = 'processed_WT.h5Seurat') # this will output the file as a h5.Seurat file in the same directory as where teh input files are stored

# copy this file to ubuntu under home/username to allow ubuntu to access it
# check the file here to make sure everything loaded in
##### connect and investigate the h5 file ####
# connect the file to read off the disk
# can set to read only to prevent file corruption
WT_hfile <- Connect('processed_WT.h5Seurat', mode = 'r')

# h5Seurat index shows the data grouped by assay
WT_hfile$index()

# remember to CLOSE THE CONNECTION
# forgetting to close it can result in file corruption
# setting to read only to help prevent corruption
WT_hfile$close_all()

##### perform this in ubuntu ####
# load datasets form Seurat.h5 file
WT <- LoadH5Seurat('processed_WT.h5Seurat')
head(WT@meta.data,3)

###### change the fragment path ####
# the fragment path needs to first be updated or else macs2 won't know where to find the files
# this path has to be in the ubuntu directory, so copy paste the fragment files into ubuntu
# replace "new_path" with the location of the fragment file in the new ubuntu terminal
# change fragment path with below script
Fragments(WT@assays$ATAC) = NULL # remove current fragments
fragpath <- CreateFragmentObject(
  path = "new_path", 
  cells = colnames(WT), 
  validate.fragments = T
  ) # generate new fragpath
Fragments(WT@assays$ATAC) = fragpath

###### call peaks ####
peaks <- CallPeaks(WT)
summary(peaks) # check to see peaks

# remove peaks on nonstandard chromosomes and in genomic blacklist regions
# a blacklist region is regions where genome assembly results in erroneous signal, to remove signal-artifact regions
peaks <- keepStandardChromosomes(peaks, pruning.mode = "coarse")
peaks <- subsetByOverlaps(x = peaks, ranges = blacklist_mm10, invert = TRUE)

# quantify counts in each peak
# this will give the same warning about the index file being older than the data file
# it is ok to ignore this
macs2_counts <- FeatureMatrix(
  fragments = Fragments(WT),
  features = peaks,
  cells = colnames(WT)
)

# create a new assay using the MACS2 peak set and add it to the Seurat object
WT[["peaks"]] <- CreateChromatinAssay(
  counts = macs2_counts,
  fragments = fragpath,
  annotation = annotation
)

head(WT@meta.data, 3) # check that peak data was added

# save the new object where CallPeaks() performed
SaveH5Seurat(WT, overwrite = T, filename = 'processed_WT_pks.h5Seurat')
# move this file to the windows directory to load it back into R in windows

##### Perform the rest in windows ####
WT <- LoadH5Seurat('young_processed_WT_pks.h5Seurat')
head(WT@meta.data,3)
WT

#### Gene Expression Processing ####
##### change fragpath again ####
Fragments(WT@assays$peaks) <- NULL # remove current fragments
fragpath <- CreateFragmentObject(
  path = "WT/atac_fragments.tsv.gz",
  cells = colnames(WT), 
  validate.fragments = T
  ) # generate new fragpath
Fragments(WT@assays$peaks) <- fragpath
head(Fragments(WT@assays$peaks)[[1]])

DefaultAssay(WT) <- "RNA" # set default assay
WT <- SCTransform(WT) # normalize
WT[['SCT']] # check the matrix
WT
head(WT@meta.data,3) # check the first three rows of data and see all columns

# run PCA
WT <- RunPCA(WT)
WT
VizDimLoadings(WT, dims = 1:2, reduction = "pca")
DimPlot(WT, reduction = "pca")
ElbowPlot(WT)
DimHeatmap(WT, dims = 1:15, cells = 500, balanced = T, assays = "SCT")

#### DNA accessibility data processing ####
# process DNA accessibility assay by performing latent sematic indexing (LSI)
DefaultAssay(WT) <- 'peaks'
WT <- FindTopFeatures(WT, min.cufoff = 5)
WT <- RunTFIDF(WT)
WT <- RunSVD(WT)
WT # see that LSI and PCA were complete
DepthCor(WT) # just to show that first component should not be used

#### Joint UMAP Visualization ####
# build a joint neighbor graph using both assays
WT <- FindMultiModalNeighbors(
  object = WT,
  reduction.list = list("pca", "lsi"), 
  dims.list = list(1:50, 2:40),
  modality.weight.name = "RNA.weight",
  snn.graph.name = 'WT', # name the output to cluster data
  verbose = T)

#### cluster the data and annotate ####
WT <- FindClusters(
  WT, 
  algorithm = 4, 
  verbose = T,
  graph.name = 'WT', # call the graph data
  resolution = 0.5
  )

# to optimize number of clusters, create various resolutions from 0 to 1 in 0.1 increments
# use culstree package to visually inspect clusters to decide resolution
# check clusters
head(WT@meta.data)
clustree(
  WT, 
  prefix = "WT_res.", 
  node_colour = "sc3_stability"
  )

# remove all but the desired resolution
WT[['WT_res.1']] = NULL
head(WT@meta.data,3)

# build a joint UMAP visualization
WT <- RunUMAP(
  object = WT,
  nn.name = "weighted.nn",
  assay = "RNA",
  verbose = T
  )

DimPlot(
  WT, 
  label = T, 
  repel = T, 
  reduction = "umap", 
  pt.size = 1.5, 
  label.box = T,
  label.size = 6
  )+
  NoLegend()

# saved as 800x800 jpeg

# save new object
SaveH5Seurat(
  WT, 
  overwrite = T, 
  filename = 'WT_final.h5Seurat'
  )

# determine clusters and save the file
all.markers_WT <- FindAllMarkers(object = WT)
all.markers_WT <- all.markers_WT %>% 
  filter(p_val_adj < 0.05) %>% 
  relocate(gene, p_val_adj)

write.csv(all.markers_WT, "WT_clusters.csv", row.names=F)

# load back in the data 
WT <- SeuratDisk::LoadH5Seurat("WT_final.h5Seurat")

# rename clusters and combine if needed
cluster_ID_WT <- c(
  "Type IIb",
  "Type IIb",
  "Type IIb",
  "Col15a1+ FAPs",
  "Type IIx/IIb",
  "Type IIa/IIx",
  "Type IIb",
  "Pi16+ FAPs",
  'SCs',
  "Type IIb",
  "Leukocytes",
  "MTJ",
  "Smooth Muscle",
  "ECs",
  "Piezo2+ FAPs",
  "Unknown",
  "Tenocytes",
  "NMJ",
  "Adipocytes",
  "Type IIb"
)

names(cluster_ID_WT) <- levels(WT)
WT <- RenameIdents(WT, cluster_ID_WT)

SaveH5Seurat(
  WT, 
  overwrite = T, 
  filename = 'WT_final_annotated.h5Seurat'
)

# identify differences between two closely related FAP populations
DefaultAssay(WT) = 'SCT'
FAP_markers <- FindMarkers(WT, ident.1 = 'Ly6a- FAPs', ident.2 = c('Col15a1+ FAPs','Pi16+ FAPs'), min.pct = 0.25)

# copy to clipboard and paste in excel by ctrl+V
# row.names as true to keep rownames (genes)
write.excel <- function(x,row.names=T,col.names=TRUE,...) {
  write.table(x,"clipboard",sep="\t",row.names=row.names,col.names=col.names,...)
}

#### subcluster WT FAPs ####
WT <- SeuratDisk::LoadH5Seurat("WT_final_annotated.h5Seurat")
DefaultAssay(WT) <- "RNA"
WT <- NormalizeData(WT)

# renamed all FAPs to just FAPs
WT_ID <- levels(WT)
WT_ID
WT_ID[11] <- "FAPs"
names(WT_ID) <- levels(WT)
WT <- RenameIdents(WT, WT_ID)
levels(WT)

# isolate FAPs
WT_FAPs_only <- subset(
  WT,
  idents = "FAPs"
)

DimPlot(
  WT_FAPs_only,
  label = T,
  repel = T,
  reduction = "umap",
  pt.size = 1.5,
  label.box = T,
  label.size = 6
)

# subcluster FAPs with default resolution
WT_FAPs_only <- FindSubCluster(
  WT_FAPs_only,
  cluster = "FAPs",
  graph.name = "WT",
  subcluster.name = "FAPs",
  algorithm = 4,
  resolution = 0.4
)

# change active idents to new fap clusters
WT_FAPs_only$FAPs <- as.factor(WT_FAPs_only$FAPs)
WT_FAPs_only@active.ident <- WT_FAPs_only$FAPs

saveRDS(WT_FAPs_only, "WT_subclustered_FAPs_object.rds")

# check that it worked
DimPlot(
  WT_FAPs_only, 
  label = T, 
  repel = T, 
  reduction = "umap", 
  pt.size = 3, 
  label.box = T,
  label.size = 6
)+
  NoLegend()

# find FAP markers
# do this for each subcluster
# filter out non-sig p vals
# add a column to identify the cluster using mutate()
FAPs_1 <- FindMarkers(
  WT_FAPs_only,
  ident.1 = "FAPs_1"
)

FAPs_2 <- FindMarkers(
  WT_FAPs_only,
  ident.1 = "FAPs_2"
)

FAPs_3 <- FindMarkers(
  WT_FAPs_only,
  ident.1 = "FAPs_3"
)

FAPs_4 <- FindMarkers(
  WT_FAPs_only,
  ident.1 = "FAPs_4"
)

FAPs_5 <- FindMarkers(
  WT_FAPs_only,
  ident.1 = "FAPs_5"
)

FAPs_1 <- FAPs_1 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_1")
FAPs_1 <- FAPs_1 %>% mutate(gene = rownames(FAPs_1)) %>% relocate(gene)
FAPs_2 <- FAPs_2 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_2")
FAPs_2 <- FAPs_2 %>% mutate(gene = rownames(FAPs_2)) %>% relocate(gene)
FAPs_3 <- FAPs_3 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_3")
FAPs_3 <- FAPs_3 %>% mutate(gene = rownames(FAPs_3)) %>% relocate(gene)
FAPs_4 <- FAPs_4 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_4")
FAPs_4 <- FAPs_4 %>% mutate(gene = rownames(FAPs_4)) %>% relocate(gene)
FAPs_5 <- FAPs_5 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_5")
FAPs_5 <- FAPs_5 %>% mutate(gene = rownames(FAPs_5)) %>% relocate(gene)

FAPs_sub <- rbind(FAPs_1, FAPs_2, FAPs_3, FAPs_4, FAPs_5)
write.csv(FAPs_sub, row.names = F, "FAPs_subcluster_WT.csv")

#### Linking peaks to genes ####
DefaultAssay(WT_proc_pks) <- "peaks"

# first compute the GC content for each peak
WT <- RegionStats(
  WT, 
  genome = BSgenome.Mmusculus.UCSC.mm10, 
  assay = 'peaks'
  )

# link peaks to genes
WT <- LinkPeaks(
  object = WT_proc_pks,
  peak.assay = "peaks",
  expression.assay = "SCT",
  genes.use = c("Ifi204", "Ifi207")
)


#### RNA expression only here ####
DefaultAssay(WT) <- 'SCT'
FeaturePlot(
  object = WT,
  features = c('Sgca','Sgcb','Sgcd','Sgce','Sgcz','Sgcg','Sspn')
)

VlnPlot(
  object = WT,
  assay = 'SCT',
  features = c('Cdkn1a'),
  idents = c('SCs','Active/Differentiating SCs'), ncol = 1
)

#### Coverage plots ####
Fragments(WT@assays$peaks) <- NULL # remove current fragments
fragpath_WT <- CreateFragmentObject(path = "C:/Users/dphel/Desktop/Thesis Work/ATAC data analysis/Old/WT/atac_fragments.tsv.gz", cells = colnames(WT), validate.fragments = T) # generate new fragpath
Fragments(WT@assays$peaks) <- fragpath_WT
DefaultAssay(WT) <- 'peaks'
CoveragePlot(WT,
             region = 'Itgbl1',
             features = 'Itgbl1',
             expression.assay = 'SCT',
             idents = c('Col15a1+ FAPs'),
             extend.upstream = 0,
             extend.downstream = 0
             )

# saved at 900 x 600 jpeg

### Sgcg-WT data ####
# load in RNA and ATAC data feature by cell matrix
counts <- Read10X_h5('SgcgWT/filtered_feature_bc_matrix.h5')
counts

# load fragment data
# do not unzip the tsv.gz file, the downstream analyses will fail
# the Seurat software is enabled to read the compressed files
# make sure the .tsv.gz  and the .tsv.gz.tbi file are in the same directory
fragpath <- 'SgcgWT/atac_fragments.tsv.gz'

file.exists(fragpath) # checking to ensure the file actually exists

# obtain gene annotations for mus musculus 
# only do this once per session
annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79) # input the correct reference database for mouse or human
# apparently, warning messages here can be ignored
annotation

seqlevels(annotation) <- paste0('chr', seqlevels(annotation))
seqlevelsStyle(annotation) <- 'UCSC'
genome(annotation) <- 'mm10'

#### data processing and organization ####
# create a Seurat object containing the RNA data
Sgcg_WT <- CreateSeuratObject(
  counts = counts$`Gene Expression`,
  assay = "RNA")
head(Sgcg_WT@meta.data,3)

# create ATAC assay and add it to the object
# this will take some time and will indicate "computing hash"
# wait for analysis to be complete
Sgcg_WT[['ATAC']] <- CreateChromatinAssay(counts = counts$Peaks,
                                    sep = c(':','-'),
                                    fragments = fragpath,
                                    annotation = annotation)

# check the new object to make sure the ATAC was added
Sgcg_WT
head(Sgcg_WT@meta.data,3)

#### Quality control ####
# make the default assay ATAC seq data
DefaultAssay(Sgcg_WT) <- "ATAC"

# calculate fragment ratio of those 147-294 bp (mononucleosome) to those <147 bp (nucleosome-free)
# this will take some time
Sgcg_WT <- NucleosomeSignal(Sgcg_WT)

# Compute the transcription start site (TSS) enrichment score for each cell, as defined by ENCODE
# may get a warning saying "The index file is older than the data file"
# this is ok to ignore, it just checks the timestamps of the .tsv.gz versus the .tsv.gz.tbi files
# as long as the files are correct, there is nothing to worry about
Sgcg_WT <- TSSEnrichment(Sgcg_WT)

head(Sgcg_WT@meta.data,3)

# generate violin plot for visual QC
VlnPlot(object = Sgcg_WT,
        features = c("nCount_RNA", 
                     "nCount_ATAC", 
                     "TSS.enrichment", 
                     "nucleosome_signal"),
        ncol = 4,
        pt.size = 1e-8
)

# goal is filter outliers
# look at plots and keep the majority of the data
# this filters out "low quality" cells
# can look visually and set thresholds, or can do manual calculations using the quantile function 
# may need to specify na.rm = T if function does not work
# this function produces sample quantiles corresponding to the given probabilities
?quantile
low_RNAcount <- quantile(Sgcg_WT[['nCount_RNA']]$nCount_RNA, probs = 0.02)
high_RNAcount <- quantile(Sgcg_WT[['nCount_RNA']]$nCount_RNA, probs = 0.98)
low_ATACcount <- quantile(Sgcg_WT[['nCount_ATAC']]$nCount_ATAC, probs = 0.02)
high_ATACcount <- quantile(Sgcg_WT[['nCount_ATAC']]$nCount_ATAC, probs = 0.98)
high_nucsig <- quantile(Sgcg_WT[['nucleosome_signal']]$nucleosome_signal, probs = 0.98, na.rm = T)
low_tss <- quantile(Sgcg_WT[['TSS.enrichment']]$TSS.enrichment, probs = 0.02)

thresholds <- data.frame(Variable = c('Low RNA',
                                     'High RNA',
                                     'Low ATAC',
                                     'High ATAC',
                                     'High NS',
                                     'Low TSS'),
                        Value = c(low_RNAcount,
                                  high_RNAcount,
                                  low_ATACcount,
                                  high_ATACcount,
                                  high_nucsig,
                                  low_tss))
View(thresholds)

# manually input threshold values to filter data
Sgcg_WT <- subset(x = Sgcg_WT,
            subset = nCount_ATAC < high_ATACcount &
              nCount_RNA < high_RNAcount &
              nCount_ATAC > low_ATACcount &
              nCount_RNA > low_RNAcount &
              nucleosome_signal < high_nucsig &
              TSS.enrichment > low_tss)
Sgcg_WT # check the number of cells/nuclei filtered out

# look at the plot again to see changes after filtering
# can go back to adjust if needed
VlnPlot(object = Sgcg_WT,
        features = c("nCount_RNA", 
                     "nCount_ATAC", 
                     "TSS.enrichment", 
                     "nucleosome_signal"),
        ncol = 4,
        pt.size = 1e-8)

#### Peak Calling ####
# CellRanger often merges distinct peaks together if they are too close
# more accurately identify peaks now
# call peaks using MACS2
# install python and macs2 in the subsystem
# save the seurat object and load in R from ubuntu terminal
# macs2 package can only be used from python on mac or linux
# save the file again in ubuntu then load in back to windows after peak calling is done
# save the object as h5
SaveH5Seurat(Sgcg_WT, overwrite = T, filename = 'processed_Sgcg_WT.h5Seurat') # this will output the file as a h5.Seurat file in the same directory as where teh input files are stored

# copy this file to ubuntu under home/username to allow ubuntu to access it
# check the file here to make sure everything loaded in
##### connect and investigate the h5 file ####
# connect the file to read off the disk
# can set to read only to prevent file corruption
Sgcg_WT_hfile <- Connect('processed_WT.h5Seurat', mode = 'r')

# h5Seurat index shows the data grouped by assay
Sgcg_WT_hfile$index()

# remember to CLOSE THE CONNECTION
# forgetting to close it can result in file corruption
# setting to read only to help prevent corruption
Sgcg_WT_hfile$close_all()

##### perform this in ubuntu ####
# load datasets form Seurat.h5 file
Sgcg_WT <- LoadH5Seurat('processed_Sgcg_WT.h5Seurat')
head(Sgcg_WT@meta.data,3)

###### change the fragment path ####
# the fragment path needs to first be updated or else macs2 won't know where to find the files
# this path has to be in the ubuntu directory, so copy paste the fragment files into ubuntu
# replace "new_path" with the location of the fragment file in the new ubuntu terminal
# change fragment path with below script
Fragments(Sgcg_WT@assays$ATAC) = NULL # remove current fragments
fragpath <- CreateFragmentObject(
  path = "new_path", 
  cells = colnames(Sgcg_WT), 
  validate.fragments = T
) # generate new fragpath
Fragments(Sgcg_WT@assays$ATAC) <- fragpath

###### call peaks ####
peaks <- CallPeaks(Sgcg_WT)
summary(peaks) # check to see peaks

# remove peaks on nonstandard chromosomes and in genomic blacklist regions
# a blacklist region is regions where genome assembly results in erroneous signal, to remove signal-artifact regions
peaks <- keepStandardChromosomes(peaks, pruning.mode = "coarse")
peaks <- subsetByOverlaps(x = peaks, ranges = blacklist_mm10, invert = TRUE)

# quantify counts in each peak
# this will give the same warning about the index file being older than the data file
# it is ok to ignore this
macs2_counts <- FeatureMatrix(
  fragments = Fragments(Sgcg_WT),
  features = peaks,
  cells = colnames(Sgcg_WT)
)

# create a new assay using the MACS2 peak set and add it to the Seurat object
Sgcg_WT[["peaks"]] <- CreateChromatinAssay(
  counts = macs2_counts,
  fragments = fragpath,
  annotation = annotation
)

head(Sgcg_WT@meta.data,3) # check that peak data was added

# save the new object where CallPeaks() performed
SaveH5Seurat(Sgcg_WT, overwrite = T, filename = 'processed_WT_pks.h5Seurat')
# move this file to the windows directory to load it back into R in windows

##### Perform the rest in windows ####
Sgcg_WT <- LoadH5Seurat('young_processed_Sgcg_WT_pks.h5Seurat')
head(Sgcg_WT@meta.data,3)
Sgcg_WT

#### Gene Expression Processing ####
##### change fragpath again ####
Fragments(Sgcg_WT@assays$peaks) <- NULL # remove current fragments
fragpath <- CreateFragmentObject(
  path = "SgcgWT/atac_fragments.tsv.gz", 
  cells = colnames(Sgcg_WT), 
  validate.fragments = T
  )
Fragments(Sgcg_WT@assays$peaks) <- fragpath
head(Fragments(Sgcg_WT@assays$peaks)[[1]])

DefaultAssay(Sgcg_WT) <- "RNA" # set default assay
Sgcg_WT <- SCTransform(Sgcg_WT) # normalize
Sgcg_WT[['SCT']] # check the matrix
Sgcg_WT
head(Sgcg_WT@meta.data,3) # check the first three rows of data and see all columns

# run PCA
Sgcg_WT <- RunPCA(Sgcg_WT)
Sgcg_WT
VizDimLoadings(Sgcg_WT, dims = 1:2, reduction = "pca")
DimPlot(Sgcg_WT, reduction = "pca")
ElbowPlot(Sgcg_WT)
DimHeatmap(Sgcg_WT, dims = 1:15, cells = 500, balanced = T, assays = "SCT")

#### DNA accessibility data processing ####
# process DNA accessibility assay by performing latent sematic indexing (LSI)
DefaultAssay(Sgcg_WT) <- 'peaks'
Sgcg_WT <- FindTopFeatures(Sgcg_WT, min.cufoff = 5)
Sgcg_WT <- RunTFIDF(Sgcg_WT)
Sgcg_WT <- RunSVD(Sgcg_WT)
Sgcg_WT # see that LSI and PCA were complete
DepthCor(Sgcg_WT) # just to show that first component should not be used

#### Joint UMAP Visualization ####
# build a joint neighbor graph using both assays
Sgcg_WT <- FindMultiModalNeighbors(
  object = Sgcg_WT,
  reduction.list = list("pca", "lsi"), 
  dims.list = list(1:50, 2:40),
  modality.weight.name = "RNA.weight",
  snn.graph.name = 'Sgcg_WT', # name the output to cluster data
  verbose = T
  )

#### cluster the data and annotate ####
Sgcg_WT <- FindClusters(
  Sgcg_WT, 
  algorithm = 4, 
  verbose = T,
  graph.name = 'Sgcg_WT', # call the graph data
  resolution = 0.5
)

# build a joint UMAP visualization
Sgcg_WT <- RunUMAP(
  object = Sgcg_WT,
  nn.name = "weighted.nn",
  assay = "RNA",
  verbose = T
)

DimPlot(
  Sgcg_WT, 
  label = T, 
  repel = T, 
  reduction = "umap", 
  pt.size = 1.5, 
  label.box = T
)+
  NoLegend()

# saved as 800x800 jpeg

# save new object
SaveH5Seurat(
  Sgcg_WT, 
  overwrite = T, 
  filename = 'Sgcg_WT_final.h5Seurat'
)

# determine clusters and save the file
DefaultAssay(Sgcg_WT) <- "SCT"
all.markers_Sgcg_WT <- FindAllMarkers(object = Sgcg_WT)
all.markers_Sgcg_WT <- all.markers_Sgcg_WT %>% 
  filter(p_val_adj < 0.05) %>% 
  relocate(gene, p_val_adj)

write.csv(all.markers_Sgcg_WT, "Sgcg_WT_clusters.csv", row.names=F)

# load back in the data 
Sgcg_WT <- LoadH5Seurat("Sgcg_WT_final.h5Seurat")

# rename clusters and combine if needed
cluster_ID_Sgcg_WT <- c(
  "Type IIb",
  "Type IIb",
  "Type IIb",
  "Type IIx/IIb",
  "Type IIb",
  "Col15a1+ FAPs",
  "Type IIa/IIx",
  "Type IIb",
  "SCs",
  "Type IIb",
  "MTJ",
  "Pi16+ FAPs",
  "Smooth Muscle",
  "Tenocytes",
  "Leukocytes",
  "ECs",
  "Adipocytes",
  "NMJ",
  "Type I",
  "Unknown",
  "Smooth Muscle",
  "Type IIb",
  "Unknown_2"
)

names(cluster_ID_Sgcg_WT) <- levels(Sgcg_WT)
Sgcg_WT <- RenameIdents(Sgcg_WT, cluster_ID_Sgcg_WT)

SaveH5Seurat(
  Sgcg_WT,
  "Sgcg_WT_final_annotated.h5Seurat"
)

### Sgcg data ####
# load in RNA and ATAC data feature by cell matrix
counts <- Read10X_h5('Sgcg/filtered_feature_bc_matrix.h5')
counts

# load fragment data
# do not unzip the tsv.gz file, the downstream analyses will fail
# the Seurat software is enabled to read the compressed files
# make sure the .tsv.gz  and the .tsv.gz.tbi file are in the same directory
fragpath <- 'Sgcg/atac_fragments.tsv.gz'

file.exists(fragpath) # checking to ensure the file actually exists

# obtain gene annotations for mus musculus 
# only do this once per session
annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79) # input the correct reference database for mouse or human
# apparently, warning messages here can be ignored
annotation

# seqlevels(annotation) = paste0('chr', seqlevels(annotation))
seqlevelsStyle(annotation) <- 'UCSC'
genome(annotation) <- 'mm10'
annotation

#### data processing and organization ####
# create a Seurat object containing the RNA data
Sgcg <- CreateSeuratObject(
  counts = counts$`Gene Expression`,
  assay = "RNA")
head(Sgcg@meta.data,3)

# create ATAC assay and add it to the object
# this will take some time and will indicate "computing hash"
# wait for analysis to be complete
Sgcg[['ATAC']] <- CreateChromatinAssay(counts = counts$Peaks,
                                         sep = c(':','-'),
                                         fragments = fragpath,
                                         annotation = annotation)

# check the new object to make sure the ATAC was added
Sgcg
head(Sgcg@meta.data,3)

#### Quality control ####
# make the default assay ATAC seq data
DefaultAssay(Sgcg) <- "ATAC"

# calculate fragment ratio of those 147-294 bp (mononucleosome) to those <147 bp (nucleosome-free)
# this will take some time
Sgcg <- NucleosomeSignal(Sgcg)

# Compute the transcription start site (TSS) enrichment score for each cell, as defined by ENCODE
# may get a warning saying "The index file is older than the data file"
# this is ok to ignore, it just checks the timestamps of the .tsv.gz versus the .tsv.gz.tbi files
# as long as the files are correct, there is nothing to worry about
Sgcg <- TSSEnrichment(Sgcg)

head(Sgcg@meta.data,3)

# generate violin plot for visual QC
VlnPlot(object = Sgcg,
        features = c("nCount_RNA", 
                     "nCount_ATAC", 
                     "TSS.enrichment", 
                     "nucleosome_signal"),
        ncol = 4,
        pt.size = 1e-8
)

# goal is filter outliers
# look at plots and keep the majority of the data
# this filters out "low quality" cells
# can look visually and set thresholds, or can do manual calculations using the quantile function 
# may need to specify na.rm = T if function does not work
# this function produces sample quantiles corresponding to the given probabilities
?quantile
low_RNAcount <- quantile(Sgcg[['nCount_RNA']]$nCount_RNA, probs = 0.02)
high_RNAcount <- quantile(Sgcg[['nCount_RNA']]$nCount_RNA, probs = 0.98)
low_ATACcount <- quantile(Sgcg[['nCount_ATAC']]$nCount_ATAC, probs = 0.02)
high_ATACcount <- quantile(Sgcg[['nCount_ATAC']]$nCount_ATAC, probs = 0.98)
high_nucsig <- quantile(Sgcg[['nucleosome_signal']]$nucleosome_signal, probs = 0.98, na.rm = T)
low_tss <- quantile(Sgcg[['TSS.enrichment']]$TSS.enrichment, probs = 0.02)

thresholds <- data.frame(Variable = c('Low RNA',
                                     'High RNA',
                                     'Low ATAC',
                                     'High ATAC',
                                     'High NS',
                                     'Low TSS'),
                        Value = c(low_RNAcount,
                                  high_RNAcount,
                                  low_ATACcount,
                                  high_ATACcount,
                                  high_nucsig,
                                  low_tss))
View(thresholds)

# manually input threshold values to filter data
Sgcg <- subset(x = Sgcg,
                 subset = nCount_ATAC < high_ATACcount &
                   nCount_RNA < high_RNAcount &
                   nCount_ATAC > low_ATACcount &
                   nCount_RNA > low_RNAcount &
                   nucleosome_signal < high_nucsig &
                   TSS.enrichment > low_tss)
Sgcg # check the number of cells/nuclei filtered out

# look at the plot again to see changes after filtering
# can go back to adjust if needed
VlnPlot(object = Sgcg,
        features = c("nCount_RNA", 
                     "nCount_ATAC", 
                     "TSS.enrichment", 
                     "nucleosome_signal"),
        ncol = 4,
        pt.size = 1e-8)

#### Peak Calling ####
# CellRanger often merges distinct peaks together if they are too close
# more accurately identify peaks now
# call peaks using MACS2
# install python and macs2 in the subsystem
# save the seurat object and load in R from ubuntu terminal
# macs2 package can only be used from python on mac or linux
# save the file again in ubuntu then load in back to windows after peak calling is done
# save the object as h5
SaveH5Seurat(Sgcg, overwrite = T, filename = 'processed_Sgcg.h5Seurat') # this will output the file as a h5.Seurat file in the same directory as where teh input files are stored

# copy this file to ubuntu under home/username to allow ubuntu to access it
# check the file here to make sure everything loaded in

##### connect and investigate the h5 file ####
# connect the file to read off the disk
# can set to read only to prevent file corruption
Sgcg_hfile <- Connect('processed_Sgcg.h5Seurat', mode = 'r')

# h5Seurat index shows the data grouped by assay
Sgcg_hfile$index()

# remember to CLOSE THE CONNECTION
# forgetting to close it can result in file corruption
# setting to read only to help prevent corruption
Sgcg_hfile$close_all()

##### perform this in ubuntu ####
# load datasets form Seurat.h5 file
Sgcg <- LoadH5Seurat('young_processed_Sgcg.h5Seurat')
head(Sgcg@meta.data,3)

###### change the fragment path ####
# the fragment path needs to first be updated or else macs2 won't know where to find the files
# this path has to be in the ubuntu directory, so copy paste the fragment files into ubuntu
# replace "new_path" with the location of the fragment file in the new ubuntu terminal
# change fragment path with below script
Fragments(Sgcg@assays$ATAC) <- NULL # remove current fragments
fragpath <- CreateFragmentObject(
  path = "new_path", 
  cells = colnames(Sgcg), 
  validate.fragments = T
) # generate new fragpath
Fragments(Sgcg@assays$ATAC) <- fragpath

###### call peaks ####
peaks <- CallPeaks(Sgcg)
summary(peaks) # check to see peaks

# remove peaks on nonstandard chromosomes and in genomic blacklist regions
# a blacklist region is regions where genome assembly results in erroneous signal, to remove signal-artifact regions
peaks <- keepStandardChromosomes(peaks, pruning.mode = "coarse")
peaks <- subsetByOverlaps(x = peaks, ranges = blacklist_mm10, invert = TRUE)

# quantify counts in each peak
# this will give the same warning about the index file being older than the data file
# it is ok to ignore this
macs2_counts <- FeatureMatrix(
  fragments = Fragments(Sgcg),
  features = peaks,
  cells = colnames(Sgcg)
)

# create a new assay using the MACS2 peak set and add it to the Seurat object
Sgcg[["peaks"]] <- CreateChromatinAssay(
  counts = macs2_counts,
  fragments = fragpath,
  annotation = annotation
)

head(Sgcg@meta.data,3) # check that peak data was added

# save the new object where CallPeaks() performed
SaveH5Seurat(Sgcg, overwrite = T, filename = 'young_processed_Sgcg_pks.h5Seurat')
# move this file to the windows directory to load it back into R in windows

##### Perform the rest in windows ####
Sgcg <- LoadH5Seurat('young_processed_Sgcg_pks.h5Seurat')
head(Sgcg@meta.data,3)
Sgcg

#### Gene Expression Processing ####
##### change fragpath again ####
Fragments(Sgcg@assays$peaks) <- NULL # remove current fragments
fragpath <- CreateFragmentObject(
  path = "Sgcg/atac_fragments.tsv.gz", 
  cells = colnames(Sgcg), 
  validate.fragments = T
  ) # generate new fragpath
Fragments(Sgcg@assays$peaks) <- fragpath
head(Fragments(Sgcg@assays$peaks)[[1]])

DefaultAssay(Sgcg) <- "RNA" # set default assay
Sgcg <- SCTransform(Sgcg) # normalize
Sgcg[['SCT']] # check the matrix
Sgcg
head(Sgcg@meta.data,3) # check the first three rows of data and see all columns

# run PCA
Sgcg <- RunPCA(Sgcg)
Sgcg
VizDimLoadings(Sgcg, dims = 1:2, reduction = "pca")
DimPlot(Sgcg, reduction = "pca")
ElbowPlot(Sgcg)
DimHeatmap(Sgcg, dims = 1:15, cells = 500, balanced = T, assays = "SCT")

#### DNA accessibility data processing ####
# process DNA accessibility assay by performing latent sematic indexing (LSI)
DefaultAssay(Sgcg) <- 'peaks'
Sgcg <- FindTopFeatures(Sgcg, min.cufoff = 5)
Sgcg <- RunTFIDF(Sgcg)
Sgcg <- RunSVD(Sgcg)
Sgcg # see that LSI and PCA were complete
DepthCor(Sgcg) # just to show that first component should not be used

#### Joint UMAP Visualization ####
# build a joint neighbor graph using both assays
Sgcg <- FindMultiModalNeighbors(
  object = Sgcg,
  reduction.list = list("pca", "lsi"), 
  dims.list = list(1:50, 2:40),
  modality.weight.name = "RNA.weight",
  snn.graph.name = 'Sgcg', # name the output to cluster data
  verbose = T)

#### cluster the data and annotate ####
Sgcg <- FindClusters(
  Sgcg, 
  algorithm = 4, 
  verbose = T,
  graph.name = 'Sgcg', # call the graph data
  resolution = 0.5
  )

# build a joint UMAP visualization
Sgcg <- RunUMAP(
  object = Sgcg,
  nn.name = "weighted.nn",
  assay = "RNA",
  verbose = T
)

DimPlot(
  Sgcg, 
  label = T, 
  repel = T, 
  reduction = "umap", 
  pt.size = 1.5, 
  label.box = T
)+
  NoLegend()

# saved as 800x800 jpeg

# save new object
SaveH5Seurat(
  Sgcg, 
  overwrite = T, 
  filename = 'Sgcg_final.h5Seurat'
  )

# determine clusters and save the file
DefaultAssay(Sgcg) <- "SCT"
all.markers_Sgcg <- FindAllMarkers(object = Sgcg)
all.markers_Sgcg <- all.markers_Sgcg %>% 
  dplyr::filter(p_val_adj < 0.05) %>% 
  relocate(gene, p_val_adj)

write.csv(all.markers_Sgcg, "Sgcg_clusters.csv", row.names=F)

# load back in the data 
Sgcg <- LoadH5Seurat("Sgcg_final.h5Seurat")

# rename clusters and combine if needed
cluster_ID_Sgcg <- c(
  "Type IIb",
  "Mt1/Mt2-high Type IIb",
  "Col15a1+ FAPs",
  "Type IIb",
  "Leukocytes",
  "Type IIx/IIb",
  "Active FAPs",
  "Lgals3+Spp1+ Leukocytes",
  "Differentiating Myoblasts",
  "Atrophy-Related Myonuclei",
  "SCs",
  "Undefined Type IIb",
  "Active SCs",
  "Pi16+ FAPs",
  "Type IIa/IIx",
  "Tenocytes",
  "Regenerating Myonuclei",
  "ECs",
  "MTJ",
  "Smooth Muscle",
  "NMJ",
  "Type IIb",
  "Adipocytes",
  "Type IIb"
)
names(cluster_ID_Sgcg) <- levels(Sgcg)
Sgcg <- RenameIdents(Sgcg, cluster_ID_Sgcg)

SeuratDisk::SaveH5Seurat(
  Sgcg,
  "Sgcg_final_annotated.h5Seurat",
  overwrite = T
)

#### Trajectory analysis with monocle3 ####
Sgcg <- SeuratDisk::LoadH5Seurat("Sgcg_final_annotated.h5Seurat")

DefaultAssay(Sgcg) <- "peaks"

# select only SCs
Sgcg_cds <- Sgcg[,
                 Sgcg@active.ident %in% c(
                   "Differentiating Myoblasts",
                   "Active SCs",
                   "Regenerating Myonuclei")
                 ]
Sgcg_cds <- as.cell_data_set(Sgcg_cds)
Sgcg_cds <- cluster_cells(cds = Sgcg_cds, reduction_method = "UMAP")
Sgcg_cds <- learn_graph(Sgcg_cds, use_partition = FALSE)

Sgcg_cds <- order_cells(Sgcg_cds, reduction_method = "UMAP")

# plot trajectories colored by pseudotime
# check clusters
plot_cells(
  cds = Sgcg_cds,
  show_trajectory_graph = F
)

# check partitions
# this shows what monocle3 will draw a trajectory through
plot_cells(
  cds = Sgcg_cds,
  color_cells_by = "partition",
  show_trajectory_graph = F
)

# show trajectory after running order_cells
plot_cells(
  cds = Sgcg_FAPs_cds,
  color_cells_by = "pseudotime",
  show_trajectory_graph = T,
  label_branch_points = F,
  label_leaves = F
)

# specify gene names 
# may get error in the next plot
rowData(Sgcg_cds)$gene_name <- rownames(Sgcg_cds)
rowData(Sgcg_cds)$gene_short_name <- rowData(Sgcg_cds)$gene_name

# show specific genes
plot_cells(
  cds = Sgcg_cds,
  genes = c("Myh4"),
  label_cell_groups = F,
  show_trajectory_graph = F,
  min_expr = 3,
  reduction_method = "UMAP"
)

# changes in gene expression over time
##  run the differential test
Sgcg_cds_test <- graph_test(Sgcg_cds, neighbor_graph = "principal_graph")

## omit na values
Sgcg_cds_test <- na.omit(Sgcg_cds_test)
head(Sgcg_cds_test)

## filter for significant pvals 
Sgcg_cds_test <- Sgcg_cds_test[Sgcg_cds_test$p_value < 0.05 & Sgcg_cds_test$status == "OK", ]
head(Sgcg_cds_test)

## order based on test statistic
Sgcg_cds_test <- Sgcg_cds_test[order(-Sgcg_cds_test$morans_test_statistic), ]
head(Sgcg_cds_test)

# save the test
Sgcg_cds_test <- Sgcg_cds_test %>% 
  select(-gene_short_name) %>% 
  relocate(gene_name, morans_test_statistic, p_value, q_value)

write.csv(Sgcg_cds_test, file = "regeneration pseudotime.csv", row.names = F)

# extract from monocle3 into seurat
Sgcg <- AddMetaData(
  object = Sgcg,
  metadata = Sgcg_cds@principal_graph_aux@listData$UMAP$pseudotime,
  col.name = "Sgcg_psuedo"
)

regenerating <- WhichCells(Sgcg, idents = c("Active SCs", "Regenerating Myonuclei", "Differentiating Myoblasts"))

FeaturePlot(
  Sgcg, 
  "Sgcg_psuedo", 
  pt.size = 1,
  cells = regenerating
  ) & 
  viridis::scale_color_viridis()

#### Subclustering FAPs ####
Sgcg <- SeuratDisk::LoadH5Seurat("Sgcg_final_annotated.h5Seurat")

# renamed all FAPs to just FAPs
Sgcg_ID <- levels(Sgcg)
Sgcg_ID
Sgcg_ID[13] <- "FAPs"
names(Sgcg_ID) <- levels(Sgcg)
Sgcg <- RenameIdents(Sgcg, Sgcg_ID)

# isolate FAPs
Sgcg_FAPs_only <- subset(
  Sgcg,
  idents = "FAPs"
)

DimPlot(
  Sgcg_FAPs_only,
  label = T,
  repel = T,
  reduction = "umap",
  pt.size = 1.5,
  label.box = T,
  label.size = 6
)

# subcluster FAPs with default resolution
Sgcg_FAPs_only <- FindSubCluster(
  Sgcg_FAPs_only,
  cluster = "FAPs",
  graph.name = "Sgcg",
  subcluster.name = "FAPs",
  algorithm = 4,
  resolution = 0.2
)

# change active idents to new fap clusters
Sgcg_FAPs_only$FAPs <- as.factor(Sgcg_FAPs_only$FAPs)
Sgcg_FAPs_only@active.ident <- Sgcg_FAPs_only$FAPs

DefaultAssay(Sgcg_FAPs_only) <- "RNA"
Sgcg_FAPs_only <- normalizeData(Sgcg_FAPs_only)

saveRDS(Sgcg_FAPs_only, "Sgcg_subclustered_FAPs_object.rds")

# check that it worked
DimPlot(
  Sgcg_FAPs_only, 
  label = T, 
  repel = T, 
  reduction = "umap", 
  pt.size = 3, 
  label.box = T,
  label.size = 6
)+
  NoLegend()

# find FAP markers
# do this for each subcluster
# filter out non-sig p vals
# add a column to identify the cluster using mutate()
FAPs_1 <- FindMarkers(
  Sgcg_FAPs_only,
  ident.1 = "FAPs_1"
)

FAPs_2 <- FindMarkers(
  Sgcg_FAPs_only,
  ident.1 = "FAPs_2"
)

FAPs_3 <- FindMarkers(
  Sgcg_FAPs_only,
  ident.1 = "FAPs_3"
)

FAPs_4 <- FindMarkers(
  Sgcg_FAPs_only,
  ident.1 = "FAPs_4"
)

FAPs_5 <- FindMarkers(
  Sgcg_FAPs_only,
  ident.1 = "FAPs_5"
)

FAPs_1 <- FAPs_1 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_1")
FAPs_1 <- FAPs_1 %>% mutate(gene = rownames(FAPs_1)) %>% relocate(gene)
FAPs_2 <- FAPs_2 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_2")
FAPs_2 <- FAPs_2 %>% mutate(gene = rownames(FAPs_2)) %>% relocate(gene)
FAPs_3 <- FAPs_3 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_3")
FAPs_3 <- FAPs_3 %>% mutate(gene = rownames(FAPs_3)) %>% relocate(gene)
FAPs_4 <- FAPs_4 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_4")
FAPs_4 <- FAPs_4 %>% mutate(gene = rownames(FAPs_4)) %>% relocate(gene)
FAPs_5 <- FAPs_5 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_5")
FAPs_5 <- FAPs_5 %>% mutate(gene = rownames(FAPs_5)) %>% relocate(gene)

FAPs_sub <- rbind(FAPs_1, FAPs_2, FAPs_3, FAPs_4, FAPs_5)
write.csv(FAPs_sub, row.names = F, "FAPs_subcluster_sgcg_corrected.csv")

DefaultAssay(Sgcg) <- "RNA"
Sgcg <- NormalizeData(Sgcg)

FeaturePlot(
  Sgcg,
  features = "Ccn2",
  pt.size = 1.5
) &
  scale_color_viridis()

FAPs <- WhichCells(Sgcg, idents = c("FAPs_1", "FAPs_2", "FAPs_3", "FAPs_4", "FAPs_5"))

DimPlot(
  Sgcg,
  label = T, 
  repel = T, 
  reduction = "umap", 
  pt.size = 1.5, 
  label.box = T,
  label.size = 6,
  cells = FAPs
)+
  NoLegend()

## pseudotime with faps
Sgcg_FAPs_only <- readRDS("E:/Young Sgcg multiome/Sgcg_subclustered_FAPs_object.rds")

#Sgcg_FAPs_cds <- Sgcg_FAPs_only[,
                  #    Sgcg_FAPs_only@active.ident %in% c(
                   #     "FAPs_1", "FAPs_2", "FAPs_3", "FAPs_4", "FAPs_5"
                    #  )]
Sgcg_FAPs_cds <- as.cell_data_set(Sgcg_FAPs_only)
Sgcg_FAPs_cds <- cluster_cells(cds = Sgcg_FAPs_cds, reduction_method = "UMAP")
plot_cells(
  Sgcg_FAPs_cds,
  cell_size = 2,
  color_cells_by = "seurat_clusters",
  label_cell_groups = F,
)

Sgcg_FAPs_cds <- learn_graph(Sgcg_FAPs_cds, use_partition = T)

Sgcg_FAPs_cds <- order_cells(Sgcg_FAPs_cds, reduction_method = "UMAP")

# check partitions
# this shows what monocle3 will draw a trajectory through
plot_cells(
  cds = Sgcg_FAPs_cds,
  color_cells_by = "partition",
  show_trajectory_graph = F
)

# show trajectory after running order_cells
plot_cells(
  cds = Sgcg_FAPs_cds,
  color_cells_by = "pseudotime",
  show_trajectory_graph = T,
  label_branch_points = F,
  label_leaves = F,
  cell_size = 2
)

# specify gene names 
# may get error in the next plot
rowData(Sgcg_FAPs_cds)$gene_name <- rownames(Sgcg_FAPs_cds)
rowData(Sgcg_FAPs_cds)$gene_short_name <- rowData(Sgcg_FAPs_cds)$gene_name

saveRDS(Sgcg_FAPs_cds, "Sgcg_FAPs_cds_pseudotime.rds") # save this object for later
Sgcg_FAPs_cds <- readRDS("Sgcg_FAPs_cds_pseudotime.rds")

# show specific genes
plot_cells(
  cds = Sgcg_FAPs_cds,
  genes = c("Pi16", "Col15a1", "Postn", "Adam12", "Nox4"),
  label_cell_groups = F,
  show_trajectory_graph = F,
  min_expr = 3,
  reduction_method = "UMAP",
  cell_size = 1.8
)

# plot the genes in pseudotime
## subset the object based on gene markers found from differential expression below
Sgcg_FAPs_cds_subset
# find gene locations
locations <- match(c("Pi16","Dpp4","Sema3c","Col15a1","Smoc2","Cxcl5","Ccl2","Postn","Cthrc1"), 
                   row.names(Sgcg_FAPs_cds))
# this stores the index of the genes from the rownames 

Sgcg_FAPs_cds <- estimate_size_factors(Sgcg_FAPs_cds) # need to run this or else the plot will not be correct (not sure why)

?plot_genes_in_pseudotime
p <- plot_genes_in_pseudotime(
  Sgcg_FAPs_cds[locations[9]],
  cell_size = 3,
  min_expr = NULL,
  color_cells_by = "ident"
)
p$theme$axis.line.x$linewidth <- 1
p$theme$axis.line.y$linewidth <- 1
p & theme(axis.text = element_text(size = 15, face = "bold", colour = "black"),
          axis.ticks = element_line(linewidth = 1),
          axis.title = element_text(size = 15, face = "bold"),
          legend.text = element_text(size = 15, face = "bold"))
#,
          #plot.title = element_text(size = 15, face = "bold.italic", hjust = 0.5)) &
  #ggtitle("Pi16")

## plot heatmap
# note the below code will only work for ~200 genes (tried with top 300 then 200)
# probably a memory issue with R
Sgcg_FAPs_cds <- readRDS("E:/Young Sgcg multiome/Sgcg_FAPs_cds_pseudotime.rds")

pseudotime_genes <- c("Postn","Adam12","Csgalnact1","Opcml","Creb5","Gm42418",
                      "Sema3c","Gm26917", "Sdk1","Nova1","Zbtb20","Cmah","Pi16",
                      "Anxa3","Hmcn2","Dpp4","Lsamp","Limch1", "Efna5","Lama2",
                      "Ebf2","Celf2","Nox4","Auts2","Runx1","Aspn","Rorb","Sned1",
                      "Serpine1","Il1r1","Tek","Slco3a1","Nfia","Meg3","Fndc1",
                      "Egfr","Airn","Ltbp2","Pdgfd","Fap","Gm47283","Sema5a",
                      "Pdzrn3","Ldb2","Col8a1","mt-Atp6","Hmga2", "Abca8a","Adgrd1",
                      "Cmss1","Cd55","Itga5","Csf1","Cd44","Taf1d","Kif26b","Bmpr1b",
                      "Fbn1","Scara5","Fn1","Pvt1","Col12a1","Rora","Grm8","Noct",
                      "Lhfpl2","Zbtb16", "Pcsk6","Mir99ahg","Ltbp1","Slc7a2","Nav3",
                      "Smoc2","Dlc1","Cald1","Ddah1","Itgbl1", "Tmeff2","Tcf4", 
                      "Klf12","Antxr2","Kcnma1","Galnt16","Malat1","C1qtnf3",
                      "Arhgap24", "Pamr1","Parp8","4833422C13Rik","Plce1","Slc4a4",
                      "Tln2","Cacna1c","Cthrc1", "Runx2","Rian","Mast4","Ptn",
                      "Plcl1","Ldlrad4") # paste genes from excel here

pt_matrix <- normalized_counts(Sgcg_FAPs_cds)[
  match(pseudotime_genes, rownames(rowData(Sgcg_FAPs_cds))), 
  order(pseudotime(Sgcg_FAPs_cds))
  ]

# creates a matrix (rows as genes, columns as cells)
pt_matrix <- t(apply(pt_matrix,1,function(x){smooth.spline(x,df=3)$y}))
pt_matrix <- t(apply(pt_matrix,1,function(x){(x-mean(x))/sd(x)}))

rownames(pt_matrix) <- pseudotime_genes

# hierarchical clustering
cols <- RColorBrewer::brewer.pal(n = 8, name = "RdBu")

hm_hc <- Heatmap(
  pt_matrix,
  name = "z-score",
  col = rev(cols),
  show_row_name = T,
  show_column_names = F,
  row_names_gp = gpar(fontsize = 15, fontface = "bold.italic"),
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",
  row_title_rot = 0,
  cluster_rows = T,
  cluster_row_slices = F,
  cluster_columns = F,
  heatmap_legend_param = list(title_gp = gpar(fontface = "bold", fontsize = 15),
                              labels_gp = gpar(fontsize = 15, fontface = "bold"))
  )

tiff("Pseudotime Figures/SgcgFAPs pseudotime heatmap.tiff", height = 5000, width = 3000, res = 300)
print(hm_hc)
dev.off()

ggsave("Pseudotime Figures/SgcgFAPs pseudotime heatmap.tiff", height = 10, width = 10, units = "cm")

# k means clustering
hm_km <- Heatmap(
  pt_matrix,
  name = "z-score",
  col = rev(cols),
  clustering_method_rows = "complete",
  show_row_names = T,
  show_column_names = F,
  row_names_gp = gpar(fontsize = 15, fontface = "bold.italic"),
  km = 4,
  row_title_rot = 0,
  cluster_rows = T,
  cluster_row_slices = F,
  cluster_columns = F,
  heatmap_legend_param = list(title_gp = gpar(fontface = "bold", fontsize = 15),
                              labels_gp = gpar(fontsize = 15, fontface = "bold"))
  )

tiff("Pseudotime Figures/SgcgFAPs pseudotime heatmap.tiff", height = 5000, width = 3000, res = 300)
print(hm_km)
dev.off()

# changes in gene expression over time
##  run the differential test
Sgcg_cds_test_FAPs <- graph_test(Sgcg_FAPs_cds, neighbor_graph = "principal_graph")

## omit na values
Sgcg_cds_test_FAPs <- na.omit(Sgcg_cds_test_FAPs)
head(Sgcg_cds_test_FAPs)

## filter for significant pvals 
Sgcg_cds_test_FAPs <- Sgcg_cds_test_FAPs[Sgcg_cds_test_FAPs$p_value < 0.05 & Sgcg_cds_test_FAPs$status == "OK", ]
head(Sgcg_cds_test_FAPs)

## order based on test statistic
Sgcg_cds_test_FAPs <- Sgcg_cds_test_FAPs[order(-Sgcg_cds_test_FAPs$morans_test_statistic), ]
head(Sgcg_cds_test_FAPs)

# save the test
Sgcg_cds_test_FAPs <- Sgcg_cds_test_FAPs %>% 
  select(-gene_short_name) %>% 
  relocate(gene_name, morans_test_statistic, p_value, q_value)

write.csv(Sgcg_cds_test_FAPs, file = "FAPs pseudotime.csv", row.names = F)

# plot genes that change with time
plot_cells(
  Sgcg_FAPs_cds,
  genes = head(Sgcg_cds_test_FAPs$gene_name, 9),
  show_trajectory_graph = FALSE,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  cell_size = 2
           )

# extract from monocle3 into seurat
Sgcg_FAPs_only <- AddMetaData(
  object = Sgcg_FAPs_only,
  metadata = Sgcg_FAPs_cds@principal_graph_aux@listData$UMAP$pseudotime,
  col.name = "Sgcg_psuedo_FAPs"
)

saveRDS(Sgcg_FAPs_only, "Sgcg_subclustered_FAPs_object.rds")
Sgcg_FAPs_only <- readRDS("Sgcg_subclustered_FAPs_object.rds")

## re-run DE with MAST
DE_mast_subclusters <- FindAllMarkers(Sgcg_FAPs_only, test.use = "MAST", only.pos = T)
DE_mast_subclusters <- DE_mast_subclusters %>% dplyr::filter(p_val_adj < 0.05)
DE_mast_subclusters <- DE_mast_subclusters %>% relocate(gene)
openxlsx::write.xlsx(DE_mast_subclusters, "DE Tables/MAST subcluster DE Sgcg FAPs.xlsx")

## plot subclusters
DimPlot(
  Sgcg_FAPs_only,
  pt.size = 0.5
) & 
  theme(axis.title = element_blank(),
        axis.line = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        legend.text = element_text(face = "bold", size = 15))
ggsave("Figures/Sgcg subcluster umap.tiff", height = 10, width = 10, units = "cm")

# can plot with seurat if desired
FeaturePlot(
  Sgcg_FAPs_only, 
 "Sgcg_psuedo_FAPs", # spelled pseudo wrong
  pt.size = 0.5
 ) &
  viridis::scale_color_viridis(option = "C") &
  theme(axis.title = element_blank(),
        axis.line = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(), 
        legend.text = element_text(face = "bold", size = 15))
ggsave("Pseudotime Figures/Sgcg FAPs umap.tiff", height = 10, width = 10, units = "cm")

FeaturePlot(
  Sgcg_FAPs_only, 
  features = c("Col15a1", "Adam12", "Nox4", "Postn", "Pi16", "Cd34"),
  pt.size = 3,
  ncol = 2
) & 
  scale_color_viridis() 

VlnPlot(
  Sgcg_FAPs_only,
  features = c("Pdgfra", "Col15a1", 
               "Adam12", "Serpine1", 
               "Postn", "Cthrc1", 
               "Pi16", "Cd34"),
  ncol = 2,
  pt.size = 0
) &
  #scale_fill_brewer(palette = "Dark2") &
  theme(axis.text.x = element_text(angle = 0, face = "bold", hjust = 0.5),
        axis.text.y = element_text(face = "bold"),
        axis.title = element_text(face = "bold"),
        axis.line = element_line(linewidth = 1),
        axis.ticks = element_line(linewidth = 1),
        legend.text = element_text(face = "bold"),
        axis.title.x = element_blank()) &
  geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white") &
  NoLegend() 

## FAPs subcluster dotplot
DE_subcluster <- readxl::read_excel("DE Tables/MAST subcluster DE Sgcg FAPs.xlsx", sheet = 1)
DE_subcluster_split <- split(DE_subcluster, f = DE_subcluster$cluster)
gene_list <- c(as.character(DE_subcluster_split[[4]]$gene[1:50]), 
               as.character(DE_subcluster_split[[1]]$gene[1:50]),
               as.character(DE_subcluster_split[[2]]$gene[1:50]), 
               as.character(DE_subcluster_split[[3]]$gene[1:50]))
Sgcg_FAPs_only <- ScaleData(Sgcg_FAPs_only)
Sgcg_FAPs_only@active.ident <- factor(Sgcg_FAPs_only@active.ident, levels = c("4","1","2","3"))

DoHeatmap(Sgcg_FAPs_only,
          features = gene_list,
          slot = "scale.data",
          label = F,
          raster = T) +
  #scale_fill_viridis() +
  theme(legend.text = element_text(face = "bold", size = 15),
        legend.title = element_text(face = "bold", size = 15),
        axis.text = element_text(face = "bold.italic", color = "black")) +
  scale_fill_gradientn(colors = rev(RColorBrewer::brewer.pal(n = 8, name = "RdBu")))
ggsave("Figures/Sgcg subcluster FAPs heatmap 50 genes.tiff", height = 50, width = 50, units = "cm")

#### Data visualization ####
DefaultAssay(Sgcg) <- "RNA"
VlnPlot(
  Sgcg,
  features = "Ccl2",
  idents = c("Col15a1+ FAPs",
             "Pi16+ FAPs",
             "Active FAPs")
) &
  scale_fill_brewer(palette = "Dark2")

### Sgcg TG data ####
# load in RNA and ATAC data feature by cell matrix
counts <- Read10X_h5('SgcgTG/filtered_feature_bc_matrix.h5')
counts

# load fragment data
# do not unzip the tsv.gz file, the downstream analyses will fail
# the Seurat software is enabled to read the compressed files
# make sure the .tsv.gz  and the .tsv.gz.tbi file are in the same directory
fragpath <- 'SgcgTG/atac_fragments.tsv.gz'

file.exists(fragpath) # checking to ensure the file actually exists

# obtain gene annotations for mus musculus 
# only do this once per session
annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79) # input the correct reference database for mouse or human
# apparently, warning messages here can be ignored
annotation

# seqlevels(annotation) = paste0('chr', seqlevels(annotation))
seqlevelsStyle(annotation) <- 'UCSC'
genome(annotation) <- 'mm10'
annotation

#### data processing and organization ####
# create a Seurat object containing the RNA data
Sgcg_TG <- CreateSeuratObject(
  counts = counts$`Gene Expression`,
  assay = "RNA")
head(Sgcg_TG@meta.data,3)

# create ATAC assay and add it to the object
# this will take some time and will indicate "computing hash"
# wait for analysis to be complete
Sgcg_TG[['ATAC']] <- CreateChromatinAssay(counts = counts$Peaks,
                                      sep = c(':','-'),
                                      fragments = fragpath,
                                      annotation = annotation)

# check the new object to make sure the ATAC was added
Sgcg_TG
head(Sgcg_TG@meta.data,3)

#### Quality control ####
# make the default assay ATAC seq data
DefaultAssay(Sgcg_TG) <- "ATAC"

# calculate fragment ratio of those 147-294 bp (mononucleosome) to those <147 bp (nucleosome-free)
# this will take some time
Sgcg_TG <- NucleosomeSignal(Sgcg_TG)

# Compute the transcription start site (TSS) enrichment score for each cell, as defined by ENCODE
# may get a warning saying "The index file is older than the data file"
# this is ok to ignore, it just checks the timestamps of the .tsv.gz versus the .tsv.gz.tbi files
# as long as the files are correct, there is nothing to worry about
Sgcg_TG <- TSSEnrichment(Sgcg_TG)
head(Sgcg_TG@meta.data,3)

# generate violin plot for visual QC
VlnPlot(object = Sgcg_TG,
        features = c("nCount_RNA", 
                     "nCount_ATAC", 
                     "TSS.enrichment", 
                     "nucleosome_signal"),
        ncol = 4,
        pt.size = 1e-8
)

# goal is filter outliers
# look at plots and keep the majority of the data
# this filters out "low quality" cells
# can look visually and set thresholds, or can do manual calculations using the quantile function 
# may need to specify na.rm = T if function does not work
# this function produces sample quantiles corresponding to the given probabilities
?quantile
low_RNAcount <- quantile(Sgcg_TG[['nCount_RNA']]$nCount_RNA, probs = 0.02)
high_RNAcount <- quantile(Sgcg_TG[['nCount_RNA']]$nCount_RNA, probs = 0.98)
low_ATACcount <- quantile(Sgcg_TG[['nCount_ATAC']]$nCount_ATAC, probs = 0.02)
high_ATACcount <- quantile(Sgcg_TG[['nCount_ATAC']]$nCount_ATAC, probs = 0.98)
high_nucsig <- quantile(Sgcg_TG[['nucleosome_signal']]$nucleosome_signal, probs = 0.98, na.rm = T)
low_tss <- quantile(Sgcg_TG[['TSS.enrichment']]$TSS.enrichment, probs = 0.02)

thresholds <- data.frame(Variable = c('Low RNA',
                                     'High RNA',
                                     'Low ATAC',
                                     'High ATAC',
                                     'High NS',
                                     'Low TSS'),
                        Value = c(low_RNAcount,
                                  high_RNAcount,
                                  low_ATACcount,
                                  high_ATACcount,
                                  high_nucsig,
                                  low_tss))
View(thresholds)

# manually input threshold values to filter data
Sgcg_TG <- subset(x = Sgcg_TG,
              subset = nCount_ATAC < high_ATACcount &
                nCount_RNA < high_RNAcount &
                nCount_ATAC > low_ATACcount &
                nCount_RNA > low_RNAcount &
                nucleosome_signal < high_nucsig &
                TSS.enrichment > low_tss)
Sgcg_TG # check the number of cells/nuclei filtered out

# look at the plot again to see changes after filtering
# can go back to adjust if needed
VlnPlot(object = Sgcg_TG,
        features = c("nCount_RNA", 
                     "nCount_ATAC", 
                     "TSS.enrichment", 
                     "nucleosome_signal"),
        ncol = 4,
        pt.size = 1e-8)

#### Peak Calling ####
# CellRanger often merges distinct peaks together if they are too close
# more accurately identify peaks now
# call peaks using MACS2
# install python and macs2 in the subsystem
# save the seurat object and load in R from ubuntu terminal
# macs2 package can only be used from python on mac or linux
# save the file again in ubuntu then load in back to windows after peak calling is done
# save the object as h5
SaveH5Seurat(Sgcg, overwrite = T, filename = 'processed_Sgcg.h5Seurat') # this will output the file as a h5.Seurat file in the same directory as where teh input files are stored

# copy this file to ubuntu under home/username to allow ubuntu to access it
# check the file here to make sure everything loaded in

##### connect and investigate the h5 file ####
# connect the file to read off the disk
# can set to read only to prevent file corruption
Sgcg_hfile <- Connect('processed_Sgcg.h5Seurat', mode = 'r')

# h5Seurat index shows the data grouped by assay
Sgcg_hfile$index()

# remember to CLOSE THE CONNECTION
# forgetting to close it can result in file corruption
# setting to read only to help prevent corruption
Sgcg_hfile$close_all()

##### perform this in ubuntu ####
# load datasets form Seurat.h5 file
Sgcg_TG <- LoadH5Seurat('young_processed_Sgcg_TG.h5Seurat')
head(Sgcg_TG@meta.data,3)

###### change the fragment path ####
# the fragment path needs to first be updated or else macs2 won't know where to find the files
# this path has to be in the ubuntu directory, so copy paste the fragment files into ubuntu
# replace "new_path" with the location of the fragment file in the new ubuntu terminal
# change fragment path with below script
Fragments(Sgcg_TG@assays$ATAC) <- NULL # remove current fragments
fragpath = CreateFragmentObject(
  path = "new_path", 
  cells = colnames(Sgcg), 
  validate.fragments = T
) # generate new fragpath
Fragments(Sgcg@assays$ATAC) = fragpath

###### call peaks ####
peaks <- CallPeaks(Sgcg)
summary(peaks) # check to see peaks

# remove peaks on nonstandard chromosomes and in genomic blacklist regions
# a blacklist region is regions where genome assembly results in erroneous signal, to remove signal-artifact regions
peaks <- keepStandardChromosomes(peaks, pruning.mode = "coarse")
peaks <- subsetByOverlaps(x = peaks, ranges = blacklist_mm10, invert = TRUE)

# quantify counts in each peak
# this will give the same warning about the index file being older than the data file
# it is ok to ignore this
macs2_counts <- FeatureMatrix(
  fragments = Fragments(Sgcg_TG),
  features = peaks,
  cells = colnames(Sgcg_TG)
)

# create a new assay using the MACS2 peak set and add it to the Seurat object
Sgcg_TG[["peaks"]] <- CreateChromatinAssay(
  counts = macs2_counts,
  fragments = fragpath,
  annotation = annotation
)

head(Sgcg_TG@meta.data,3) # check that peak data was added

# save the new object where CallPeaks() performed
SaveH5Seurat(Sgcg_TG, overwrite = T, filename = 'young_processed_Sgcg_TG_pks.h5Seurat')
# move this file to the windows directory to load it back into R in windows

##### Perform the rest in windows ####
Sgcg_TG <- LoadH5Seurat('young_processed_Sgcg_TG_pks.h5Seurat')
head(Sgcg_TG@meta.data,3)
Sgcg_TG

#### Gene Expression Processing ####
##### change fragpath again ####
Fragments(Sgcg_TG@assays$peaks) <- NULL # remove current fragments
fragpath = CreateFragmentObject(
  path = "SgcgTG/atac_fragments.tsv.gz", 
  cells = colnames(Sgcg_TG), 
  validate.fragments = T
) # generate new fragpath
Fragments(Sgcg_TG@assays$peaks) = fragpath
head(Fragments(Sgcg_TG@assays$peaks)[[1]])

DefaultAssay(Sgcg_TG) <- "RNA" # set default assay
Sgcg_TG <- SCTransform(Sgcg_TG) # normalize
Sgcg_TG[['SCT']] # check the matrix
Sgcg_TG
head(Sgcg_TG@meta.data,3) # check the first three rows of data and see all columns

# run PCA
Sgcg_TG <- RunPCA(Sgcg_TG)
Sgcg_TG
VizDimLoadings(Sgcg_TG, dims = 1:2, reduction = "pca")
DimPlot(Sgcg_TG, reduction = "pca")
ElbowPlot(Sgcg_TG)
DimHeatmap(Sgcg_TG, dims = 1:15, cells = 500, balanced = T, assays = "SCT")

#### DNA accessibility data processing ####
# process DNA accessibility assay by performing latent sematic indexing (LSI)
DefaultAssay(Sgcg_TG) <- 'peaks'
Sgcg_TG <- FindTopFeatures(Sgcg_TG, min.cufoff = 5)
Sgcg_TG <- RunTFIDF(Sgcg_TG)
Sgcg_TG <- RunSVD(Sgcg_TG)
Sgcg_TG # see that LSI and PCA were complete
DepthCor(Sgcg_TG) # just to show that first component should not be used

#### Joint UMAP Visualization ####
# build a joint neighbor graph using both assays
Sgcg_TG <- FindMultiModalNeighbors(
  object = Sgcg_TG,
  reduction.list = list("pca", "lsi"), 
  dims.list = list(1:50, 2:40),
  modality.weight.name = "RNA.weight",
  snn.graph.name = 'Sgcg', # name the output to cluster data
  verbose = T
  )

#### cluster the data and annotate ####
Sgcg_TG <- FindClusters(
  Sgcg_TG, 
  algorithm = 4, 
  verbose = T,
  graph.name = 'Sgcg', # call the graph data
  resolution = 0.5
)

# build a joint UMAP visualization
Sgcg_TG <- RunUMAP(
  object = Sgcg_TG,
  nn.name = "weighted.nn",
  assay = "RNA",
  verbose = T
)

DimPlot(
  Sgcg_TG, 
  label = T, 
  repel = T, 
  reduction = "umap", 
  pt.size = 1.5, 
  label.box = T
)+
  NoLegend()

# saved as 800x800 jpeg

# save new object
SaveH5Seurat(
  Sgcg_TG, 
  overwrite = T, 
  filename = 'Sgcg_TG_final.h5Seurat'
)

# determine clusters and save the file
DefaultAssay(Sgcg_TG) <- "SCT"
all.markers_Sgcg_TG <- FindAllMarkers(object = Sgcg_TG)
all.markers_Sgcg_TG <- all.markers_Sgcg_TG %>% 
  dplyr::filter(p_val_adj < 0.05) %>% 
  relocate(gene, p_val_adj)

write.csv(all.markers_Sgcg_TG, "Sgcg_TG_clusters.csv", row.names=F)

# load back in the data 
Sgcg_TG <- LoadH5Seurat("Sgcg_TG_final.h5Seurat")

# rename clusters and combine if needed
cluster_ID_Sgcg_TG <- c(
  "Type IIb",
  "Type IIb",
  "Type IIb",
  "Type IIx/IIb",
  "Col15a1+ FAPs",
  "Type IIa/IIx",
  "Pi16+ FAPs",
  "Leukocytes",
  "Atrophy-Related Myonuclei",
  "MTJ",
  "ECs",
  "Piezo2+ FAPs",
  "Smooth Muscle",
  "Tenocytes",
  "SCs",
  "NMJ",
  "Type IIb",
  "Adipocytes",
  "Type I",
  "Leukocytes",
  "ECs",
  "Smooth Muscle",
  "Unknown"
)
names(cluster_ID_Sgcg_TG) <- levels(Sgcg_TG)
Sgcg_TG <- RenameIdents(Sgcg_TG, cluster_ID_Sgcg_TG)

SaveH5Seurat(
  Sgcg_TG,
  "Sgcg_TG_final_annotated.h5Seurat"
)

#### subcluster Sgcg_TG FAPs ####
Sgcg_TG <- SeuratDisk::LoadH5Seurat("Sgcg_TG_final_annotated.h5Seurat")
DefaultAssay(Sgcg_TG) <- "RNA"
Sgcg_TG <- NormalizeData(Sgcg_TG)

# renamed all FAPs to just FAPs
Sgcg_TG_ID <- levels(Sgcg_TG)
Sgcg_TG_ID
Sgcg_TG_ID[10] <- "FAPs"
names(Sgcg_TG_ID) <- levels(Sgcg_TG)
Sgcg_TG <- RenameIdents(Sgcg_TG, Sgcg_TG_ID)
levels(Sgcg_TG)

# isolate FAPs
Sgcg_TG_FAPs_only <- subset(
  Sgcg_TG,
  idents = "FAPs"
)

DimPlot(
  Sgcg_TG_FAPs_only,
  label = T,
  repel = T,
  reduction = "umap",
  pt.size = 1.5,
  label.box = T,
  label.size = 6
)

# subcluster FAPs with default resolution
names(Sgcg_TG_FAPs_only@graphs) <- c("Sgcg_TG", "wknn") # the graph was named wrong before
Sgcg_TG_FAPs_only <- FindSubCluster(
  Sgcg_TG_FAPs_only,
  cluster = "FAPs",
  graph.name = "Sgcg_TG",
  subcluster.name = "FAPs",
  algorithm = 4,
  resolution = 0.2
)

# change active idents to new fap clusters
Sgcg_TG_FAPs_only$FAPs <- as.factor(Sgcg_TG_FAPs_only$FAPs)
Sgcg_TG_FAPs_only@active.ident <- Sgcg_TG_FAPs_only$FAPs

saveRDS(Sgcg_TG_FAPs_only, "Sgcg_TG_subclustered_FAPs_object.rds")

# check that it worked
DimPlot(
  Sgcg_TG_FAPs_only, 
  label = T, 
  repel = T, 
  reduction = "umap", 
  pt.size = 3, 
  label.box = T,
  label.size = 6
)+
  NoLegend()

# find FAP markers
# do this for each subcluster
# filter out non-sig p vals
# add a column to identify the cluster using mutate()
FAPs_1 <- FindMarkers(
  Sgcg_TG_FAPs_only,
  ident.1 = "FAPs_1"
)

FAPs_2 <- FindMarkers(
  Sgcg_TG_FAPs_only,
  ident.1 = "FAPs_2"
)

FAPs_3 <- FindMarkers(
  Sgcg_TG_FAPs_only,
  ident.1 = "FAPs_3"
)

FAPs_4 <- FindMarkers(
  Sgcg_TG_FAPs_only,
  ident.1 = "FAPs_4"
)

FAPs_5 <- FindMarkers(
  Sgcg_TG_FAPs_only,
  ident.1 = "FAPs_5"
)

FAPs_6 <- FindMarkers(
  Sgcg_TG_FAPs_only,
  ident.1 = "FAPs_6"
)

FAPs_1 <- FAPs_1 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_1")
FAPs_1 <- FAPs_1 %>% mutate(gene = rownames(FAPs_1)) %>% relocate(gene)
FAPs_2 <- FAPs_2 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_2")
FAPs_2 <- FAPs_2 %>% mutate(gene = rownames(FAPs_2)) %>% relocate(gene)
FAPs_3 <- FAPs_3 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_3")
FAPs_3 <- FAPs_3 %>% mutate(gene = rownames(FAPs_3)) %>% relocate(gene)
FAPs_4 <- FAPs_4 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_4")
FAPs_4 <- FAPs_4 %>% mutate(gene = rownames(FAPs_4)) %>% relocate(gene)
FAPs_5 <- FAPs_5 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_5")
FAPs_5 <- FAPs_5 %>% mutate(gene = rownames(FAPs_5)) %>% relocate(gene)
FAPs_6 <- FAPs_6 %>% filter(p_val_adj < 0.05) %>% mutate(Cluster = "FAPs_6")
FAPs_6 <- FAPs_6 %>% mutate(gene = rownames(FAPs_6)) %>% relocate(gene)

FAPs_sub <- rbind(FAPs_1, FAPs_2, FAPs_3, FAPs_4, FAPs_5, FAPs_6)
write.csv(FAPs_sub, row.names = F, "FAPs_subcluster_Sgcg_TG.csv")

# cluster 6 are actually Schwann cells
# remove these
Sgcg_TG_FAPs_only <- subset(
  Sgcg_TG_FAPs_only,
  FAPs != "FAPs_6"
)

saveRDS(Sgcg_TG_FAPs_only, "Sgcg_TG_subclustered_FAPs_object.rds")

## pseudotime with faps
Sgcg_TG_FAPs_only <-  readRDS("Sgcg_TG_subclustered_FAPs_annotated.rds") # annotated
clusters <- levels(Sgcg_TG_FAPs_only)
Sgcg_TG_FAPs_cds <- Sgcg_TG_FAPs_only[,
                      Sgcg_TG_FAPs_only@active.ident %in% clusters
                      ]
Sgcg_TG_FAPs_cds <- as.cell_data_set(Sgcg_TG_FAPs_cds)
Sgcg_TG_FAPs_cds <- cluster_cells(cds = Sgcg_TG_FAPs_cds, reduction_method = "UMAP")
Sgcg_TG_FAPs_cds <- learn_graph(Sgcg_TG_FAPs_cds, use_partition = T)

Sgcg_TG_FAPs_cds <- order_cells(Sgcg_TG_FAPs_cds, reduction_method = "UMAP")

# plot trajectories colored by pseudotime
# check clusters
plot_cells(
  cds = Sgcg_TG_FAPs_cds,
  show_trajectory_graph = F
)

# check partitions
# this shows what monocle3 will draw a trajectory through
plot_cells(
  cds = Sgcg_TG_FAPs_cds,
  color_cells_by = "partition",
  show_trajectory_graph = F
)

# show trajectory after running order_cells
plot_cells(
  cds = Sgcg_TG_FAPs_cds,
  color_cells_by = "pseudotime",
  show_trajectory_graph = T,
  label_branch_points = F,
  label_leaves = F,
  cell_size = 1.8
)

# specify gene names 
# may get error in the next plot
rowData(Sgcg_TG_FAPs_cds)$gene_name <- rownames(Sgcg_TG_FAPs_cds)
rowData(Sgcg_TG_FAPs_cds)$gene_short_name <- rowData(Sgcg_TG_FAPs_cds)$gene_name

saveRDS(Sgcg_TG_FAPs_cds, "SgcgTG_FAPs_cds_pseudotime.rds") # save this object for later
Sgcg_TG_FAPs_cds <- readRDS("SgcgTG_FAPs_cds_pseudotime.rds")

# show specific genes
plot_cells(
  cds = Sgcg_TG_FAPs_cds,
  genes = c("Pi16", "Col15a1", "Postn", "Adam12", "Nox4"),
  label_cell_groups = F,
  show_trajectory_graph = F,
  min_expr = 3,
  reduction_method = "UMAP",
  cell_size = 1.8
)

# plot the genes in pseudotime
## subset the object based on gene markers found from differential expression below
Sgcg_FAPs_cds_subset
# find gene locations
locations <- match("Postn", row.names(Sgcg_FAPs_cds))
# this stores the index of the genes from the rownames 

Sgcg_TG_FAPs_cds <- estimate_size_factors(Sgcg_TG_FAPs_cds) # need to run this or else the plot will not be correct (not sure why)

pdf("D:/Young Sgcg Multiome/Figures/Postn gene in pseudotime.pdf", height = 3, width = 4)
plot_genes_in_pseudotime(
  Sgcg_FAPs_cds[locations[1]],
  cell_size = 3,
  min_expr = NULL,
  color_cells_by = "ident"
)
dev.off()

## plot heatmap
# note the below code will only work for ~200 genes (tried with top 300 then 200)
# probably a memory issue with R
pseudotime_genes <- c() # paste genes from excel here

pt_matrix <- normalized_counts(Sgcg_TG_FAPs_cds)[
  match(pseudotime_genes, rownames(rowData(Sgcg_TG_FAPs_cds))), 
  order(pseudotime(Sgcg_TG_FAPs_cds))
  ]

# creates a matrix (rows as genes, columns as cells)
pt_matrix <- t(apply(pt_matrix,1,function(x){smooth.spline(x,df=3)$y}))
pt_matrix <- t(apply(pt_matrix,1,function(x){(x-mean(x))/sd(x)}))

rownames(pt_matrix) <- pseudotime_genes
max(pt_matrix)
min(pt_matrix)

# hierarchical clustering
hm_hc <- Heatmap(
  pt_matrix,
  name = "z-score",
  col = colorRamp2(seq(from = -3,to = 3, length=11), viridis(11)),
  show_row_name = T,
  show_column_names = F,
  row_names_gp = gpar(fontsize = 6),
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",
  row_title_rot = 0,
  cluster_rows = T,
  cluster_row_slices = F,
  cluster_columns = F)

pdf("Figures/Sgcg_TGFAPs pseudotime heatmap.pdf", height = 7, width = 5)
print(hm_hc)
dev.off()

# k means clustering
hm_km <- Heatmap(
  pt_matrix,
  name = "z-score",
  col = colorRamp2(seq(from=-3.5,to=3.5,length=11), viridis(11)),
  show_row_names = T,
  show_column_names = F,
  row_names_gp = gpar(fontsize = 6),
  km = 3,
  row_title_rot = 0,
  cluster_rows = T,
  cluster_row_slices = F,
  cluster_columns = F)

pdf("Figures/SgcgFAPs pseudotime heatmap kmeans.pdf", height = 7, width = 5)
print(hm_km)
dev.off()

# changes in gene expression over time
##  run the differential test
Sgcg_TG_cds_test_FAPs <- graph_test(Sgcg_TG_FAPs_cds, neighbor_graph = "principal_graph")

## omit na values
Sgcg_TG_cds_test_FAPs <- na.omit(Sgcg_TG_cds_test_FAPs)
head(Sgcg_TG_cds_test_FAPs)

## filter for significant pvals 
Sgcg_TG_cds_test_FAPs <- Sgcg_TG_cds_test_FAPs[Sgcg_TG_cds_test_FAPs$p_value < 0.05 & Sgcg_TG_cds_test_FAPs$status == "OK", ]
head(Sgcg_TG_cds_test_FAPs)

## order based on test statistic
Sgcg_TG_cds_test_FAPs <- Sgcg_TG_cds_test_FAPs[order(-Sgcg_TG_cds_test_FAPs$morans_test_statistic), ]
head(Sgcg_TG_cds_test_FAPs)

# save the test
Sgcg_TG_cds_test_FAPs <- Sgcg_TG_cds_test_FAPs %>% 
  dplyr::select(-gene_short_name) %>% 
  relocate(gene_name, morans_test_statistic, p_value, q_value)

write.csv(Sgcg_TG_cds_test_FAPs, file = "SgcgTG FAPs pseudotime.csv", row.names = F)

# plot genes that change with time
plot_cells(
  Sgcg_TG_cds_test_FAPs,
  genes = head(Sgcg_TG_cds_test_FAPs$gene_name, 9),
  show_trajectory_graph = FALSE,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  cell_size = 2
           )

# extract from monocle3 into seurat
Sgcg_TG_cds_test_FAPs <- AddMetaData(
  object = Sgcg_TG_cds_test_FAPs,
  metadata = Sgcg_TG_cds_test_FAPs@principal_graph_aux@listData$UMAP$pseudotime,
  col.name = "Sgcg_psuedo_FAPs"
)

saveRDS(Sgcg_FAPs_only, "Sgcg_subclustered_FAPs_object.rds")

# can plot with seurat if desired
FeaturePlot(
  Sgcg_FAPs_only, 
 "Sgcg_psuedo_FAPs", # spelled pseudo wrong
  pt.size = 3
) & 
  viridis::scale_color_viridis()

FeaturePlot(
  Sgcg_FAPs_only, 
  features = c("Col15a1", "Adam12", "Nox4", "Postn", "Pi16", "Cd34"),
  pt.size = 3,
  ncol = 2
) & 
  scale_color_viridis() 

VlnPlot(
  Sgcg_FAPs_only,
  features = c("Pdgfra", "Col15a1", 
               "Adam12", "Ltbp2", "Serpine1", "Ccl7", "Ccl2", 
               "Nox4", 
               "Postn", "Cthrc1",
               "Pi16", "Cd34"),
  ncol = 4,
  pt.size = 0
) &
  scale_fill_brewer(palette = "Dark2") &
  theme(axis.text.x = element_text(angle = 45, face = "bold"),
        axis.text.y = element_text(face = "bold"),
        axis.title = element_text(face = "bold"),
        axis.line = element_line(linewidth = 1),
        axis.ticks = element_line(linewidth = 1))

### Integrated data analysis ####
# information for integration 
# found here https://satijalab.org/seurat/articles/integration_introduction.html#performing-integration-on-datasets-normalized-with-sctransform-1
# recommendations for integrating multiple multiome datasets 
## https://github.com/satijalab/seurat/discussions/4015
## https://github.com/satijalab/seurat/issues/5831

WT <- LoadH5Seurat('WT_final_annotated.h5Seurat')
Sgcg_WT <- LoadH5Seurat('Sgcg_WT_final_annotated.h5Seurat')
Sgcg <- LoadH5Seurat('Sgcg_final_annotated.h5Seurat')
Sgcg_TG <- LoadH5Seurat('Sgcg_TG_final_annotated.h5Seurat')

# normalize and identify variable features for each dataset independently, as per Seurat instruction
# data is already processed
# select features that are repeatedly variable across datasets for integration
DefaultAssay(WT) <- 'SCT'
DefaultAssay(Sgcg_WT) <- 'SCT'
DefaultAssay(Sgcg) <- 'SCT'
DefaultAssay(Sgcg_TG) <- 'SCT'

# add a column in meta data to differentiate genotypes
WT@meta.data$Genotype <- 'WT'
head(WT@meta.data,3)

Sgcg_WT@meta.data$Genotype <- 'Sgcg_WT'
head(Sgcg_WT@meta.data,3)

Sgcg@meta.data$Genotype <- 'Sgcg'
head(Sgcg@meta.data,3)

Sgcg_TG@meta.data$Genotype <- 'Sgcg_TG'
head(Sgcg_TG@meta.data,3)

# create object list and integrate
all_objects <- c(WT, Sgcg_WT, Sgcg, Sgcg_TG)
features <- SelectIntegrationFeatures(
  object.list = all_objects,
  nfeatures = 3000
  )

# need to run since SCTransform was performed independently
?PrepSCTIntegration
all_objects <- PrepSCTIntegration(
  all_objects, 
  anchor.features = features
  )

?FindIntegrationAnchors
# integration anchors using SCT assay
# note that this will take a long time and requires a lot fo memory to function
anchors <- FindIntegrationAnchors(
  object.list = all_objects,
  anchor.features = features,
  normalization.method = 'SCT'
  )

# combine the data
integrated_data <- IntegrateData(
  anchorset = anchors,
  normalization.method = 'SCT'
  )

# save the integrated object
saveRDS(integrated_data, "Young_data_integrated.rds")

# to reload the integrated object
integrated_data <- readRDS('Young_data_integrated.rds')

# just the RNA data was integrated
# would need to integrate the ATAC data separately and do both PCA and LSI again
# these are performed on the "integrated" assay
integrated_data <- RunPCA(integrated_data)
integrated_data <- RunUMAP(integrated_data, reduction = 'pca', dims = 1:30)
DimPlot(
  integrated_data,
  label = T,
  repel = T, 
  reduction = "umap",
  pt.size = 1.5,
  label.box = T
  )+
  NoLegend()

DimPlot(
  integrated_data,
  label = T,
  repel = T, 
  reduction = "umap", 
  pt.size = 1.5,
  label.box = T,
  split.by = 'Genotype'
  )+
  NoLegend()

#### Normalized integrated data ####
# visualize and find markers using RNA assay
# integrating data aligns shared cell populations
# The integration procedure inherently introduces dependencies between data points
# part of this process changes the data and will make DE on integrated data invalid
# change the DE test (default is Wilcoxon rank sum test) as needed
DefaultAssay(integrated_data) <- 'RNA'

# normalize the RNA assay of integrated object
# do not use SCT for visualization or differential expression 
# information on DE of integrated object here https://www.biostars.org/p/399789/
# may want to normalize and scale data in the RNA assay
# also refer to https://github.com/satijalab/seurat/discussions/5452 and linked posts for discussion 
# also here https://github.com/satijalab/seurat/issues/5881 
# again, integrating introduces dependencies into the data
# this means the samples are effectively no longer independent, making statistical tests invalid
integrated_data <- NormalizeData(integrated_data)
saveRDS(integrated_data, "Young_data_integrated_normalized.rds")
integrated_data <- readRDS("Young_data_integrated_normalized.rds")

# change order genotypes
integrated_data$Genotype <- factor(
  x = integrated_data$Genotype,
  levels = c(' <- ', 'Sgcg_WT', 'Sgcg', 'Sgcg_TG')
  )

FeaturePlot(
  integrated_data,
  features = c(
    "Pdgfra"
    ),
  split.by = 'Genotype'
)

# those with three genes saved as 1500 x 900
# one gene 1000 x 300

# grouped by genotype and cluster
VlnPlot(
  integrated_data,
  features = c("Pdia6"),
  assay = 'RNA',
  idents = c("FAPs", "Myonuclei"),
  split.plot = F,
  pt.size = 0.5,
  split.by = "Genotype"
) +
  scale_fill_brewer(palette = "Dark2")

# saved individual as 900 x 600 jpeg

#### differential expression across conditions ####
# find gene markers that differentiate WT and Sgcg FAPs (i.e., Sgcg vs WT) from integrated object
# use the RNA assay
# compare FAPs across genotypes
DefaultAssay(integrated_data) <- "RNA"
levels(integrated_data)
FAP_ID <- levels(integrated_data)
FAP_ID
FAP_ID[13:14] <- "FAPs"
names(FAP_ID) <- levels(integrated_data)
integrated_data <- RenameIdents(integrated_data, FAP_ID)
levels(integrated_data)
Sgcg_WT <- as.data.frame(integrated_data@meta.data$Genotype)
rows <- rownames(Sgcg_WT)[Sgcg_WT$`integrated_data@meta.data$Genotype` == "Sgcg_WT"]
rows <- as.data.frame(rows)
rows <- as.numeric(rows$rows)
minval <- min(rows)
maxval <- max(rows)
integrated_data@meta.data$Genotype <- integrated_data@meta.data$Genotype[A:B] == "WT"

## myonuclei
Myonuclei_SgcgvsWT <- FindMarkers(
  integrated_data,
  ident.1 = "Sgcg",
  ident.2 = "WT",
  group.by = "Genotype",
  subset.ident = "Myonuclei"
)

Myonuclei_SgcgvsWT <- Myonuclei_SgcgvsWT %>% 
  filter(p_val_adj < 0.05)
write.csv(Myonuclei_SgcgvsWT, "SgcgvsWTMyonuclei.csv", row.names = T)

Myonuclei_SgcgTGvsSgcg <- FindMarkers(
  integrated_data,
  ident.1 = "Sgcg_TG",
  ident.2 = "Sgcg",
  group.by = "Genotype",
  subset.ident = "Myonuclei"
)

Myonuclei_SgcgTGvsSgcg <- Myonuclei_SgcgTGvsSgcg %>% 
  filter(p_val_adj < 0.05)
write.csv(Myonuclei_SgcgTGvsSgcg, "SgcgTGvsSgcgMyonuclei.csv", row.names = T)

Myonuclei_SgcgTGvsWT <- FindMarkers(
  integrated_data,
  ident.1 = "Sgcg_TG",
  ident.2 = "WT",
  group.by = "Genotype",
  subset.ident = "Myonuclei"
)

Myonuclei_SgcgTGvsWT <- Myonuclei_SgcgTGvsWT %>% 
  filter(p_val_adj < 0.05)
write.csv(Myonuclei_SgcgTGvsWT, "SgcgTGvsWTMyonuclei.csv", row.names = T)

Myonuclei_SgcgTGvsWT <- readxl::read_excel(
  "SgcgTGvsWTMyonuclei.xlsx"
)

EnhancedVolcano::EnhancedVolcano(
  Myonuclei_SgcgTGvsWT,
  lab = Myonuclei_SgcgTGvsWT$gene,
  x = "avg_log2FC",
  y = "p_val_adj",
  xlab = bquote(~log[2]~ 'fold change'),
  ylab = bquote(~-log[10]~ italic('p')-"value"),
  pCutoff = 0.05,
  FCcutoff = 1,
  title = "SgcgTG vs WT",
  subtitle = "",
  labSize = 6.0,
  col = c('black', '#1b9e77', '#d95f02', '#7570b3'),
  selectLab = NULL
) &
  theme(axis.text = element_text(face = "bold", color = "black")) &
  theme(axis.title = element_text(face = "bold")) &
  theme(axis.line = element_line(linewidth = 1.2))

genes <- subset(
  Myonuclei_SgcgTGvsWT,
  gene %in% DGC
) # filter for significant genes

unique(sort(genes$p_val_adj)) # check if there any any p vals of 0

second_val <- unique(sort(genes$p_val_adj))[2] # if there are, store the 2nd lowest p value

# replace the 0 p valus with the second lowest p values (for visualization)
genes <- genes %>% arrange(gene)
genes$p_val_adj <- ifelse(
  genes$p_val_adj != 0, 
  genes$p_val_adj, 
  second_val
)

genes$p_vals <- -log10(genes$p_val_adj) # log transform...if any pvals are 0, this will not work

ggplot(genes, aes(x = avg_log2FC, y = gene)) +
  geom_point(aes(size = p_vals, fill = p_vals), shape = 22) +
  scale_size("-log10 p-value") +
  ylab("") + xlab("avg log2FC") +
  theme_bw() +
  scale_fill_viridis() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", linewidth = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved as 500x1100

# percentage of cells expressing given markers
percent_cells <- genes %>% select(pct.1, pct.2)
percent_cells <- percent_cells %>% dplyr::rename(Sgcg_TG = pct.1, Sgcg = pct.2)
percent_cells <- percent_cells %>% 
  tidyr::pivot_longer(
    cols = 1:2,
    names_to = "Genotype",
    values_to = "Percent"
  )

percent_cells$Percent <- percent_cells$Percent*100

gene_names <- genes$gene
gene_names <- rep(gene_names, each = 2) # duplicate gene names

percent_cells$Gene <- gene_names
percent_cells <- percent_cells %>% relocate(Gene, Genotype, Percent)

ggplot(percent_cells, aes(x = Genotype, y= Gene)) +
  geom_point(aes(size = Percent, fill = Percent), shape = 22) +
  ylab("") +
  xlab("") +
  scale_fill_viridis() +
  scale_x_discrete(limits = rev) +
  scale_y_discrete(limits = rev) +
  theme_bw() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved 300x1100
          
## FAPs
### re-do this with faps only object
FAPs_SgcgvsWT <- FindMarkers(
  integrated_data,
  ident.1 = 'Sgcg',
  ident.2 = 'WT',
  group.by = 'Genotype',
  subset.ident = 'FAPs'
)

# can search the gene list this way
FAPs_SgcgvsWT <- FAPs_SgcgvsWT %>% mutate(gene = rownames(FAPs_SgcgvsWT))

FAPs_SgcgvsWT_filtered <- FAPs_SgcgvsWT %>% 
  filter(p_val_adj < 0.05, avg_log2FC >1 | avg_log2FC < -1) %>% 
  relocate(p_val_adj) %>% 
  arrange(desc(avg_log2FC))

# volcano plot of all genes
EnhancedVolcano::EnhancedVolcano(
  SC_DEG,
  lab = rownames(SC_DEG),
  x = "avg_log2FC",
  y = "p_val_adj",
  xlab = bquote(~log[2]~ 'fold change'),
  ylab = bquote(~-log[10]~ italic('p')-"value"),
  pCutoff = 0.05,
  FCcutoff = 1,
  title = "Sgcg vs WT",
  subtitle = "",
  labSize = 6.0,
  col = c('black', '#1b9e77', '#d95f02', '#7570b3'),
  selectLab = collagen
) &
  theme(axis.text = element_text(face = "bold", color = "black")) &
  theme(axis.title = element_text(face = "bold")) &
  theme(axis.line = element_line(linewidth = 1.2))

# create dotplot on top genes
pdf("Figures/Basement membrane dotplot.pdf", height = 10, width = 10)
DotPlot(
  integrated_data, 
  features = c("Agrn", "Col4a1", "Col4a2", "Col4a5", "Hspg2", "Lama2", "Lama4", 
               "Lama5", "Lamb1", "Lamb2", "Lamb3", "Lamc1", "Nid1", "Nid2"),
  dot.scale = 8,
  group.by = 'genotype_ident',
  scale = F
  ) &
  theme(axis.title = element_blank(),
        axis.text.x = element_text(face = "bold.italic", 
                                   size = 15, 
                                   angle = 45, 
                                   hjust = 1, 
                                   vjust = 1.05),
        axis.line = element_line(linewidth = 1),
        axis.ticks = element_line(linewidth = 1),
        axis.text.y = element_text(face = "bold", size = 15),
        legend.text = element_text(face = "bold", size = 15),
        legend.title = element_text(face = "bold", size = 15)) &
  scale_y_discrete(limits= rev) &
  scale_color_viridis()
dev.off()

levels(integrated_data)
SC_ID <- levels(integrated_data)
SC_ID
SC_ID <- c(
  "FAPs", "MuSCs and progenitors", "Adipocytes",
  "Myonuclei", "MuSCs and progenitors", "ECs",
  "Leukocytes", "MTJ", "NMJ", 
  "MuSCs and progenitors", "MuSCs and progenitors", "Smooth Muscle",
  "Tenotyes", "Unknown"
)
names(SC_ID) <- levels(integrated_data)
integrated_data <- RenameIdents(integrated_data, SC_ID)
levels(integrated_data)

# aggregate all non-mature myonuclei
SC_SgcgvsWT <- FindMarkers(
  integrated_data,
  ident.1 = 'Sgcg',
  ident.2 = 'WT',
  group.by = 'Genotype',
  subset.ident = 'MuSCs and progenitors'
)

SC_SgcgvsWT <- SC_SgcgvsWT %>% filter(p_val_adj < 0.05)
write.csv(SC_SgcgvsWT, "SgcgvsWT_MuSCs_and_progenitors.csv", row.names = T)

#### heatmap of differentially expressed genes ####

# specify the cell type by using WhichCells function
# set the idents to the desired cluster to extrapolate those cells only
myonuclei <- WhichCells(integrated_data, idents = c("Atrophy-Related Myonuclei", "Mt1/Mt2-high Type IIb", "Regenerating Myonuclei", "Type I", "Type IIa/IIx", "Type IIb", "Type IIx/IIb", "Undefined Type IIb"))
FAPs <- WhichCells(integrated_data, idents = c("Active FAPs", "Pi16+ FAPs", "Col15a1+ FAPs", "Piezo2+ FAPs"))

# make the heatmap using the differentially expressed genes identified from findmarkers
# generate the heatmap using the DoHeatmap function

DoHeatmap(
  integrated_data,
  features = rownames(FAPs_SgcgvsWT_filtered)[1:100],
  group.by = "Genotype",
  slot = "data",
  disp.max = 8,
  angle = 0,
  hjust = 0.5,
  vjust = 0.2
) +
  scale_fill_viridis()

# filter for adj p values
Active_SC_SgcgvsWT <- Active_SC_SgcgvsWT %>% 
  filter(p_val_adj < 0.05)
nrow(Acive_SC_SgcgvsWT)

ActiveSC_genes_SgcgvsWT <- row.names(Active_SC_SgcgvsWT)
top_30_ActiveSCs <- ActiveSC_genes_SgcgvsWT[1:30]

# difference between immune cells Sgcg vs wt
immune_SgcgWT <- FindMarkers(
  integrated_data,
  ident.1 = 'Sgcg',
  ident.2 = 'WT',
  group.by = 'Genotype',
  subset.ident = 'Leukocytes'
)

immune_SgcgWT <- immune_SgcgWT %>% 
  filter(p_val_adj < 0.05)
nrow(immune_SgcgWT)
immune_SgcgWT_genes <- rownames(immune_SgcgWT)
top_50_immune_SgcgWT <- immune_SgcgWT_genes[1:50]

DotPlot(
  integrated_data, 
  features = top_50_immune_SgcgWT,
  dot.scale = 8,
  cols = c('#1b9e77','#7570b3'),
  group.by = 'Genotype',
  idents = 'Leukocytes'
) +
  coord_flip()

# enrichr database for pathway analysis
# check available databases here https://maayanlab.cloud/Enrichr/#libraries
# FAP pathways
# be sure to rename all FAPs to just FAPs first

# subset the integrated object by genotype
# then look at number of genes differentiating FAPs
# use sig num of differentially expressed genes to input in EnrichR
WT_only <- subset(
  x = integrated_data,
  Genotype == "WT"
)

SgcgWT_only <- subset(
  x = integrated_data,
  Genotype == "Sgcg_WT"
)

Sgcg_only <- subset(
  x = integrated_data,
  Genotype == "Sgcg"
)

SgcgTG_only <- subset(
  x = integrated_data,
  Genotype == "Sgcg_TG"
)

# top 2000 genes for FAPs, 20 pathways
# top 2000 genes, 20 pathways
DEenrichRPlot(
  integrated_data,
  ident.1 = 'Sgcg_FAPs',
  ident.2 = "WT_FAPs",
  balanced = F,
  logfc.threshold = 0.25,
  assay = 'RNA',
  max.genes = 2000,
  test.use = "wilcox",
  p.val.cutoff = 0.05,
  cols = "white",
  enrich.database = 'GO_Biological_Process_2023',
  num.pathway = 20,
  return.gene.list = T,
  )

# supramolecular fiber organization
supramol_genelist <- c("App", "Col18a1", "Colgalt2", "Tnfaip6", "Col14a1", "Col12a1", "Loxl3", "Ppp1r9a", "Loxl1", "Loxl2", "Efemp2", "Adamts2", "Adamts3", "Cyp1b1", "Emilin1", "Nckap5", "Cgnl1", "Col27a1", "Tpm4", "Actn1", "Tmod3", "Tmod2", "P3h4", "Rhoa", "Shroom4", "Clip3", "Clip2", "Kif2a", "Lox", "Map7d3", "Pxdn", "Dbn1", "Hdgfl3", "Ddr2", "Tnxb", "Dpt", "Ltbp2", "Fbln5", "Cnn3", "Spta1", "Adamts14", "Serpinh1", "Fyn", "Zbed3", "Carmil1", "Dync1h1", "Crtap", "Gsn", "Fus", "Lum", "Nckap5l", "Col1a1", "Myo1d", "Ccdc88a", "Mfap4", "Col3a1", "Marcks", "Myo1b", "Col1a2", "Bmp1", "Col5a1", "Col5a3", "Col5a2", "Fat1", "Tll1", "Vim")

# active SCs vs SCs in total
DEenrichRPlot(
  integrated_data,
  ident.1 = 'Active/Differentiating SCs',
  ident.2 = 'SCs',
  balanced = T,
  logfc.threshold = 0.25,
  assay = 'RNA',
  max.genes = 1500,
  test.use = "wilcox",
  p.val.cutoff = 0.05,
  cols = c('#1b9e77','#7570b3'),
  enrich.database = 'GO_Biological_Process_2023',
  num.pathway = 30,
  return.gene.list = F
  )

#### rename clusters as needed ####
cluster_ID_integrated <- levels(integrated_data)
cluster_ID_integrated
cluster_ID_integrated[9] <- "Leukocytes"
names(cluster_ID_integrated) <- levels(integrated_data)
integrated_data <- RenameIdents(integrated_data, cluster_ID_integrated)
levels(integrated_data)

#### Comparing peak data across conditions ####
# see notes here https://github.com/stuart-lab/signac/issues/17 for coverage plot ideas
# add metadata column to link genotype and cluster
integrated_data$genotype_ident <- paste0(
  integrated_data$Genotype, 
  "_", 
  integrated_data@active.ident
  )

saveRDS(integrated_data, "integrated_data_normalized_final.rds")
integrated_data <- readRDS("integrated_data_normalized_final.rds")

integrated_data <- readRDS("integrated_data_noSgcgWT_aggregated.rds") # from below


# group by genotype and cluster
CoveragePlot(
  object = integrated_data,
  region = "Plod2",
  features = "Plod2",
  assay = "peaks",
  expression.assay = "RNA",
  idents = c("WT_SCs",
             "Sgcg_SCs",
             "Sgcg_Active SCs",
             "Sgcg_TG_SCs"
             ),
  group.by = "genotype_ident",
  extend.downstream = 0
  ) &
  scale_fill_brewer(palette = "Dark2")

# group by genotype
CoveragePlot(
  object = integrated_data,
  region = c("Col4a5"),
  features = c("Col4a5"),
  assay = "peaks",
  expression.assay = "RNA",
  group.by = "Genotype"
) &
  scale_fill_brewer(palette = "Dark2")

# saved as 1000 x 600

#### ECM data plots ####
# collect protein lists from qcotcat
basemem <- c("Agrn", "Col4a1", "Col4a2", "Col4a5", "Hspg2", "Lama2", "Lama4", "Lama5", "Lamb1", "Lamb2", "Lamb3", "Lamc1", "Nid1", "Nid2")
ECM_affil <- c("Anxa2", "Anxa4", "Aspn", "Bcan", "Ecm1", "Lgals1", "Lgals3", "Ogn", "Prg2")
fib_col <- c("Col1a1", "Col1a2", "Col3a1", "Col5a1", "Col5a2")
matri <- c("Fbln5", "Postn", "Sparc", "Thbs1", "Tnc", "Tnxb")
struc_ECM <- c("Bgn", "Chad", "Col18a1", "Col6a1", "Col6a2", "Col6a3", "Col6a5", "Col7a1", "Dcn", "Dpt", "Efemp1", "Efemp2", "Emilin1", "Fbln1", "Fbn1", "Fbn2", "Fmod", "Fn1", "Lum", "Matn1", "Mfap2", "Omd", "Prelp", "Spp1", "Vcan", "Vtn")

# check heatmap for trends
# can look at specific cells if needed
# use WhichCells to specify cells
myonuclei <- WhichCells(integrated_data, idents = Myonuclei_list)
FAPs <- WhichCells(integrated_data, idents = c("FAPs"))
SCs <- WhichCells(integrated_data, idents = c("SCs", "Active SCs"))

# can also easily create list of cells to include in idents = 
FAPs_list <- c("Col15a1+ FAPs", "Pi16+ FAPs", "Piezo2+ FAPs", "Active FAPs")
Myonuclei_list <- c("Atrophy-Related Myonuclei", "Mt1/Mt2-high Type IIb", "MTJ", "NMJ", "Type I", "Type IIa/IIx", "Type IIb", "Type IIx/IIb", "Undefined Type IIb")
SCs_list <- c("SCs", "Active SCs")

# reorder genotype_ident
# this is useful for plotting genotype_ident
# this is done after aggregating all myonuclei and FAPs 
integrated_data$genotype_ident <- factor(
  x = integrated_data$genotype_ident,
  levels = c('WT_Myonuclei',
            "Sgcg_Myonuclei",
            "Sgcg_TG_Myonuclei",
            "WT_SCs",
            "Sgcg_SCs",
            "Sgcg_TG_SCs",
            "Sgcg_Active SCs",
            "Sgcg_Differentiating Myoblasts",
            "Sgcg_Regenerating Myonuclei",
            "WT_NMJ",
            "Sgcg_NMJ",
            "Sgcg_TG_NMJ",
            "WT_MTJ",
            "Sgcg_MTJ",
            "Sgcg_TG_MTJ",
            "WT_FAPs",
            "Sgcg_FAPs",
            "Sgcg_TG_FAPs",
            "WT_Leukocytes",
            "Sgcg_Leukocytes",
            "Sgcg_TG_Leukocytes",
            "WT_Adipocytes",
            "Sgcg_Adipocytes",
            "Sgcg_TG_Adipocytes",
            "WT_ECs",
            "Sgcg_ECs",
            "Sgcg_TG_ECs",
            "WT_Smooth Muscle",
            "Sgcg_Smooth Muscle",
            "Sgcg_TG_Smooth Muscle",
            "WT_Tenocytes",
            "Sgcg_Tenocytes",
            "Sgcg_TG_Tenocytes",
            "WT_Unknown",
            "Sgcg_Unknown",
            "Sgcg_TG_Unknown")
)

integrated_data <- ScaleData(integrated_data)
DoHeatmap(
  acgexpfaps,
  features = collagen,
  group.by = "Genotype",
  slot = "data",
  angle = 0,
  hjust = 0.5,
  vjust = 0.8,
  cells = FAPs
) +
  scale_fill_viridis()

# use to call specific genes and see which cluster
FeaturePlot(
  integrated_data,
  features = c(
    "Pcolce"
    ),
  split.by = 'Genotype',
  pt.size = 1
) &
  scale_color_viridis()

# visualize globally or in specific cell population with dotplot and vlnplot
DotPlot(
  integrated_data, 
  features = collagen,
  dot.scale = 8,
  group.by = 'Genotype',
  idents = c("FAPs")
)+
  scale_color_viridis() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))+
  scale_y_discrete(limits = rev)
  coord_flip()

## dotplot for specific clusters
DotPlot(
  integrated_data, 
  features = collagen,
  dot.scale = 5,
  group.by = 'genotype_ident',
  #idents = c("FAPs", "Regenerating Myonuclei", "Myonuclei", "SCs", "Active SCs", "Differentiating #Myoblasts"),
  scale = F
)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1.1),
        axis.text = element_text(face = "bold"),
        axis.line = element_line(linewidth = 1),
        axis.ticks = element_line(linewidth = 1),
        legend.text = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),
        axis.title = element_blank()) +
  scale_y_discrete(limits = rev)+ # reverse order of axis 
  scale_color_viridis() 

RidgePlot(
  integrated_data,
  features = "Pdgfra",
  group.by = "genotype_ident",
  idents = "FAPs"
) +
  scale_fill_brewer(palette = "Dark2") +
  scale_y_discrete(limits = rev)

pdf("Figures/Myonuclei Lama2.pdf", height = 2.5, width = 3.5)
VlnPlot(
  integrated_data,
  features = "Col4a1",
  pt.size = 0,
  group.by = "genotype_ident",
  #idents = c("Myonuclei"),
  #cols = Dark2
) &
  theme(axis.text.x = element_text(angle = 45, hjust = 0.5, face = "bold", size = 15),
        axis.text.y = element_text(face = "bold", size = 15),
        axis.title = element_text(face = "bold", size = 15),
        axis.line = element_line(linewidth = 1),
        axis.ticks = element_line(linewidth = 1),
        legend.text = element_text(face = "bold"),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15)) &
  geom_boxplot(width = 0.1, fill = "white", outliers = F) &
  NoLegend() 
dev.off()

Dark2 <- RColorBrewer::brewer.pal(7, "Dark2")
levels(integrated_data)
head(integrated_data@meta.data,3)

## heatmap for basement membrane
integrated_data <- readRDS("integrated_data_aggregated_noSgcgWT_noUnknown.rds") # unknown removed

integrated_data$Annotation <- droplevels(integrated_data$Annotation) # remove "unknown" level
levels(integrated_data$Annotation) <- c(
  "Myonuclei", "SCs", "Active SCs", "Differentiating Myoblasts", "Regenerating Myonuclei",
  "NMJ", "MTJ", "FAPs", "Leukocytes", "Adipocytes", "ECs", "Smooth Muscle", "Tenocytes"
)
levels(integrated_data$Annotation)

# clear memory space by removing ATAC data
integrated_data[["ATAC"]] <- NULL
integrated_data[["peaks"]] <- NULL
integrated_data[["integrated"]] <- NULL
saveRDS(integrated_data, "integrated_data_noSgcgWT_noUnknown_RNAonly.rds")
integrated_data <- readRDS("integrated_data_noSgcgWT_noUnknown_RNAonly.rds")

# scale data
integrated_data <- ScaleData(integrated_data)

# average expression by cells
integrated_data@active.ident <- as.factor(integrated_data$genotype_ident)
avg_allcells <- AverageExpression(integrated_data, assays = "RNA", return.seurat = T, group.by = "genotype_ident")
levels(avg_allcells)

?DoHeatmap

# first make scaled heatmap for each cell type, then individual vln plots for those of interest
pdf("D:/Young Sgcg multiome/Figures/basement membrane heatmap all cells.pdf", height = 4, width = 9)
DoHeatmap(
  avg_allcells,
  features = basemem,
  slot = "scale.data",
  label = T,
  group.colors = NULL,
  raster = T,
  group.bar = T,
  draw.lines = F
) &
 # scale_fill_viridis() &
  theme(legend.text = element_text(face = "bold", size = 15),
        legend.title = element_text(face = "bold", size = 15),
        axis.text = element_text(face = "bold.italic", color = "black", size = 15)) &
  scale_fill_gradientn(colors = rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu"))) &
  NoLegend()
dev.off()

# look individual
integrated_data@active.ident <- integrated_data$genotype_ident

# colors for plot
cols <- c(
  rep(c(Dark2[1], Dark2[2], Dark2[3]), 2),
  rep(Dark2[2],3),
  rep(c(Dark2[1], Dark2[2], Dark2[3]), 8)
)

pdf("Figures/vln plots Nid2.pdf", height = 1.5, width = 12)
VlnPlot(
  integrated_data,
  features = basemem[14],
  #ncol = 7,
  pt.size = 0,
  cols = cols
  ) &
  #scale_fill_brewer(palette = "Dark2") &
  theme(#axis.text.x = element_text(angle = 45, face = "bold", hjust = ),
        axis.text.x = element_blank(),
        axis.text.y = element_text(face = "bold"),
        axis.title = element_text(face = "bold"),
        axis.line = element_line(linewidth = 1),
        axis.ticks = element_line(linewidth = 1),
        legend.text = element_text(face = "bold"),
        axis.title.x = element_blank()) &
  geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white") &
  NoLegend() 
dev.off()

# combine with atac
FAPs_list_coverage <- c(
  "WT_Col15a1+ FAPs",
  "Sgcg_WT_Col15a1+ FAPs",
  "Sgcg_Col15a1+ FAPs",
  "Sgcg_TG_Col15a1+ FAPs",
  "WT_Pi16+ FAPs",
  "Sgcg_WT_Pi16+ FAPs",
  "Sgcg_Pi16+ FAPs",
  "Sgcg_TG_Pi16+ FAPs",
  "Sgcg_Active FAPs"
)

# by genotype and cluster
CoveragePlot(
  object = integrated_data,
  region = c("Postn"),
  features = c("Postn"),
  assay = "peaks",
  expression.assay = "RNA",
  group.by = "genotype_ident",
  idents = FAPs_list_coverage
) &
  scale_fill_brewer(palette = "Dark2")

# by genotype only
CoveragePlot(
  object = integrated_data,
  region = c("Lgals1"),
  features = c("Lgals1"),
  assay = "peaks",
  expression.assay = "RNA",
  group.by = "Genotype"
) &
  scale_fill_brewer(palette = "Dark2")

#### barcharts and donut chart of cells ####
# renamed all FAPs to FAPs, renamed all myonuclei to myonuclei (not MTJ and NMJ), and leukocytes to leukocytes

# table of annotations and frequency 
pt <- table(Idents(integrated_data), integrated_data$Genotype)
pt <- as.data.frame(pt)
pt$Var1 <- as.character(pt$Var1)

# creating percentages of each cell
total_WT <- with(pt, sum(Freq[Var2 == 'WT']))
# total_SgcgWT <- with(pt, sum(Freq[Var2 == 'Sgcg_WT']))
total_Sgcg <- with(pt, sum(Freq[Var2 == 'Sgcg']))
total_SgcgTG <- with(pt, sum(Freq[Var2 == 'Sgcg_TG']))

WT_perc_total <- as.data.frame(pt$Freq[1:14]/total_WT*100)
colnames(WT_perc_total) <- "percent"

# SgcgWT_perc_total <- as.data.frame(pt$Freq[16:30]/total_SgcgWT*100)
# colnames(SgcgWT_perc_total) <- "percent"

Sgcg_perc_total <- as.data.frame(pt$Freq[29:42]/total_Sgcg*100)
colnames(Sgcg_perc_total) <- "percent"

SgcgTG_perc_total <- as.data.frame(pt$Freq[43:56]/total_SgcgTG*100)
colnames(SgcgTG_perc_total) <- "percent"

# binding to one
pt <- pt %>% filter(Var2 != "Sgcg_WT")
perc_all <- rbind(WT_perc_total, Sgcg_perc_total, SgcgTG_perc_total)
pt <- cbind(pt, perc_all)
View(pt)

# making the plot
ggpubr::ggbarplot(
  data = pt,
  x = "Var2",
  y = "percent",
  fill = "Var1",
  xlab = "",
  ylab = "Percent Total Cells",
  size = 1,
  palette = colors_new
) +
  ggprism::theme_prism()+
  theme(axis.text = element_text(size = 20)) +
  theme(axis.title = element_text(size = 20)) +
  theme(legend.text = element_text(face = "bold", size = 15))+
  theme(axis.line = element_line(linewidth = 1)) +
  theme(axis.ticks = element_line(linewidth = 1))

# color palette for the pie charts
colors_new <- c(
  "dodgerblue2", "#E31A1C",
  "green4",
  "#6A3D9A", 
  "#FF7F00",
  "black", "gold1",
  "skyblue2", "#FB9A99",
  "palegreen2",
  "#CAB2D6", 
  "#FDBF6F",
  "gray70", "khaki2",
  "maroon", "orchid1", "deeppink1", "blue1", "steelblue4",
  "darkturquoise", "green1", "yellow4", "yellow3",
  "darkorange4", "brown"
)

# individual donut charts per sample
WT_only <- filter(pt, Var2 == "WT")
Sgcg_WT_only <- filter(pt, Var2 == "Sgcg_WT")
Sgcg_only <- filter(pt, Var2 == "Sgcg")
Sgcg_TG_only <- filter(pt, Var2 == "Sgcg_TG")

# compute min and max values
WT_only$ymax = cumsum(WT_only$percent)
WT_only$ymin = c(0, head(WT_only$ymax, n=-1))

# make the plot
WT_only$Var1 <- factor(WT_only$Var1, levels = sort(WT_only$Var1))

ggplot(
  WT_only, 
  aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = Var1)) +
  geom_rect() +
  coord_polar(theta="y") +
  xlim(c(2, 4)) +
  theme_void() +
  scale_fill_manual(values = colors_new) +
  theme(legend.text = element_text(size = 15, face = "bold"))

#### remove Sgcg_WT ####
integrated_data <- subset(
  x = integrated_data,
  Genotype != "Sgcg_WT"
)

saveRDS(integrated_data, "integrated_data_noSgcgWT_final.rds")

# save the object that has all FAPs aggregated, all leukocytes aggregated, and all myonuclei aggregated
# I also changed the order of the genotype_idents so any plot with these will be in order
saveRDS(integrated_data, "integrated_data_noSgcgWT_aggregated.rds")
integrated_data <- readRDS("integrated_data_noSgcgWT_aggregated.rds")

#### Average expression heatmap ####
collagen <- c(
  "Prrx1", "Tgfb1", "Ccn2", "Tnc", "Larp6", "Dhx9", "Myh9", "Myh10", "Myh14", "Vim",
  "Hsp90b1", "Serpinh1", "Bgn", "Hyou1", "Dnajb11", "Rrbp1", "Cnpy2", "P4ha1", 
  "P4ha2", "P4ha3", "P4hb", "P3h1",  "P3h2", "P3h3", "P3h4", "Colgalt1", "Colgalt2",
  "Prkcsh", "Ganab", "Uggt1", "Uggt2", "Fut10", "Fut11", "Gyg1", "Gyg2", "Glt8d1",
  "Glt8d2", "Ppib", "Crtap", "Pdia2", "Pdia3", "Pdia4", "Pdia5", "Pdia6", "Txndc5",
  "Erp29","Ero1a", "Ero1b", "Prdx1", "Prdx4", "Erp44", "Calr", "Canx", "Calu", "Rcn1", 
  "Fkbp2", "Fkbp7", "Fkbp9", "Fkbp10", "Fkbp11", "Fkbp14", "Hspa5", "Plod1", "Plod2", 
  "Plod3", "Asph", "Sar1a", "Sar1b", "Sec23a", "Sec23b", "Sec24a", "Sec24b", "Sec24c", 
  "Sec24d", "Sec13", "Sec31a", "Sec31b", "Mia3", "Trappc2b", "Golim4", "Anxa2", 
  "Bmp1", "Tll1", "Pcolce", "Pcolce2", "Adamts2", "Adamts3","Adamts14", "Pcsk6", 
  "Lox", "Loxl1", "Loxl2", "Loxl3", "Loxl4", "Tgm2", "Pxdn", "Col14a1", "Fn1", 
  "Postn", "Comp", "Sparc", "Fbln5", "Fmod", "Sdc4", "Dcn", "Aspn", "Ltbp1", "Ltbp2", 
  "Ltbp4", "Vcan", "Mmp8", "Mmp13", "Mmp2","Mmp9", "Mmp12", "Col1a1", "Col1a2", 
  "Col3a1", "Col5a1", "Col5a2", "Col5a3", "Thbs4"
)

collagen <- sort(collagen) # makes the list alphabetical

# ER stress response genes
ER_stressresponse <- c(
  "Ern1", "Atf6", "Eif2ak3", "Xbp1", "Mapk8", "Nfkb1", "Atf4", "Sel1l", "Syvn1",
  "Dnajb9", "Edem1", "Os9", "Erlec1", "Erlin1", "Erlin2", "Insig1", "Insig2",
  "Derl3", "Vcp", "Amfr", "Rnf139", "Rnf5", "Rnf170", "Rnf185", "Tmem129"
)

ER_stressresponse <- sort(ER_stressresponse)

# Hif target genes
Hif <- c(
  "Hif1a", "Hif3a", "Hk2", "Gpi1", "Pfkl", "Pfkm", "Pfkp", "Aldoa", "Aldoc", 
  "Tpi1", "Gapdh", "Pkg1", "Pgam1", "Eno1", "Eno2", "Pkm", "Slc2a1", "Slc2a3", 
  "Ldha", "Slc16a3", "Sdha", "Sdhb", "Sdhc", "Shmt2", "Mthfd2", "Slc2a4", "Gls1",
  "Gls2", "Pdk1", "Serpine1", "P4ha1", "P4ha2", "PC", "Pfkfb3", "Pfkfb4", "Plod2",
  "Ptprm"
)

Hif <- sort(Hif)

# metabolism genes
metab <- c(
  "Hk2", "Pfkm", "G6pdx", "G6pd2", "Ldha", "Ldhb", "Ldhc", "Pdk1", "Pdk2", "Pdk4", 
  "Slc1a2", "Galk1", "Glud1", "Cs", "Aco1", "Idh1", "Idh2", "Ogdh", "Suclg1", 
  "Suclg2", "Sucla2", "Sdha", "Fh1", "Mdh1", "Mdh2", "Slc7a11", "Glul", "Gpt2", 
  "Pcx"
)

metab <- sort(metab)

# only FAPs
FAPs_object <- subset(
  integrated_data,
  idents = "FAPs"
)

saveRDS(FAPs_object, "all_FAPs_only.rds")
FAPs_object <- read_rds("all_FAPs_only.rds")

MuSCs <- WhichCells(integrated_data, idents = c("Active SCs", "Regenerating Myonuclei", "Differentiating Myoblasts", "SCs"))

MuSCs_object <- subset(
  integrated_data,
  cells = MuSCs
)

## heatmap of all cells (not average exp)

# FAPs
Dark2 <- RColorBrewer::brewer.pal(n = 7, name = "Dark2")
pdf("Figures/FAPs only collagen processing heatmap.pdf", height = 20, width = 20)
DoHeatmap(
  FAPs_object,
  features = collagen,
  label = F,
  slot = "data",
  group.colors = Dark2,
  group.by = "Genotype"
) +
  scale_fill_viridis() +
  theme(axis.text = element_text(face = "bold")) +
  theme(axis.text = element_text(colour = "black"))

dev.off()

# SCs and progenitors
pdf("Figures/SCs only collagen processing heatmap.pdf", height = 20, width = 20)
DoHeatmap(
  MuSCs_object,
  features = collagen,
  label = F,
  slot = "data",
  group.colors = Dark2,
  group.by = "Genotype"
) +
  scale_fill_viridis() +
  theme(axis.text = element_text(face = "bold")) +
  theme(axis.text = element_text(colour = "black"))

dev.off()

# create a seurat object with avg expression
avgexp_FAPs <- AverageExpression(
  FAPs_object, 
  return.seurat = T, 
  assays = "RNA", 
  group.by = "Genotype"
  )

avgexp_MuSCs <- AverageExpression(
  MuSCs_object, 
  return.seurat = T,
  assays = "RNA", 
  group.by = "Genotype"
  )

# generate heatmap from avg expression vals in faps
pdf("Figures/avg FAPs collagen processing heatmap.pdf", height = 20, width = 5)
DoHeatmap(
  avgexp_FAPs, 
  features = collagen, 
  label = F, 
  draw.lines = F, 
  slot = "data",
  group.colors = Dark2
  ) +
  scale_fill_viridis() +
  theme(axis.text = element_text(face = "bold")) +
  theme(axis.text = element_text(colour = "black"))

dev.off()

# repeat for SCs
pdf("Figures/avg SCs collagen processing heatmap.pdf", height = 20, width = 5)
DoHeatmap(
  avgexp_MuSCs, 
  features = collagen, 
  label = F, 
  draw.lines = F, 
  slot = "data",
  group.colors = Dark2
) +
  scale_fill_viridis() +
  theme(axis.text = element_text(face = "bold")) +
  theme(axis.text = element_text(colour = "black"))

dev.off()

##### heatmap across genotypes ####
average_all_cells <- AverageExpression(
  integrated_data,
  return.seurat = T,
  assays = "RNA",
  group.by = "Genotype"
  )

DoHeatmap(
  average_all_cells,
  features = ER_stressresponse,
  label = F,
  draw.lines = F,
  slot = "data"
) +
  scale_fill_viridis() +
  coord_flip() +
  scale_x_discrete(limits = rev)

#### custom plots #####
##### FAPs ####
SgcgvsWTFAPs <- readxl::read_excel(
  "D:/Young Sgcg multiome/DE Tables/FAPs/Overlap Sgcg vs WT.xlsx",
  sheet = 3
)

genes <- subset(
  SgcgvsWTFAPs,
  gene %in% collagen
) # filter for significant genes

genes <- genes %>% arrange(gene)
unique(sort(genes$p_val_adj))
second_val <- unique(sort(genes$p_val_adj))[2] # if there are, store the 2nd lowest p value

# replace the 0 p valus with the second lowest p values (for visualization)
genes$p_val_adj <- ifelse(
  genes$p_val_adj != 0, 
  genes$p_val_adj, 
  second_val
)
genes$p_vals <- -log10(genes$p_val_adj)

ggplot(genes, aes(x = avg_log2FC, y = gene)) +
  geom_point(aes(size = p_vals, fill = p_vals), shape = 22) +
  scale_size("-log10 p-value") +
  ylab("") + xlab("avg log2FC") +
  theme_bw() +
  scale_fill_viridis() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", linewidth = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
      ) +
  scale_y_discrete(limits = rev) +
  geom_vline(xintercept = 0, linewidth = 1, linetype = "dashed")

tiff("Figures/SgcgvsWT Hif1a.tiff", height = 300, width = 250)
dev.off()

# percentage of cells expressing given markers
percent_cells <- genes %>% select(pct.1, pct.2)
percent_cells <- percent_cells %>% dplyr::rename(Sgcg = pct.1, WT = pct.2)
percent_cells <- percent_cells %>% 
  tidyr::pivot_longer(
    cols = 1:2,
    names_to = "Genotype",
    values_to = "Percent"
  )

percent_cells$Percent <- percent_cells$Percent*100

gene_names <- genes$gene
gene_names <- rep(gene_names, each = 2) # duplicate gene names

percent_cells$Gene <- gene_names
percent_cells <- percent_cells %>% relocate(Gene, Genotype, Percent)

ggplot(percent_cells, aes(x = Genotype, y= Gene)) +
  geom_point(aes(size = Percent, fill = Percent), shape = 22) +
  ylab("") +
  xlab("") +
  scale_fill_viridis() +
  scale_x_discrete(limits = rev) +
  scale_y_discrete(limits = rev) +
  theme_bw() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

tiff(filename = "Figures/SgcgvsWT Hif percent.tiff", height = 300, width = 200)
dev.off()

##### SCs ####
SC_SgcgvsWT <- readxl::read_excel(
  "SgcgvsWT_MuSCs_and_progenitors.xlsx",
  sheet = 2
)

genes <- subset(
  SC_SgcgvsWT,
  Gene %in% collagen
) # filter for significant genes

genes <- genes %>% arrange(Gene)

genes$p_vals <- -log10(genes$p_val_adj)

ggplot(genes, aes(x = avg_log2FC, y = Gene)) +
  geom_point(aes(size = p_vals, fill = p_vals), shape = 22) +
  scale_size("-log10 p-value") +
  ylab("") + xlab("avg log2FC") +
  theme_bw() +
  scale_fill_viridis() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved 400x400

# percentage of cells expressing given markers
percent_cells <- genes %>% select(pct.1, pct.2)
percent_cells <- percent_cells %>% dplyr::rename(Sgcg = pct.1, WT = pct.2)
percent_cells <- percent_cells %>% 
  tidyr::pivot_longer(
    cols = Sgcg:WT,
    names_to = "Genotype",
    values_to = "Percent"
  )

percent_cells$Percent <- percent_cells$Percent*100

gene_names <- genes$Gene
gene_names <- rep(gene_names, each = 2) # duplicate gene names

percent_cells$Gene <- gene_names
percent_cells <- percent_cells %>% relocate(Gene, Genotype, Percent)

ggplot(percent_cells, aes(x = Genotype, y= Gene)) +
  geom_point(aes(size = Percent, fill = Percent), shape = 22) +
  ylab("") +
  xlab("") +
  scale_fill_viridis() +
  scale_x_discrete(limits = rev) +
  scale_y_discrete(limits = rev) +
  theme_bw() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved 300x400

##### subclustered FAPs ####
## FAPs_1 vs rest
FAPs_1vsall <- readxl::read_excel(
  "FAPs_subcluster_sgcg_corrected.xlsx",
  sheet = 3
)

genes <- subset(
  FAPs_1vsall,
  gene %in% ER_stressresponse
) # filter for significant genes

genes <- genes %>% arrange(gene)

genes$p_vals <- -log10(genes$p_val_adj)

ggplot(genes, aes(x = avg_log2FC, y = gene)) +
  geom_point(aes(size = p_vals, fill = p_vals), shape = 22) +
  scale_size("-log10 p-value") +
  ylab("") + xlab("avg log2FC") +
  theme_bw() +
  scale_fill_viridis() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved collagen as 400 x 550

# percentage of cells expressing given markers
percent_cells <- genes %>% select(pct.1, pct.2)
percent_cells <- percent_cells %>% dplyr::rename(FAPs_1 = pct.1, Others = pct.2)
percent_cells <- percent_cells %>% 
  tidyr::pivot_longer(
    cols = FAPs_1:Others,
    names_to = "Genotype",
    values_to = "Percent"
  )

percent_cells$Percent <- percent_cells$Percent*100

gene_names <- genes$gene
gene_names <- rep(gene_names, each = 2) # duplicate gene names

percent_cells$gene <- gene_names
percent_cells <- percent_cells %>% relocate(gene, Genotype, Percent)

ggplot(percent_cells, aes(x = Genotype, y= gene)) +
  geom_point(aes(size = Percent, fill = Percent), shape = 22) +
  ylab("") +
  xlab("") +
  scale_fill_viridis() +
  scale_y_discrete(limits = rev) +
  theme_bw() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saves as collagen as 350 x 550

## FAPs_2 vs rest
FAPs_2vsall <- readxl::read_excel(
  "FAPs_subcluster_sgcg_corrected.xlsx",
  sheet = 4
)

genes <- subset(
  FAPs_2vsall,
  gene %in% ER_stressresponse
) # filter for significant genes

genes <- genes %>% arrange(gene)

genes$p_vals <- -log10(genes$p_val_adj)

ggplot(genes, aes(x = avg_log2FC, y = gene)) +
  geom_point(aes(size = p_vals, fill = p_vals), shape = 22) +
  scale_size("-log10 p-value") +
  ylab("") + xlab("avg log2FC") +
  theme_bw() +
  scale_fill_viridis() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved collagen as 350x500

# percentage of cells expressing given markers
percent_cells <- genes %>% select(pct.1, pct.2)
percent_cells <- percent_cells %>% dplyr::rename(FAPs_2 = pct.1, Others = pct.2)
percent_cells <- percent_cells %>% 
  tidyr::pivot_longer(
    cols = FAPs_2:Others,
    names_to = "Genotype",
    values_to = "Percent"
  )

percent_cells$Percent <- percent_cells$Percent*100

gene_names <- genes$gene
gene_names <- rep(gene_names, each = 2) # duplicate gene names

percent_cells$gene <- gene_names
percent_cells <- percent_cells %>% relocate(gene, Genotype, Percent)

ggplot(percent_cells, aes(x = Genotype, y= gene)) +
  geom_point(aes(size = Percent, fill = Percent), shape = 22) +
  ylab("") +
  xlab("") +
  scale_fill_viridis() +
  scale_y_discrete(limits = rev) +
  theme_bw() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved collagen as 350 x 500

## FAPs_3 vs rest
FAPs_3vsall <- readxl::read_excel(
  "FAPs_subcluster_sgcg_corrected.xlsx",
  sheet = 5
)

genes <- subset(
  FAPs_3vsall,
  gene %in% ER_stressresponse
) # filter for significant genes

genes <- genes %>% arrange(gene)

genes$p_vals <- -log10(genes$p_val_adj)

ggplot(genes, aes(x = avg_log2FC, y = gene)) +
  geom_point(aes(size = p_vals, fill = p_vals), shape = 22) +
  scale_size("-log10 p-value") +
  ylab("") + xlab("avg log2FC") +
  theme_bw() +
  scale_fill_viridis() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved collagen as 350 x 350

# percentage of cells expressing given markers
percent_cells <- genes %>% select(pct.1, pct.2)
percent_cells <- percent_cells %>% dplyr::rename(FAPs_3 = pct.1, Others = pct.2)
percent_cells <- percent_cells %>% 
  tidyr::pivot_longer(
    cols = FAPs_3:Others,
    names_to = "Genotype",
    values_to = "Percent"
  )

percent_cells$Percent <- percent_cells$Percent*100

gene_names <- genes$gene
gene_names <- rep(gene_names, each = 2) # duplicate gene names

percent_cells$gene <- gene_names
percent_cells <- percent_cells %>% relocate(gene, Genotype, Percent)

ggplot(percent_cells, aes(x = Genotype, y= gene)) +
  geom_point(aes(size = Percent, fill = Percent), shape = 22) +
  ylab("") +
  xlab("") +
  scale_fill_viridis() +
  scale_y_discrete(limits = rev) +
  theme_bw() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved as 350 x 350

## FAPs_4 vs rest
FAPs_4vsall <- readxl::read_excel(
  "FAPs_subcluster_sgcg_corrected.xlsx",
  sheet = 6
)

genes <- subset(
  FAPs_4vsall,
  gene %in% collagen
) # filter for significant genes

genes <- genes %>% arrange(gene)

genes$p_vals <- -log10(genes$p_val_adj)

ggplot(genes, aes(x = avg_log2FC, y = gene)) +
  geom_point(aes(size = p_vals, fill = p_vals), shape = 22) +
  scale_size("-log10 p-value") +
  ylab("") + xlab("avg log2FC") +
  theme_bw() +
  scale_fill_viridis() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved 400x350

# percentage of cells expressing given markers
percent_cells <- genes %>% select(pct.1, pct.2)
percent_cells <- percent_cells %>% dplyr::rename(FAPs_4 = pct.1, Others = pct.2)
percent_cells <- percent_cells %>% 
  tidyr::pivot_longer(
    cols = FAPs_4:Others,
    names_to = "Genotype",
    values_to = "Percent"
  )

percent_cells$Percent <- percent_cells$Percent*100

gene_names <- genes$gene
gene_names <- rep(gene_names, each = 2) # duplicate gene names

percent_cells$gene <- gene_names
percent_cells <- percent_cells %>% relocate(gene, Genotype, Percent)

ggplot(percent_cells, aes(x = Genotype, y= gene)) +
  geom_point(aes(size = Percent, fill = Percent), shape = 22) +
  ylab("") +
  xlab("") +
  scale_fill_viridis() +
  scale_y_discrete(limits = rev) +
  theme_bw() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved as 350 x 350

## FAPs_5 vs rest
FAPs_5vsall <- readxl::read_excel(
  "FAPs_subcluster_sgcg_corrected.xlsx",
  sheet = 7
)

genes <- subset(
  FAPs_5vsall,
  gene %in% collagen
) # filter for significant genes

genes <- genes %>% arrange(gene)

genes$p_vals <- -log10(genes$p_val_adj)

ggplot(genes, aes(x = avg_log2FC, y = gene)) +
  geom_point(aes(size = p_vals, fill = p_vals), shape = 22) +
  scale_size("-log10 p-value") +
  ylab("") + xlab("avg log2FC") +
  theme_bw() +
  scale_fill_viridis() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved 350 x 350

# percentage of cells expressing given markers
percent_cells <- genes %>% select(pct.1, pct.2)
percent_cells <- percent_cells %>% dplyr::rename(FAPs_5 = pct.1, Others = pct.2)
percent_cells <- percent_cells %>% 
  tidyr::pivot_longer(
    cols = FAPs_5:Others,
    names_to = "Genotype",
    values_to = "Percent"
  )

percent_cells$Percent <- percent_cells$Percent*100

gene_names <- genes$gene
gene_names <- rep(gene_names, each = 2) # duplicate gene names

percent_cells$gene <- gene_names
percent_cells <- percent_cells %>% relocate(gene, Genotype, Percent)

ggplot(percent_cells, aes(x = Genotype, y= gene)) +
  geom_point(aes(size = Percent, fill = Percent), shape = 22) +
  ylab("") +
  xlab("") +
  scale_fill_viridis() +
  scale_y_discrete(limits = rev) +
  theme_bw() +
  theme(
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 12),
    panel.grid.major.y = element_line(colour =  "grey", size = 0.5, linetype = 2),
    panel.grid.major.x = element_line(colour = "white"),
    panel.grid.minor.x = element_line(colour = "white"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  scale_y_discrete(limits = rev)

# saved as 350 x 350

#### ATAC data analysis ####
## try to run on FAPs only (from the below analysis)
WT_FAPs_only <- readRDS("WT_subclustered_FAPs_annotated.rds")
Sgcg_FAPs_only <- readRDS("Sgcg_subclustered_FAPs_annotated.rds")
Sgcg_TG_FAPs_only <-  readRDS("Sgcg_TG_subclustered_FAPs_annotated.rds") # Schwann cells removed

DefaultAssay(WT_FAPs_only) <- "peaks"
DefaultAssay(Sgcg_FAPs_only) <- "peaks"
DefaultAssay(Sgcg_TG_FAPs_only) <- "peaks"

# find common peaks since these were called individually on each dataset
combined_peaks <- reduce(x = c(WT_FAPs_only@assays$peaks@ranges,
                               Sgcg_FAPs_only@assays$peaks@ranges,
                               Sgcg_TG_FAPs_only@assays$peaks@ranges)
  )

# filter peaks
peakwidths <- width(combined_peaks)
combined_peaks <- combined_peaks[peakwidths < 10000 & peakwidths > 20]
combined_peaks

# create feature matrices for each dataset
WT_counts <- FeatureMatrix(
  fragments = WT_FAPs_only@assays$peaks@fragments$index1,
  features = combined_peaks
)

Sgcg_counts <- FeatureMatrix(
  fragments = Sgcg_FAPs_only@assays$peaks@fragments$index1,
  features = combined_peaks
)

Sgcg_TG_counts <- FeatureMatrix(
  fragments = Sgcg_TG_FAPs_only@assays$peaks@fragments$index1,
  features = combined_peaks
)

# create the seurat objects again from combined peak data
WT_assay <- CreateChromatinAssay(
  WT_counts, 
  fragments = WT_FAPs_only@assays$peaks@fragments$index1
  )

WT_obj <- CreateSeuratObject(
  WT_assay, 
  assay = "ATAC"
  )

Sgcg_assay <- CreateChromatinAssay(
  Sgcg_counts, 
  fragments = Sgcg_FAPs_only@assays$peaks@fragments$index1
)

Sgcg_obj <- CreateSeuratObject(
  Sgcg_assay, 
  assay = "ATAC"
)

Sgcg_TG_assay <- CreateChromatinAssay(
  Sgcg_TG_counts, 
  fragments = Sgcg_TG_FAPs_only@assays$peaks@fragments$index1
)

Sgcg_TG_obj <- CreateSeuratObject(
  Sgcg_TG_assay, 
  assay = "ATAC"
)

# add information to identify dataset of origin
WT_obj$genotype <- "WT"
Sgcg_obj$genotype <- "Sgcg"
Sgcg_TG_obj$genotype <- "Sgcg_TG"

# merge all datasets, adding a cell ID to make sure cell names are unique
combined <- merge(
  x = WT_obj,
  y = list(Sgcg_obj, Sgcg_TG_obj),
  add.cell.ids = c("WT", "Sgcg", "Sgcg_TG")
)
combined[["ATAC"]]

# process combined object
combined <- RunTFIDF(combined)
combined <- FindTopFeatures(combined, min.cutoff = 20)
combined <- RunSVD(combined)
combined <- RunUMAP(combined, dims = 2:50, reduction = 'lsi')

DimPlot(combined, group.by = 'genotype', pt.size = 3)

saveRDS(combined, "common_peaks_all_FAPs.rds")

combined@assays$ATAC@ranges@seqinfo@genome <- rep("mm10", 20) # not sure why this causes the analysis issues, but it seems like this is necessary

combined$genotype <- factor(combined$genotype, levels = c("WT", "Sgcg", "Sgcg_TG"))

pdf("Figures/Col1a1 coverageplot.pdf", height = 10, width = 10)
CoveragePlot(
  object = combined,
  group.by = 'genotype',
  region = "Tgfb1",
  assay = "ATAC"
) & ggplot2::scale_fill_brewer(palette = "Dark2")

## need to re-run this...for some reason this data disappeared
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "mm10"
Annotation(combined) <- annotations

# extract genes form ATAC data...could be useful to compare RNA data to this inferred data
gene_activities <- GeneActivity(
  combined,
  assay = "ATAC"
  )

combined[['pseudo_RNA']] <- CreateAssayObject(counts = gene_activities)
combined <- NormalizeData(
  object = combined,
  assay = 'pseudo_RNA',
  normalization.method = 'LogNormalize',
  scale.factor = median(combined$nCount_pseudo_RNA)
)

DefaultAssay(combined) <- "pseudo_RNA"
FeaturePlot(
  combined, 
  features = c("Col1a1"),
  pt.size = 2,
  ncol = 2,
  split.by = "genotype"
) & 
  scale_color_viridis() 

VlnPlot(
  combined,
  features = c("Hif1a"),
  pt.size = 0
)

## combine with RNA data
# first need to name the cell barcodes the same
FAPs_object_subset <- readRDS("subclustered_subset_object_all.rds")
FAPs_object_subset@active.ident <- FAPs_object_subset$Genotype
WT_bar <- WhichCells(FAPs_object_subset, idents = "WT")
Sgcg_bar <- WhichCells(FAPs_object_subset, idents = "Sgcg")
Sgcg_TG_bar <- WhichCells(FAPs_object_subset, idents = "Sgcg_TG")
all_cells <- c(WT_bar, Sgcg_bar, Sgcg_TG_bar) # extract all cell names
combined <- RenameCells(combined, new.names = all_cells)

# add in the normalized RNA data
RNA_data <- GetAssayData(object =  FAPs_object_subset[["RNA"]], slot = "data")
combined_[["RNA"]] <- CreateAssayObject(data = RNA_data)
combined_@assays$RNA # see that the new assay has been added

combined <- RegionStats(combined, genome = BSgenome.Mmusculus.UCSC.mm10)

combined <- LinkPeaks(
  object = combined,
  peak.assay = "ATAC",
  expression.assay = "RNA",
  genes.use = c("Col1a1", "Col1a2")
)

pdf("Figures/Col1 linked genes.pdf", height = 5, width = 7)
CoveragePlot(
  object = combined,
  group.by = 'genotype',
  region = "Col1a2",
  features = "Col1a2",
  assay = "ATAC",
  expression.assay = "RNA"
) & ggplot2::scale_fill_brewer(palette = "Dark2")
dev.off()

##### motif analysis ####
combined_early <- readRDS("E:/Young Sgcg multiome/re-called_peaks_FAPs.rds")

DefaultAssay(combined) <- "peaks"
motif_freq <- getMatrixSet(
  x = JASPAR2020,
  opts = list(collection = "CORE", tax_group = 'vertebrates', all_versions = F)
)

combined <- AddMotifs(
  object = combined,
  genome = BSgenome.Mmusculus.UCSC.mm10,
  pfm = motif_freq
)

combined@active.ident <- combined$genotype
combined@active.ident
DA_peaks <- FindMarkers(
  object = combined,
  ident.1 = 'Sgcg',
  ident.2 = 'WT',
  only.pos = T,
  test.use = 'LR',
  min.pct = 0.05,
  latent.vars = 'nCount_ATAC'
)

top_peaks <- DA_peaks %>% dplyr::filter(p_val_adj < 0.05)
# top_peaks <- rownames(DA_peaks[DA_peaks$p_val < 0.005, ])

enriched_motifs <- FindMotifs(
  object = combined,
  features = rownames(top_peaks)
)

enriched_motifs <- enriched_motifs %>% dplyr::filter(p.adjust < 0.05)

# save the motifs as csv
write.csv(enriched_motifs, "Sgcg_TG vs Sgcg FAPs motifs.csv", row.names = F)

# convert to xlsx and load back in the data after saving
enriched_motifs <- readxl::read_excel(
  "Sgcg vs WT FAPs motifs.xlsx"
)

MotifPlot(
  object = combined,
  motifs = head(rownames(enriched_motifs)) # if using from the original data
)

motifs <- as.vector(head(enriched_motifs$motif.name)) # convert first column to vector
motifs <- motifs$motif # take the vector out, it will now be a character vector

pdf("Figures/top 6 motifs in Sgcg faps vs wt.pdf", height = 4, width = 10)
MotifPlot(
  object = combined,
  motifs = motifs 
)
dev.off()

Dark2 <- RColorBrewer::brewer.pal(n = 7, "Dark2")

p <- PlotFootprint(
  combined_early, 
  features = "Smad2::Smad3",
  label.top = 3
) &
  theme(axis.text = element_text(size = 15, face = "bold", colour = "black"),
        axis.title = element_text(size = 15, face = "bold", colour = "black"),
        axis.line = element_line(linewidth = 1),
        axis.ticks = element_line(linewidth = 1),
        title = element_text(size = 15, face = "bold", colour = "black"),
        legend.text = element_text(size = 15, face = "bold", colour = "black"),
        legend.title = element_text(size = 15, face = "bold", colour = "black")) &
  scale_color_manual(values = c(Dark2[1], Dark2[2], Dark2[3]))

p[[1]][[1]]$layers[[1]]$aes_params$size <- 0.8 # tn5 insertion
p[[1]][[2]]$layers[[1]]$aes_params$size <- 0.8 # expected
p

ggsave("Figures/early FAPs smad2 smad3 enrichment.tiff", height = 13, width = 18, units = "cm")

###### motif anaysis on subclustered Sgcg FAPs ####
Sgcg_FAPs_only <- readRDS("Sgcg_subclustered_FAPs_object.rds")
DefaultAssay(Sgcg_FAPs_only) <- "peaks"
rep_number <- length(Sgcg_FAPs_only@assays$peaks@ranges@seqinfo@genome)
Sgcg_FAPs_only@assays$peaks@ranges@seqinfo@genome <- rep("mm10", rep_number)

Sgcg_FAPs_only <- AddMotifs(
  object = Sgcg_FAPs_only,
  genome = BSgenome.Mmusculus.UCSC.mm10,
  pfm = motif_freq
)

## compare subclusters to rest
# cluster 4 -> progenitors
# cluster 1 -> basement membrane cells
# cluster 2 -> inflammatory
# cluster 3 -> fibroblasts

DA_peaks <- FindMarkers(
  object = Sgcg_FAPs_only,
  ident.1 = '3',
  only.pos = T,
  test.use = 'LR',
  min.pct = 0.05,
  latent.vars = 'nCount_ATAC'
)

top_peaks <- DA_peaks %>% dplyr::filter(p_val_adj < 0.05)

enriched_motifs <- FindMotifs(
  object = Sgcg_FAPs_only,
  features = rownames(top_peaks)
)

enriched_motifs <- enriched_motifs %>% dplyr::filter(p.adjust < 0.05)
View(enriched_motifs)

# cluster 4: FOS/JUN
# cluster 1: none
# cluster 2: BAFT, FOS/JUN, Smad2::Smad3, Stat, etc.
# cluster 3: RUNX1

# save the motifs as csv
openxlsx::write.xlsx(enriched_motifs, "DE Tables/Sgcg FAPs subluster 3 enriched_motifs.xlsx")

# convert to xlsx and load back in the data after saving
enriched_motifs <- readxl::read_excel(
  "Sgcg vs WT FAPs motifs.xlsx"
)

MotifPlot(
  object = combined,
  motifs = head(rownames(enriched_motifs)) # if using from the original data
)

motifs <- as.vector(head(enriched_motifs$motif.name)) # convert first column to vector
motifs <- motifs$motif # take the vector out, it will now be a character vector

pdf("Figures/top 6 motifs in Sgcg faps vs wt.pdf", height = 4, width = 10)
MotifPlot(
  object = combined,
  motifs = motifs 
)
dev.off()

## chromVAR Sgcg subclusters only
Sgcg_FAPs_only <- RunChromVAR(
  object = Sgcg_FAPs_only,
  genome = BSgenome.Mmusculus.UCSC.mm10
)

DefaultAssay(Sgcg_FAPs_only) <- "chromvar"

differential_activity <- FindMarkers(
  object = Sgcg_FAPs_only,
  ident.1 = '3',
  only.pos = T,
  mean.fxn = rowMeans,
  fc.name = "avg_diff"
)

differential_activity <- differential_activity %>% dplyr::filter(p_val_adj < 0.05)

enriched_motifs <- FindMotifs(
  object = Sgcg_FAPs_only,
  features = rownames(differential_activity)
)

enriched_motifs <- enriched_motifs %>% dplyr::filter(p.adjust < 0.05)
View(enriched_motifs)

MotifPlot(
  object = Sgcg_FAPs_only,
  motifs = head(rownames(enriched_motifs)),
  assay = 'peaks'
)

# cluster 4: ATF2, FOS/JUN
# cluster 1: none
# cluster 2: BATF/JUN, BATF, FOS, SMAD, TEAD, STAT, ETC.
# cluster 3: RUNX

openxlsx::write.xlsx(enriched_motifs, "DE Tables/Sgcg FAPs subcluster 3 chromvar motifs.xlsx")

## subcluster FAPs footprint
# need to get get insersion bias from larger region since the data is sparse
Sgcg_FAPs_only <-  InsertionBias(
  object = Sgcg_FAPs_only,
  genome = BSgenome.Mmusculus.UCSC.mm10,
  region = c("chr1-1-195471971", "chr2-1-182113224")
)

DefaultAssay(Sgcg_FAPs_only) <- "peaks"
Sgcg_FAPs_only <- Footprint(
  object = Sgcg_FAPs_only,
  motif.name = "Smad2::Smad3",
  genome = BSgenome.Mmusculus.UCSC.mm10,
  #compute.expected = FALSE
)

p <- PlotFootprint(
  Sgcg_FAPs_only, 
  features = "Smad2::Smad3",
  label = FALSE
) &
  theme(axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 8, colour = "black"),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        title = element_text(size = 8, colour = "black"),
        axis.ticks.length.y = unit(-0.1, "cm"),
        axis.ticks.length.x = unit(0, "cm")) &
  NoLegend()

p[[1]][[1]]$layers[[1]]$aes_params$size <- 0.2 # tn5 insertion
p[[1]][[2]]$layers[[1]]$aes_params$size <- 0.2 # expected
p

ggsave("Figures/sgcg subcluster smad2_smad3.svg", height = 6, width = 6, units = "cm")

saveRDS(Sgcg_FAPs_only, "Sgcg_subclustered_FAPs_object.rds")

# using chromVAR
## this creates a new assay showing motif activities per cell
## this is an alternative method for determining differentially active motifs
combined <- RunChromVAR(
  object = combined,
  genome = BSgenome.Mmusculus.UCSC.mm10
)

DefaultAssay(combined) <- 'chromvar'
p1 <- DimPlot(
  combined, 
  label = F, 
  pt.size = 3,
  split.by = "annotation"
  )

p2 <- FeaturePlot(
  object = combined,
  features = "MA1106.1",
  min.cutoff = 'q10',
  max.cutoff = 'q90',
  pt.size = 3,
  split.by = "annotation"
)

p1/p2

# differential activity in chromvar assay rather than ATAC assay
differential_activity <- FindMarkers(
  object = combined,
  ident.1 = 'Sgcg',
  ident.2 = 'WT',
  only.pos = T,
  mean.fxn = rowMeans,
  fc.name = "avg_diff"
)

MotifPlot(
  object = combined,
  motifs = head(rownames(differential_activity)),
  assay = 'ATAC'
)

cell_IDs <- c(
  WT_FAPs_only@active.ident, 
  Sgcg_FAPs_only@active.ident, 
  Sgcg_TG_FAPs_only@active.ident
  )
cell_IDs <- as.character(cell_IDs)
combined$annotation <- cell_IDs # add in cell annotations

DefaultAssay(combined) <- "ATAC"
combined <- Footprint(
  object = combined,
  motif.name = "FOXP2",
  genome = BSgenome.Mmusculus.UCSC.mm10
)

p3 <- PlotFootprint(
  combined, 
  features = "FOXP2"
  ) &
  ggplot2::scale_color_brewer(palette = "Dark2")

pdf("Figures/FOSL2_JUN motif comparison across FAPs.pdf", height = 4, width = 5.5)
p3 + patchwork::plot_layout(ncol = 1)
dev.off()

saveRDS(combined, "common_peaks_all_FAPs.rds")
combined <- readRDS("common_peaks_all_FAPs.rds")

### Integration with regeneration data ####
# load the data in 
integrated_data <- readRDS("integrated_data_noSgcgWT_aggregated.rds")
injury_data <- readRDS("D:/Available injured muscle scRNA/all objects integrated.rds")

WT <- subset(
  integrated_data,
  Genotype == "WT"
)

Sgcg <- subset(
  integrated_data,
  Genotype == "Sgcg"
)

Sgcg_TG <- subset(
  integrated_data,
  Genotype == "Sgcg_TG"
)

DM <- injury_data$DiMicheli_obj
rm(list = c("injury_data", "integrated_data"))

all_objects <- c(WT, Sgcg, Sgcg_TG, DM)
all_objects[[1]] <- SCTransform(all_objects[[1]])
all_objects[[2]] <- SCTransform(all_objects[[2]])
all_objects[[3]] <- SCTransform(all_objects[[3]])
all_objects[[4]] <- SCTransform(all_objects[[4]])

rm(list=setdiff(ls(), "all_objects"))

features <- SelectIntegrationFeatures(
  object.list = all_objects,
  nfeatures = 3000
)

# need to run since SCTransform was performed independently
all_objects <- PrepSCTIntegration(
  all_objects, 
  anchor.features = features
)

# integration anchors using SCT assay
# note that this will take a long time and requires a lot fo memory to function
anchors <- FindIntegrationAnchors(
  object.list = all_objects,
  anchor.features = features,
  normalization.method = 'SCT'
)

# combine the data
integrated_data <- IntegrateData(
  anchorset = anchors,
  normalization.method = 'SCT'
)

rm(list = c("all_objects", "anchors"))

saveRDS(integrated_data, "injury_Sgcg_integrated.rds")
integrated_data <- readRDS("injury_Sgcg_integrated.rds")

integrated_data <- RunPCA(integrated_data)
integrated_data <- RunUMAP(integrated_data, reduction = 'pca', dims = 1:30)

# need to add meta data to differentiate the datasets
# count the number of true values that match the criteria to see the number of cells in each dataset
WT_sum <- sum(integrated_data@meta.data$Genotype == "WT", na.rm = T)
Sgcg_sum <- sum(integrated_data@meta.data$Genotype == "Sgcg", na.rm = T)
Sgcg_TG_sum <- sum(integrated_data@meta.data$Genotype == "Sgcg_TG", na.rm = T)
day0_sum <- sum(integrated_data@meta.data$injury == "Day 0", na.rm = T)
day2_sum <- sum(integrated_data@meta.data$injury == "Day 2", na.rm = T)
day5_sum <- sum(integrated_data@meta.data$injury == "Day 5", na.rm = T)
day7_sum <- sum(integrated_data@meta.data$injury == "Day 7", na.rm = T)

# create a list of labels based on number of cells per dataset
labels <- c(
  rep("WT",WT_sum), 
  rep("Sgcg", Sgcg_sum), 
  rep("Sgcg_TG", Sgcg_TG_sum),
  rep("Day 0", day0_sum),
  rep("Day 2", day2_sum),
  rep("Day 5", day5_sum),
  rep("Day 7", day7_sum)
  )

# should have 66800 total cells

integrated_data # check to see that the total cells match

# add metadata column
integrated_data$label <- labels

# reorder
integrated_data$label <- factor(
  integrated_data$label, 
  levels = c("WT", "Sgcg", "Sgcg_TG", "Day 0", "Day 2", "Day 5", "Day 7")
  )

DimPlot(
  integrated_data,
  label = T,
  repel = T, 
  reduction = "umap",
  pt.size = 1.5,
  label.box = T
)+
  NoLegend()

DimPlot(
  integrated_data,
  label = F,
  repel = F, 
  reduction = "umap",
  pt.size = 1.5,
  label.box = F,
  split.by = "label"
)

#### see conserved markers ####
DefaultAssay(integrated_data) <- "RNA"

rm(list=setdiff(ls(), c("integrated_data", "FAPs_markers")))

# join the layers
integrated_data[["RNA"]] <- JoinLayers(integrated_data[["RNA"]])

## FAPs
FAPs_markers <- FindConservedMarkers(integrated_data, ident.1 = "FAPs", grouping.var = "label", verbose = F)

plot_FAPs_markers <- rownames(FAPs_markers)
plot_FAPs_markers <- plot_FAPs_markers[1:50]

Dark2 <- RColorBrewer::brewer.pal(7, "Dark2")

DotPlot(
  integrated_data, 
  features = plot_FAPs_markers,
  split.by = "label",
  idents = "FAPs",
  cols = Dark2
  ) +
  RotatedAxis()

## SCs
# group SCs and progenitors together
cluster_ID <- levels(integrated_data)
cluster_ID
cluster_ID[12:13] <- "MuSCs and progenitors"
names(cluster_ID) <- levels(integrated_data)
integrated_data <- RenameIdents(integrated_data, cluster_ID)
levels(integrated_data)

MuSCs_cells <- WhichCells(integrated_data, idents = "MuSCs and progenitors")
DimPlot(
  integrated_data,
  label = F,
  repel = F, 
  reduction = "umap",
  pt.size = 1.5,
  label.box = F,
  cells = MuSCs_cells,
  split.by = "label"
)

DimPlot(
  integrated_data,
  label = F,
  repel = F, 
  reduction = "umap",
  pt.size = 1.5,
  label.box = F,
  cells = MuSCs_cells,
  group.by = "label"
)

SCs_markers <- FindConservedMarkers(integrated_data, ident.1 = "MuSCs and progenitors", grouping.var = "label", verbose = F)

plot_SCs_markers <- rownames(SCs_markers)
plot_SCs_markers <- plot_SCs_markers[1:30]

DotPlot(
  integrated_data, 
  features = plot_SCs_markers,
  split.by = "label",
  idents = "MuSCs and progenitors",
  cols = Dark2
) +
  RotatedAxis()

#### heatmap collagen genes ####
MuSCs_cells <- WhichCells(integrated_data, idents = "MuSCs and progenitors")
FAPs <- WhichCells(integrated_data, idents = "FAPs")

# use above script for heatmaps with collagen genes 
# FAPs
pdf("Figures/injured and sgcg data FAPs collagen processing heatmap.pdf", height = 20, width = 30)
DoHeatmap(
  integrated_data,
  features = collagen,
  label = F,
  slot = "data",
  group.colors = Dark2,
  group.by = "label",
  cells = FAPs
) +
  scale_fill_viridis() +
  theme(axis.text = element_text(face = "bold")) +
  theme(axis.text = element_text(colour = "black"))

dev.off()

## perform on subclustered FAPs in sgcg
Sgcg_FAPs_only <- readRDS("Young Sgcg multiome/Sgcg_subclustered_FAPs_object.rds")

# import subclustered markers
all_markers <- readxl::read_excel("Young Sgcg multiome/DE Tables/FAP subclusters markers sgcg.xlsx")

# filter for positive markers
genes <- subset(
  all_markers,
  gene %in% pseudotime_genes
)
genes <- genes %>% arrange(cluster, desc(avg_log2FC))
genes <- genes %>% filter(avg_log2FC > 0 | p_val_adj < 0.05)

Dark2 <- RColor
Brewer::brewer.pal(7, "Dark2")
cols <- RColorBrewer::brewer.pal(n = 11, name = "RdBu")

DoHeatmap(
  Sgcg_FAPs_only,
  features = genes$gene,
  label = F,
  group.colors = Dark2,
  raster = F
) +
  scale_fill_gradient2(low = "blue4", high = "red4", mid = cols[6], midpoint = 0) +
  theme(axis.text.y = element_text(face = "bold.italic", colour = "black", size = 15),
        legend.title = element_text(face = "bold", colour = "black", size = 15),
        legend.text = element_text(face = "bold", colour = "black", size = 15)) 

DoHeatmap(
  Sgcg_FAPs_only,
  features = collagen,
  label = T,
  slot = "data",
  group.colors = Dark2,
  group.by = "FAPs"
) +
  scale_fill_viridis() +
  theme(axis.text = element_text(face = "bold")) +
  theme(axis.text = element_text(colour = "black"))

# SCs and progenitors
pdf("Figures/SCs only collagen processing heatmap.pdf", height = 20, width = 20)
DoHeatmap(
  MuSCs_object,
  features = collagen,
  label = F,
  slot = "data",
  group.colors = c(Dark2[1], Dark2[2], Dark2[3]),
  group.by = "Genotype"
) +
  scale_fill_viridis() +
  theme(axis.text = element_text(face = "bold")) +
  theme(axis.text = element_text(colour = "black"))

dev.off()

# create a seurat object with avg expression
FAPs_object <- subset(
  integrated_data,
  idents = "FAPs"
)

avgexp_FAPs <- AverageExpression(
  FAPs_object, 
  return.seurat = T, 
  assays = "RNA", 
  group.by = "label"
)

MuSCs_object <- subset(
  integrated_data,
  idents = "MuSCs and progenitors"
)

avgexp_MuSCs <- AverageExpression(
  MuSCs_object, 
  return.seurat = T,
  assays = "RNA", 
  group.by = "label"
)

# average expression with subclustered faps
average_sub_FAPs <- AverageExpression(
  Sgcg_FAPs_only,
  return.seurat = T,
  assays = "RNA",
  group.by = "FAPs"
)

# generate heatmap from avg expression vals in faps
pdf("Figures/injured and Sgcg avg FAPs collagen processing heatmap.pdf", height = 20, width = 10)
DoHeatmap(
  avgexp_FAPs, 
  features = collagen, 
  label = F, 
  draw.lines = F, 
  slot = "data",
  group.colors = Dark2
) +
  scale_fill_viridis() +
  theme(axis.text = element_text(face = "bold")) +
  theme(axis.text = element_text(colour = "black"))

dev.off()

## for subclusters
DoHeatmap(
  average_sub_FAPs, 
  features = collagen, 
  label = F, 
  draw.lines = F, 
  slot = "data",
  group.colors = Dark2
) +
  scale_fill_viridis() +
  theme(axis.text = element_text(face = "bold")) +
  theme(axis.text = element_text(colour = "black"))

# repeat for SCs
pdf("Figures/avg SCs collagen processing heatmap.pdf", height = 20, width = 5)
DoHeatmap(
  avgexp_MuSCs, 
  features = collagen, 
  label = F, 
  draw.lines = F, 
  slot = "scale.data",
  group.colors = Dark2
) +
  scale_fill_viridis() +
  theme(axis.text = element_text(face = "bold")) +
  theme(axis.text = element_text(colour = "black"))

dev.off()

#### compare injury fap markers to Sgcg markers ####
FAPs_object_subset <- readRDS("subclustered_subset_object_all.rds")
DM_FAPs_only <- readRDS("D:/Available injured muscle scRNA/DiMicheli_FAPs_object.rds")

all_objects <- c(FAPs_object_subset, DM_FAPs_only)
for (i in 1:length(all_objects)) {
  DefaultAssay(all_objects[[i]]) <- "RNA"
  all_objects[[i]] <- SCTransform(all_objects[[i]])
}

rm(list=setdiff(ls(), "all_objects"))

features <- SelectIntegrationFeatures(
  object.list = all_objects,
  nfeatures = 3000
)

# need to run since SCTransform was performed independently
all_objects <- PrepSCTIntegration(
  all_objects, 
  anchor.features = features
)

# integration anchors using SCT assay
# note that this will take a long time and requires a lot fo memory to function
anchors <- FindIntegrationAnchors(
  object.list = all_objects,
  anchor.features = features,
  normalization.method = 'SCT'
)

# combine the data
integrated_data <- IntegrateData(
  anchorset = anchors,
  normalization.method = 'SCT'
)

rm(list = c("all_objects", "anchors"))

integrated_data <- RunPCA(integrated_data)
integrated_data <- RunUMAP(integrated_data, reduction = 'pca', dims = 1:30)

head(integrated_data@meta.data,3)
# no identifier for genotype and injury data

## take advantage of existing metadata columms
# below code finds number of cells with each identifier
row_count_genotype <- as.data.frame(x = table(integrated_data$Genotype))
row_count_genotype <- as.data.frame(x = table(integrated_data$injury))

sample <- c(rep("WT", 1724),
              rep("Sgcg", 1604),
              rep("Sgcg_TG", 1567),
              rep("D0", 2425),
              rep("D2", 583),
              rep("D5", 2591),
              rep("D7", 3161))

# add "sample" metadata
integrated_data$Sample <- sample
integrated_data$Sample <- as.factor(integrated_data$Sample)
integrated_data@active.ident <- integrated_data$Sample

saveRDS(integrated_data, "FAPs Sgcg Injured integrated.rds")
integrated_data <- readRDS("FAPs Sgcg Injured integrated.rds")

integrated_data$Sample <- factor(x = integrated_data$Sample, 
                                 levels = c("WT", "Sgcg", "Sgcg_TG", "D0", "D2", "D5", "D7"))

pdf("Figures/RNA integrated FAPs Sgcg and injury.pdf", height = 3, width = 12)
DimPlot(
  integrated_data,
  pt.size = 0.8,
  split.by = "Sample"
) + NoLegend()
dev.off()

pdf("Figures/RNA integrated FAPs Sgcg and injury grouped.pdf", height = 4, width = 5)
DimPlot(
  integrated_data,
  pt.size = 0.8,
  group.by = "Sample"
)
dev.off()

SgcgvsWT <- readxl::read_xlsx("D:/Young Sgcg multiome/DE Tables/FAPs/RNA Sgcg vs WT.xlsx",
                              sheet = 2)
Regen_FAPs <- readxl::read_xlsx("D:/Available injured muscle scRNA/FAPs_byDay_DM.xlsx",
                                sheet = 10)

## number of DEGs
venn.diagram(
  x = list(
    SgcgvsWT %>% select(gene) %>% unlist(),
    Regen_FAPs %>% select(gene) %>% unlist()
  ),
  category.names = c("Sgcg", "D7"),
  filename = "Figures/Sgcg vs D7 DE comparion.tiff",
  output = T,
  imagetype = "tiff",
  main = "Sgcg vs D7",
  main.col = "black",
  main.pos = c(0.5,1),
  height = 600 , 
  width = 600 , 
  resolution = 300,
  disable.logging = T,
  compression = "lzw",
  lwd = 1,
  col = c("#440154ff", '#fde725ff'),
  fill = c(alpha("#440154ff",0.3), alpha('#fde725ff',0.3)),
  main.cex = 0.6,
  fontfamily = "sans",
  cat.cex = 0.6,
  cat.default.pos = "outer",
  cat.fontfamily = "sans",
  cat.col = "black",
  cat.pos = c(330, 30),
  cat.dist = c(0.03, 0.03)
)

## add score to it
Regen_FAPs <- readxl::read_xlsx("E:/Available injured muscle scRNA/FAPs_byDay_DM.xlsx",
                                sheet = 6)
Regen_FAPs <- Regen_FAPs %>% dplyr::filter(avg_log2FC > 0)
D0_pos <- Regen_FAPs$gene
D2_pos <- Regen_FAPs$gene
D5_pos <- Regen_FAPs$gene
D7_pos <- Regen_FAPs$gene

integrated_data <- AddModuleScore(integrated_data,
                       features = list(D2_pos),
                       name="D2_enriched")

# get only dystrophic experiment samples
wt <- WhichCells(integrated_data, idents = "WT")
sgcg <- WhichCells(integrated_data, idents = "Sgcg")
TG <- WhichCells(integrated_data, idents = "Sgcg_TG")
all <- c(wt, sgcg, TG)

pdf("Figures/Enrichment with injury Date.pdf", height = 3.5, width = 10)
FeaturePlot(
  integrated_data,
  features = "D2_enriched1",
  pt.size = 1.8,
  cells = all,
  split.by = "Genotype"
  ) &
  scale_colour_gradientn(colours = rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu")))
dev.off()

pdf("Figures/enrichment scale bars.pdf", height = 3.5, width = 10)
FeaturePlot(
  integrated_data,
  features = "D7_enriched1",
  pt.size = 1.8,
  cells = all
) &
  scale_colour_gradientn(colours = rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu")))
dev.off()


### Working with subclustered FAPs from the genotypes ####
WT_FAPs_only <- readRDS("WT_subclustered_FAPs_object.rds")
Sgcg_FAPs_only <- readRDS("Sgcg_subclustered_FAPs_object.rds")
Sgcg_TG_FAPs_only <- readRDS("Sgcg_TG_subclustered_FAPs_object.rds") # this has the removed Schwann cells
FAPs_object <- readRDS("all_FAPs_only.rds") # FAPs from the integrated data, DO NOT USE THIS ONE. Contains Schwann cells in SgcgTG

# check umap for spatial location
tiff("Figures/SgcgTG_subclusteredFAPs.tiff", height = 400, width = 400)
DimPlot(
  Sgcg_TG_FAPs_only,
  label = T,
  label.box = T,
  label.size = 6,
  pt.size = 3
) + NoLegend()
dev.off()

# rename accordingly
## WT
WT_ID <- c("Col15a1+ FAPs", "Col15a1+ FAPs", "Pi16+ FAPs", "Piezo2+ FAPs",
           "Col15a1+ FAPs")
names(WT_ID) <- levels(WT_FAPs_only)
WT_FAPs_only <- RenameIdents(WT_FAPs_only, WT_ID)

## Sgcg
Sgcg_ID <- c("Col15a1+ FAPs", "Adam12+ FAPs", "Piezo2+ FAPs", "Postn+ FAPs",
             "Pi16+ FAPs")
names(Sgcg_ID) <- levels(Sgcg_FAPs_only)
Sgcg_FAPs_only <- RenameIdents(Sgcg_FAPs_only, Sgcg_ID)

## Sgcg TG
Sgcg_TG_ID <- c("Col15a1+ FAPs", "Pi16+ FAPs", "Intermediate FAPs", "Piezo2+ FAPs",
             "Postn+ FAPs")
names(Sgcg_TG_ID) <- levels(Sgcg_TG_FAPs_only)
Sgcg_TG_FAPs_only <- RenameIdents(Sgcg_TG_FAPs_only, Sgcg_TG_ID)

## save annotated objects
saveRDS(WT_FAPs_only, "WT_subclustered_FAPs_annotated.rds")
saveRDS(Sgcg_FAPs_only, "Sgcg_subclustered_FAPs_annotated.rds")
saveRDS(Sgcg_TG_FAPs_only, "Sgcg_TG_subclustered_FAPs_annotated.rds")

WT_FAPs_only <- readRDS("WT_subclustered_FAPs_annotated.rds")
Sgcg_FAPs_only <- readRDS("Sgcg_subclustered_FAPs_annotated.rds")
Sgcg_TG_FAPs_only <-  readRDS("Sgcg_TG_subclustered_FAPs_annotated.rds")

WT_FAPs_only$Genotype_Annotation <- paste0(
  "WT",
  "_",
  WT_FAPs_only@active.ident
)

Sgcg_FAPs_only$Genotype_Annotation <- paste0(
  "Sgcg",
  "_",
  Sgcg_FAPs_only@active.ident
)

Sgcg_TG_FAPs_only$Genotype_Annotation <- paste0(
  "Sgcg_TG",
  "_",
  Sgcg_TG_FAPs_only@active.ident
)

# in the integrated data, cells are labeled with _1 (WT), _2 (Sgcg_WT), _3 (Sgcg), and _4 (Sgcg_TG)
# change the barcodes in the FAPs object
WT_FAPs_only <- RenameCells(
  object = WT_FAPs_only, 
  new.names = paste0(Cells(x = WT_FAPs_only), "_1")
  )
head(WT_FAPs_only@meta.data,3)

Sgcg_FAPs_only <- RenameCells(
  object = Sgcg_FAPs_only, 
  new.names = paste0(Cells(x = Sgcg_FAPs_only), "_3")
)
head(Sgcg_FAPs_only@meta.data,3)

Sgcg_TG_FAPs_only <- RenameCells(
  object = Sgcg_TG_FAPs_only, 
  new.names = paste0(Cells(x = Sgcg_TG_FAPs_only), "_4")
)
head(Sgcg_TG_FAPs_only@meta.data,3)

# create a vector of cell barcodes
WT_cell_vector <- WhichCells(WT_FAPs_only)
Sgcg_cell_vector <- WhichCells(Sgcg_FAPs_only)
Sgcg_TG_cell_vector <- WhichCells(Sgcg_TG_FAPs_only)
cell_vector <- c(WT_cell_vector, Sgcg_cell_vector, Sgcg_TG_cell_vector)

# since we removed schwann cells from Sgcg_TG, need to subset the FAPs object using these barcodes
FAPs_object_subset <- subset(
  FAPs_object,
  cells = cell_vector
)

FAPs_object_subset # make sure number of cells is the same

# export the genotype and annotations
FAPs_annotated <- c(
  WT_FAPs_only$Genotype_Annotation,
  Sgcg_FAPs_only$Genotype_Annotation,
  Sgcg_TG_FAPs_only$Genotype_Annotation
)

# extract the annotations
annotations <- c(
  WT_FAPs_only@active.ident,
  Sgcg_FAPs_only@active.ident,
  Sgcg_TG_FAPs_only@active.ident
)

# add these columns to subset data object
FAPs_object_subset$FAPs <- annotations
FAPs_object_subset$Genotype_FAPs <- FAPs_annotated

saveRDS(FAPs_object_subset, "subclustered_subset_object_all.rds")
FAPs_object_subset <- readRDS("subclustered_subset_object_all.rds")

DimPlot(
  FAPs_object_subset,
  label = F,
  label.box = F,
  label.size = 6,
  pt.size = 3,
  group.by = "Genotype_FAPs"
)

FAPs_object_subset$Genotype_FAPs <- factor(
  x = FAPs_object_subset$Genotype_FAPs,
  levels = c(
    "WT_Pi16+ FAPs", "WT_Col15a1+ FAPs", "WT_Piezo2+ FAPs",
    "Sgcg_Pi16+ FAPs", "Sgcg_Col15a1+ FAPs", "Sgcg_Piezo2+ FAPs", "Sgcg_Adam12+ FAPs",
    "Sgcg_Postn+ FAPs",
    "Sgcg_TG_Pi16+ FAPs", "Sgcg_TG_Col15a1+ FAPs", "Sgcg_TG_Piezo2+ FAPs",
    "Sgcg_TG_Intermediate FAPs", "Sgcg_TG_Postn+ FAPs"
  )
)

pdf("Figures/Col1a1 Vln plot.pdf", height = 10, width = 8)
VlnPlot(
  FAPs_object_subset,
  features = c("Col1a1", "Col1a2"),
  ncol = 1,
  pt.size = 0,
  group.by = "Genotype_FAPs"
) &
  theme(axis.text.x = element_text(angle = 45, face = "bold"),
        axis.text.y = element_text(face = "bold"),
        axis.title = element_text(face = "bold"),
        axis.line = element_line(linewidth = 1),
        axis.ticks = element_line(linewidth = 1),
        legend.text = element_text(face = "bold"),
        axis.title.x = element_blank()) +
  NoLegend() 
dev.off()

FeaturePlot(
  FAPs_object_subset,
  features = c(
    "Hif1a"
  ),
  split.by = 'Genotype',
  pt.size = 1
) &
  scale_color_viridis()