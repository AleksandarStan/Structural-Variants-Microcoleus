########################################################
#                                                      #
#  Script to perform GO enrichment analyses in topGO   #
#                                                      #
#======================================================#
#                                                      #
# Contact: aleksandar.stanojkovicdbe@gmail.com         #
#                                                      #
########################################################


library(topGO)
library(Rgraphviz)

#Prepare all genes' GOs
gene.go <- read.delim("background.txt", stringsAsFactors = FALSE, header = F)
gene.go <- gene.go[which(gene.go$V2 != ""),]
#make an array of gene ids and GOs
gene2GO <- tapply(gene.go$V2, gene.go$V1, function(x)x)

#Prepare Vst genes' GOs (from the reference, 1 kb flanking genes)
vst_acc <- read.table("vst_acc.txt", quote="\"", comment.char="")

vst_ID <- gene.go[gene.go$V1 %in% vst_acc$V1, ]

geneList.vst <- factor(as.integer(gene.go$V1 %in% vst_ID$V1))

names(geneList.vst) <- gene.go$V1

#Vst GO biological process (BP)

GOdata_vst <- new("topGOdata", ontology = "BP", allGenes = geneList.vst, geneSelectionFun = function(x)(x == 1),annot = annFUN.gene2GO, gene2GO = gene2GO)

#Building most specific GOs .....
#( 898 GO terms found. )
#
#Build GO DAG topology ..........
#( 1898 GO terms and 3583 relations. )
#
#Annotating nodes ...............
#( 2804 genes annotated to the GO terms. )

resultFisher_vst <- runTest(GOdata_vst, algorithm = "elim", statistic = "fisher") 
tab_vst <- GenTable(GOdata_vst, raw.p.value = resultFisher_vst, topNodes = length(resultFisher_vst@score), numChar = 120)
write.csv(tab_vst, "VST-GO-BP-significant.csv")

#need package Rgraphviz
par(cex = 0.3)
showSigOfNodes(GOdata_vst, score(resultFisher_vst), firstSigNodes = 3, useInfo = "def")

#Vst GO molecular function (MF)

GOdata.predictor.vst.MF <- new("topGOdata",ontology = "MF", allGenes = geneList.vst, geneSelectionFun = function(x)(x == 1),annot = annFUN.gene2GO, gene2GO = gene2GO)

#Building most specific GOs .....
#( 1249 GO terms found. )
#
#Build GO DAG topology ..........
#( 1635 GO terms and 2085 relations. )
#
#Annotating nodes ...............
#( 3715 genes annotated to the GO terms. )

resultFisher.vst.MF <- runTest(GOdata.predictor.vst.MF, algorithm = "elim", statistic = "fisher") 
tab_flank.vst.MF <- GenTable(GOdata.predictor.vst.MF, raw.p.value = resultFisher.vst.MF, topNodes = length(resultFisher.vst.MF@score), numChar = 120)
write.csv(tab_flank.vst.MF, "vst.core-SV-MF-GO-significant.csv")

par(cex = 0.3)
showSigOfNodes(GOdata.predictor.vst.MF, score(resultFisher.vst.MF), firstSigNodes = 3, useInfo = "def")

#Vst GO cellular component (CC)

GOdata.predictor.vst.CC <- new("topGOdata",ontology = "CC", allGenes = geneList.vst, geneSelectionFun = function(x)(x == 1),annot = annFUN.gene2GO, gene2GO = gene2GO)

#Building most specific GOs .....
#( 1249 GO terms found. )
#
#Build GO DAG topology ..........
#( 1635 GO terms and 2085 relations. )
#
#Annotating nodes ...............
#( 3715 genes annotated to the GO terms. )

resultFisher.vst.CC <- runTest(GOdata.predictor.vst.CC, algorithm = "elim", statistic = "fisher") 
tab_flank.vst.CC <- GenTable(GOdata.predictor.vst.CC, raw.p.value = resultFisher.vst.CC, topNodes = length(resultFisher.vst.CC@score), numChar = 120)
write.csv(tab_flank.vst.CC, "vst.core-SV-CC-GO-significant.csv")

par(cex = 0.3)
showSigOfNodes(GOdata.predictor.vst.CC, score(resultFisher.vst.CC), firstSigNodes = 3, useInfo = "def")