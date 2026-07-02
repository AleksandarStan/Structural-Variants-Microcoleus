########################################################
#                                                      #
#  Script to perform GO enrichment analyses in topGO   #
#                  Morphology                          #
#======================================================#
#                                                      #
# Contact: aleksandar.stanojkovicdbe@gmail.com         #
#                                                      #
########################################################

#Load packages
library(topGO)
library(Rgraphviz)
library(dplyr)

#Prepare all genes' GOs
gene.go <- read.delim("background.txt", stringsAsFactors = FALSE, header = F)
gene.go <- gene.go[which(gene.go$V2 != ""),]
#make an array of gene ids and GOs
gene2GO <- tapply(gene.go$V2, gene.go$V1, function(x)x)

#Prepare genes from the reference and GOs
length_acc <- read.table("C:/X2.Morphology_GO/length_acc.txt", quote="\"", comment.char="")
point_acc <- read.table("C:/X2.Morphology_GO/point_acc.txt", quote="\"", comment.char="")
width_acc <- read.table("C:/X2.Morphology_GO/width_acc.txt", quote="\"", comment.char="")

length_ID <- gene.go[gene.go$V1 %in% length_acc$V1, ]
width_ID <- gene.go[gene.go$V1 %in% width_acc$V1, ]
point_ID <- gene.go[gene.go$V1 %in% point_acc$V1, ]

geneList.length <- factor(as.integer(gene.go$V1 %in% length_ID$V1))
geneList.width <- factor(as.integer(gene.go$V1 %in% width_ID$V1))
geneList.point <- factor(as.integer(gene.go$V1 %in% point_ID$V1))

names(geneList.length) <- gene.go$V1
names(geneList.width) <- gene.go$V1
names(geneList.point) <- gene.go$V1

#Length

GOdata_length <- new("topGOdata", ontology = "BP", allGenes = geneList.length, geneSelectionFun = function(x)(x == 1),annot = annFUN.gene2GO, gene2GO = gene2GO)

#Building most specific GOs .....
#( 898 GO terms found. )
#
#Build GO DAG topology ..........
#( 1898 GO terms and 3583 relations. )
#
#Annotating nodes ...............
#( 2804 genes annotated to the GO terms. )

resultFisher_length <- runTest(GOdata_length, algorithm = "elim", statistic = "fisher") 
tab_length <- GenTable(GOdata_length, raw.p.value = resultFisher_length, topNodes = length(resultFisher_length@score), numChar = 120)
write.csv(tab_length, "Length-GO-BP-significant.csv")

#plot pathways
par(cex = 0.3)
showSigOfNodes(GOdata_length, score(resultFisher_length), firstSigNodes = 3, useInfo = "def")

#Width

GOdata_width <- new("topGOdata", ontology = "BP", allGenes = geneList.width, geneSelectionFun = function(x)(x == 1),annot = annFUN.gene2GO, gene2GO = gene2GO)

#Building most specific GOs .....
#( 898 GO terms found. )
#
#Build GO DAG topology ..........
#( 1898 GO terms and 3583 relations. )
#
#Annotating nodes ...............
#( 2804 genes annotated to the GO terms. )

resultFisher_width <- runTest(GOdata_width, algorithm = "elim", statistic = "fisher") 
tab_width <- GenTable(GOdata_width, raw.p.value = resultFisher_width, topNodes = length(resultFisher_width@score), numChar = 120)
write.csv(tab_width, "width-GO-BP-significant.csv")

#plot pathways
par(cex = 0.3)
showSigOfNodes(GOdata_width, score(resultFisher_width), firstSigNodes = 3, useInfo = "def")

#Pointiness index

GOdata_point <- new("topGOdata", ontology = "BP", allGenes = geneList.point, geneSelectionFun = function(x)(x == 1),annot = annFUN.gene2GO, gene2GO = gene2GO)

#Building most specific GOs .....
#( 898 GO terms found. )
#
#Build GO DAG topology ..........
#( 1898 GO terms and 3583 relations. )
#
#Annotating nodes ...............
#( 2804 genes annotated to the GO terms. )

resultFisher_point <- runTest(GOdata_point, algorithm = "elim", statistic = "fisher") 
tab_point <- GenTable(GOdata_point, raw.p.value = resultFisher_point, topNodes = length(resultFisher_point@score), numChar = 120)
write.csv(tab_point, "point-GO-BP-significant.csv")

#plot pathways
par(cex = 0.3)
showSigOfNodes(GOdata_point, score(resultFisher_point), firstSigNodes = 3, useInfo = "def")