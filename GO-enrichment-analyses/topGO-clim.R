########################################################
#                                                      #
#  Script to perform GO enrichment analyses in topGO   #
#                                                      #
#======================================================#
#                                                      #
# Contact: aleksandar.stanojkovicdbe@gmail.com         #
#                                                      #
########################################################

#Load packages
library(topGO)
library(Rgraphviz)

#Prepare all genes' GOs
#background.txt - reference annotated with pannzer2 and GOs collected
gene.go <- read.delim("background.txt", stringsAsFactors = FALSE, header = F)
gene.go <- gene.go[which(gene.go$V2 != ""),]
#make an array of gene ids and GOs
gene2GO <- tapply(gene.go$V2, gene.go$V1, function(x)x)

#Load GOs per variable (genes in flanking 1 kb regions)

b7.flank <- read.delim("C:/5.Enrichment-analysis-GO/b7-flank.txt", header=FALSE)
b8.flank <- read.delim("C:/5.Enrichment-analysis-GO/b8-flank.txt", header=FALSE)
b17.flank <- read.delim("C:/5.Enrichment-analysis-GO/b17-flank.txt", header=FALSE)
b18.flank <- read.delim("C:/5.Enrichment-analysis-GO/b18-flank.txt", header=FALSE)

#b7 - Temperature Seasonality

b7_ID.flank <- b7.flank$V1
geneList.b7.flank <- factor(as.integer(gene.go$V1 %in% b7_ID.flank))
names(geneList.b7.flank) <- gene.go$V1

#b7 biological process (BP)

GOdata.predictor.flank <- new("topGOdata",ontology = "BP", allGenes = geneList.b7.flank, geneSelectionFun = function(x)(x == 1),annot = annFUN.gene2GO, gene2GO = gene2GO)

#Building most specific GOs .....
#( 898 GO terms found. )
#
#Build GO DAG topology ..........
#( 1898 GO terms and 3583 relations. )
#
#Annotating nodes ...............
#( 2804 genes annotated to the GO terms. )

resultFisher <- runTest(GOdata.predictor.flank, algorithm = "elim", statistic = "fisher") 
tab_flank <- GenTable(GOdata.predictor.flank, raw.p.value = resultFisher, topNodes = length(resultFisher@score), numChar = 120)
write.csv(tab_flank, "b7.flank.GO-significant.csv")

#plot pathways
par(cex = 0.3)
showSigOfNodes(GOdata.predictor.flank, score(resultFisher), firstSigNodes = 3, useInfo = "def")

#b8 - Maximum Temperature of Warmest Month

b8_ID.flank <- b8.flank$V1
geneList.b8.flank <- factor(as.integer(gene.go$V1 %in% b8_ID.flank))
names(geneList.b8.flank) <- gene.go$V1

#b8 biological process (BP)

GOdata.predictor.flank <- new("topGOdata",ontology = "BP", allGenes = geneList.b8.flank, geneSelectionFun = function(x)(x == 1),annot = annFUN.gene2GO, gene2GO = gene2GO)

#Building most specific GOs .....
#( 898 GO terms found. )
#
#Build GO DAG topology ..........
#( 1898 GO terms and 3583 relations. )
#
#Annotating nodes ...............
#( 2804 genes annotated to the GO terms. )

resultFisher <- runTest(GOdata.predictor.flank, algorithm = "elim", statistic = "fisher") 
tab_flank <- GenTable(GOdata.predictor.flank, raw.p.value = resultFisher, topNodes = length(resultFisher@score), numChar = 120)
write.csv(tab_flank, "b8.flank.GO-significant.csv")
#plot pathways
par(cex = 0.3)
showSigOfNodes(GOdata.predictor.flank, score(resultFisher), firstSigNodes = 3, useInfo = "def")

#b17 - Precipitation of Driest Month

b17_ID.flank <- b17.flank$V1
geneList.b17.flank <- factor(as.integer(gene.go$V1 %in% b17_ID.flank))
names(geneList.b17.flank) <- gene.go$V1

#b17 biological process (BP)

GOdata.predictor.flank <- new("topGOdata",ontology = "BP", allGenes = geneList.b17.flank, geneSelectionFun = function(x)(x == 1),annot = annFUN.gene2GO, gene2GO = gene2GO)

#Building most specific GOs .....
#( 898 GO terms found. )
#
#Build GO DAG topology ..........
#( 1898 GO terms and 3583 relations. )
#
#Annotating nodes ...............
#( 2804 genes annotated to the GO terms. )

resultFisher <- runTest(GOdata.predictor.flank, algorithm = "elim", statistic = "fisher") 
tab_flank <- GenTable(GOdata.predictor.flank, raw.p.value = resultFisher, topNodes = length(resultFisher@score), numChar = 120)
write.csv(tab_flank, "b17.flank.GO-significant.csv")
#plot pathways
par(cex = 0.3)
showSigOfNodes(GOdata.predictor.flank, score(resultFisher), firstSigNodes = 3, useInfo = "def")

#b18 - Precipitation Seasonality

b18_ID.flank <- b18.flank$V1
geneList.b18.flank <- factor(as.integer(gene.go$V1 %in% b18_ID.flank))
names(geneList.b18.flank) <- gene.go$V1

#b18 biological process (BP)

GOdata.predictor.flank <- new("topGOdata",ontology = "BP", allGenes = geneList.b18.flank, geneSelectionFun = function(x)(x == 1),annot = annFUN.gene2GO, gene2GO = gene2GO)

#Building most specific GOs .....
#( 898 GO terms found. )
#
#Build GO DAG topology ..........
#( 1898 GO terms and 3583 relations. )
#
#Annotating nodes ...............
#( 2804 genes annotated to the GO terms. )

resultFisher <- runTest(GOdata.predictor.flank, algorithm = "elim", statistic = "fisher") 
tab_flank <- GenTable(GOdata.predictor.flank, raw.p.value = resultFisher, topNodes = length(resultFisher@score), numChar = 120)
write.csv(tab_flank, "b18.flank.GO-significant.csv")
#plot pathways
par(cex = 0.3)
showSigOfNodes(GOdata.predictor.flank, score(resultFisher), firstSigNodes = 3, useInfo = "def")

#We then repeat for MF and CC, replacing ontology = "BP" with MF or CC.
