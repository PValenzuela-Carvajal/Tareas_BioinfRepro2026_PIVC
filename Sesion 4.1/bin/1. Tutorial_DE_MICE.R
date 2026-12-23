set.seed(2026)  # Semilla fija para reproducibilidad
outdir     <- "../results"  # Directorio de salida
fdr_th     <- 0.19  # Umbral de FDR (modificado de 0.2 a 0.19)

source("../data/Rfxs.R")  # Funciones auxiliares (p. ej. logdiff2FC)

# Selección aleatoria de 5.000 sondas desde la matriz completa
Data.Raw.completa  <- read.delim("../data/Illum_data.txt")
subsample <- sample(rownames(Data.Raw.completa), size = 5000, replace = F)
Data.Raw.completa <- Data.Raw.completa[subsample,]

# Exportar el subconjunto a archivo plano
write.table(
  Data.Raw.completa, 
  file = "../results/subset_data.txt", 
  sep = "\t",          
  row.names = FALSE,   
  col.names = TRUE,    
  quote = FALSE)

# Lectura del subconjunto y definición de columnas de señal y detección
Data.Raw  <- read.delim("../results/subset_data.txt")

signal    <- grep("AVG_Signal", colnames(Data.Raw))  # Columnas con intensidades
detection <- grep("Detection.Pval", colnames(Data.Raw))  # Columnas con valores p de detección

# Anotación de sondas, alineada al subconjunto
annot     <- read.delim("../data/MouseRef-8_annot_full.txt")
annot <- annot[match(Data.Raw$PROBE_ID, annot$ProbeID),]

table(annot$ProbeQuality)  # Distribución de calidad de sondas

# Clasificar sondas como buenas o malas según ProbeQuality
probe_qc <- ifelse(annot$ProbeQuality %in% c("Bad", "No match"), "Bad probes",
                   "Good probes")

# Lectura del diseño experimental
design <- read.csv("../data/YChrom_design.csv")
print(design)

######## Figura 1: boxplot de datos crudos por calidad de sonda ########
palette(rainbow(4))
alabel <- sprintf("Array%02i", 1:length(signal))
afact  <- factor(rep(alabel, each=nrow(Data.Raw)))
qcfact <- factor(rep(probe_qc, length(signal)))
png(file.path(outdir,"boxplot_raw_probe_qc.png"), width=6.5, height=4, unit="in", res=150)

par(xpd=NA, mar= c(6.1, 5.1, 4.1, 2.1), cex=.7, las=3)
boxplot(unlist(log2(Data.Raw[,signal]))~qcfact+afact, horiz=T, main="Raw log2 values Boxplot",
        col=rep(1:2, length(signal)), axes=F, varwidth=TRUE)
axis(1, at=seq(1, length(signal)*2, by=2)+.5, labels=alabel)
axis(2)
legend("top", legend=levels(qcfact), fill=1:2, ncol=2, xjust=.5, bty="n", inset=-.1)

dev.off()

######## Figura 2: boxplot de datos crudos por tratamiento ########
png(file.path(outdir,"boxplot_raw_treatment.png"), width=4, height=4, unit="in", res=150)

design$Treatment <- factor(design$Treatment, levels = c("C", "I"))  # Ordenar niveles para colorear
par(xpd=NA, mar= c(6.1, 4.1, 4.1, 2.1), cex=.7)
boxplot(as.data.frame(log2(Data.Raw[,signal])), horiz=T, main="Raw log2 values Boxplot", las=1, col=design$Treatment, names=design$Sentrix_Position, cex.axis=.9)
legend(8, 2.5, legend=levels(design$Treatment), fill=1:2, ncol=2, xjust=.5)

dev.off()

######## Figura 3: diagramas de dispersión entre microarreglos ########
png(file.path(outdir,"Pairs_scatter_log2.png"), width=8, height=8, unit="in", res=150)
par(cex=.2, mar=c(2.1,2.1,2.1,1.1))
pairs(log2(Data.Raw[,signal]), main="Log2 Raw Intensity Values", pch=".",  gap=.5, cex.labels=.5)
dev.off()


###### Filtrado de sondas por calidad (QC) ######
cat("Sondas iniciales:", nrow(Data.Raw), "\n")
Data.Raw <- Data.Raw[probe_qc %in% "Good probes",]
annot    <- annot[probe_qc %in% "Good probes",]

# Construir matriz de datos crudos
rawdata           <- as.matrix(Data.Raw[,signal])
rownames(rawdata) <- Data.Raw$PROBE_ID
colnames(rawdata) <- design$Sample_Name

cat("Sondas después del filtrado QC:", nrow(Data.Raw), "\n")

# Normalización por cuantiles para hacer comparables las distribuciones entre microarreglos
library(preprocessCore)
normdata           <- normalize.quantiles(rawdata)
colnames(normdata) <- colnames(rawdata)
rownames(normdata) <- rownames(rawdata)

# Filtrado por detección: se retiene una sonda solo si fue detectada (p<0.04)
# en al menos el 25% de las muestras de TODOS los grupos experimentales
probe_present      <- Data.Raw[,detection] < 0.04
detected_per_group <- t(apply(probe_present, 1, tapply, design$Group, mean))
present  <- apply(detected_per_group >= 0.25, 1, all)
normdata <- normdata[present,]
annot    <- annot[present, ]

# Ajuste del modelo de expresión diferencial con MAanova
library(maanova)
madata <- read.madata(normdata, design, log.trans=T)
fit.fix <- fitmaanova(madata, formula=~Group)

# Medias y errores estándar por grupo, para incluir en la tabla final
Means           <- t(apply(madata$data, 1, tapply, design$Group, mean)) 
colnames(Means) <- paste("Mean", colnames(Means), sep=":")
SEs             <- t(apply(madata$data, 1, tapply, design$Group, function(x) sqrt(var(x)/length(x))))
colnames(SEs)   <- paste("SE", colnames(SEs), sep=":")

# Matriz de contrastes
cmat <- rbind(Geno     =  c( 1,   1,  -1,  -1 )*.5,
              Trt      =  c( 1,  -1,   1,  -1 )*.5,
              Int      =  c( 1,  -1,  -1,   1 ),
              Geno_I   =  c( 0,   1,   0,  -1 ),
              Geno_C   =  c( 1,   0,  -1,   0 ),
              Trt_B    =  c( 1,  -1,   0,   0 ),
              Trt_BY   =  c( 0,   0,   1,  -1 ),
              B.C_BY.I =  c( 1,   0,   0,  -1 ),
              B.I_BY.C =  c( 0,   1,  -1,   0 ))

logDiffs  <- Means %*% t(cmat)
FC <- apply(logDiffs, 2, logdiff2FC)  # Convertir diferencias log a fold-change

# Prueba de cada contraste con 500 permutaciones (modificado de 200)
test.cmat <- matest(madata, fit.fix, term="Group", Contrast=cmat, n.perm=500, 
                    test.type = "ttest", shuffle.method="sample", verbose=TRUE)

# Corregir nombres de contrastes en la matriz de valores p permutacionales (bug de MAanova)
colnames(test.cmat$Fs$Pvalperm) <- colnames(test.cmat$Fs$Ptab)

# Control de comparaciones múltiples con FDR adaptativo
test.cmat <- adjPval(test.cmat, method="adaptive")

## Figura 4: densidades de valores p (F1 y Fs, tabular y permutacional) ##
png(file.path(outdir,"P-values Hist.png"), width=6, height=6, unit="in", res=150)
par(mfrow=c(2,2), oma=c(2,0,2,0), cex=.8, xpd=NA)
palette(rainbow(3))
plot(density(test.cmat$F1$Ptab[,1]), col=1, main="F1:Ptab", lwd=2)
lines(density(test.cmat$F1$Ptab[,2]), col=2, lwd=2)
lines(density(test.cmat$F1$Ptab[,3]), col=3, lwd=2)

plot(density(test.cmat$F1$Pvalperm[,1]), col=1, main="F1:Pvalperm", lwd=2)
lines(density(test.cmat$F1$Pvalperm[,2]), col=2, lwd=2)
lines(density(test.cmat$F1$Pvalperm[,3]), col=3, lwd=2)

plot(density(test.cmat$Fs$Ptab[,1]), col=1, main="Fs:Ptab", lwd=2)
lines(density(test.cmat$Fs$Ptab[,2]), col=2, lwd=2)
lines(density(test.cmat$Fs$Ptab[,3]), col=3, lwd=2)

plot(density(test.cmat$Fs$Pvalperm[,1]), col=1, main="Fs:Pvalperm", lwd=2)
lines(density(test.cmat$Fs$Pvalperm[,2]), col=2, lwd=2)
lines(density(test.cmat$Fs$Pvalperm[,3]), col=3, lwd=2)

legend(-.5, -1.6, legend=c("Geno", "Trt", "Int"), col=1:3,lwd=2,xjust=.5,ncol=3,xpd=NA)
dev.off()

# Construir tabla final de resultados usando la prueba Fs y los valores p permutacionales
results <- data.frame(annot, Means, SEs, F_val=test.cmat$Fs$Fobs,
                      P_val=test.cmat$Fs$Pvalperm, FDR=test.cmat$Fs$adjPvalperm, FC=FC)

# Sondas DE por cualquiera de los tres efectos
es_DE <- which(results$FDR.Geno <= fdr_th |
                 results$FDR.Trt  <= fdr_th |
                 results$FDR.Int  <= fdr_th)
length(es_DE)

# Matriz de expresión normalizada, solo sondas DE
write.table(normdata[es_DE, ], file.path(outdir, "normdata_DE.txt"),
            sep="\t", row.names=TRUE, quote=FALSE)


write.table(results, file=file.path(outdir,"DE_results.csv"), sep=",", row.names=F)

# Identificador de gen: usar EntrezID; si no existe, usar ProbeID
results$GeneID <- results$EntrezID
results$GeneID[is.na(results$GeneID)] <- results$ProbeID[is.na(results$GeneID)]

# Conteo de genes DE: un gen se considera DE solo si TODAS sus sondas son significativas
Probes.DE <- results[, c("FDR.Geno", "FDR.Trt", "FDR.Int")]  <= fdr_th
Genes.DE  <- apply(Probes.DE, 2, tapply, results$GeneID, all)

# Descomposición de la interacción: efecto del genotipo dentro de cada tratamiento
# Solo sobre las sondas con FDR.Int significativo
Probes.Int_Geno <- results[results$FDR.Int <= fdr_th, 
                           c("FDR.Geno_I", "FDR.Geno_C")] <= fdr_th
Genes.Int_Geno  <- apply(Probes.Int_Geno, 2, tapply, 
                         results$GeneID[results$FDR.Int <= fdr_th], all)

# Descomposición de la interacción: efecto del tratamiento dentro de cada genotipo
Probes.Int_Trt  <- results[results$FDR.Int <= fdr_th,
                           c("FDR.Trt_B", "FDR.Trt_BY")]  <= fdr_th
Genes.Int_Trt   <- apply(Probes.Int_Trt, 2, tapply,
                         results$GeneID[results$FDR.Int <= fdr_th], all)

# Diagramas de Venn con limma
library(limma)
Counts.DE <- vennCounts(Genes.DE)  # Venn triple: Geno, Trt, Int

print(Counts.DE)

Counts.Int_Geno <- vennCounts(Genes.Int_Geno)  # Venn doble: Geno_I vs Geno_C

print(Counts.Int_Geno)

Counts.Int_Trt  <- vennCounts(Genes.Int_Trt)  # Venn doble: Trt_B vs Trt_BY

print(Counts.Int_Trt)

# Figura 5: Venn de efectos marginales e interacción
png(file.path(outdir, "vennDiagram_DiffExprs.png"), width=3.5, height=3, unit="in", res=150)
par(cex=.7)
vennDiagram(Counts.DE, names=c("Geno", "Trt", "Int"), 
            main="\n\n\nDifferentially Expressed Genes")
dev.off()

# Figura 6: Venn de interacción desglosada (por tratamiento y por genotipo)
png(file.path(outdir, "vennDiagram_Int.png"), width=6.5, height=3, unit="in", res=150)

par(mfrow=c(1,2), cex=.7)
vennDiagram(Counts.Int_Geno, names=c("I", "C"), 
            main="\n\n\nGenes Responding to Genotype\nin a Treatment Dependent Manner")
vennDiagram(Counts.Int_Trt, names=c("B", "BY"),
            main="\n\n\nGenes Responding to Treatment\nin a Genotype Dependent Manner")

dev.off()

# Análisis funcional con topGO
library("topGO")

# Eliminar sondas sin anotación Entrez (no utilizables en enriquecimiento)
results   <- results[!is.na(results$EntrezID),]

# Sondas con efecto de interacción significativo
probes.int <- results[, "FDR.Int"]  <= fdr_th

# Resumen por gen: seleccionado solo si TODAS sus sondas son significativas
genes.int <- tapply(probes.int, results$EntrezID, all)

# Convertir a factor 0/1 (requerido por topGO)
genes.int <- ifelse(genes.int, 1, 0)
genes.int <- as.factor(genes.int)

# Crear objeto topGOdata para enriquecimiento en ontología BP
GOdata <- new("topGOdata", ontology="BP", allGenes=genes.int,
              description="Genes DE by Interaction", nodeSize=5,
              annotationFun=annFUN.org, mapping="org.Mm.eg.db", ID="entrez")               

# Prueba exacta de Fisher con algoritmos "classic" y "elim"
resultFisher.classic <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
resultFisher.elim    <- runTest(GOdata, algorithm = "elim", statistic = "fisher")

# Tabla de los 20 términos GO más enriquecidos, ordenados por Fisher.elim
GO_BP_Table <- GenTable(GOdata , topNodes = 20, Fisher.classic=resultFisher.classic, 
                        Fisher.elim=resultFisher.elim, 
                        orderBy = "Fisher.elim", ranksOf = "Fisher.classic")

print(GO_BP_Table)

# Exportar tabla de términos GO enriquecidos
write.table(GO_BP_Table, file.path(outdir, "GO_BP_Table.csv"), sep=",", 
            row.names=F)
