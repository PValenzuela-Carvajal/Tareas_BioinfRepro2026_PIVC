set.seed(123)  # k-means parte al azar: así el resultado es reproducible
outdir <- "../results"

k_muestras <- 4  
k_sondas <- 4 

# Sondas con expresión diferencial 
normdata <- as.matrix(read.delim("../data/normdata_DE.txt"))
design   <- read.csv("../data/YChrom_design.csv")


# Nombres únicos por muestra
colnames(normdata) <- make.unique(as.character(design$Group))

# Estandarizar cada sonda (filas = sondas, columnas = muestras)
de_z <- t(scale(t(normdata)))


######## Suma de cuadrados dentro de los grupos ########
calc_wss <- function(x, kmax) {
  kmax <- min(kmax, nrow(unique(x)) - 1)
  sapply(1:kmax, function(k)
    kmeans(x, centers = k, nstart = 25, iter.max = 100)$tot.withinss)
}

wss_m <- calc_wss(t(de_z), 15)
png(file.path(outdir, "wss_muestras.png"), width = 6, height = 5, units = "in", res = 150)
plot(seq_along(wss_m), wss_m, type = "b", pch = 19,
     xlab = "Número de clusters (k)", ylab = "Suma de cuadrados intra-grupo",
     main = "Muestras")
dev.off()

wss_s <- calc_wss(de_z, 15)
png(file.path(outdir, "wss_sondas.png"), width = 6, height = 5, units = "in", res = 300)
plot(seq_along(wss_s), wss_s, type = "b", pch = 19,
     xlab = "Número de clusters (k)", ylab = "Suma de cuadrados intra-grupo",
     main = "Sondas")
dev.off()
######## Clustering jerárquico de muestras (distancia euclidiana)
d_m <- dist(t(de_z), method = "euclidean")
h_m <- hclust(d_m, method = "ward.D2")

png(file.path(outdir, "hclust_muestras.png"), width = 8, height = 5, units = "in", res = 300)
plot(h_m, hang = -1, cex = 0.8, main = "Muestras: Ward",
     xlab = "", sub = "", ylab = "Distancia")
rect.hclust(h_m, k = k_muestras, border = "red")
dev.off()

tabla_muestras <- table(cluster = cutree(h_m, k = k_muestras), grupo = design$Group)
print(tabla_muestras)


######## Clustering jerárquico de sondas (1 - correlación de Pearson) ########

d_s <- as.dist(1 - cor(t(de_z), method = "pearson"))
h_s <- hclust(d_s, method = "average")

png(file.path(outdir, "hclust_sondas.png"), width = 8, height = 5, units = "in", res = 300)
plot(h_s, labels = FALSE, hang = -1, main = "Sondas: 1 - Pearson",
     xlab = "", sub = "", ylab = "1 - r")
rect.hclust(h_s, k = k_sondas, border = "red")
dev.off()

clusters_sondas <- cutree(h_s, k = k_sondas)
print(table(clusters_sondas))
