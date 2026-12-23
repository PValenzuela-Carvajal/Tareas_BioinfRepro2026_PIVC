# Analisis de Clustering DE

**Estudiante:** Pablo Valenzuela-Carvajal

**Curso:** Bioinformática e investigación reproducible para análisis genómicos

**Sesión:** 4.2

**Fecha:** 2026-09-23

---


## 1. Datos y preprocesamiento

Se analizaron 1.361 sondas con expresión diferencial (genotipo, tratamiento o interacción) obtenidas con MAanova, con FDR <= 0,19, a partir de una selección aleatoria de 5.000 sondas. El diseño tiene 16 muestras: dos genotipos (B y BY), dos tratamientos (C e I) y cuatro réplicas por grupo. La matriz de los datos se exportó desde el script de expresión diferencial de la clase pasada

Los datos están normalizados por cuantiles. Cada sonda se estandarizó (media 0, desviación estándar 1), para que las de mayor expresión o variabilidad no dominen las medidas de distancias.

```r
set.seed(123)  # k-means parte al azar: así el resultado es reproducible
outdir <- "../results"

k_muestras <- 4
k_sondas <- 4

# Sondas con expresión diferencial
normdata <- as.matrix(read.delim("../data/normdata_DE.txt"))
design   <- read.csv("../data/YChrom_design.csv")

# Nombres únicos por muestra
colnames(normdata) <- make.unique(as.character(design$Group))

# Estandarizar 
de_z <- t(scale(t(normdata)))
```

## 2. Suma de cuadrados y elección de k

```r
calc_wss <- function(x, kmax) {
  kmax <- min(kmax, nrow(unique(x)) - 1)
  sapply(1:kmax, function(k)
    kmeans(x, centers = k, nstart = 25, iter.max = 100)$tot.withinss)
}
wss_m <- calc_wss(t(de_z), 15)
png(file.path(outdir, "wss_muestras.png"), width = 6, height = 5,
    units = "in", res = 150)
plot(seq_along(wss_m), wss_m, type = "b", pch = 19,
     xlab = "Número de clusters (k)",
     ylab = "Suma de cuadrados intra-grupo", main = "Muestras")
dev.off()
```

![](./results/wss_muestras.png)

**Figura 1.** Suma de cuadrados intra-grupo de k-means para las 16 muestras, con k de 1 a 15. El eje X indica el número de clusters y el eje Y la variabilidad que queda dentro de ellos. 

En la Figura 1, la suma de cuadrados baja de cerca de 20.000 (k = 1) a 9.000 (k = 4), una reducción de alrededor del 55%, desde ese punto el descenso es forma mucho más gradual, podemos observar que el codo no es muy marcado, pero k = 4 es una elección razonable por la cantidad de reducción de suma de cuadrados y además coincide con el número de grupos experimentales. 


```r
wss_s <- calc_wss(de_z, 15)
png(file.path(outdir, "wss_sondas.png"), width = 6, height = 5,
    units = "in", res = 300)
plot(seq_along(wss_s), wss_s, type = "b", pch = 19,
     xlab = "Número de clusters (k)",
     ylab = "Suma de cuadrados intra-grupo", main = "Sondas")
dev.off()
```

![](./results/wss_sondas.png)

**Figura 2.** Suma de cuadrados intra-grupo de k-means para las 1.361 sondas, con k de 1 a 15. El eje X indica el número de clusters y el eje Y la variabilidad que queda dentro de ellos. 

En la Figura 2 el codo se ve con más claridad. La suma de cuadrados cae de cerca de 20.000 (k = 1) a 11.000 (k = 4), y después cada cluster adicional aporta poco. Se eligió k = 4, por que el codo aquí es mucho más marcado.

## 3. Clustering jerárquico de muestras

Se usaron distancias euclidianas sobre los datos estandarizados y el método de Ward para el metodo de clustering jerárquico.

```r
d_m <- dist(t(de_z), method = "euclidean")
h_m <- hclust(d_m, method = "ward.D2")

png(file.path(outdir, "hclust_muestras.png"), width = 8, height = 5,
    units = "in", res = 300)
plot(h_m, hang = -1, cex = 0.8, main = "Muestras: Ward",
     xlab = "", sub = "", ylab = "Distancia")
rect.hclust(h_m, k = k_muestras, border = "red")
dev.off()

tabla_muestras <- table(cluster = cutree(h_m, k = k_muestras),
                        grupo = design$Group)
print(tabla_muestras)
```

![](./results/hclust_muestras.png)

**Figura 3.** Dendrograma de las muestras (distancia euclidiana, método de Ward). Los rectángulos rojos marcan los 4 clusters. Las etiquetas indican genotipo (B, BY), tratamiento (C, I) y réplica (sin número, 1, 2 y 3). 

Resultado:

```
       grupo
cluster B.C B.I BY.C BY.I
      1   0   4    0    2
      2   4   0    0    0
      3   0   0    4    0
      4   0   0    0    2
```

Podemos observar que la primera división del árbol (Figura 3) separa todas las muestras I de todas las C, por lo que el clustering nos estaría mostrando que el tratamiento es la principal fuente de diferencias entre muestras, luego entre las muestras C, los genotipos se separan por completo (clusters 2 y 3) pero entre las muestras I, los genotipos no se separan con claridad: el cluster 1 reúne las cuatro B.I con dos BY.I, y las otras dos BY.I forman el cluster 4. Por lo tanto, los cuatro clusters no corresponden exactamente a los cuatro grupos experimentales. El patrón podría sugerir que la diferencia entre genotipos depende del tratamiento, lo que sería compatible con una interacción.

## 4. Clustering jerárquico de sondas

La distancia para las sondas fue 1 - correlación de Pearson. se usó enlace promedio, porque el método de Ward supone distancias euclidianas.

```r
d_s <- as.dist(1 - cor(t(de_z), method = "pearson"))
h_s <- hclust(d_s, method = "average")

png(file.path(outdir, "hclust_sondas.png"), width = 8, height = 5,
    units = "in", res = 300)
plot(h_s, labels = FALSE, hang = -1, main = "Sondas: 1 - Pearson",
     xlab = "", sub = "", ylab = "1 - r")
rect.hclust(h_s, k = k_sondas, border = "red")
dev.off()

clusters_sondas <- cutree(h_s, k = k_sondas)
print(table(clusters_sondas))
```

![](./results/hclust_sondas.png)

**Figura 4.** Dendrograma de las sondas (distancia 1 - correlación de Pearson, enlace promedio). Los rectángulos rojos marcan los 4 clusters. No se muestran los nombres de las sondas por su gran número. 

Resultado:

```
clusters_sondas
  1   2   3   4
371 352 342 296
```

Los cuatro clústeres de la Figura 4 presentan tamaños similares, que oscilan entre 296 sondas (22 %) y 371 sondas (27 %). La primera bifurcación separa dos grandes grupos a una distancia cercana a 1,2. Dado que la distancia (\(1 - r\)) supera el valor de 1 cuando la correlación es negativa, la correlación promedio entre ambos grupos resulta levemente negativa (cercana a -0,2), lo que indica que tienden a comportarse en sentidos opuestos. Asimismo, dentro de cada clúster se observan subgrupos de sondas altamente correlacionadas (con distancias inferiores a 0,2), los cuales podrían corresponder a genes coexpresados.

## 5. Conclusiones y limitaciones

El análisis de clustering permitió identificar patrones de organización tanto entre las muestras como entre las sondas con expresión diferencial. En el clustering de muestras, el tratamiento constituyó la principal fuente de separación, mientras que las diferencias entre genotipos fueron más evidentes en las condiciones control que en las tratadas. Este comportamiento sugiere una posible modificación de las diferencias de expresión entre genotipos en respuesta al tratamiento. Por otra parte, el clustering de sondas identificó cuatro grupos relativamente similares, lo que podría suggerir la existencia de distintos patrones de expresión entre las sondas. La presencia de subgrupos altamente correlacionados sugiere posibles módulos de coexpresión, mientras que la separación entre grandes grupos con correlación promedio ligeramente negativa indica la existencia de patrones de expresión contrapuestos entre grandes grupos de sondas.
