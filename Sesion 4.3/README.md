# Analisis RNA-seq

**Estudiante:** Pablo Valenzuela-Carvajal

**Curso:** Bioinformática e investigación reproducible para análisis genómicos

**Sesión:** 4.3

**Profesor:** Dr. Ricardo Verdugo
 
**Fecha:** 2026-26-12

---


- [Introducción](#introducción)
- [Métodos](#métodos)
  - [Control de calidad](#control-de-calidad)
  - [Filtrado de secuencias](#filtrado-de-secuencias)
  - [Alineamiento](#alineamiento)
  - [Estimación de abundancia](#estimación-de-abundancia)
  - [Análisis de expresión
    diferencial](#análisis-de-expresión-diferencial)
    - [Directorios y librerías](#directorios-y-librerías)
    - [Carga y filtrado de los
      conteos](#carga-y-filtrado-de-los-conteos)
    - [Comparación por medio de
      cultivo](#comparación-por-medio-de-cultivo)
    - [Comparación por genotipo](#comparación-por-genotipo)
    - [Pseudoconteos y tablas de
      salida](#pseudoconteos-y-tablas-de-salida)
- [Resultados y discusión](#resultados-y-discusión)
  - [Calidad de las lecturas
    originales](#calidad-de-las-lecturas-originales)
    - [Calidad promedio por posición](#calidad-promedio-por-posición)
    - [Distribución de calidad de las
      lecturas](#distribución-de-calidad-de-las-lecturas)
  - [Efecto del filtrado](#efecto-del-filtrado)
  - [Asignación de lecturas y filtrado de
    genes](#asignación-de-lecturas-y-filtrado-de-genes)
  - [Genes diferencialmente
    expresados](#genes-diferencialmente-expresados)
    - [Diez genes con menor valor P según medio de
      cultivo](#diez-genes-con-menor-valor-p-según-medio-de-cultivo)
    - [Diez genes con menor valor P según
      genotipo](#diez-genes-con-menor-valor-p-según-genotipo)
  - [Comparación de pseudoconteos](#comparación-de-pseudoconteos)
    - [Medio de cultivo](#medio-de-cultivo)
    - [Genotipo](#genotipo)
  - [Distribución de valores P y FDR](#distribución-de-valores-p-y-fdr)
  - [Discusión](#discusión)
- [Conclusiones](#conclusiones)

# Introducción

*Sulfolobus acidocaldarius* es una arquea termoacidófila capaz de crecer
en forma de células libres (estado planctónico) o formando biopelículas,
comunidades adheridas a una superficie. El paso de un estilo de vida a
otro implica cambios en la expresión génica.

En este trabajo se analizan cuatro librerías de RNA-seq. En ellas se
compara una cepa silvestre (MW001) con una mutante *knockdown* 
del gen *Lrs14-like*, involucrado en la formación de biopelículas, cada
una cultivada en ambas condiciones.

**Tabla 1.** Muestras analizadas, con su librería, genotipo y medio de
cultivo.

| Muestra    | Librería | Genotipo  | Medio de cultivo |
|:-----------|:---------|:----------|:-----------------|
| WildType_P | MW001_P  | Silvestre | Planctónico      |
| WildType_B | MW001_B3 | Silvestre | Biopelícula      |
| Mutant_P   | 0446_P   | Mutante   | Planctónico      |
| Mutant_B   | 0446_B3  | Mutante   | Biopelícula      |

El objetivo es identificar genes diferencialmente expresados según el
medio de cultivo y según el genotipo. Como el organismo cuenta con un
genoma de referencia, no se requiere ensamble *de novo*.

# Métodos

El flujo de trabajo fue: control de calidad, filtrado, alineamiento,
conteo de lecturas por gen y análisis de expresión diferencial. Los
pasos previos al conteo se describen a partir del tutorial y de los
reportes generados, y sus códigos no se ejecutan en este documento.

## Control de calidad

Se usó `IlluQC_PRLL.pl` de NGS QC Toolkit v2.3.3, solo para obtener
estadísticas de las lecturas originales.

``` bash
illuqc -se "$RAW/MW001_P.fastq" 5 A -onlystat -t 2 -o "$QC/wild_planctonic" -c 10 &
illuqc -se "$RAW/MW001_B3.fastq" 5 A -onlystat -t 2 -o "$QC/wild_biofilm" -c 10 &
illuqc -se "$RAW/0446_P.fastq" 5 A -onlystat -t 2 -o "$QC/mut_planctonic" -c 10 &
illuqc -se "$RAW/0446_B3.fastq" 5 A -onlystat -t 2 -o "$QC/mut_biofilm" -c 10 &
```

## Filtrado de secuencias

Se conservaron las lecturas con calidad PHRED ≥ 20 en al menos el 80% de
su longitud.

``` bash
illuqc -se "$RAW/MW001_P.fastq" 5 A -l 80 -s 20 -t 2 -o "$FIL/wild_planctonic" -c 1 &
illuqc -se "$RAW/MW001_B3.fastq" 5 A -l 80 -s 20 -t 2 -o "$FIL/wild_biofilm" -c 1 &
illuqc -se "$RAW/0446_P.fastq" 5 A -l 80 -s 20 -t 2 -o "$FIL/mut_planctonic" -c 1 &
illuqc -se "$RAW/0446_B3.fastq" 5 A -l 80 -s 20 -t 2 -o "$FIL/mut_biofilm" -c 1 &
```

**Tabla 2.** Argumentos de `illuqc` usados en el control de calidad y
filtrado.

| Argumento | Significado |
|:---|:---|
| `-se` | Datos *single-end* |
| `5` | Biblioteca de adaptadores/partidores |
| `A` | Detección automática de la codificación de calidad FASTQ (33 o 64) |
| `-l 80` | Porcentaje mínimo de la lectura que debe ser de alta calidad |
| `-s 20` | Puntaje PHRED mínimo (1% de probabilidad de error) |
| `-t 2` | Estadísticas en formato tabulado |
| `-o` | Carpeta de salida |
| `-c` | Número de CPUs |

## Alineamiento

Las lecturas filtradas se alinearon contra el genoma de *S.
acidocaldarius* con `bwa mem`.

``` bash
bwa mem "$REF/genome.fasta" -t 1 "$FIL/wild_planctonic/MW001_P.fastq_filtered" > "$ALN/MW001_P_aligned.sam" &
bwa mem "$REF/genome.fasta" -t 1 "$FIL/wild_biofilm/MW001_B3.fastq_filtered" > "$ALN/MW001_B3_aligned.sam" &
bwa mem "$REF/genome.fasta" -t 1 "$FIL/mut_planctonic/0446_P.fastq_filtered" > "$ALN/0446_P_aligned.sam" &
bwa mem "$REF/genome.fasta" -t 10 "$FIL/mut_biofilm/0446_B3.fastq_filtered" > "$ALN/0446_B3_aligned.sam" &
```

## Estimación de abundancia

Las lecturas asignadas a cada gen de la anotación GFF3 se contaron con
`HTSeq-count`.

``` bash
python -m HTSeq.scripts.count -t Gene -i GenID "$ALN/MW001_P_aligned.sam" "$ANN/saci.gff3" > "$CNT/MW001_P.count" &
python -m HTSeq.scripts.count -t Gene -i GenID "$ALN/MW001_B3_aligned.sam" "$ANN/saci.gff3" > "$CNT/MW001_B3.count" &
python -m HTSeq.scripts.count -t Gene -i GenID "$ALN/0446_P_aligned.sam" "$ANN/saci.gff3" > "$CNT/0446_P.count" &
python -m HTSeq.scripts.count -t Gene -i GenID "$ALN/0446_B3_aligned.sam" "$ANN/saci.gff3" > "$CNT/0446_B3.count" &
```

## Análisis de expresión diferencial

Se utilizó el paquete `edgeR`, que modela los conteos con una
distribución binomial negativa.

### Directorios y librerías

``` r
input_dir        <- file.path("data", "count")
output_table     <- file.path("results", "diff_expr", "tables")

#Verificar si existe:

if(!file.exists(input_dir)){
  stop("Data directory doesn't exist: ", input_dir)
}
if(!file.exists(output_table)){
  dir.create(output_table, mode = "0755", recursive=T)
}

library(edgeR)
```

### Carga y filtrado de los conteos

Se eliminaron las filas resumen de HTSeq y se conservaron los genes con
más de 1 conteo por millón (CPM) en al menos tres de las cuatro
librerías.

``` r
##Cargamos los datos:

wild_p <- read.delim(file=file.path(input_dir, "MW001_P.count"), sep="\t", header = F, check=F); colnames(wild_p) <- c("Gen_ID", "Count")
wild_b <- read.delim(file=file.path(input_dir, "MW001_B3.count"), sep="\t", header = F, check=F); colnames(wild_b) <- c("Gen_ID", "Count")
mut_p <- read.delim(file=file.path(input_dir, "0446_P.count"), sep="\t", header = F, check=F); colnames(mut_p) <- c("Gen_ID", "Count")
mut_b <- read.delim(file=file.path(input_dir, "0446_B3.count"), sep="\t", header = F, check=F); colnames(mut_b) <- c("Gen_ID", "Count")

# Juntamos los datos

rawcounts <- data.frame(wild_p$Gen_ID, WildType_P = wild_p$Count, WildType_B = wild_b$Count, Mutant_P = mut_p$Count, Mutant_B = mut_b$Count, row.names = 1)
rpkm <- cpm(rawcounts)

to_remove <- rownames(rawcounts) %in% c("__no_feature","__ambiguous","__too_low_aQual","__not_aligned","__alignment_not_unique")
keep <- rowSums(rpkm > 1) >= 3 & !to_remove
rawcounts <- rawcounts[keep,]
```

### Comparación por medio de cultivo

``` r
##Agrupar por medio de cultivo
group_culture <- c("planctonic","biofilm","planctonic","biofilm")

#Crear un objeto del tipo DGE
dge_culture <- DGEList(counts = rawcounts, group = group_culture)

#Normalización
dge_culture <- calcNormFactors(dge_culture)

#Estimar dos valores de dispersión
dge_culture <- estimateCommonDisp(dge_culture)
dge_culture <- estimateTagwiseDisp(dge_culture)

# Test exactos
de_culture <- exactTest(dge_culture, pair = c("planctonic","biofilm"))

#Tabla resumen
results_culture <- topTags(de_culture, n = nrow(dge_culture))
results_culture <- results_culture$table

##Obtener ID de genes diferencialmente expresados
ids_culture <- rownames(results_culture[results_culture$FDR < 0.1,])
```

### Comparación por genotipo

Para esta comparación se excluyeron los genes diferencialmente
expresados por medio de cultivo.

``` r
# Crear un set de conteos que no considere los genes diferencialmente expresados por Medio de Cultivo.

rawcounts_genotype <- rawcounts[!rownames(rawcounts) %in% ids_culture,]
group_genotype <- c("wildtype","wildtype","mutant","mutant")
dge_genotype <- DGEList(counts = rawcounts_genotype, group = group_genotype)
dge_genotype <- calcNormFactors(dge_genotype)
dge_genotype <- estimateCommonDisp(dge_genotype)
dge_genotype <- estimateTagwiseDisp(dge_genotype)
de_genotype <- exactTest(dge_genotype, pair = c("wildtype","mutant"))
results_genotype <- topTags(de_genotype, n = nrow(de_genotype))
results_genotype <- results_genotype$table
ids_genotype <- rownames(results_genotype[results_genotype$FDR < 0.1,])
```

### Pseudoconteos y tablas de salida

``` r
## Generar resultados

de_genes_culture  <- rownames(rawcounts) %in% ids_culture
de_genes_genotype <- rownames(rawcounts) %in% ids_genotype

# Obtener pseudiconteos

pseudocounts <- data.frame(rownames(rawcounts), WildType_P = log10(dge_culture$pseudo.counts[,1]), WildType_B = log10(dge_culture$pseudo.counts[,2]), Mutant_P =  log10(dge_culture$pseudo.counts[,3]), Mutant_B = log10(dge_culture$pseudo.counts[,4]), DE_C = de_genes_culture, DE_G = de_genes_genotype, row.names = 1)

#Medio de Cultivo
write.table(x=results_culture, file=file.path(output_table, "table_de_genes_culture.csv"), quote=F, sep="\t", dec=".", row.names=T, col.names=T)
#Genotipo
write.table(x=results_genotype, file=file.path(output_table, "table_de_genes_genotype.csv"), quote=F, sep="\t", dec=".", row.names=T, col.names=T)
```

# Resultados y discusión

## Calidad de las lecturas originales

Todas las lecturas tienen un largo de 94 pb, Las estadísticas
descriptivas sobre la secuenciación provienen de los reportes de NGS QC
Toolkit y se detallan a continuación.

**Tabla 3.** Estadísticas de las lecturas originales por muestra. HQ:
alta calidad.

| Muestra    | Lecturas totales | % lecturas HQ (criterio 70%) | % bases HQ |
|:-----------|-----------------:|-----------------------------:|-----------:|
| WildType_P |       22.451.001 |                        95,26 |      95,00 |
| WildType_B |       24.986.943 |                        95,11 |      94,88 |
| Mutant_P   |       24.466.353 |                        95,39 |      95,13 |
| Mutant_B   |       25.351.990 |                        95,32 |      95,06 |

Las cuatro librerías tienen una calidad alta y muy similar ya que cerca
del 95% de las bases supera el umbral, y solo un 0,7% de las lecturas
contiene bases ambiguas. Esto indica que no hay una muestra secuenciada
que fuese deficiente y que pueda provocar un posible sesgo las
comparaciones ni que perderemos muchas lecturas durante el filtrado.

### Calidad promedio por posición

Este gráfico permite ver si la calidad cae sistematicamente en alguna
zona de la lectura, por ejemplo hacia el final de la lectura (común en
este tipo de secuenciación), lo que justificaría recortarla.

**A**

![](data/filtered/wild_planctonic/MW001_P.fastq_avgQual.png)

**B**

![](data/filtered/wild_biofilm/MW001_B3.fastq_avgQual.png)

**C**

![](data/filtered/mut_planctonic/0446_P.fastq_avgQual.png)

**D**

![](data/filtered/mut_biofilm/0446_B3.fastq_avgQual.png)

**Figura 1.** Calidad PHRED promedio por posición de la lectura en cada
muestra, después del filtrado (A:WildType_P;B:WildType_B;C:Mutant_P;D:Mutant_B).

### Distribución de calidad de las lecturas

Los histogramas muestran el número de lecturas según su calidad PHRED
promedio, esto es para tener una visión general de la calidad de
secuenciación y el filtrado posterior.

**A**

![](data/filtered/wild_planctonic/MW001_P.fastq_qualDistribution.png)

**B**

![](data/filtered/wild_biofilm/MW001_B3.fastq_qualDistribution.png)

**C**

![](data/filtered/mut_planctonic/0446_P.fastq_qualDistribution.png)

**D**

![](data/filtered/mut_biofilm/0446_B3.fastq_qualDistribution.png)

**Figura 2.** Distribución de la calidad PHRED promedio de las lecturas
en cada muestra, después del filtrado (A:WildType_P;B:WildType_B;C:Mutant_P;D:Mutant_B).

## Efecto del filtrado

**Tabla 4.** Lecturas conservadas y porcentaje de bases de alta calidad
(HQ) antes y después del filtrado.

| Muestra    | Lecturas filtradas | % retenido | % bases HQ antes | % bases HQ después |
|:-----------|-------------------:|-----------:|-----------------:|-------------------:|
| WildType_P |         20.829.923 |      92,78 |            95,00 |              97,73 |
| WildType_B |         23.119.750 |      92,53 |            94,88 |              97,70 |
| Mutant_P   |         22.736.587 |      92,93 |            95,13 |              97,80 |
| Mutant_B   |         23.541.245 |      92,86 |            95,06 |              97,76 |

El criterio de PHRED ≥ 20 en el 80% de la lectura fue una elección
adecuada, ya que retuvo entre 92,5% y 92,9% de las lecturas, aumentó las
bases de alta calidad de aproximadamente 95% a 97,7% y redujo las bases
ambiguas de 0,08% a 0,02%. Respecto del criterio de 70%, se pierden solo
unos 2,4 puntos porcentuales más de lecturas. Dado que la calidad
inicial ya era alta, se mantuvo este filtro, considerar la opción de un
criterio más estricto descartaría más datos con un margen de mejora
relativamente pequeño.

## Asignación de lecturas y filtrado de genes

La siguiente tabla muestra las lecturas que HTSeq no asignó a ningún
gen.

**Tabla 5.** Lecturas no asignadas a ningún gen por HTSeq-count, según
categoría y muestra.

| Categoria                | WildType_P | WildType_B | Mutant_P | Mutant_B |
|:-------------------------|-----------:|-----------:|---------:|---------:|
| \_\_no_feature           |   20630390 |   22799521 | 22518480 | 23128410 |
| \_\_ambiguous            |       1728 |       4276 |     1839 |     6047 |
| \_\_too_low_aQual        |      45429 |      49129 |    27455 |    47460 |
| \_\_not_aligned          |      15728 |      36217 |    23014 |    29879 |
| \_\_alignment_not_unique |          0 |          0 |        0 |        0 |

De 2222 genes anotados, 993 superaron el filtro de expresión. Los
conteos asignados a estos genes y los factores de normalización son:

**Tabla 6.** Conteos asignados a los genes que superaron el filtro de
expresión y factores de normalización TMM.

| Muestra    | Conteos | Factor_TMM |
|:-----------|--------:|-----------:|
| WildType_P |  185886 |  0.9089563 |
| WildType_B |  293131 |  1.0978409 |
| Mutant_P   |  204361 |  0.9546037 |
| Mutant_B   |  386133 |  1.0497708 |

## Genes diferencialmente expresados

Con un FDR \< 0,1 se obtuvieron:

**Tabla 7.** Número de genes evaluados y diferencialmente expresados
(FDR \< 0,1) en cada comparación.

| Comparacion | Evaluados | Diferenciales | logFC_positivo | logFC_negativo |
|:---|---:|---:|---:|---:|
| Medio de cultivo (biopelícula vs. planctónico) | 993 | 163 | 105 | 58 |
| Genotipo (mutante vs. silvestre) | 830 | 1 | 1 | 0 |

Un logFC positivo indica mayor expresión en biopelícula (primera
comparación) o en la mutante (segunda comparación).

### Diez genes con menor valor P según medio de cultivo

**Tabla 8.** Diez genes con menor valor P en la comparación biopelícula
vs. planctónico. logFC: log2 del cambio de expresión; logCPM: log2 de la
expresión media en conteos por millón.

|           | logFC | logCPM | PValue   | FDR      |
|:----------|:------|:-------|:---------|:---------|
| Saci_1717 | 3.70  | 11.04  | 7.91e-24 | 7.85e-21 |
| Saci_1078 | 3.36  | 12.07  | 1.57e-19 | 7.81e-17 |
| Saci_2035 | -2.90 | 9.37   | 4.46e-13 | 1.48e-10 |
| Saci_1952 | 2.39  | 9.19   | 1.17e-10 | 2.43e-08 |
| Saci_1953 | 2.15  | 11.07  | 1.22e-10 | 2.43e-08 |
| Saci_1226 | 2.38  | 11.13  | 4.03e-10 | 6.66e-08 |
| Saci_1109 | 2.01  | 8.65   | 2.49e-09 | 3.54e-07 |
| Saci_2196 | 2.00  | 8.60   | 4.63e-09 | 5.52e-07 |
| Saci_1819 | 2.24  | 9.77   | 5.00e-09 | 5.52e-07 |
| Saci_2094 | 2.27  | 8.37   | 9.02e-09 | 8.96e-07 |

### Diez genes con menor valor P según genotipo

**Tabla 9.** Diez genes con menor valor P en la comparación mutante
vs. silvestre. Columnas como en la Tabla 8.

|           | logFC  | logCPM | PValue   | FDR      |
|:----------|:-------|:-------|:---------|:---------|
| Saci_2195 | 2.207  | 11.09  | 1.03e-10 | 8.54e-08 |
| Saci_2207 | 1.369  | 9.89   | 2.62e-04 | 1.09e-01 |
| Saci_2057 | -1.143 | 8.87   | 5.42e-04 | 1.50e-01 |
| Saci_1180 | 1.488  | 8.18   | 1.14e-03 | 2.36e-01 |
| Saci_1894 | -1.099 | 12.15  | 2.02e-03 | 3.36e-01 |
| Saci_0317 | -1.245 | 7.65   | 4.71e-03 | 5.77e-01 |
| Saci_0213 | 0.941  | 11.48  | 5.30e-03 | 5.77e-01 |
| Saci_1275 | 1.189  | 8.51   | 5.57e-03 | 5.77e-01 |
| Saci_0286 | 0.907  | 8.96   | 8.06e-03 | 7.44e-01 |
| Saci_0485 | -0.781 | 9.50   | 1.07e-02 | 8.15e-01 |

## Comparación de pseudoconteos

En rojo se muestran los genes diferencialmente expresados. La línea
negra es la regresión lineal y los ejes correponden a log10.

### Medio de cultivo

``` r
#Medio de Cultivo
par(mfrow = c(1,2))
plot(pseudocounts$WildType_P, pseudocounts$WildType_B, col = ifelse(pseudocounts$DE_C, "red", "blue"), main = "Wild Type", xlab = "Planctonic", ylab = "Biofilm", cex.main = 1.3, cex.lab = 1.3, cex.axis = 1.2, las = 01)
abline(lsfit(pseudocounts$WildType_P, pseudocounts$WildType_B), col = "black")
plot(pseudocounts$Mutant_P, pseudocounts$Mutant_B, col = ifelse(pseudocounts$DE_C, "red", "blue"), main = "Mutant", xlab = "Planctonic", ylab =  "Biofilm", cex.main = 1.3, cex.lab = 1.3, cex.axis = 1.2, las = 01)
abline(lsfit(pseudocounts$Mutant_P, pseudocounts$Mutant_B), col = "black")
```

![](README_files/figure-gfm/plot-cultivo-1.png)<!-- -->

**Figura 3.** Pseudoconteos (log10) en biopelícula frente a planctónico,
en la cepa silvestre (izquierda) y la mutante (derecha). Cada punto es
un gen; en rojo, los diferencialmente expresados según medio de cultivo
(FDR \< 0,1). La línea negra es la regresión lineal.

### Genotipo

``` r
#Genotipo
par(mfrow = c(1,2))
plot(pseudocounts$WildType_P, pseudocounts$Mutant_P, col = ifelse(pseudocounts$DE_G, "red", "blue"), main = "Planctonic", xlab = "Wild Type", ylab = "Mutant", cex.main = 1.3, cex.lab = 1.3, cex.axis = 1.2, las = 01)
abline(lsfit(pseudocounts$WildType_P, pseudocounts$Mutant_P), col = "black")
plot(pseudocounts$WildType_B, pseudocounts$Mutant_B, col = ifelse(pseudocounts$DE_G, "red", "blue"), main = "Biofilm", xlab = "Wild Type", ylab = "Mutant", cex.main = 1.3, cex.lab = 1.3, cex.axis = 1.2, las = 01)
abline(lsfit(pseudocounts$WildType_B, pseudocounts$Mutant_B), col = "black")
```

![](README_files/figure-gfm/plot-genotipo-1.png)<!-- -->

**Figura 4.** Pseudoconteos (log10) en la mutante frente a la silvestre,
en cultivo planctónico (izquierda) y biopelícula (derecha). Cada punto
es un gen; en rojo, el diferencialmente expresado según genotipo (FDR \<
0,1). La línea negra es la regresión lineal.

En estos gráficos, los genes cercanos a la línea tienen niveles de
expresión consistentes entre las dos condiciones comparadas. Los genes
alejados de ella son los que más cambian. La comparación por genotipo
marca como no diferenciales a los genes excluidos por responder al medio
de cultivo.

## Distribución de valores P y FDR

``` r
#Graficar un histograma de Valores P.
par(mfrow = c(1,2))
hist(x = results_culture$PValue, col = "skyblue", border = "blue", main = "Culture", xlab = "P-value", ylab = "Frequency", cex.main = 1.3, cex.lab = 1.3, cex.axis = 1.2)
hist(x = results_genotype$PValue, col = "skyblue", border = "blue", main = "Genotype", xlab = "P-value", ylab = "Frequency", cex.main = 1.3, cex.lab = 1.3, cex.axis = 1.2)
```

![](README_files/figure-gfm/plot-histogramas-1.png)<!-- -->

**Figura 5.** Distribución de los valores P en las comparaciones por
medio de cultivo (izquierda) y por genotipo (derecha).

La proporción de genes con P \< 0,05 es 24.8% para medio de cultivo y
4.8% para genotipo. Si no hubiera diferencias y la prueba estuviera bien
calibrada, se esperaría una distribución aproximadamente uniforme, con
cerca de 5%, por otra parte, una acumulación cerca de cero sugiere que
existen genes con cambios reales.

``` r
#Graficar Valores P vs FDR.
par(mfrow = c(1,2))
plot(results_culture$PValue, results_culture$FDR, col = "blue", main = "Culture", xlab = "P-value", ylab = "FDR", cex.main = 1.3, cex.lab = 1.3, cex.axis = 1.2, las = 01)
plot(results_genotype$PValue, results_genotype$FDR, col = "blue", main = "Genotype", xlab = "P-value", ylab = "FDR", cex.main = 1.3, cex.lab = 1.3, cex.axis = 1.2, las = 01)
```

![](README_files/figure-gfm/plot-fdr-1.png)<!-- -->

**Figura 6.** Relación entre el valor P y el FDR en las comparaciones
por medio de cultivo (izquierda) y por genotipo (derecha). Cada punto es
un gen.

## Discusión

- **No hay réplicas biológicas.** En cada comparación, las dos muestras
  tratadas como réplicas difieren en el otro factor. La variación de ese
  factor se suma a la dispersión y reduce el poder estadístico.
- **La interacción no se evalúa.** El diseño no permite probar si el
  efecto de la biopelícula depende del genotipo.
- **La comparación por genotipo está condicionada.** Los genes que
  responden al medio de cultivo no se evalúan, aunque también podrían
  depender de *Lrs14-like*.

# Conclusiones

- Las cuatro muestras presentaron una calidad alta y homogénea. El
  filtro de PHRED ≥ 20 en el 80% de la lectura mejoró la calidad y
  retuvo más del 92% de las lecturas.
- Se identificaron 163 genes diferencialmente expresados según el medio
  de cultivo y 1 según el genotipo (FDR \< 0,1).
- Estos genes son candidatos a participar en la formación de
  biopelículas o a depender de *Lrs14-like*, sin embargo, dado el nulo
  numero de replicas, se consideran los resultados como exploratorios,
  para confirmarlos se requieren réplicas biológicas, un modelo con
  ambos factores y su interacción, y validación experimental, por
  ejemplo mediante RT-qPCR.
