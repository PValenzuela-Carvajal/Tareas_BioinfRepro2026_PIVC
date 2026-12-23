# Analisis de Expresión Diferencial

**Estudiante:** Pablo Valenzuela-Carvajal

**Curso:** Bioinformática e investigación reproducible para análisis genómicos

**Sesión:** 4.1

**Fecha:** 2026-09-12

---

## 1. Introducción

Se realizó un análisis de expresión diferencial (DE) sobre un subconjunto de datos aleatorios correspondiente a 5.000 sondas de un microarreglo más grande, el cual correspondía a tejido cardíaco de ratones machos de dos genotipos diferentes sometidos a dos condiciones experimentales distintas (machos intactos y machos castrados). El objetivo del trabajo fue evaluar el efecto del genotipo, del tratamiento y su interacción sobre la expresión génica usando el paquete `maanova` con 500 permutaciones y un umbral de FDR de 0,19.

El script utilizado para generar y analizar los datos se encuentra en `./bin/1. Tutorial_DE_MICE.R`

## 2. Materiales y métodos

### 2.1 Datos

- Archivo de expresión: `Illum_data.txt` (matriz completa de 25.697 sondas), del cual se seleccionaron aleatoriamente 5.000 sondas con la función `sample` y fijando la semilla con `set.seed(2026)`. Finalmente se exportó el subconjunto a `./results/subset_data.txt`.
- Anotación: `MouseRef-8_annot_full.txt` (anotación completa de sondas).
- Diseño experimental: `YChrom_design.csv`, con 16 microarreglos distribuidos en 4 grupos experimentales (B.C, B.I, BY.C, BY.I) donde cada grupo tiene 4 réplicas (n = 16)

### 2.2 Flujo de análisis

1. Control de calidad (QC) de sondas: se clasificaron las sondas según `ProbeQuality`. Las sondas "Bad" y "No match" se agruparon como Bad probes y fueron posteriormente eliminadas, luego, el resto de las sondas se consideraron como Good probes. Tras este filtro se retuvieron 4.756 sondas de las 5.000 iniciales (Tabla 1).
2. Normalización: Se realizó una normalización por cuantiles (`preprocessCore::normalize.quantiles`).
3. Filtrado por detección: una sonda se consideró presente si fue detectada (p < 0,04) en al menos el 25 % de las muestras de todos los grupos experimentales (criterio modificado respecto al tutorial original, que usaba 50 % en cualquiera de los grupos).
4. Prueba de expresión diferencial: modelo `~Group` con `maanova::fitmaanova` y `matest` con matriz de contrastes (Geno, Trt, Int, Geno_I, Geno_C, Trt_B, Trt_BY, B.C_BY.I, B.I_BY.C), usando 500 permutaciones y corrección FDR adaptativa de 0,19 como umbral de significancia.
5. Colapso a nivel de gen: un gen se consideró DE solo si todas sus sondas asociadas resultaron significativas (criterio modificado respecto al tutorial original, que usaba "cualquier sonda").
6. Diagramas de Venn con `limma::vennCounts` y `vennDiagram`.
7. Enriquecimiento funcional: con `topGO` (ontología BP, prueba exacta de Fisher, algoritmos *classic* y *elim*).

### 2.3 Tabla 1. Resumen del filtrado

| Etapa | Sondas retenidas |
|---|---|
| Subconjunto inicial | 5.000 |
| Tras filtro de calidad (Good probes) | 4.756 |
| Calidad de sondas (Good / Good**** / Perfect / Perfect*** / Perfect****) | 82 / 19 / 4.481 / 47 / 127 |

---

## 3. Resultados

### 3.1 Control de calidad y normalización

Antes de normalizar los datos se evaluó la calidad de aquellos mediante diagramas de caja de los valores de log2 de intensidad coloreados según la calidad de la sonda. La Figura 1 muestra que las sondas de mala calidad tienden a presentar menores intensidades que las de buena calidad, pero que también son proporcionalmente menos que las de buena calidad.

![Figura 1. Diagramas de caja de datos sin procesar en escala log2 por microarreglo y calidad de sonda. El ancho de las cajas es proporcional al número de sondas.](./results/boxplot_raw_probe_qc.png)

**Figura 1.** Diagramas de caja de datos sin procesar en escala log2 por microarreglo y calidad de sonda. El ancho de las cajas es proporcional al número de sondas.

Posteriormente, la Figura 2 muestra los diagramas de caja según el microarreglo coloreado según el tratamiento, donde el eje x nos indica la posición. Este tipo de gráfico nos permite detectar si existen efectos de la posición dentro del chip, donde podríamos detectar si sistemáticamente hay posiciones que producen mayores o menores intensidades.

![Figura 2. Diagramas de caja de datos en bruto por microarreglo, coloreados según tratamiento.](./results/boxplot_raw_treatment.png)

**Figura 2.** Diagramas de caja de datos en bruto por microarreglo, coloreados según tratamiento.

Finalmente, la Figura 3 presenta los diagramas de dispersión entre microarreglos en escala log2, que nos permite evaluar la homogeneidad global entre muestras antes de la normalización.

![Figura 3. Diagramas de dispersión entre microarreglos de los valores de intensidad cruda en escala log2.](./results/Pairs_scatter_log2.png)

**Figura 3.** Diagramas de dispersión entre microarreglos de los valores de intensidad cruda en escala log2.

Tras la normalización por cuantiles, se aplicó el filtro de detección con un criterio diferente al del tutorial (>25% en todos los grupos vs >50% en cualquier grupo), este filtro lo podríamos considerar como más estricto y esperaríamos a que retuviera un conjunto de sondas que tenga una expresión más consistente entre condiciones.

### 3.2 Expresión diferencial

La Figura 4 muestra las densidades de los valores de *p* para los contrastes Geno, Trt e Int, comparando las cuatro variantes del cálculo. Podemos observar que la distribución de estos valores presenta una clara asimetría hacia los valores cercanos al 0, por lo que podríamos esperar que existiese una señal real de expresión diferencial ya que bajo H0 esperaríamos que los valores de *P* tuvieran una densidad uniforme.

![Figura 4. Densidad de la distribución de los valores p para los contrastes Geno, Trt e Int, comparando las variantes F1 y Fs, tabulares y permutacionales.](./results/P-values%20Hist.png)

**Figura 4.** Densidad de los valores *p*. Ptab: tabular; Pvalperm: permutación; F1: prueba de *F* convencional; Fs: prueba de *F* con contracción de la varianza usando información de múltiples sondas.


### 3.3 Conteo de genes diferencialmente expresados

La Tabla 2 (salida de `vennCounts`) resume el número de genes (colapsados con el criterio "todas las sondas significativas") que resultaron significativos para cada combinación de efectos marginales e interacción.

*Tabla 2. Genes DE por efectos marginales (Geno, Trt, Int)**

| Geno | Trt | Int | Genes |
|:---:|:---:|:---:|:---:|
| 0 | 0 | 0 | 842 |
| 0 | 0 | 1 | 18 |
| 0 | 1 | 0 | 438 |
| 0 | 1 | 1 | 20 |
| 1 | 0 | 0 | 422 |
| 1 | 0 | 1 | 31 |
| 1 | 1 | 0 | 268 |
| 1 | 1 | 1 | 33 |

Trt (castración) es el factor con mayor número de genes exclusivos: 438 genes responden solo al tratamiento de castración, mientras que Geno (genotipo) afecta a 422 genes de forma exclusiva mientras que la interacción Genotipo × Tratamiento afecta a 18 genes exclusivos, y hay 33 genes que responden de forma conjunta a los tres efectos, en total, 102 genes muestran efecto de interacción significativo (18 + 20 + 31 + 33). También podemos observar que 268 responden de forma aditiva al genotipo y al tratamiento, pero aquí consideramos el efecto del tratamiento como el mismo entre genotipos.

La Figura 5 representa gráficamente esta tabla de triple Venn.

![Figura 5. Diagrama de Venn de genes diferencialmente expresados por efectos marginales (Geno, Trt) y de interacción (Int).](./results/vennDiagram_DiffExprs.png)

**Figura 5.** Genes DE por efectos marginales y de interacción.

### 3.4 Interacciones


Dado que el contraste `Int` indica que el efecto de un factor depende del otro, se descompuso la interacción evaluando el efecto del genotipo en cada nivel de tratamiento (Geno_I, Geno_C) y el efecto del tratamiento en cada genotipo (Trt_B, Trt_BY), **restringido a las sondas con FDR.Int ≤ 0,19**.

**Tabla 3. Genes con efecto de interacción, desglosados por genotipo dentro de tratamiento**

| Geno_I | Geno_C | Genes |
|:---:|:---:|:---:|
| 0 | 0 | 0 |
| 0 | 1 | 60 |
| 1 | 0 | 35 |
| 1 | 1 | 18 |

**Tabla 4. Genes con efecto de interacción, desglosados por tratamiento dentro de genotipo**

| Trt_B | Trt_BY | Genes |
|:---:|:---:|:---:|
| 0 | 0 | 0 |
| 0 | 1 | 67 |
| 1 | 0 | 20 |
| 1 | 1 | 26 |

La Figura 6 ilustra ambas descomposiciones de la interacción.

![Figura 6. Diagramas de Venn de genes DE por efectos de interacción, divididos por tratamiento (izquierda) y por genotipo (derecha).](./results/vennDiagram_Int.png)

**Figura 6.** Genes DE por efectos de interacción, divididos por tratamiento (izquierda) y genotipo (derecha).

Efecto del genotipo es dependiente del tratamiento ya que 60 genes muestran diferencia entre genotipos solo en animales castrados (Geno_C), frente a 35 que la muestran solo en intactos (Geno_I). Esto sugiere que la castración revela o amplifica diferencias genotípicas en la expresión cardíaca mientras que el efecto del tratamiento también es dependiente del genotipo ya que 67 genes responden a la castración solo en el genotipo BY, frente a 20 que responden solo en B. Es decir, el genotipo BY es más sensible a la castración que el genotipo B, y 26 genes responden en ambos genotipos.

### 3.5 Análisis funcional (topGO)

La Tabla 5 muestra los 20 términos GO (BP) más enriquecidos entre los genes con efecto de interacción significativo (FDR.Int ≤ 0,19), ordenados por el algoritmo *elim*.

**Tabla 5. Términos GO enriquecidos (top 20, ontología BP)**

| GO.ID      | Term                                         | Annotated | Significant | Expected | Rank in Fisher.classic | Fisher.classic | Fisher.elim |
|------------|----------------------------------------------|----------:|------------:|---------:|-----------------------:|---------------:|------------:|
| GO:0001541 | ovarian follicle development                 | 8         | 4           | 0.39     | 2                      | 0.00032        | 0.00032     |
| GO:0042633 | hair cycle                                   | 17        | 5           | 0.83     | 12                     | 0.00098        | 0.00098     |
| GO:0048641 | regulation of skeletal muscle tissue dev...  | 5         | 3           | 0.24     | 15                     | 0.00106        | 0.00106     |
| GO:0051384 | response to glucocorticoid                   | 12        | 4           | 0.59     | 25                     | 0.00197        | 0.00197     |
| GO:0060253 | negative regulation of glial cell prolif...  | 6         | 3           | 0.29     | 27                     | 0.00204        | 0.00204     |
| GO:0031325 | positive regulation of cellular metaboli...  | 444       | 34          | 21.71    | 31                     | 0.00243        | 0.00243     |
| GO:0046632 | alpha-beta T cell differentiation            | 13        | 4           | 0.64     | 32                     | 0.00274        | 0.00274     |
| GO:0042752 | regulation of circadian rhythm               | 21        | 5           | 1.03     | 33                     | 0.00275        | 0.00275     |
| GO:0051881 | regulation of mitochondrial membrane pot...  | 7         | 3           | 0.34     | 36                     | 0.00344        | 0.00344     |
| GO:0010665 | regulation of cardiac muscle cell apopto...  | 15        | 4           | 0.73     | 42                     | 0.00484        | 0.00484     |
| GO:0044093 | positive regulation of molecular functio...  | 210       | 19          | 10.27    | 45                     | 0.00489        | 0.00489     |
| GO:0046326 | positive regulation of glucose import        | 8         | 3           | 0.39     | 47                     | 0.00531        | 0.00531     |
| GO:0046628 | positive regulation of insulin receptor ...  | 8         | 3           | 0.39     | 48                     | 0.00531        | 0.00531     |
| GO:0097191 | extrinsic apoptotic signaling pathway        | 35        | 6           | 1.71     | 52                     | 0.00600        | 0.00600     |
| GO:0030154 | cell differentiation                         | 508       | 40          | 24.84    | 5                      | 0.00042        | 0.00754     |
| GO:0002931 | response to ischemia                         | 9         | 3           | 0.44     | 58                     | 0.00768        | 0.00768     |
| GO:0090398 | cellular senescence                          | 9         | 3           | 0.44     | 59                     | 0.00768        | 0.00768     |
| GO:2000378 | negative regulation of reactive oxygen s...  | 9         | 3           | 0.44     | 60                     | 0.00768        | 0.00768     |
| GO:0001654 | eye development                              | 38        | 6           | 1.86     | 66                     | 0.00906        | 0.00906     |
| GO:0009636 | response to toxic substance                  | 18        | 4           | 0.88     | 70                     | 0.00969        | 0.00969     |

La tabla completa se encuentra en `./results/GO_BP_Table.csv`.
## 4. Discusión

El análisis confirma que la castración es el factor que induce el mayor número de cambios en la expresión génica cardíaca (438 genes exclusivos), seguido del genotipo (422 genes exclusivos), lo que es consistente con el papel que tienen las hormonas en la fisiología cardíaca. Respecto a los criterios modificados, el filtro de detección más estricto y el colapso génico con criterio "todas las sondas" reducen el número de genes reportados pero aumentan la consistencia de la evidencia. Como limitaciones, el análisis se restringe a 5.000 sondas arbitrarias y a 4 réplicas por grupo, por lo que los términos GO enriquecidos y los conteos absolutos no son representativos del estudio completo y deben interpretarse con cautela.

## 5. Conclusión

El tratamiento (castración) y el genotipo del cromosoma Y tienen efectos sobre la expresión génica en cardiomiocitos de ratón, afectando a cientos de genes cada uno, además, existe una interacción Genotipo × Tratamiento significativa que afecta a un centenar de genes, con dos patrones: (i) la castración revela diferencias genotípicas que no se observan en intactos, y (ii) el genotipo BY es más sensible a la castración que el genotipo B. Por último, el tutorial cumple su objetivo: introduce de forma completa y comprensible las técnicas de análisis de expresión diferencial en microarreglos, desde los datos crudos hasta la interpretación funcional, usando un caso de estudio real y bien diseñado.