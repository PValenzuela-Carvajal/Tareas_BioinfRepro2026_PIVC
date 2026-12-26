# Predicción del complejo GRB2-inhibidor

**Estudiante:** Pablo Valenzuela-Carvajal

**Curso:** Bioinformática e investigación reproducible para análisis genómicos

**Sesión:** 3.3

**Fecha:** 2026-07-12

## 1. Predicción del complejo GRB2-inhibidor utilizando Boltz-2

La proteína adaptadora GRB2 es una proteína multidominio involucrada en numerosas cascadas de señalización celular.

Prediga, utilizando Boltz-2 (<http://build.nvidia.com/mit/boltz2>), la estructura del complejo GRB2-inhibidor:

Inhibidor: ácido (4-{(10R,11E,14S,18S)-18-(2-amino-2-oxoetil)-14-[(naftalen-1-il)metil]-8,17,20-trioxo-7,16,19-triazaspiro[5.14]icos-11-en-10-il}fenil)acético.

Utilice los siguientes datos:

- Código CCD del inhibidor: ZLY.
- Proteína: GRB2.
- Código UniProt de GRB2: P62993.

Responda:

**a)** Copie una captura de imagen de la predicción (5 pt).

![Predicción del complejo GRB2-inhibidor (ZLY) con Boltz-2](./capturas/Boltz.png)

**Figura 1.** Complejo GRB2-inhibidor predicho con Boltz-2. La proteína se muestra en cintas y el inhibidor ZLY en barras (naranja).

**b)** Explique brevemente si la predicción del complejo proteína-inhibidor es confiable, basándose en el test de distancias locales (pLDDT) y en la probabilidad de unión (*affinity likelihood*) (2,5 pt).

El complejo predicho tiene un pLDDT de 81, que corresponde a un rango de confianza alta (70-90), por lo que la estructura del complejo, incluida la posición del inhibidor, puede considerarse confiable. En cambio, la probabilidad de unión (affinity likelihood) es de 0,49, cercana a un umbral de 0.5, por lo que el modelo no puede afirmar con confianza que la molécula se una a la proteina GRB2, ya que para un ligando esperaríamos valores altos de probabilidad de union, por lo que la predicción estructural es confiable, pero la predicción de unión es ambigua y requeriría validación adicional.

---

## 2. Predicción de la estructura de GRB2 utilizando AlphaFold 3

Prediga, utilizando el servidor de **AlphaFold 3** (<http://alphafoldserver.com/>), solamente la estructura de GRB2.

Recuerde que el servidor tiene capacidad limitada para el modelado de algunos ligandos, por lo que no es posible modelar la estructura del inhibidor.

Responda:

**a)** Copie una captura de imagen de la predicción de AlphaFold 3 (5 pt).

![Estructura de GRB2 predicha con AlphaFold 3](./capturas/Alpha_Fold.png)

**Figura 2.** Estructura de GRB2 predicha con AlphaFold 3, coloreada por pLDDT (azul: confianza alta; celeste, amarillo y naranja: confianza decreciente).

**b)** Explique brevemente si los algoritmos de AlphaFold 3 y Boltz-2 predicen modelos confiables y similares para toda la estructura de la proteína. Fundamente su respuesta utilizando los parámetros pLDDT y PAE de AlphaFold 3 y pLDDT de Boltz-2 (1,5 pt).

AlphaFold 3 predice la proteina con un pLDDT alto (en promedio, >85), con una confianza alta en la mayor parte de la secuencia salvo en los extremos y en algunas regiones cortas, que podrían corresponder a regiones flexibles ya que presentan pLDDT bajo. Boltz-2 tambien muestra una confianza alta, con valores bajos en los extremos y en una region candidata a ser flexible, en este sentido ambos algoritmos coinciden, por lo que la confianza a nivel local es alta.

![Mapa de PAE de AlphaFold 3 para GRB2](./capturas/PAE.png)

**Figura 3.** Mapa de error de posición esperado (PAE, en Å) de la predicción de AlphaFold 3 para GRB2. Verde oscuro indica error bajo y verde claro, error alto.

Sin embargo, el PAE de AlphaFold 3 muestra que la confianza no es uniforme en toda la proteína. En el mapa de calor se distinguen dos bloques compactos sobre la diagonal, que corresponden a regiones bien definidas internamente, con error bajo, donde fuera de esos bloques, en cambio, el error es alto, por lo que cada región está bien predicha, pero no se sabe con confianza cómo están orientadas una respecto de la otra.

**c)** Considerando la estructura y la calidad de la predicción del sitio de unión del inhibidor en GRB2 predicho por Boltz-2, y la confiabilidad de la predicción de esa región en la estructura de GRB2 obtenida mediante AlphaFold 3, ¿es ese sitio una región estructuralmente confiable para la unión del inhibidor a GRB2? (1 pt).

En el modelo de Boltz-2, el inhibidor interactúa aproximadamente con los residuos Arg67, Arg86, Ser88, Glu89, Ser90, His107, Lys109, Leu111, Phe119, Leu120 y Trp121, mediante puentes de hidrógeno e interacciones cation-π (Arg67 y Trp121). Todos estos residuos tienen un pLDDT mayor a 79, es decir, el sitio se predice con confianza alta. Por otra parte, en AlphaFold 3, esos mismos residuos también se predicen con alta confianza (pLDDT mayores a 85) y con un PAE bajo entre ellos, lo que indica que forman una región bien definida, entonces podríamos considerar al sitio como una región estructuralmente confiable para la unión del inhibidor. Sin embargo, la probabilidad de unión predicha por Boltz-2 es de 0,49, es decir, ambigua, y AlphaFold 3 se predijo sin el ligando, por lo que solo respalda la estructura de la región y no la posición del inhibidor.