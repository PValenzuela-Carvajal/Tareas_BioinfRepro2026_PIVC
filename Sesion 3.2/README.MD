# Informe de genómica del cáncer

**Estudiante:** Pablo Valenzuela-Carvajal

**Profesores:** Dr. Ricardo Verdugo y Dr. Luis Zapata 

**Curso:** Bioinformática e investigación reproducible para análisis genómicos

**Sesión:** 3.2

**Fecha:** 2026-27-11


## Resultados

Las figuras se pueden encontrar en el Anexo.

**Pregunta 0.1 ¿Por qué la pureza (fracción de células tumorales) de las muestras M es tan baja, y en algunos casos 0? ¿Qué esperas encontrar en el VCF de una muestra M con 0 % de tumor?**

Las muestras M son la pieza de mastectomía tomada después del tratamiento preoperatorio (quimioterapia + radioterapia). Desde un punto de vista biológico, el tratamiento eliminó células tumorales debido a esto la pureza cae en todos los pacientes. PAC01 pasa de 0,34 a 0,05, PAC05 de 0,21 a 0,04 y PAC06 de 0,12 a 0,00. La pureza es la fracción de células tumorales en el tejido secuenciado. Tras el tratamiento, la zona donde se ubica el tumor se llena de otros tipos de células, donde ese material diluye el resto de células cancerosas que sobreviven al tratamiento y de ahí que la pureza baja en M.

**Pregunta 1.1. En la primera variante, ¿cuántas lecturas apoyan el alelo alternativo en el tumor y cuántas en el normal? ¿Por qué es importante que el normal tenga casi 0 lecturas alternativas?**

La primera variante del VCF (chr1:1315521 G>A en INTS11, missense), donde podemos inspeccionar las columnas NORMAL y TUMOR para responder lo solicitado. La columna tumor (0/1:184,5:189:0.026) tiene 5 lecturas ALT de 189 (184 REF + 5 ALT), con VAF = 5/189 ≈ 0,026. Para la columna Normal (0/0:125,0:125:0.000): hay 0 lecturas ALT de 125, con genotipo 0/0 y VAF = 0. 

Es importante que el normal tenga casi 0 lecturas alternativas porque el normal (sangre del mismo paciente) representa su ADN autosómico y actúa como control. En la primera variante (chr1:1315521 G>A, INTS11), el tumor presenta 5 lecturas alternativas de 189, mientras que el normal tiene 0 de 125. Esto indica que el cambio está presente solo en el tumor y, por tanto, es una mutación somática. Si el normal también mostrara lecturas alternativas, la variante podría ser germinal o un artefacto técnico.


**Pregunta 1.2. Si una mutación clonal y heterocigota está en un tumor diploide con pureza p su VAF esperada es p/2 Con la pureza patológica de D (0,207), ¿qué VAF esperarías? ¿Coincide con el histograma?**

Con una pureza de 0.207, esperaríamos una VAF de aproximadamente 0.10, en este sentido, la mediana de VAF observada es 0,139 y la mayor parte de la distribución queda por encima de 0,10, con una cola hasta ≈ 0,3–0,45, lo que se podría considerar como desviaciones pequeñas respecto a lo esperado.

**Pregunta 1.3. ¿Por qué la muestra M tiene casi todas sus variantes con VAF < 0,1? Plantea al menos dos explicaciones: una biológica y una técnica.**

En la Fig. 1B, la muestra M (azul) se concentra en VAF ≈ 0,02–0,08, con la mediana en 0,058, por lo que podemos observar de M que su histograma es mucho más estrecho y presenta en su mayoría, valores bajo 0,1 

Desde un punto de vista biológico, La VAF de una mutación clonal heterocigota es p/2, en este caso, la pureza de PAC05 cae de 0,207 en D a 0,040 en M, así que la VAF esperada baja de ≈ 0,10 a ≈ 0,02, lo que podría ocurrir debido a que el tratamiento preoperatorio (quimioterapia + radioterapia) eliminó la mayoría de las células tumorales, y las que sobreviven quedan diluidas entre el resto de células, por lo que las mutaciones que persisten están en pocas células, por lo que casi todas aparecen con VAF baja aunque sean clonales en el tumor residual.

Desde un punto de vista técnico, existe un límite en el poder de detección, ya que con VAF ≈ 0,02–0,03, hay que tener mucha profundidad para ver ≥ 3 lecturas ALT. Con más profundidad, el llamador puede detectar VAF más bajas, por eso M se llena de variantes de VAF baja, que en D no se habrían llamado, debido a un aumento en la profundidad de cobertura como se observa en la Figura A1.


**Pregunta 2.1. ¿TP53 persiste en la muestra residual de PAC05? ¿Cuántas lecturas la apoyan y qué tan convincente es esa evidencia?**

TP53 persiste en M con 14 lecturas alternativas de 217, frente a 22 de 92 en D. Esto está de lo que podríamos considerar como ruido técnico y es compatible con el descenso de pureza tras el tratamiento, lo que apoya la persistencia del clon tumoral original.

**Pregunta 2.2. En la Fig. 2B, ¿qué pacientes muestran una persistencia por encima del ruido de fondo que definen las muestras con 0 % de tumor? ¿Por qué PAC05 es tan distinto?**

Las muestras M con 0 % de tumor (PAC02, PAC06 y PAC07) permiten estimar el ruido de fondo, en ellas, entre el 1,8 % y el 7,4 % de las mutaciones detectadas en el diagnóstico (D) presentan al menos tres lecturas alternativas en la muestra de cirugía (M), a pesar de que no hay tumor. Cualquier valor dentro de ese rango no puede distinguirse de ruido técnico.

Al comparar la cohorte, solo PAC05 supera claramente ese umbral, con un 53,5 % de sus mutaciones de D persistiendo en M. PAC04 (9,2 %) queda apenas por encima del techo del ruido, por lo que su persistencia es dudosa, mientras que el resto de pacientes (PAC01, PAC02, PAC03, PAC06, PAC07 y PAC08) se mantiene dentro del rango del ruido y no permite afirmar persistencia.

PAC05 destaca aunque su pureza patológica en M (≈ 4 %) es similar a la de PAC01 y PAC04, de modo que esta no explica la diferencia, por lo que probable que la pureza tumoral, que es una estimación visual de un bloque de células y no del ADN secuenciado, subestime el contenido tumoral real, ya que la mediana de VAF en M (≈ 0,06) correspondería a una pureza cercana al 11 %. A ello se suma la alta profundidad de secuenciación en M, que aumenta la capacidad de detectar VAF bajas. Por último, es importante destacar que el clon original sí persiste en PAC05, ya que el driver TP53 se mantiene en M con 14 lecturas alternativas de 217, frente a 22 de 92 en D, por lo que PAC05 es el único caso con persistencia clonal inequívoca.

**Pregunta 2.3. Las muestras M con 0 % de tumor tienen igualmente entre 106 y 188 variantes “somáticas” llamadas. ¿Qué son? ¿Qué consecuencia tiene esto al interpretar mutaciones “privadas de M” como evolución clonal?**

Entre sus posibles orígenes se encuentran los errores de secuenciación y de PCR, los artefactos de preparación del ADN, los errores de alineamiento en regiones difíciles y la alta profundidad de M, que permite al llamador aceptar señales muy débiles, en menor medida, también pueden corresponder a mutaciones somáticas reales del tejido normal que el normal sanguíneo no comparte. Que el VCF sea de alta confianza (PASS y confirmado por al menos dos llamadores) no garantiza que las variantes sean reales.

Esto tiene una consecuencia directa para la interpretación de las 366 variantes llamadas solo en M en PAC05. Aunque podrían leerse como mutaciones adquiridas tras el tratamiento, las M sin tumor generan también cientos de variantes, de modo que una parte de las privadas de M puede ser ruido. Para considerarlas evolución clonal deben compararse con el nivel de ruido de las M con 0 % de tumor, exigir un mínimo de lecturas alternativas y una VAF superior al ruido. 

**Pregunta 3.1. El umbral de TMB alto aprobado por la FDA para pembrolizumab, de forma agnóstica al tumor, es ≥ 10 mut/Mb (medido con el panel FoundationOne CDx). ¿Alguno de estos tumores lo alcanza? ¿Por qué no es trivial comparar una TMB de WES con una de panel?**

Ninguno de los ocho tumores alcanza el umbral de ≥ 10 mut/Mb, ya que las TMB del diagnóstico va de 0,79 mut/Mb (PAC07) a 3,79 mut/Mb (PAC05), que es el valor más alto de la cohorte. Todas son, por tanto, TMB baja.

Comparar una TMB de WES con la de un panel no es trivial por varias razones. El WES se calcula sobre unos 50 Mb de exoma, mientras que el panel FoundationOne CDx cubre cerca de 0,8 Mb, de modo que el panel tiene mucha más varianza cuando hay pocas mutaciones. Los genes del panel están además enriquecidos en genes del cáncer, por lo que no son una muestra representativa del exoma. 


**Pregunta 3.2. ¿Qué tipo de sustitución domina entre las variantes de VAF baja? Las muestras son tejido fijado en formalina e incluido en parafina (FFPE), y la formalina desamina citosinas. ¿Qué sugiere esto?**

Entre las variantes de VAF baja domina la sustitución C>T la cual representa el 82 % con VAF < 0,05 y el 80 % entre 0,05 y 0,1, frente al 59 % entre 0,1 y 0,2 y el 50 % con VAF > 0,2. Esto sugiere que una parte importante de las variantes de VAF baja son artefactos de la fijación en formalina (FFPE), porque la desaminación de citosinas genera justamente cambios C>T al azar, lo que produce VAF bajas.


**Pregunta 3.3. Al filtrar por VAF ≥ 0,1, ¿qué firmas ganan peso? (SBS2/SBS13 = APOBEC; SBS1/SBS5 = “reloj”; SBS3 = déficit de recombinación homóloga; SBS30 se parece al daño por desaminación.) ¿Qué cambia en la interpretación?**

Según la Fig. 3C, al filtrar por VAF ≥ 0,1 ganan peso las firmas APOBEC (SBS2 y SBS13), que pasan de aproximadamente el 28 % al 42 % del total en la cohorte, mientras que pierden peso SBS1 y SBS30, esta última parecida al daño por desaminación. SBS5 baja ligeramente y SBS3 se mantiene baja y con un intervalo muy amplio. La interpretación cambia porque las variantes de VAF baja diluyen la señal con artefactos con ruido. Al quedarnos con las variantes más clonales aparece la señal biológica del tumor, dominada por la actividad de APOBEC. Para PAC05, el ajuste con todas sus mutaciones ya muestra ese predominio de SBS13 (~42 %) y SBS2 (~31 %).


**Pregunta 3.4. Compara los intervalos de PAC05 (~630 SNV) con los de la cohorte. ¿Podrías afirmar que PAC05 tiene un déficit de recombinación homóloga (SBS3) con estos datos? ¿Qué dato adicional (por ejemplo, WGS, firmas de indels o de reordenamientos, o mutaciones en BRCA1/2) lo permitiría?**

PAC05, presenta 630 SNV donde la contribución de SBS3 es muy baja y su intervalo de confianza incluye el cero, y en la cohorte con VAF ≥ 0,1 es de ~12 % con un intervalo muy amplio. Con estos datos no se puede afirmar un déficit de recombinación homóloga ya que con pocas mutaciones la atribución a firmas es muy incierta y SBS3 se confunde fácilmente con ruido o con otras firmas. Para afirmarlo harían falta datos adicionales como por ejemplo, WGS QUE aportaría muchas más mutaciones y permitiría ajustar SBS3 con mayor precisión


**Pregunta 3.5. En PAC01, TP53 está en un segmento con CN mayor = 3 y CN menor = 0, es decir, con pérdida de heterocigosidad (LOH). Si todas las copias portan la mutación (m=3), ¿cuál es la CCF? ¿Y con m=1? ¿Qué valor es biológicamente coherente? Repite el cálculo con la pureza patológica: ¿cuán sensible es la CCF a la pureza?**

La CCF se calcula como VAF · (p · CN + 2 · (1 − p)) / (p · m). En PAC05, TP53 tiene VAF = 0,237 y está en un segmento con CN total 1, mayor 1 y menor 0, es decir, con pérdida de heterocigosidad, Como el alelo mayor tiene una sola copia, el número máximo de copias mutadas es m = 1. Con la pureza de Sequenza (0,17) la CCF resulta ≈ 2,5, y con la pureza patológica (0,207) ≈ 2,05. Ambos valores son biológicamente imposibles, porque una CCF no puede superar 1 y TP53 es un evento clonal (truncal). Para que la CCF fuera 1 haría falta una pureza ≈ 0,38. La CCF es, por tanto, muy sensible a la pureza (y al número de copias asignado) ya que pasar de 0,17 a 0,21 reduce la CCF de 2,5 a 2,0. 


**Pregunta 3.6. ¿Por qué el perfil de M es casi plano (diploide)? ¿Significa que el tumor residual perdió las alteraciones de número de copias?**

El perfil de M es casi plano (diploide) porque la pureza de M es muy baja (≈ 4 % por patología y 0,12 según Sequenza), de modo que la señal de ganancias y pérdidas del tumor queda diluida por el ADN normal y Sequenza no puede resolver los segmentos, lo que no significa que el tumor residual haya perdido sus alteraciones de número de copias, solo que no se detectan con tan poco tumor. De hecho, en M aún se distinguen algunas alteraciones, como la ganancia en 1 y en 5, mientras que en D se ven pérdidas generalizadas y ganancias más marcadas.


**Pregunta 3.7. El WES captura ~1–2 % del genoma. ¿Por qué Manta detecta tan pocas SV en estos exomas, y qué tecnología usarías para caracterizarlas (WGS, lecturas largas)? Las fusiones de Arriba vienen del ARN: ¿qué evidencia mínima pedirías para considerar una fusión real y “accionable” (por ejemplo, NTRK)?**

Manta detecta pocas variantes estructurales porque el WES captura solo ~1–2 % del genoma, Los puntos de rotura de los reordenamientos suelen caer en regiones intrónicas o intergénicas que no se capturan, y por eso hay pocas lecturas que los crucen. Para caracterizarlas se usaría WGS y, para resolver regiones complejas o repetitivas, secuenciación de lecturas largas (PacBio u Oxford Nanopore).

En cuanto a las fusiones de Arriba, que se detectan en el ARN, en PAC05 no aparece ninguna de alta confianza en la tabla. Para considerar una fusión real y accionable (por ejemplo, de NTRK) pediría varias lecturas partidas (split reads) y ausencia de artefactos (read-through, genes homólogos), además de confirmación con un método independiente (RT-PCR o un panel validado).

**Pregunta 3.8 (MSI). En estos datos no se ejecutó ningún algoritmo de MSI (por ejemplo, MSIsensor). ¿Qué esperarías encontrar en un tumor con inestabilidad de microsatélites (dMMR/MSI-H) en cuanto a indels en homopolímeros, TMB y firmas (SBS6/15/26/44)? La MSI es rara en mama (<1–2 %). ¿Qué prueba clínica pedirías (IHQ de MLH1/MSH2/MSH6/PMS2, PCR o NGS)?**

En un tumor con inestabilidad de microsatélites (dMMR/MSI-H), el sistema de reparación de errores de apareamiento no funciona, y los errores de la polimerasa en secuencias repetitivas no se corrigen. Por eso esperaría encontrar:

- **Indels en homopolímeros y microsatélites.** Sería la señal más característica, con muchas inserciones y deleciones de una base en tractos de A o T y en repeticiones cortas, que causan desplazamientos del marco de lectura. Estas indels también afectan a genes con repeticiones codificantes.
- **TMB alta.** La falta de reparación acumula mutaciones, así que esperaría una TMB claramente más alta que la de estos tumores (0,79–3,79 mut/Mb), y en muchos casos por encima del umbral de 10 mut/Mb.
- **Firmas de dMMR.** Contribuciones relevantes de SBS6, SBS15, SBS26 y SBS44, que son las firmas COSMIC asociadas al déficit de reparación de apareamientos. Estas firmas no estaban entre las ajustadas en la práctica (SBS1, 2, 13, 3, 5, 8, 18, 30 y 31), así que habría que incluirlas en el modelo.

La MSI es rara en cáncer de mama, por lo que, sin sospecha previa, la probabilidad a priori es baja. En estos ocho casos, la TMB baja y la ausencia de esas firmas no sugieren MSI, aunque sin ejecutar un algoritmo como MSIsensor no se puede descartar formalmente. Pediría como primera prueba la **inmunohistoquímica de MLH1, MSH2, MSH6 y PMS2**, porque es rápida, barata y está disponible en la mayoría de los laboratorios de patología. 

**Pregunta 4.1. La CYT baja de D a M en casi todos los pacientes. ¿Es “inmunosupresión por el tratamiento”? Mira EPCAM y COL1A1: ¿cómo cambia la composición del tejido? ¿Qué método usarías para separar composición de estado celular (deconvolución, scRNA-seq, transcriptómica espacial)?**

La actividad citolítica (CYT) baja de D a M en casi todos los pacientes (en PAC05 pasa de 6,74 a 0,65 y el IFN-γ de 5,09 a 2,86; PAC07 es la excepción, con un ligero aumento). Esto no demuestra inmunosupresión por el tratamiento, porque la composición del tejido cambia a la vez. EPCAM, marcador epitelial, cae en todos los pacientes (PAC05: 3,47 → 2,46; PAC02: 4,04 → 0,30), y COL1A1, marcador de estroma y fibrosis, sube en casi todos (PAC05: 10,29 → 10,60; PAC06: 8,28 → 10,59). El tejido residual tiene menos tumor y más estroma, y también menos linfocitos (el sTIL de PAC05 baja de 15 a 5).

Como el ARN es de tejido completo, una CYT más baja puede deberse solo a que hay menos células inmunes por unidad de tejido, no a que cada linfocito esté menos activo. Para separar composición de estado celular usaría primero una deconvolución de los datos de ARN existentes y normalizaría la CYT por la cantidad de células inmunes.

**Pregunta 4.2. Con n = 6 pacientes con ARN, ¿puedes concluir algo sobre respondedores vs no respondedores? ¿Qué tamaño muestral necesitarías?**

Con seis pacientes con ARN, tres respondedores y tres no respondedores, no se puede concluir nada. Los valores de CYT en D se solapan entre grupos (no respondedores: 2,33, 6,74 y 1,00; respondedores: 5,51, 2,01 y 1,11), y además los pacientes difieren en subtipo (HER2+, HR+ y TNBC), lo que confunde cualquier comparación. Con n = 3 por grupo no hay potencia estadística y una diferencia aparente puede deberse al azar.

El tamaño muestral necesario para detectar una diferencia que no se deba al azar depende del tamaño del efecto, de la varianza, de la potencia deseada y del error tipo I (α). Si el efecto fuera grande y la varianza baja, bastaría un tamaño muestral pequeño para una potencia y un α determinados. Con n = 6 (3 respondedores y 3 no respondedores) no se puede concluir nada: la muestra es insuficiente y su potencia es muy baja, de modo que solo se detectarían efectos enormes, y cualquier diferencia observada podría deberse al azar. En la práctica, con corrección por comparaciones múltiples (muchos genes) y ajuste por subtipo, harían falta decenas de pacientes por grupo.


**Pregunta 4.3. Casi ningún clonotipo se comparte entre T0 y T3. ¿Es recambio biológico del repertorio o submuestreo (cientos de moléculas frente a ~10⁸ clonotipos en una persona)? ¿Cómo lo distinguirías: más profundidad, réplicas técnicas o comparación con sangre? ¿Qué indicaría que los clones dominantes de T3 fueran nuevos o preexistentes? ¿Puedes saber si un clon expandido reconoce un antígeno tumoral? ¿Qué falta: la cadena α, la especificidad, el HLA, datos funcionales?**

En PAC05 solo se comparte 1 clonotipo entre T0 y T3, frente a 48 exclusivos de T0 y 46 exclusivos de T3. Esto es compatible con submuestreo: se secuenciaron entre 224 y 364 moléculas de un repertorio de ~10⁸ clonotipos, de modo que, incluso con un repertorio estable, el solapamiento esperado es casi nulo. Además, la fracción ocupada por los 10 clones principales apenas cambia (0,086 → 0,089), lo que no apunta a una expansión clonal. Para distinguir recambio de submuestreo usaría más profundidad, réplicas técnicas de la misma muestra (si dos réplicas solapan poco, el problema es el muestreo) y la comparación con sangre periférica. Un clon dominante de T3 sería preexistente si se detecta, aunque sea a baja frecuencia, en T0, en T1 o en sangre, y nuevo si no aparece pese a una secuenciación profunda de esas muestras.

Que un clon esté expandido no demuestra que reconozca un antígeno tumoral. Faltan la cadena α (para el receptor completo, por ejemplo con secuenciación de célula única), el HLA del paciente, la especificidad y datos funcionales (tetrámeros, ELISpot o expresión del TCR con los péptidos candidatos).


**5.1 (Observación vs estimación). Clasifica estas afirmaciones como observación, estimación, hipótesis o implicación clínica: (a) “M tiene 142 variantes llamadas”; (b) “TP53 es clonal en D”; (c) “el tumor residual desciende del clon fundador”; (d) “PAC01 podría beneficiarse de inmunoterapia”.**

(a) Observación 
(b) Estimación
(c) Hipótesis
(d) Implicación clínica

**5.2 (Biomarcadores de inmunoterapia). En TNBC temprano de alto riesgo, pembrolizumab neoadyuvante con quimioterapia (KEYNOTE-522) se usa sin exigir PD-L1, TMB ni MSI. En TNBC metastásico de primera línea (KEYNOTE-355), se exige PD-L1 CPS ≥ 10 (22C3). ¿Qué tres biomarcadores evaluarías en PAC05 si recayera, y qué umbral usaría cada uno? ¿Por qué una TMB baja no excluye el beneficio?**

Si PAC05 (HR+) recayera, primero volvería a biopsiar para confirmar el subtipo, porque los biomarcadores dependen de él. Evaluaría tres:

- **PD-L1 (CPS ≥ 10, ensayo 22C3)**, que es el criterio de KEYNOTE-355 en TNBC metastásico.
- **TMB ≥ 10 mut/Mb**, el umbral agnóstico de la FDA (medido con FoundationOne CDx). La de PAC05 es 3,79 mut/Mb, por debajo del umbral.
- **MSI-H/dMMR**, presente o ausente, también indicación agnóstica de pembrolizumab. Aquí no se evaluó.

Una TMB baja no excluye el beneficio porque es un indicador imperfecto del número de neoantígenos eficaces. En TNBC temprano el beneficio de pembrolizumab se observa sin exigir TMB y depende también de la infiltración linfocitaria, la presentación de antígenos (HLA, B2M) y la calidad (clonalidad) de los neoantígenos. La quimioterapia, además, libera antígenos y favorece la respuesta.

**5.3 (Vacunas de neoantígenos y CAR-T). Con la TMB de PAC05, ¿cuántos neoantígenos candidatos esperarías, en orden de magnitud? ¿Por qué conviene priorizar mutaciones clonales y persistentes (como TP53) para una vacuna personalizada? ¿Por qué CAR-T ha funcionado en neoplasias hematológicas (CD19, BCMA) y no aún en cáncer de mama?**

En PAC05 hay unas 193 mutaciones no sinónimas (en PAC01, 115), como solo una pequeña fracción (del orden del 1–10 %) genera péptidos que se unen al HLA, esperaría del orden de 10 candidatos predichos y pocos (0–5) realmente inmunogénicos. Conviene priorizar mutaciones clonales y persistentes, como TP53, porque están en todas las células tumorales y siguen presentes tras el tratamiento (TP53 persiste en M con 14/217 lecturas). 

CAR-T funciona en neoplasias hematológicas porque CD19 y BCMA son antígenos de superficie homogéneos del linaje, y la toxicidad por perder células B normales es tolerable. En cáncer de mama faltan antígenos de superficie específicos del tumor (los compartidos con tejido normal causan toxicidad), la expresión es heterogénea, y el microambiente inmunosupresor, la barrera del estroma y el agotamiento de los linfocitos limitan la infiltración y la persistencia.


**5.4 (Conclusión y validación). Redacta en tres líneas una conclusión molecular sobre PAC05 y propón un experimento o dato adicional que podría cambiarla (por ejemplo, secuenciación profunda dirigida de M, ctDNA, WGS o la prueba de PD-L1).**

PAC05 es un tumor HR+ sin respuesta patológica completa, con TMB baja (3,79 mut/Mb), un driver TP53 clonal con pérdida de heterocigosidad y firmas mutacionales dominadas por APOBEC. El tumor residual tiene muy baja pureza, pero conserva el clon fundador (TP53 persiste en M) y el microambiente inmune se diluye (CYT 6,74 → 0,65; sTIL 15 → 5) sin expansión clonal T aparente.

Para ponerlo a prueba haría una secuenciación profunda dirigida de M (o de ADN tumoral circulante) sobre las mutaciones clonales de D, para confirmar la persistencia y detectar posible evolución, y completaría el perfil con PD-L1 y MSI. Si el clon de TP53 desapareciera, o si apareciesen clones nuevos, cambiaría la interpretación de la enfermedad residual.

## Anexo


![Resultado ejercicio 2](./figuras/Fig1_QC_VAF_PAC05.png)

Figura 1. Distribución de la VAF en PAC05 en el diagnóstico, D, y la cirugía, M. A. VAF frente a profundidad. B. Histograma de VAF: en D se centra en ≈ 0,1–0,2 y en M queda por debajo de 0,1.


![Resultado ejercicio 2](./figuras/Fig2_persistencia_D_vs_M.png)

Figura 2. Persistencia de mutaciones tras el tratamiento. A. VAF en D frente a VAF en M en PAC05, con TP53 señalado. B. Mutaciones de D con ≥ 3 lecturas alternativas en M frente a la pureza de M, en toda la cohorte. C. Potencia de detección según pureza y profundidad.

![Resultado ejercicio 2](./figuras/Fig3_TMB_espectro_firmas.png)

Figura 3. Espectro y firmas mutacionales. A. Espectro SBS96 de la cohorte con VAF ≥ 0,1. B. Tipos de sustitución según la VAF. C. Atribución a firmas con IC 95 %. D. TMB por paciente y umbral de 10 mut/Mb.

![Resultado ejercicio 2](./figuras/Fig4_CNV_CCF_PAC05.png)

Figura 4. A. Número de copias alelo-específico en PAC05, en D y M, estimado con Sequenza. B. Distribución de la CCF en D, truncada en 1,5.

![Resultado ejercicio 2](./figuras/Fig5_firmas_inmunes.png)

Figura 5. A. Cambio de D a M de CYT, IFN-γ, CD8A, PTPRC, EPCAM y COL1A1. B. Respondedores frente a no respondedores en D. C. Mapa de calor de genes inmunes y de linaje.

![Resultado ejercicio 2](./figuras/Fig6_TCR.png)

Figura 6. Repertorio TCRβ. A. Clonotipos frente a moléculas secuenciadas. B. Fracción ocupada por los 10 clones principales entre T0 y T3. C. Solapamiento de clonotipos entre T0 y T3.