**Pregunta 0.1 ¿Por qué la pureza (fracción de células tumorales) de las muestras M es tan baja, y en algunos casos 0? ¿Qué esperas encontrar en el VCF de una muestra M con 0 % de tumor?**

Las muestras M son la pieza de mastectomía tomada después del tratamiento preoperatorio (quimioterapia + radioterapia). Hay dos razones, una biológica y otra de muestreo:

Biológica: el tratamiento eliminó células tumorales. La pureza cae en todos los pacientes. PAC01 pasa de 0,34 a 0,05, PAC05 de 0,21 a 0,04 y PAC06 de 0,12 a 0,00. En los pacientes con pCR (PAC02, PAC03, PAC07, PAC08) la caída es casi total, de 0,2–0,4 a valores entre 0 y 0,003. Esos pacientes responden bien, así que tiene sentido que casi no quede tumor.
Lo que queda en la pieza es otra cosa. La pureza es la fracción de células tumorales en el tejido secuenciado. Tras el tratamiento, el lecho tumoral se llena de estroma, fibrosis, tejido mamario normal e infiltrado inmune. Ese material diluye las pocas células cancerosas que sobreviven, y de ahí la pureza baja en M incluso sin pCR.

**Pregunta 1.1. En la primera variante, ¿cuántas lecturas apoyan el alelo alternativo en el tumor y cuántas en el normal? ¿Por qué es importante que el normal tenga casi 0 lecturas alternativas?**

Este fragmento corresponde a la Pregunta 1.1. Con la primera variante del VCF (chr1:1315521 G>A en INTS11, missense), la respuesta sale de las columnas NORMAL y TUMOR.

Lecturas alternativas

El campo AD es REF,ALT, DP es la profundidad total y AF es la VAF:

Tumor (0/1:184,5:189:0.026): 5 lecturas ALT de 189 (184 REF + 5 ALT), con VAF = 5/189 ≈ 0,026.
Normal (0/0:125,0:125:0.000): 0 lecturas ALT de 125, con genotipo 0/0 y VAF = 0.

Por qué importa que el normal tenga casi 0 lecturas ALT

El normal es la sangre del mismo paciente, es decir, su ADN germinal. Una variante es somática solo si está en el tumor y no en el genoma heredado. El normal sirve para descartar tres cosas:

Variantes germinales. Un polimorfismo o variante heterocigota heredada aparecería en el normal con VAF ≈ 0,5 (homocigota, ≈ 1). Si el normal también mostrara el alelo G>A, la variante no sería del tumor, aunque el tumor la tuviera.
Artefactos recurrentes. Los errores de secuenciación, de mapeo o de preparación de la muestra afectan a ambas muestras. Que el normal esté limpio con 125 lecturas apoya que la señal del tumor es real y no sistemática.

**Pregunta 1.2. Si una mutación clonal y heterocigota está en un tumor diploide con pureza p su VAF esperada es p/2 Con la pureza patológica de D (0,207), ¿qué VAF esperarías? ¿Coincide con el histograma?**

Con 0,10 (pureza de PAC05): la mediana observada es 0,139 y la mayor parte de la distribución queda por encima de 0,10, con una cola hasta ≈ 0,3–0,45. La VAF esperada es algo menor que la observada, pero del orden correcto.

**Pregunta 1.3. ¿Por qué la muestra M tiene casi todas sus variantes con VAF < 0,1? Plantea al menos dos explicaciones: una biológica y una técnica.**

Observación. En la Fig. 1B, la muestra M (azul) se concentra en VAF ≈ 0,02–0,08, con la mediana en 0,058. En D la mediana es 0,139. El pico de M es mucho más estrecho y está pegado al borde inferior.

Explicación biológica: pureza muy baja tras el tratamiento

La VAF de una mutación clonal heterocigota es p/2. La pureza de PAC05 cae de 0,207 en D a 0,040 en M, así que la VAF esperada baja de ≈ 0,10 a ≈ 0,02. Esto ocurre porque:

El tratamiento preoperatorio (quimioterapia + radioterapia) eliminó la mayoría de las células tumorales, y las que sobreviven quedan diluidas entre estroma, tejido normal e infiltrado inmune.
Las mutaciones que persisten están en pocas células, por lo que casi todas aparecen con VAF baja aunque sean clonales en el tumor residual.
Puede haber además selección de subclones resistentes. Estos subclones son una fracción pequeña del tejido, lo que baja aún más la VAF.

Explicación técnica: sesgo de detección por la VAF baja

Límite de detección. Con VAF ≈ 0,02–0,03, hay que tener mucha profundidad para ver ≥ 3 lecturas ALT. En la Fig. 1A, M tiene mayor profundidad (mediana 166× frente a 108× en D) y un borde inferior curvo: con más profundidad, el llamador puede detectar VAF más bajas. Por eso M se «llena» de variantes de VAF baja, que en D no se habrían llamado.

**Pregunta 2.1. ¿TP53 persiste en la muestra residual de PAC05? ¿Cuántas lecturas la apoyan y qué tan convincente es esa evidencia?**

**Pregunta 2.2. En la Fig. 2B, ¿qué pacientes muestran una persistencia por encima del ruido de fondo que definen las muestras con 0 % de tumor? ¿Por qué PAC05 es tan distinto?**

**Pregunta 2.3. Las muestras M con 0 % de tumor tienen igualmente entre 106 y 188 variantes “somáticas” llamadas. ¿Qué son? ¿Qué consecuencia tiene esto al interpretar mutaciones “privadas de M” como evolución clonal?**

**Pregunta 3.1. El umbral de TMB alto aprobado por la FDA para pembrolizumab, de forma agnóstica al tumor, es ≥ 10 mut/Mb (medido con el panel FoundationOne CDx). ¿Alguno de estos tumores lo alcanza? ¿Por qué no es trivial comparar una TMB de WES con una de panel?**

**Pregunta 3.2. ¿Qué tipo de sustitución domina entre las variantes de VAF baja? Las muestras son tejido fijado en formalina e incluido en parafina (FFPE), y la formalina desamina citosinas. ¿Qué sugiere esto?**

**Pregunta 3.3. Al filtrar por VAF ≥ 0,1, ¿qué firmas ganan peso? (SBS2/SBS13 = APOBEC; SBS1/SBS5 = “reloj”; SBS3 = déficit de recombinación homóloga; SBS30 se parece al daño por desaminación.) ¿Qué cambia en la interpretación?**

**Pregunta 3.4. Compara los intervalos de PAC01 (~250 SNV) con los de la cohorte. ¿Podrías afirmar que PAC01 tiene un déficit de recombinación homóloga (SBS3) con estos datos? ¿Qué dato adicional (por ejemplo, WGS, firmas de indels o de reordenamientos, o mutaciones en BRCA1/2) lo permitiría?**

**Pregunta 3.5. En PAC01, TP53 está en un segmento con CN mayor = 3 y CN menor = 0, es decir, con pérdida de heterocigosidad (LOH). Si todas las copias portan la mutación (m=3), ¿cuál es la CCF? ¿Y con m=1? ¿Qué valor es biológicamente coherente? Repite el cálculo con la pureza patológica: ¿cuán sensible es la CCF a la pureza?**

**Pregunta 3.6. ¿Por qué el perfil de M es casi plano (diploide)? ¿Significa que el tumor residual perdió las alteraciones de número de copias?**

**Pregunta 3.7. El WES captura ~1–2 % del genoma. ¿Por qué Manta detecta tan pocas SV en estos exomas, y qué tecnología usarías para caracterizarlas (WGS, lecturas largas)? Las fusiones de Arriba vienen del ARN: ¿qué evidencia mínima pedirías para considerar una fusión real y “accionable” (por ejemplo, NTRK)?**

**Pregunta 3.8 (MSI). En estos datos no se ejecutó ningún algoritmo de MSI (por ejemplo, MSIsensor). ¿Qué esperarías encontrar en un tumor con inestabilidad de microsatélites (dMMR/MSI-H) en cuanto a indels en homopolímeros, TMB y firmas (SBS6/15/26/44)? La MSI es rara en mama (<1–2 %). ¿Qué prueba clínica pedirías (IHQ de MLH1/MSH2/MSH6/PMS2, PCR o NGS)?**

**Pregunta 4.1. La CYT baja de D a M en casi todos los pacientes. ¿Es “inmunosupresión por el tratamiento”? Mira EPCAM y COL1A1: ¿cómo cambia la composición del tejido? ¿Qué método usarías para separar composición de estado celular (deconvolución, scRNA-seq, transcriptómica espacial)?**

**Pregunta 4.2. Con n = 6 pacientes con ARN, ¿puedes concluir algo sobre respondedores vs no respondedores? ¿Qué tamaño muestral necesitarías?**

**Pregunta 4.3. Casi ningún clonotipo se comparte entre T0 y T3. ¿Es recambio biológico del repertorio o submuestreo (cientos de moléculas frente a ~10⁸ clonotipos en una persona)? ¿Cómo lo distinguirías: más profundidad, réplicas técnicas o comparación con sangre? ¿Qué indicaría que los clones dominantes de T3 fueran nuevos o preexistentes? ¿Puedes saber si un clon expandido reconoce un antígeno tumoral? ¿Qué falta: la cadena α, la especificidad, el HLA, datos funcionales?**

**Pregunta 4.4 (BCR). Estos datos son solo de TCRβ. ¿Qué agregaría el repertorio BCR? Piensa en las estructuras linfoides terciarias, en CXCL13 y MS4A1 de la Fig. 5C, y en la hipermutación somática.**

**5.1 (Observación vs estimación). Clasifica estas afirmaciones como observación, estimación, hipótesis o implicación clínica: (a) “M tiene 142 variantes llamadas”; (b) “TP53 es clonal en D”; (c) “el tumor residual desciende del clon fundador”; (d) “PAC01 podría beneficiarse de inmunoterapia”.**

(a) Observación 
(b) Estimación
(c) Hipótesis
(d) Implicación clínica

**5.2 (Biomarcadores de inmunoterapia). En TNBC temprano de alto riesgo, pembrolizumab neoadyuvante con quimioterapia (KEYNOTE-522) se usa sin exigir PD-L1, TMB ni MSI. En TNBC metastásico de primera línea (KEYNOTE-355), se exige PD-L1 CPS ≥ 10 (22C3). ¿Qué tres biomarcadores evaluarías en PAC05 si recayera, y qué umbral usaría cada uno? ¿Por qué una TMB baja no excluye el beneficio?**

**5.3 (Vacunas de neoantígenos y CAR-T). Con la TMB de PAC01, ¿cuántos neoantígenos candidatos esperarías, en orden de magnitud? ¿Por qué conviene priorizar mutaciones clonales y persistentes (como TP53) para una vacuna personalizada? ¿Por qué CAR-T ha funcionado en neoplasias hematológicas (CD19, BCMA) y no aún en cáncer de mama?**

**5.4 (Conclusión y validación). Redacta en tres líneas una conclusión molecular sobre PAC05 y propón un experimento o dato adicional que podría cambiarla (por ejemplo, secuenciación profunda dirigida de M, ctDNA, WGS o la prueba de PD-L1).**