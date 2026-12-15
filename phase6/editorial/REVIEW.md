# Evaluación editorial y límites de prioridad

## Decisión recomendada

Preparar la primera versión para **Journal of Cheminformatics**. El argumento más sólido es la posibilidad de distinguir, en un mismo proceso de evaluación computacional, entre una selección robusta, una tarea todavía resoluble y una imposibilidad probada. El paquete permite repetir esa decisión con el código, los umbrales y un segundo verificador. El objetivo editorial es un artículo metodológico con ejemplos químicos. Es una evaluación del encaje y no una confirmación de admisibilidad por la revista.

**Journal of Chemical Information and Modeling** es la segunda opción. Para esa presentación reforzaría antes el valor químico con una cohorte independiente de compuestos más diversos, reglas de precisión justificadas por el uso de referencia y un contraste adicional frente a métodos de familias distintas. Dos de los tres predictores comparten la familia xTB. Las dos cartas son alternativas y ninguna se ha enviado.

| Revista | Categoría común | SJR 2024 | SJR 2025 | Cuartil de la categoría en ambos años |
|---|---|---:|---:|---|
| Journal of Cheminformatics | Computer Science Applications | 1,570 | 1,355 | Q1 |
| Journal of Chemical Information and Modeling | Computer Science Applications | 1,467 | 1,430 | Q1 |

**Fuente y alcance.** Se leyó la columna de categorías de la compilación secundaria [sjrdata](https://github.com/ikashnitsky/sjrdata/tree/c3ed19f683b7385650d4f75e20202fd892297289) con datos de SCImago, sin inferir la categoría a partir del mejor cuartil. [Extracto](quartiles.csv) y [script de verificación](quartiles.py). El fichero de 2026 contiene registros hasta 2025. El indicador se refiere a SJR. No se verificó un cuartil JCR. El proxy denegó el acceso directo a SCImago, Crossref y las instrucciones de Springer y ACS durante esta revisión. Las condiciones vigentes de extensión, tasas, licencias, IA y depósito deben revisarse antes del envío. No hay promesa de aceptación.

- [Guía de Journal of Cheminformatics](https://link.springer.com/journal/13321/submission-guidelines) y [ficha SCImago](https://www.scimagojr.com/journalsearch.php?q=19600157322&tip=sid).
- [Guía de JCIM](https://researcher-resources.acs.org/publish/author_guidelines?coden=jcisd8) y [ficha SCImago](https://www.scimagojr.com/journalsearch.php?q=130080&tip=sid).

Reproducción opcional desde la raíz en un entorno con DuckDB 1.4.4. El fichero de 49 MB queda fuera del paquete.

```bash
curl -fsSL https://raw.githubusercontent.com/ikashnitsky/sjrdata/c3ed19f683b7385650d4f75e20202fd892297289/data-raw/sjr-journal/sjr_journals-2026.parquet -o /tmp/sjr.parquet
python phase6/editorial/quartiles.py /tmp/sjr.parquet --out /tmp/selected.csv
cmp /tmp/selected.csv phase6/editorial/quartiles.csv
```

## Dictamen de revisión interna

| Riesgo de revisión | Evidencia actual | Implicación |
|---|---|---|
| «El GP no mejora al uniforme» | 33 frente a 34 en doce casos, diferencia concentrada en un fragmento. 77 frente a 77 en el contraste ordinal de 32 casos. | Mantener como contribución el certificado y presentar el GP como planificador intercambiable. |
| «El coste baja porque se renuncia a decidir» | La tarea exige la decisión negativa cuando no existe método robusto. Manteniendo esa tarea, 18 consultas ahorradas proceden de selecciones y nueve de pruebas negativas. | Informar siempre de cobertura y trabajo. Con informes positivos obligatorios, el estimando cambia. |
| «La precisión es arbitraria» | Curva completa, cambio de referencia, perturbación de predictores y cambio de geometría. | No afirmar que 0,05 sea un error físico típico. Calibrar una tolerancia en desarrollo para la futura aplicación. |
| «Hay empates numéricos y simetrías» | Cuatro paneles con centros repetidos. Ninguno en los paneles modificados. Caso 134 en el suplemento. | Evitar una explicación causal. Conservar los dos diseños sin sustituir el primero. |
| «Los costes no transportan» | Pares cronológicos alternados en una máquina. Dos casos con más CPU aun usando menos consultas. | No convertir el ahorro en una cifra universal ni mezclar el 41,8 % con el 63,2 % anterior. |
| «La muestra se seleccionó por coste» | Doce fragmentos y diez grafos pesados. Hay agrupación y sensibilidad al omitir grupos. | Evidencia descriptiva. No declarar independencia poblacional. |
| «La idea ya existe» | Hay antecedentes directos de regiones de decisión y adquisición de información. No se ha descartado solapamiento con literatura de certificados y árboles óptimos por instancia. | Acotar la contribución al criterio con intervalos y las dos fórmulas demostradas. Revisar prioridad antes de alegar novedad. |

## Antecedentes cotejados

Se consultaron las versiones PDF distribuidas por PMLR en GitHub. Se revisó la formulación relevante, sin atribuirles resultados ausentes. Se conserva el inventario más amplio de [fase 3](../../phase3/prior_art.csv). Los dos indicios bibliográficos no verificados de ese inventario no se citan como evidencia.

| Texto y sección | Coincidencia | Delimitación del manuscrito |
|---|---|---|
| [Javdani et al., 2014](https://raw.githubusercontent.com/mlresearch/v33/b2b9c05b87e5b8fbefc54f9abef030480d6c9105/javdani14.pdf), teorema 1, secciones 3.4 y 3.5 | Identificación de una región común y corte de hiperaristas. | Aquí los conjuntos que se cortan son inversiones adversas para un rival concreto. La realizabilidad se reduce a caminos entre centros medidos. |
| [Neiswanger et al., 2021](https://raw.githubusercontent.com/mlresearch/v139/a7800e70b9588fff210070116e84deb0d507846a/neiswanger21a/neiswanger21a.pdf), sección 3 y algoritmo 1 | Adquirir evaluaciones para inferir la salida de un algoritmo. | La adquisición optimiza un recuento finito. La corrección del certificado se exige incluso fuera del soporte del GP. |
| [Kossen et al., 2021](https://raw.githubusercontent.com/mlresearch/v139/a7800e70b9588fff210070116e84deb0d507846a/kossen21a/kossen21a.pdf), sección 2 y algoritmo 1 | Elegir puntos para evaluar modelos con pocas etiquetas. | El objetivo es determinar una decisión compartida bajo incertidumbre, en lugar de estimar el riesgo medio. |

Las referencias químicas [1], [2] y [6] se comprobaron con los README de los repositorios citados, no mediante una revisión integral de los artículos. La revisión de prioridad permanece abierta. Registrar consultas, fecha y textos leídos en índices de química y ciencias de la computación para «interval orders Kendall minimax regret», «necessary winner partial rankings», «competitive query complexity with uncertainty», «instance optimal decision tree certificate complexity», «decision region determination» y «adaptive conformer benchmarking». La fórmula para los umbrales se demuestra en el manuscrito. Eso establece su validez bajo las hipótesis, no su prioridad bibliográfica.
