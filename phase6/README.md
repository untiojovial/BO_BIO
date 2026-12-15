# Fase 6 · Seleccionar un método o demostrar que ninguno es robusto

[Informe completo](paper/BO_BIO_informe_06.pdf) · [Resumen en español](paper/resumen.pdf) · [Artículo principal](paper/main.pdf) · [Suplemento](paper/supplement.pdf) · [Resumen gráfico](paper/graphical.pdf) · [Evaluación editorial](editorial/REVIEW.md) · [Preparación del envío](editorial/RELEASE.md)

## Lectura en dos minutos

Cada cálculo DF-MP2 compra una energía de referencia en una geometría fija. Elegimos entre GFN2-xTB, GFN1-xTB y MMFF94s según su número de inversiones de Kendall. Admitimos que cada energía de referencia pueda variar dentro de un intervalo cerrado. La prueba autoriza dos salidas tempranas. Puede existir una elección válida para todas las energías compatibles, o puede quedar demostrado que incluso tras comprar las demás referencias ningún método será robusto. Una falta de convergencia no autoriza la segunda salida.

| Estudio | Cobertura estricta | GP | Uniforme | Exhaustivo |
|---|---:|---:|---:|---:|
| Doce acíclicos nuevos | 7/12 | 33 | 34 | 60 |
| Ocho cíclicos de fase 5 | 3/8 | 18 | 18 | 40 |
| Veinte sistemas de fase 4 | 17/20 | 41 | 41 | 100 |

Radio de referencia ±0,05 kcal/mol, criterio exacto y coste medido en consultas. La cobertura cuenta paneles con al menos un ganador común. Los tres conjuntos tienen diseños distintos. En los doce acíclicos, el GP alcanzó la menor cantidad retrospectiva de consultas en cada caso. El control uniforme gastó una más en el fragmento 456. Los siete positivos ahorraron 18 consultas y las cinco pruebas de imposibilidad ahorraron otras nueve. La diferencia entre los controles no acredita superioridad del GP.

El cálculo inicial completo, el ensayo cronometrado y la prueba de cambio angular suman 165 cálculos DF-MP2 nuevos. En el ensayo pareado se midieron **375,45 s de CPU frente a 218,36 s**, una reducción del 41,84 %. El intervalo percentil descriptivo por grupos de grafos es 24,28–59,49 %. Dos fragmentos consumieron más CPU con GP. El coste del estudio completo incluye también los cálculos iniciales y adicionales.

La cobertura de siete es específica del criterio y del panel. Si se permite una inversión más que el mejor método en cada orden, sube a once. Si se reemplaza −75° por −105°, también sube a once bajo el criterio estricto. Si además de la referencia se perturban en ±0,05 kcal/mol los tres predictores sobre los paneles originales, baja a cuatro. Los análisis de reemplazo y perturbación de predictores son posteriores. El radio es una prueba de sensibilidad y carece de interpretación probabilística.

## Demostración y reproducción

Desde la raíz, en Linux x86-64, con Python 3.12 y las versiones de fase 4.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r phase4/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m phase6.demo --id 134
python -m phase6.demo --id 374
python -m phase6.demo --id 134 --radius 50000 --slack 1
bash phase6/reproduce.sh offline
```

La primera demostración compra 0 y 2 y devuelve imposibilidad. La segunda compra 0, 2, 3 y 4 y elige GFN2-xTB. El radio de la línea de comandos es entero en micro-kcal/mol. El margen se mide en inversiones. Los predictores no se reentrenan sobre las etiquetas.

El modo offline, después de la instalación, no requiere red, acceso al modelo original ni un nuevo cálculo electrónico. Verifica las huellas SHA-256, reproduce las políticas, ejecuta el verificador separado de Z3 y compara las tablas CSV byte por byte en una copia de resultados recién creada. El análisis histórico usa también los registros de fase 4 y 5 guardados en el repositorio. Para repetir esos estudios completos, véanse sus propias instrucciones.

```bash
bash phase6/reproduce.sh priors
bash phase6/reproduce.sh live
bash phase6/paper/build.sh
python -m unittest -v phase2.test_research phase2.test_coupling phase3.test_phase3 phase4.test_cost phase5.test_phase5 phase6.test_phase6
```

- El modo **priors** regenera las medias y covarianzas mediante el módulo de AxisForgeBO fijado por versión y SHA-256. Se necesita red y g++ con C++17 o una caché previa de confianza. Se probó con `BO6_CACHE="$PWD/.cache"` y se reprodujeron los parámetros originales.
- El modo **live** repite las 165 consultas en una copia temporal que conserva el histórico. Requiere acceso a la fuente SDF y al modelo, tres trabajadores y memoria para varias instancias de PySCF. Los tiempos son variables. Un fallo detiene la auditoría y conserva los registros escritos. No se sustituyen moléculas. Una discrepancia de orden de predictores en empates numéricos debe documentarse antes de comparar resultados entre máquinas.
- El script de compilación reconstruye las dos tablas detalladas del suplemento y los cuatro PDF individuales y el informe unificado. Se usaron pdfLaTeX, Latin Modern, TikZ, standalone, microtype, booktabs, fancyhdr, hyperref y pdfinfo.
- [Consulta de cuartiles](editorial/REVIEW.md) separada del experimento, con DuckDB como dependencia opcional.

## Aportación demostrada en el manuscrito

Para cada método, el radio G es el máximo que admite una garantía con los datos ya comprados y P el máximo que aún podría alcanzarse con alguna terminación del panel. Un camino de d separaciones estrictas entre dos geometrías ya medidas exige una distancia entre centros de al menos d × (2r + 1) unidades de la cuadrícula. La desigualdad puede fallar aunque cada separación parezca posible por separado. El teorema 1 demuestra la necesidad y suficiencia del test. El planificador explora qué comprar y el certificado valida el resultado para cualquier prior.

La implementación está especializada en cinco geometrías y tres predictores. La enumeración de permutaciones y conjuntos transversales limita el escalado. El método con separaciones discretizadas es óptimo en su ley empírica y con esa información restringida. No se afirma optimalidad bayesiana para energías continuas. Se han contrastado los umbrales de 7.680 combinaciones de método, subconjunto, panel y margen con enumeración y 8.285 consultas a Z3. Las 2.800 trayectorias son comprobaciones del software, no réplicas químicas independientes.

## Mapa de archivos

| Archivo | Función y resultados |
|---|---|
| [DESIGN.md](DESIGN.md) y [SECONDARY.md](SECONDARY.md) | Diseño fijado en `90bbffe` antes de calcular las referencias y extensiones tras el análisis principal en `4e0df75`. Las moléculas proceden de una base pública. Sin prerregistro público ni custodia externa. |
| reference.py, live.py | Selección, nuevos cálculos y brazos independientes. reference/panel_*.json y live/pair_*.jsonl incluyen los pasos de cada cálculo. La tercera línea de cada par contiene el nuevo ángulo. |
| radius.py | Compilador de conjuntos mínimos y caminos, función bounds y decisión. El valor −1 de un umbral excluye todos los radios no negativos. inf indica ausencia de límite finito. |
| planner.py, analysis.py | Generación de leyes y decisiones. priors.json contiene parámetros. energies.csv conserva hartree, centros enteros y predictores. Las filas fuente acyclic, timed y development identifican respectivamente los doce, ocho y veinte paneles. |
| thresholds.csv, panels.csv, traces.csv | Umbrales por subconjunto, máscaras de ganadores y recorridos. En mask, los bits 1, 2 y 4 identifican GFN2-xTB, GFN1-xTB y MMFF94s. En choice los índices son 0, 1, 2 y −1 para imposibilidad. Leer path, subset y witness como cadenas, incluidos ceros iniciales. |
| verify.py, verification.csv | Permutaciones directas y satisfacibilidad entera sin importar el compilador de certificados ni el planificador. |
| secondary.py, diagnostics.py, precision.py | CPU pareada, cambio de ángulo y nivel de referencia, contribuciones al ahorro y perturbación conjunta. pairs.csv, alternative.csv, graphs.csv, diagnostics.csv, cpu.csv y precision.csv. |
| editorial/ | Revisión de fuentes y clasificación, condiciones pendientes de depósito, dos cartas alternativas y declaración propuesta sobre uso de IA. |

## Estado de entrega

Este paquete sirve para evaluación interna y reproducción. La [lista de cierre](editorial/RELEASE.md) identifica la autoría, revisión experta, derechos de publicación, políticas y depósitos pendientes. La [réplica independiente](../phase5/REPLICA.md) requiere otras moléculas y un custodio real. La aportación se formula como una demostración para el problema especificado. La revisión bibliográfica no permite afirmar prioridad mundial.
