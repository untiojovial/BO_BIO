# Fase 5 · ¿Cuánto añade el modelo bayesiano al certificado?

[Resumen de una página](paper/resumen.pdf) · [Manuscrito en inglés](paper/main.pdf) · [Protocolo local](PROTOCOL.md) · [Diagnóstico anterior a la referencia](FORECAST.md) · [Réplica independiente pendiente](REPLICA.md)

## Qué se evaluó

Cada panel contiene cinco geometrías de un fragmento, o siete en la extensión. Elegimos un método que minimice las inversiones de Kendall frente al orden creciente de la referencia. Comprar una geometría revela su posición respecto a las ya compradas. La política calcula dónde consultar. El certificado permite parar cuando existe un ganador común a **todos** los órdenes compatibles con lo adquirido. Se admite empate entre ganadores. Se desempatan energías por índice local y se elige el primer método certificado.

| Muestra | Completo | Grado | Uniforme | GP | Minimax | Mínimo retrospectivo | Ahorro GP por familia, IC descriptivo del 95 % |
|---|---:|---:|---:|---:|---:|---:|---|
| 32 × 5, principal | 160 | 84 | 77 | 77 | 77 | 77 | 49,70 % [43,18, 55,91] |
| 259 × 5 | 1.295 | 623 | 568 | 569 | 563 | 560 | 51,22 % [47,28, 55,03] |
| 32 × 7 | 224 | 124 | 111 | 111 | 110 | 108 | 48,00 % [40,91, 55,19] |
| 259 × 7 | 1.813 | 914 | 811 | 815 | 808 | 786 | 50,77 % [46,86, 54,59] |

Las consultas se cuentan sin ponderar. La columna de ahorro promedia primero dentro de cada familia y después entre familias. La muestra ampliada incluye la principal. La ampliación de siete geometrías conserva las cinco originales. Los intervalos proceden de 20.000 remuestras de familias con reemplazo. Las familias se definen por el núcleo de grado mínimo dos del grafo pesado, ignorando elementos, estereoquímica y orden de enlace. Las firmas obtenidas a partir de XYZ dependen de una inferencia de conectividad por radios.

**Resultado principal.** El percentil 5 fue 44,24 % y se realizaron las 2.590 decisiones sin fallos de certificación. Antes de extraer las etiquetas ya se sabía que, si la ejecución era válida, el peor percentil 5 alcanzable en cinco puntos era 28,18 %. Por tanto, el objetivo de superar el 20 % resultó insuficiente para distinguir la calidad del GP. El contraste con el control uniforme dio cero en cada panel principal. El ahorro por familia sigue en 46,82 % al excluir los tres casos unánimes. En los 259 casos, uniforme menos GP dio −0,0007 consultas en cinco puntos y −0,0353 en siete. Los controles activos y análisis secundarios se mantienen aunque no favorezcan al GP.

**Tiempo real.** Los ocho representantes con menos funciones de base de familias distintas requirieron 16 de 40 evaluaciones DF-MP2/cc-pVDZ. Se consumieron 285,48 frente a 776,71 segundos de CPU. Las dos ramas ejecutaron de nuevo los predictores y cada consulta. Se incluyeron planificación y parada. Solo el fragmento 4 pertenece a la muestra principal. Los cálculos se hicieron una vez por brazo en esta máquina compartida, con tres procesos y un hilo de cálculo por proceso. No extrapolar el 63,2 % al banco completo. Seis de ocho decisiones siguieron siendo óptimas al pasar a la referencia publicada. Tres de ocho sobrevivieron a todas las perturbaciones independientes de ±0,05 kcal/mol de las cinco energías DF-MP2 completas.

**Precisión.** Entre los 259 paneles de cinco puntos, 58 tenían empates exactos en algún predictor y ninguno en la referencia publicada. En 39 fragmentos los ángulos de −75 y +75 grados dan distancias interatómicas por índice iguales a 1e−9 Å. No encontramos coordenadas idénticas. Al retirar paneles con empates de predictor, quedaron 23 principales y un ahorro del 47,5 %. En un análisis posterior, 23 de las 32 elecciones primarias resistieron perturbaciones independientes de ±0,05 en la escala original de Energy. Esa escala no se identifica aquí con kcal/mol. El certificado protege el orden numérico contratado.

## Cronología y procedencia

- [Selección](SELECTION.md) en el commit local `bd5880f`. Se cribaron los 500 fragmentos sin usar las propiedades de energía. Dos grafos ya estaban representados, 28 eran acíclicos, 135 tenían núcleo tipado conocido y 76 duplicaban otro núcleo tipado. De los 259 admitidos, 32 pertenecen a 22 familias genéricas ausentes del desarrollo. Los otros 227 pertenecen a 42 familias ya representadas.
- [Protocolo](PROTOCOL.md) en `82f007b`, durante el cálculo de predictores y antes de iniciar el subestudio físico. El plan se apoya en la fase 4. Los resultados de tiempos no alimentan la planificación externa.
- [Tablas de decisiones](results/plans5.npz) y límites guardados en `210a518` antes de extraer el campo Energy. El archivo fuente ya estaba descargado y contiene coordenadas y etiquetas. El orden temporal local no demuestra cegamiento independiente. No hubo custodio externo ni registro público.
- [Datos y análisis](results/) en `df6e487`. Tras la extracción se añadieron la revisión de geometrías, la sensibilidad de Energy y el límite de exceso por orden. Los cálculos de MP2 y su sensibilidad estaban previstos.
- Fuente primaria [TorsionNet de Pfizer](https://github.com/pfizer-opensource/TorsionNet/tree/0bce68044fbbd2de5d06d4143bae9ee6b4eb3ad8), [licencia MIT](TorsionNet-LICENSE.txt). La copia de entrada de OpenFF enlazada en [cohort.py](cohort.py) coincide con el puntero LFS del archivo original `data/TorsionNet500_qm_opt_geometries.sdf`, SHA-256 `d15c20f669f19c0fed180eb1603ef959d44baa07cdfc383b8726856edcff7dca`. Se usan sus geometrías ya optimizadas. No se aplican las reoptimizaciones de OpenFF ni la red neuronal TorsionNet.
- Fuentes de desarrollo y verificación de versiones en [phase2/data.py](../phase2/data.py), [phase2/external.py](../phase2/external.py) y [phase2/overlap.py](../phase2/overlap.py). Se reutilizan la covarianza de AxisForgeBO con huella verificada y el código de química de [fase 4](../phase4/chem.py).

## Reproducción desde la raíz

Python 3.12.14 en Linux x86-64. Para regenerar los planes se necesita g++ con C++17. Para recompilar los PDF se necesita pdfLaTeX con TikZ, Latin Modern y microtype.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r phase4/requirements.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd phase5/results && sha256sum -c SHA256SUMS)
python -m unittest -v phase5.test_phase5
bash phase5/reproduce.sh offline
```

El script trabaja en una copia temporal nueva cuya ruta imprime. El modo offline no requiere red después de instalar las dependencias. Comprueba las decisiones, máscaras, límites y registros de CPU archivados. Los demás modos descargan fuentes en la primera ejecución. Puede indicarse una caché previa de **confianza** con `BO5_CACHE="$PWD/.cache"`. Se comprueban las huellas del SDF, el archivo de desarrollo y el modelo.

```bash
bash phase5/reproduce.sh plans
bash phase5/reproduce.sh chemistry
bash phase5/reproduce.sh live
(cd phase5/paper && pdflatex -halt-on-error main.tex && pdflatex -halt-on-error resumen.tex)
```

- `plans` vuelve a calcular las leyes, las estrategias y la extensión restringida a partir de las predicciones guardadas.
- `chemistry` repite además el cribado, los 1.813 conjuntos de tres predicciones y la extracción de etiquetas. Se verificó en una copia con las fuentes en caché. La diferencia absoluta máxima de predicciones fue cero. La CPU de los predictores se excluye de la comparación de archivos. Las diferencias de plataforma, cálculo numérico y desempate pueden alterar los resultados. Examinar la copia si la verificación detecta una diferencia.
- `live` ejecuta una nueva comparación de CPU y guarda sus registros en `repeat/`. Los segundos son variables. La comprobación de huellas sigue apuntando a los registros históricos. En el ensayo original el compilador y el módulo GP ya se habían utilizado en fases anteriores. En un entorno en frío la primera llamada puede incluir su preparación.
- Las pruebas cruzadas se ejecutan con `python -m unittest -v phase2.test_research phase2.test_coupling phase3.test_phase3 phase4.test_cost phase5.test_phase5`.

## Archivos para continuar

| Código | Resultados y uso |
|---|---|
| cohort.py, inputs.py | previous.csv, cohort.csv, timing_set.csv y features.jsonl. ID de fragmento desde cero. Índice del registro SDF desde cero igual a 24 × id + slot. |
| plans.py, bounds.py | plans5.npz y plans7.npz contienen ids, acciones por brazo y máscaras de ganadores. Orden de brazos grado, uniforme, GP, minimax. Nodos por longitud de historia y luego orden lexicográfico. planner.csv, bounds.csv y forecast.csv registran límites y supuestos previos. |
| evaluate.py, exhaustive.py | labels.csv conserva las cadenas decimales. traces.csv contiene caminos de índices locales, por ejemplo 031. Las máscaras usan bits 1, 2 y 4 para GFN2-xTB, GFN1-xTB y MMFF94s. Los índices de elección son 0, 1 y 2. exhaustive.csv cuenta historias comprobadas con agrupación independiente. |
| summary.py, geometry_audit.py | summary.csv y families.csv con contrastes control menos GP. geometry.csv incluye error angular y diferencia máxima de distancias para el par más similar. |
| physical.py, time_audit.py | physical/time_*.jsonl guarda energías en hartree y tiempos en segundos. timing.csv compara los ocho pares y distingue pertenencia al conjunto ganador de coincidencia exacta. |
| overhead.py, constrained.py | overhead.csv y constrained.csv. Cota óptima, coste adicional previsto bajo la ley GP y camino realizado en cada panel. |

## Aportación exploratoria y límite de prioridad

Para cada orden completo se calcula la menor cantidad de geometrías que bastan para probar una decisión. Frente a esa referencia retrospectiva, un árbol adaptativo puede gastar más. La página 5 del manuscrito demuestra cómo obtener la menor cota uniforme de ese exceso y cómo minimizar la esperanza bajo el GP sujeto a ella. El criterio es distinto del arrepentimiento minimax entre tres leyes del protocolo.

En el fragmento 129 con cinco geometrías, la cota baja de dos consultas extra a una y el coste esperado según el GP sube de 3,621 a 3,965. Ambos planes gastaron tres en el orden observado. Con siete puntos la cota mejoró en 15 paneles y el coste medio adicional esperado fue 0,00157 consultas sobre los 259. Se revisaron todas las permutaciones. Esta idea es posterior a la extracción y requiere validación nueva y contraste bibliográfico con optimalidad por instancia, complejidad de certificados y árboles de decisión. No se afirma prioridad mundial ni aceptación editorial.
