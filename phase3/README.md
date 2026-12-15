# Fase 3 · Certificación, adquisición y error de modelo

[Resumen de una página](paper/resumen.pdf) · [Suplemento científico](paper/main.pdf) · [Protocolo local](PROTOCOL.md) · [Evidencia bibliográfica](prior_art.csv)

Esta es una prueba metodológica sintética. Las 32 matrices de predicción son artificiales y no corresponden a las 32 moléculas externas del artículo anterior. La fase 2 se conserva en el commit `5719e1c`. El plan de fase 3 quedó registrado localmente en `f052f1d`. No hubo prerregistro público. La verificación constructiva adicional, la repetición del caso SMT agotado y el juego minimax son análisis posteriores.

## Qué se aprendió

**El verificador.** Una cadena de separaciones entre intervalos puede ser imposible aunque cada separación por sí sola sea factible. La proposición 1 caracteriza cuándo se puede certificar un método mediante esas cadenas y los desacuerdos de Kendall. El motor elimina aristas en los caminos imposibles. Las máscaras de enteros Python admiten componentes mayores que el motor previo. La recursión y el crecimiento exponencial siguen limitando el tamaño.

**La adquisición.** El planificador puede decidir una primera consulta, ver su resultado y elegir una segunda antes de suponer información perfecta para el resto del plan. Sigue pagando por las pruebas necesarias. Repite esta decisión tras cada observación. La proposición 2 acota el óptimo de Bellman. El conocimiento retrospectivo sirve para obtener cotas y puntuar acciones en mundos hipotéticos. Ningún estado observado revela el mundo real al planificador.

**La sensibilidad al modelo.** Si el proceso generador coincide con el GP y cada petición cuesta dos unidades adicionales, el plan de dos pasos paga 29,729 frente al óptimo 29,567. Frente al plan de dos pasos con prior simetrizado ahorra un 5,73 %. El resultado depende del diseño y de la ley generadora. El control simétrico promedia la distribución conjunta sobre las 24 permutaciones antes de observar. El barajado de la fase 2 operaba en cada adquisición. Los porcentajes de ambos estudios no son intercambiables.

**La incertidumbre sobre el modelo.** El exceso de coste es la diferencia con la política óptima que conoce la distribución generadora. En el peor de los tres promedios por distribución, el plan GP de dos pasos pierde 3,679 unidades con tarifa dos. La estrategia aleatoria de la proposición 3 pierde 0,544. Selecciona una de tres políticas al empezar. Cada política resuelve el árbol de decisión completo para una mezcla de priors. Esa mejora incluye el efecto de ampliar el horizonte y cambiar el objetivo. El intervalo numérico [0,542005, 0,544100] acota el óptimo minimax hasta redondeo. No es un intervalo estadístico.

### Límites y decisiones

- La búsqueda resolvió 352/405 casos con 128 nodos y 20.000 estados de programación dinámica. El filtro constructivo posterior añade 35. Los 18 casos que quedan tienen desacuerdos densos. Se conservan todos los casos originales. Las comprobaciones de gran tamaño no usan SMT.
- C++ coincide en 216/216 casos. Z3 coincide en 179/180 al primer intento. El caso de ocho objetos, denso, réplica 4 necesitó 180 cortes con tope ampliado a 1.000. No se observó ninguna discrepancia en casos resueltos.
- Los 131.072 pares panel y mundo suman 1.620.000 estados de información. En 14.468 pares hay varios vectores de recuentos no dominados. La cifra se calcula sin ponderar por el prior. En el panel 2 cambia el óptimo al comparar tarifas acumuladas (1,3,9) y (1,4,5).
- El coste por consulta es ficticio. No se han realizado cálculos químicos adicionales. El fallo de la hipótesis principal anterior permanece. La complejidad del planificador exacto crece como 15 elevado al número de objetos distintos del ancla en este diseño.
- La equivalencia con regiones de decisión, la relajación de información y la dualidad minimax son antecedentes metodológicos relevantes. No se demuestra prioridad mundial. No se ha validado todavía un artículo listo para enviar a una revista Q1.

## Reproducción desde la raíz de BO_BIO

Entorno probado en Linux x86_64 con Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, z3-solver 4.15.4.0, g++ 14.2.0 y TeX Live. Se usan como máximo tres procesos de trabajo en paralelo por etapa. El primer uso descarga el [módulo de AxisForgeBO](https://github.com/untiojovial/AXISFORGE3D/blob/80013bcb260dbbb6e6b620f115a441e8cc020015/axisforge_bo/models.py) desde raw.githubusercontent.com, valida su SHA-256 y lo ejecuta. El código de la fase 2 compila el motor C++ en .cache. No se necesita tblite para esta fase.

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r phase3/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m phase2.freeze
(cd phase2/results && sha256sum -c SHA256SUMS)
(cd phase3/results && sha256sum -c SHA256SUMS)
python -m unittest -v
python -m phase3.verify
python -m phase3.example
```

El ejemplo reproduce el contraejemplo de precios con tarifa fija de dos. Tras el ancla se adquieren los objetos 3, 4 y 2 a niveles 2, 3 y 1. La prueba concluye imposibilidad con coste total 30. Los intervalos son cerrados para la prueba. Para identificar las hojas enteras del sensor se usa el extremo superior excluido.

Para recalcular todo desde la raíz de **una copia** del proyecto, en el mismo entorno activado, ejecutar

```bash
bash phase3/reproduce.sh
```

Se sobrescriben los resultados de fase 3 en esa copia. Las mediciones de CPU y memoria, la compresión de PDF y las versiones numéricas pueden cambiar las huellas. Se conserva el manifiesto de los originales. Consultar la tabla del PDF tras cada cambio experimental. Las filas de las tablas se generan de los CSV. El resto del texto y la figura son estáticos.

Al terminar, desde la copia original se pueden comparar resultados con `python -m phase3.verify --compare /ruta/a/copia/phase3/results`. Se contrastan los registros de decisiones, los testigos y once archivos completos. Los tiempos y picos de memoria se excluyen de la comparación. El recorrido interno de Z3 puede variar. La comparación informa de cualquier cambio en los recuentos de cortes. Añadir `--strict-cuts` para exigir su igualdad. En la segunda ejecución se obtuvieron las mismas decisiones y pruebas constructivas y los mismos once archivos numéricos. En 69 de las 180 instancias de SMT cambió el número de cortes. Se conservan ambos recuentos en [repeat_cuts.csv](results/repeat_cuts.csv). Esta variación importa cerca del límite de recursos. No se ha aislado su causa.

### Archivos de investigación

| Código | Evidencia |
|---|---|
| `paths.py`, `smt.py`, `bench.py` | `instances.jsonl` y `bench.csv` contienen entradas, tamaño de componentes, nodos, cortes, CPU instrumentada y memoria máxima trazada de Python para el buscador. |
| `recheck.py`, `screen.py` | `recheck.csv` separa los reintentos. `screen.jsonl` conserva los testigos adicionales. |
| `bayes.py` | `features.csv`, `policies.csv`, `bounds.csv` y `scores.csv` recogen los 11 controles y políticas, las cotas y la pérdida logarítmica conjunta exacta sobre celdas ocultas. El tamaño efectivo es el inverso de la suma de cuadrados de las probabilidades de los mundos. |
| `robust.py` | `game.json` conserva cotas por iteración, priors, adversario y pesos de la política. `responses.csv` permite reconstruir costes por panel. |
| `audit.py` | `audit.json` contrasta paradas por enumeración de 120 órdenes por mundo y costes por contracción de tensores. Comparte pesos y predicciones con el primer cálculo. |
| `frontier.py`, `summarize.py` | `frontier.json` contiene cinco ejemplos. `means.csv` y `scale.csv` contienen los promedios y el rendimiento por tamaño. |

Cada registro de búsqueda se identifica por n, kind y rep. Los códigos de resultado son el índice del método robusto, −1 para imposibilidad y −2 si quedan refinamientos certificables pero todavía no se puede parar. Los textos states, nodes y unknown son agotamientos computacionales. Para localizar pendientes, cruzar bench.csv y screen.jsonl por esos tres identificadores y seleccionar los agotados sin prueba adicional.

## Prioridad y fase siguiente

El 15 de diciembre de 2026 las consultas directas a OpenAlex, Crossref, arXiv y PMLR devolvieron HTTP 403. Se revisaron resúmenes de las actas en el repositorio de PMLR, documentación de autores y referencias secundarias. Se buscó Kemeny con restricciones, determinación de regiones, relajación de información y políticas minimax. El registro distingue el nivel de lectura. Las entradas 10–13 requieren verificar metadatos y texto completo. Faltan comparaciones con ganadores necesarios, adquisición bajo incertidumbre de intervalos, complejidad de certificados y resultados recientes de agregación de órdenes. No inferir ausencia de trabajos previos a partir de búsquedas sin resultados.

Para la fase 4, separar el tiempo de calcular predictores, preparar el servicio, consultar niveles y planificar. Comprobar antes si existe un procedimiento que entregue intervalos realmente anidados con garantías y ahorro. Si se calcula primero la referencia completa y se la redondea, el ahorro sigue siendo simulado. Si se emplean intervalos estadísticos, reformular la garantía. Registrar de antemano tamaño de panel, carga, espín, criterios de selección, controles y tratamiento de fallos sin reutilizar los 32 sistemas de la fase 2 como prueba ciega.
