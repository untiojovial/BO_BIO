# Fase 4 · Cuándo se puede evitar un cálculo cuántico

[Resumen de una página](paper/resumen.pdf) · [Manuscrito en inglés](paper/main.pdf) · [Protocolo local](PROTOCOL.md) · [Estudios posteriores](SECONDARY.md) · [Energías](results/energies.csv) · [Geometrías XYZ](results/scans.xyz)

## Pregunta y resultados

En un barrido de cinco geometrías, queremos elegir un predictor que minimice las inversiones de Kendall frente al orden de una referencia cuántica con desempate determinista. El verificador solo autoriza parar si ese método es óptimo para todos los órdenes que completan las observaciones. Una consulta principal ejecuta DF-RHF y DF-MP2, ambos en cc-pVDZ, sobre la geometría pedida. Los tres predictores también se calculan en cada brazo.

Se fijaron la lista de moléculas, reglas y código del ensayo principal en el commit local `9fc3fb1` antes de ejecutar el banco. No hubo registro público. Los 20 sistemas son una muestra de conveniencia de moléculas pequeñas neutras con cinco ángulos cada una. Se generaron para este trabajo. No se reutilizan referencias de 37CONF8. Las coordenadas de escaneo no tienen por qué ser mínimos. Los índices de los métodos son 0 para GFN2-xTB, 1 para GFN1-xTB y 2 para MMFF94s.

| Brazo | Consultas por pasada | CPU inicial, s | CPU en orden inverso, s |
|---|---:|---:|---:|
| Exhaustivo | 100 | 270,62 | 240,70 |
| Grado de desacuerdo | 44 | 112,60 | 113,16 |
| Prior uniforme | 41 | 113,51 | 103,59 |
| GP de AxisForgeBO | 39 | 95,23 | 96,97 |
| Minimax | 39 | 98,52 | 110,23 |

La reducción primaria de CPU de minimax frente al exhaustivo fue del **63,60 %** con intervalo bootstrap pareado de 50,52 a 74,71 %. En la repetición fue del 54,20 %. Con los tiempos promediados por molécula fue del 59,17 %. La misma comparación se reduce al 50,63 % si se consideran los 16 casos con predicciones discordantes. Los tiempos incluyen geometrías, predictores, planificación, selección, cálculos y parada, y excluyen importaciones, escritura y auditoría posterior. La CPU mide tiempo de proceso. La suma de intervalos de reloj por panel difiere del tiempo total transcurrido cuando hay procesos concurrentes.

**Alcance.** Frente al uniforme, minimax usó dos consultas menos en una sola molécula. El ahorro de CPU frente al uniforme cambió de signo entre pasadas. El GP sencillo alcanzó el mismo mínimo de 39 y fue más rápido en ambas. En 13 paneles existe un árbol de decisión que alcanza el mínimo retrospectivo para cualquiera de los 120 órdenes posibles. Los márgenes de mejora son pequeños. No se demuestra superioridad de minimax. La garantía se refiere al orden calculado, con resolución numérica de 1e−7 hartree y desempate por índice. En tres paneles, al permitir variaciones independientes de ±0,05 kcal/mol, ningún ganador sigue estando garantizado.

### Diseño y análisis adicionales

- La política de fase 3 se adaptó a información ordinal. Para cada panel se resuelve un juego entre tres distribuciones de órdenes y las estrategias de consulta. Al inicio se sortea una política con semilla prefijada. Integrando esa aleatoriedad sobre las respuestas medidas se obtienen 39,474 consultas esperadas, con probabilidad 0,763 de usar 39 y el resto de usar 41. La repetición mantuvo los sorteos para estudiar tiempos.
- Se probó un servicio real por intervalos. Calcula las integrales transformadas y deja pendientes dos contribuciones diagonales de MP2 con límites de Cauchy–Schwarz. Se verificaron las 39 geometrías adquiridas frente al código estándar y se completaron fuera del cronómetro los 16 términos omitidos. Estos apenas costaron 0,0127 segundos de CPU. La mayor parte del coste ya se había pagado. Las cotas se demuestran para los factores dados en aritmética exacta. La guarda numérica se comprobó empíricamente.
- La repetición en orden inverso, los precios comunes, la división por unanimidad, la integración de las políticas, el mínimo retrospectivo y la sensibilidad a referencia y tolerancia son posteriores. Se conservaron todas las decisiones y la medición inicial. El servicio secundario se ejecutó con un trabajador adicional durante parte de los ensayos. El sistema estaba compartido. Los intervalos de remuestreo no modelan toda la variabilidad de ejecución.

## Verificación y reproducción

En Linux x86_64 desde la raíz del proyecto. Probado con Python 3.12.14, g++ 14.2.0 y Xeon Platinum 8573C. La primera llamada a la librería GP descarga desde raw.githubusercontent.com el módulo de [AxisForgeBO](https://github.com/untiojovial/AXISFORGE3D/blob/80013bcb260dbbb6e6b620f115a441e8cc020015/axisforge_bo/models.py), valida su SHA-256 y lo ejecuta. Se reutiliza el código de fases anteriores sin modificar sus archivos.

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r phase4/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd phase4/results && sha256sum -c SHA256SUMS)
python -m phase4.audit
python -m phase4.analyze
python -m phase4.sensitivity
python -m phase4.export
python -m phase4.tables
python -m unittest -v
```

La comprobación de fase 4 incluye una llamada física a PySCF y pruebas con datos alterados. El módulo audit solo necesita NumPy y los registros para verificar la primera pasada y el servicio parcial. El módulo analyze añade la segunda pasada y contrastes. Los análisis regeneran archivos derivados. Las tablas de LaTeX provienen de los CSV. La narración del artículo es estática. Para recompilar los PDF publicados usar TeX Live con TikZ, Latin Modern, microtype, fancyhdr y booktabs.

```bash
(cd phase4/paper && pdflatex -halt-on-error main.tex && pdflatex -halt-on-error resumen.tex)
```

Para **repetir físicamente las 526 consultas estándar y el ensayo por niveles**, ejecutar `bash phase4/reproduce.sh` desde la raíz tras activar el entorno. El script crea una copia temporal y conserva los datos originales. Se necesitan varios minutos de CPU y memoria para tres trabajadores. El script ejecuta los estudios por separado para evitar concurrencia entre ensayos. La secuencia original solapó parte del servicio secundario. Los tiempos y sus huellas variarán. En caso de interrupción se conserva lo escrito. Los registros no se sobrescriben.

### Archivos de continuidad

| Archivo | Uso |
|---|---|
| chem.py y order.py | Geometrías, energías, árboles de decisión, mezcla y políticas. |
| run.py y repeat.py | Rotación balanceada y repetición inversa. Registros en results/live y results/repeat. |
| interval.py y staged.py | Contracciones parciales. Cada línea de staged.jsonl contiene el historial y los términos de validación. |
| results/energies.csv y results/scans.xyz | 100 geometrías en orden de panel e índice. Predicciones centradas en kcal/mol y referencias absolutas en hartree. El campo minimax_step vacío identifica una referencia omitida por minimax. |
| results/minima.csv | Mínimo por panel, subconjunto testigo codificado por bits, número de ganadores y brecha de energía. |
| results/summary.csv y results/contrasts.csv | Costes y contrastes. first es el ensayo principal, repeat la repetición, mean promedia por panel, shared usa el tiempo mediano por geometría. |
| results/report.json y results/stages.csv | Resumen de auditoría y costes del servicio parcial. |
| results/sensitivity.csv y results/mixture.csv | Dependencia de la referencia, tolerancia y aleatoriedad. |

## Hacia la fase 5

Reservar familias independientes con custodia externa y controles para diversidad de tamaño, polaridad y desacuerdo. Usar como referencia de comparación el GP sencillo y el uniforme. Separar la utilidad del certificado frente a la evaluación exhaustiva del valor añadido de minimax. Definir si se exige una tolerancia científicamente relevante antes de abrir etiquetas. Publicar fallos de convergencia y paneles sin decisión. Los 20 sistemas de esta fase ya pertenecen al desarrollo. La prioridad bibliográfica y el encaje editorial requieren revisión antes de enviar.
