# BO_BIO · Selección certificada de rankings

## Fase 6 · Artículo integrado y sensibilidad química

[**Informe completo de 15 páginas**](phase6/paper/BO_BIO_informe_06.pdf) · [Resumen](phase6/paper/resumen.pdf) · [Artículo](phase6/paper/main.pdf) · [Suplemento](phase6/paper/supplement.pdf) · [Código y reproducción](phase6/README.md) · [Evaluación editorial](phase6/editorial/REVIEW.md)

En doce fragmentos acíclicos, a ±0,05 kcal/mol, se certificaron siete selecciones y cinco casos de imposibilidad. El GP necesitó 33 de 60 consultas y el control uniforme 34. En una comparación física independiente de los recuentos simulados, la CPU bajó de 375,45 a 218,36 segundos. Los ensayos incluyen 165 nuevos cálculos DF-MP2. El artículo sigue en revisión interna, sin depósito público ni envío.

Con el entorno de fase 4 activo, ejecutar `python -m phase6.demo --id 134` para ver una prueba negativa y `bash phase6/reproduce.sh offline` para reconstruir las tablas.

## Fase 5 · Validación externa en TorsionNet500

[Resumen de una página](phase5/paper/resumen.pdf) · [Manuscrito](phase5/paper/main.pdf) · [Resultados y reproducción](phase5/README.md) · [Trazas](phase5/results/traces.csv) · [Réplica independiente pendiente](phase5/REPLICA.md)

En 32 fragmentos de 22 familias nuevas, el GP y el plan uniforme alcanzaron el mínimo retrospectivo de 77 consultas sobre 160. El ahorro medio por familia fue del 49,7 %. Se comprobaron 259 fragmentos con cinco y siete geometrías. En ocho fragmentos de bajo coste, el GP redujo la CPU un 63,2 % frente a la evaluación exhaustiva. Solo tres decisiones resistieron perturbaciones independientes de ±0,05 kcal/mol. El protocolo fue local y los datos son públicos. La página 5 del manuscrito presenta una extensión exploratoria que limita el exceso de consultas en el peor caso.

## Fase 4 · Tiempos de química cuántica

[Resumen en español](phase4/paper/resumen.pdf) · [Manuscrito](phase4/paper/main.pdf) · [Reproducción y límites](phase4/README.md) · [Energías](phase4/results/energies.csv)

En 20 moléculas pequeñas, GP y minimax requirieron 39 de 100 referencias DF-MP2. El ensayo de CPU comparó cinco estrategias y se repitió en orden inverso. Para ejecutar todas las fases instalar con `python -m pip install -r phase4/requirements.txt` y seguir las instrucciones de fase 4.

## Fase 3 · Métodos y sensibilidad al modelo

[Informe y reproducción](phase3/README.md) · [Resumen en español](phase3/paper/resumen.pdf) · [Suplemento científico](phase3/paper/main.pdf) · [Antecedentes](phase3/prior_art.csv)

Esta fase añade un buscador por caminos, un verificador SMT y un estudio sintético de adquisición bayesiana. Para ejecutar solo las fases 2 y 3 instala las dependencias con `python -m pip install -r phase3/requirements.txt`.

## Fase 2 · Experimento molecular

**¿Cuánta información necesitamos para decidir qué método ordena mejor las conformaciones de una molécula?** Este trabajo combina el proceso gaussiano de [AxisForgeBO](https://github.com/untiojovial/AXISFORGE3D/blob/80013bcb260dbbb6e6b620f115a441e8cc020015/axisforge_bo/models.py) con una prueba combinatoria de optimalidad o imposibilidad.

[Resumen en español](paper/resumen.pdf) · [Manuscrito en inglés](paper/main.pdf) · [Auditoría](docs/AUDITORIA.md) · [Plan por fases](docs/FASES.md) · [Protocolo](phase2/PROTOCOL.md) · [Resultados](phase2/results/summary.csv)

Este paquete reconstruye la fase 2 tras una restauración de la máquina. La fase 1 original y su historial no están en esta copia. El protocolo local del commit `836c0b1` precede a la lectura externa reconstruida. No hubo prerregistro público. Las etiquetas externas ya son conocidas. Los estudios de coste mínimo y origen se hicieron después.

## Resultado

Se estudiaron 627 paneles de desarrollo y 32 externos. La unidad de análisis es una molécula. El simulador revela intervalos de energías de referencia ya calculadas. Las predicciones baratas se usan para planificar. La decisión exige un argumento válido para todos los órdenes compatibles con los intervalos observados.

| Estrategia | Coste medio externo | Consultas por panel |
|---|---:|---:|
| Referencia completa | 72,000 | 8,00 |
| GP limitado al nivel final | 45,478 | 5,05 |
| GP con predicciones pendientes barajadas | 14,819 | 5,69 |
| GP con tres niveles | 14,780 | 5,63 |
| Plan con prior intercambiable | 14,692 | 5,62 |
| Mínimo con conocimiento retrospectivo | 14,125 | — |

**La hipótesis principal falló.** El GP ahorró un 0,26 % frente al barajado, con intervalo bilateral del 95 % de −0,79 a 1,38 %. El límite unilateral inferior fue −0,62 % y debía superar el 5 %. La enumeración posterior acota el ahorro al 4,68 % bajo ese control y protocolo. La reducción del 67,50 % frente al GP limitado al nivel final corresponde al acceso por niveles a precios simulados. Falta demostrar ahorro de tiempo de química cuántica.

## Reproducción

Probado en Linux x86_64, Python 3.12.14 y g++ 14.2 con C++17. Desde la raíz del proyecto, en un entorno limpio, ejecuta

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m phase2.freeze
(cd phase2/results && sha256sum -c SHA256SUMS)
python -m unittest discover -s phase2 -t . -v
python -m phase2.check_frontier
```

El primer uso del GP descarga y ejecuta el módulo Python de AxisForgeBO tras validar su SHA-256. Se necesitan GitHub y raw.githubusercontent.com para la primera descarga de entradas. El módulo C++ se compila automáticamente. La caché local ignorada por Git reside en `.cache/`. Las nueve pruebas recorren 1.764 casos exhaustivos de tres objetos y 188 casos aleatorios de hasta siete, además de comprobar la adquisición, las tarifas y las huellas.

Para reproducir las tres colecciones sin sobrescribir las originales, usa el mismo entorno y un directorio nuevo. La igualdad binaria puede variar según la biblioteca numérica y la compresión.

```bash
D=$(mktemp -d)
python -m phase2.run --output "$D/dev.jsonl.gz" --workers 4
python -m phase2.run --source external --sensitivity --workers 2 --output "$D/external.jsonl.gz"
python -m phase2.run --source external --draws 64 --policies gp --workers 3 --output "$D/draw64.jsonl.gz"
for log in dev external draw64
do
  cmp "$D/$log.jsonl.gz" "phase2/results/$log.jsonl.gz" || exit 1
done
```

La auditoría y los análisis leen las colecciones incluidas y regeneran sus derivados. La auditoría completa tarda varios minutos. La primera llamada a analysis usa los mínimos de hindsight y genera panels.csv para frontier.

```bash
python -m phase2.audit
python -m phase2.hindsight
python -m phase2.analysis
python -m phase2.frontier
python -m phase2.check_frontier
python -m phase2.origin
python -m phase2.coupling
(cd phase2/results && sha256sum -c SHA256SUMS)
(cd paper && python tables.py && pdflatex -halt-on-error main.tex && pdflatex -halt-on-error resumen.tex)
```

El PDF requiere TeX Live, Latin Modern, TikZ, microtype, booktabs, fancyhdr e hyperref. Las tablas se generan desde los CSV. El texto y el gráfico del borrador son estáticos. El perfil opcional `python -m phase2.timing` reemplaza timing.csv con medidas propias de cada máquina y cambiará su huella. Ejecutarlo en una copia.

### Recálculo opcional de química

Las 768 predicciones ya están en [external_candidates.csv](phase2/external_candidates.csv). Para verificar su compatibilidad numérica y la exclusión de duplicados, con acceso adicional a api.github.com y codeload.github.com, ejecuta

```bash
python -m pip install tblite==0.8.0 cffi==2.1.1 pycparser==3.12
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m phase2.external
python -m phase2.overlap
python -m phase2.freeze
```

Las fuentes son [Folmsbee y Hutchison](https://github.com/ghutchis/conformer-benchmark/tree/0109c8ec7cff3c10d3617ed65392fffc81492755) y [37CONF8](https://github.com/grimme-lab/benchmark-37CONF8/tree/af5098b5b16ff01e27d9a309be815723c1f5ae71). Las coordenadas y tablas originales se recuperan de sus repositorios. Las trayectorias incluyen los intervalos adquiridos. Revisar licencias y citas antes de distribuir.

### Guía del código

- `data.py`, `external.py`, `overlap.py` y `reference.py` preparan paneles, identifican coincidencias y cotejan las dos representaciones de la referencia externa.
- `engine.cpp` resuelve el peor exceso de inversiones y busca refinamientos. Solo admite hasta 10 conformaciones y 16 métodos. `policy.py` implementa el GP, las nueve políticas y la interfaz de observaciones. El código −1 indica imposibilidad demostrada y −2 obliga a seguir consultando. Los enteros no negativos identifican un método robusto.
- `run.py` emite una línea JSON por trayectoria. Cada paso guarda índice, nivel, extremos enteros, pago y puntuación. El ancla se incluye en el coste. Los casos 0 a 3 son los definidos en `policy.CASES`.
- `audit.py` implementa un verificador independiente en Python. `analysis.py` obtiene contrastes pareados, intervalos y resúmenes por panel. `hindsight.py`, `frontier.py`, `check_frontier.py` y `origin.py` son análisis retrospectivos. Ninguno interviene en la política.
