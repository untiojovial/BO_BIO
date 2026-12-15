# Auditoría de antecedentes de untiojovial

Se enumeraron 18 repositorios públicos visibles en la API de GitHub. Se inspeccionaron los árboles de las ramas por defecto de los seis proyectos relacionados con optimización bayesiana y sus documentos de entrada. BO_BIO no devolvió un HEAD remoto. Esta revisión es temática y limitada a las versiones indicadas. No incluye repositorios privados, una comprobación de cada prueba formal ni una réplica de cada artículo. Los enlaces fijan revisiones para que puedan revisarse las atribuciones.

| Proyecto y fuente | Antecedente | Qué se usa en BO_BIO |
|---|---|---|
| [AXISFORGE3D](https://github.com/untiojovial/AXISFORGE3D/tree/80013bcb260dbbb6e6b620f115a441e8cc020015) | Optimización, planificación de agarres y comparación de representaciones. | Se reutiliza directamente axisforge_bo/models.py. La media, los contrastes, la adquisición y el verificador de rankings son de este proyecto. |
| [PRISM-BO](https://github.com/untiojovial/PRISM-BO/tree/8bd988d57c3e24762cbb825b57c7abcbde4bf087) | Validación de transferencia en KITTI y separación entre ajuste y certificación. | El predictor ordena consultas y el certificado se evalúa con un criterio independiente de su calibración. |
| [coupled-harm-bo](https://github.com/untiojovial/coupled-harm-bo/tree/10169685bab2016803e7d9d392508284608f9f17) | La tasa de daño entre optimizadores depende de cómo se acopla su aleatoriedad. | El suplemento S1 calcula extremos exactos con marginales empíricas uniformes mediante asignación lineal. La cuestión es afín a la del artículo. Aquí no se estima la curva de Bernstein de aquel modelo. |
| [NEW_BO_IDEA](https://github.com/untiojovial/NEW_BO_IDEA/tree/d68151ee0b548f68d9496616f2685800a8a41101) | BIFROST-BO, fidelidades, verificación y coste paralelo para SLAM. | La distinción entre información y coste motiva comparar precios, consultas y tiempo. Esta evaluación es secuencial. |
| [BO_CHARGE_BATTERY](https://github.com/untiojovial/BO_CHARGE_BATTERY/tree/7469153b13c711248708c9427bbc71909fabc367) | Geocharge aprende una función latente y compara con una cota certificada de coste. | Una energía afecta simultáneamente a muchas inversiones. Se analiza cuánto margen de ahorro existe con esa estructura. Las observaciones por intervalo requieren otra inferencia. |
| [BO_PROJECT_PROTEINS](https://github.com/untiojovial/BO_PROJECT_PROTEINS/blob/e9e8563ace8af3913a1d33cb848bb0ced62246da/COMITE_PRISM_FOLD.md) | PRISM-FOLD estudia el coste de una decisión con emparejamiento desconocido. | Aquí cada geometría tiene identificación conocida. La incertidumbre nace de la resolución de las energías y de los órdenes compatibles. No se reutiliza el banco de proteínas. |

## Resultado derivado de esta lectura

En fase 2 el ahorro medio se calcula con las medias marginales por molécula. Ese estimando es invariante al emparejamiento de las semillas. La probabilidad de que una ejecución cueste más sí cambia. El [suplemento S1](../paper/main.pdf) y [los datos por molécula](../phase2/results/coupling.csv) separan ambas preguntas. El intervalo de 6,56 % a 21,25 % contra el barajado describe acoplamientos posibles de las 20 semillas observadas por molécula. No mide la incertidumbre de generalización.

## Otros repositorios enumerados

Aulas-infrautilizadas, deus_vult_apologetics, InfinityCode, Isa-and-Edu-YT-to-MP3, Isa-and-Edu-YT-to-MP4, juego_Romareda_bueno, Modulo_voz, pcb_software, Popscorne, Pruebas y Zaragoza-City. Quedaron fuera de la lectura técnica por falta de una conexión evidente en sus metadatos. Las afirmaciones de prioridad requieren la revisión descrita en [FASES.md](FASES.md).
