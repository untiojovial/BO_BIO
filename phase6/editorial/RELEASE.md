# Antes de depositar o enviar

El paquete es una versión de revisión. No se realizó ningún envío, depósito público, registro de estudio ni cesión de derechos. No se ha asignado un DOI. Los materiales de las fases anteriores se incluyen para auditoría local y trazabilidad.

## Responsables y revisión humana

- [ ] Identificar a las personas que asumen responsabilidad por el artículo, orden de autoría, ORCID, afiliaciones y contacto. Completar roles CRediT con aportaciones reales y obtener aprobación del texto final de cada firmante.
- [ ] Incorporar financiación, conflictos, disponibilidad de datos y demás declaraciones solicitadas por la revista. No inferir ausencia de conflictos o financiación.
- [ ] Revisar con un especialista la pertinencia del panel, el estado electrónico, la base, la optimización previa de los ángulos y la precisión para la aplicación. La prueba matemática cubre el contrato de datos.
- [ ] Revisar las dos demostraciones y su precedencia bibliográfica. Comprobar especialmente el uso de contactos cerrados, centros enteros, órdenes de predictores fijos y el modelo de centros no medidos sin cotas.
- [ ] Validar el título, la estrategia estadística y la denominación de cada análisis como fijado, posterior o histórico. El diseño de fase 6 se guardó localmente. La réplica nueva custodiada por terceros sigue pendiente, según [la plantilla existente](../../phase5/REPLICA.md).
- [ ] Confirmar normas editoriales sobre IA, límites, tasas y formato en la guía del destino definitivo. Seleccionar una sola carta, completar la firma y las declaraciones verificadas, y actualizar los metadatos de los PDF. Revisar la declaración propuesta que aparece a continuación.

## Texto propuesto sobre IA para revisión de los autores

OpenAI Codex was used to develop the computational design, implement and test the software, conduct numerical analyses, inspect selected literature and draft the manuscript, figures and supplemental materials. The calculations used the software and input records identified in the reproducibility archive. The scope of human verification and the authors responsible for each part must be specified before submission.

## Derechos y trazabilidad

| Material | Estado y tratamiento |
|---|---|
| Código y manuscrito propios de BO_BIO | No consta una licencia general en la raíz. La persona titular debe elegir y aprobar condiciones de distribución. No se ha impuesto una licencia ni simulado consentimiento. |
| Geometrías y valores derivados de TorsionNet500 | Repositorio original con [licencia MIT de Pfizer](../../phase5/TorsionNet-LICENSE.txt). Conservar el aviso y citar la versión. La copia de OpenFF se compara por SHA-256. Las nuevas energías DF-MP2 se calcularon en este proyecto. |
| AxisForgeBO | [Licencia Apache 2.0](https://github.com/untiojovial/AXISFORGE3D/blob/80013bcb260dbbb6e6b620f115a441e8cc020015/LICENSE) en la revisión consultada. El paquete guarda parámetros numéricos. El módulo externo se descarga con comprobación SHA-256 para el modo de regeneración. No se distribuye su código en la caché. |
| Benchmarks anteriores | Conservar atribuciones y confirmar derechos de redistribución de Folmsbee y Hutchison y de 37CONF8 antes de publicar material derivado. El ZIP de continuidad no es un depósito público aprobado. |
| Programas científicos y artículos | Se citan el software y sus versiones. No se incluyen las dependencias binarias ni los PDF externos revisados. Solo se conserva el extracto de cuatro registros de SJR con procedencia. No es parte de los resultados científicos. |

## Cierre de versión

1. Repetir la verificación desde un directorio limpio y comparar las huellas. Los ficheros de tiempos nuevos deben archivarse por separado.
2. Una vez aclarados derechos y autoría, seleccionar los datos que pueden hacerse públicos. Excluir registros cuyo permiso no se haya verificado. Mantener scripts de obtención y huellas cuando sea posible.
3. Tras autorización del titular, depositar la versión en un repositorio con identificador persistente, incorporar el DOI real y actualizar la declaración de disponibilidad.
4. Ajustar el texto al destino, eliminar notas internas del borrador y comprobar que las cartas y el manuscrito concuerdan. Obtener aprobación explícita para el envío externo.
