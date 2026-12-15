# Plantilla de réplica con custodia independiente

**Estado pendiente.** Este documento sirve para acordar un estudio posterior con una entidad independiente. Los 500 fragmentos de TorsionNet500 y los demás bancos de este repositorio quedan como desarrollo. Una persona distinta tendrá que aceptar la custodia y el registro antes de generar evidencias confirmatorias. No se ha enviado material a terceros.

## Acta que deben completar los responsables

| Campo | Decisión que debe quedar registrada antes de acceder a resultados |
|---|---|
| Responsabilidad | Identidad y afiliación de quien genera las referencias, quien mantiene el código y quien ejecuta la auditoría. Declaración de acceso previo y conflictos. |
| Banco reservado | Procedencia, permiso de uso, fecha de corte, huellas de estructuras, familias y orden de índices. Conservar causas de exclusión y contrastar con todos los bancos anteriores. |
| Referencia | Definir nivel de teoría, geometrías de entrada, carga, estado electrónico, unidades, convergencia, precisión exigida, tolerancia química y regla para empates o abstención. |
| Hipótesis | Elegir un solo contraste principal. Si se estudia valor bayesiano, comparar con el plan uniforme exacto. Si se estudia la garantía de exceso, fijar el límite de pérdida aceptable en coste esperado, su justificación y el método de medición. |
| Diseño | Número de familias, paneles por familia y ponderación. Prever costes de cálculo, tiempos de planificación, fallos y repeticiones. Registrar semillas, política, estimador, umbral, regla de decisión y análisis de sensibilidad. |
| Registro | Identificador público y fecha, revisión de código, archivo de entorno, huellas SHA-256 de tablas de decisiones y compromiso criptográfico de las referencias ocultas. |

## Separación de responsabilidades

1. El custodio conserva las referencias en un entorno distinto. Entrega identificadores opacos, estructuras, ángulos y metadatos autorizados. Elimina propiedades, nombres, índices ordenados por energía y ficheros auxiliares que puedan revelar resultados. Conserva la correspondencia y genera el compromiso con una sal privada aleatoria.
2. El equipo verifica la separación de familias y calcula con los predictores las cotas de ahorro y el intervalo de diferencias posibles entre brazos sobre todos los órdenes. Si el umbral está garantizado por construcción o es inalcanzable, documentar el diagnóstico y diseñar otra pregunta antes de registrar. No retirar paneles después de conocer su resultado.
3. Dimensionar el contraste con simulaciones por familia que incluyan dependencia interna, incertidumbre sobre el prior, discordancia, empates y fallos. Los 22 grupos del análisis actual no justifican por sí solos otro tamaño muestral. Si el banco es pequeño, registrar explícitamente una estimación descriptiva.
4. Registrar el protocolo y los artefactos congelados. El custodio ejecuta una única evaluación. Si se necesita interacción, devuelve solo el rango de inserción de cada consulta aceptada y registra cada paso. El código de fase 5 usa etiquetas locales para auditoría retrospectiva y debe mantenerse fuera del proceso de planificación reservado.
5. Un tercero valida las huellas y comprueba las decisiones, la precisión y los costes. Publicar, cuando las licencias lo permitan, los resultados nulos, cambios de protocolo y fallos junto con el registro. Documentar las restricciones de acceso si las referencias permanecen cerradas.

Para la evaluación editorial, revisar primero la bibliografía sobre árboles de decisión con garantías por instancia y minimización de coste de certificados. Determinar la revista, categoría y año del cuartil en la fecha de envío. Mantener la extensión posterior separada del análisis que quedó fijado en Git.
