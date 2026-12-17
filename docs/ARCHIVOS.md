# Inventario de los 55 CSV

Los archivos se leen en UTF-8 con coma como separador y punto decimal. Las filas no incluyen el encabezado. Los genes de una lista se separan por punto y coma. Los prefijos numéricos coinciden con el [recorrido del código](../README.md#recorrido-por-el-código).

## 01 · Entradas

| Archivo | Filas | Columnas | Contenido |
|---|---:|---:|---|
| [accessions.csv](../data/input/accessions.csv) | 34 | 4 | Procedencia por accesión de los subconjuntos Hyon y CPTAC |
| [blast_focused.csv](../data/input/blast_focused.csv) | 18 | 9 | Candidatas focalizadas con estado de verificación |
| [blast_strict.csv](../data/input/blast_strict.csv) | 45 | 5 | Resultados históricos de la búsqueda estricta |
| [cptac.csv](../data/input/cptac.csv) | 80 | 18 | Tejido, etiquetas PAM50 y 16 proteínas |
| [hyon.csv](../data/input/hyon.csv) | 130 | 21 | Plasma, subtipos, conjunto de medición y 18 proteínas |
| [mouse.csv](../data/input/mouse.csv) | 2,135 | 23 | Matriz log₂ murina con cuatro mediciones por grupo |
| [shen_s4.csv](../data/input/shen_s4.csv) | 348 | 1 | Accesiones alteradas publicadas en S4 |
| [shen_s7.csv](../data/input/shen_s7.csv) | 94 | 6 | Clases y cambios de la tabla publicada S7 |
| [sources.csv](../data/input/sources.csv) | 10 | 2 | SHA-256 de las fuentes de entrada |
| [xu.csv](../data/input/xu.csv) | 114 | 358 | Suero, etiquetas y las 356 proteínas en la escala suministrada |

## 02 · Resultados reproducidos

| Archivo | Filas | Columnas | Contenido |
|---|---:|---:|---|
| [01_counts.csv](../results/tables/01_counts.csv) | 6 | 5 | Totales y dirección de cambio por contraste |
| [01_s7.csv](../results/tables/01_s7.csv) | 94 | 17 | Coincidencias verificadas entre regla y publicación |
| [01_shen.csv](../results/tables/01_shen.csv) | 2,135 | 13 | ANOVA, razones y pertenencia a S4, S7 y extensión a diez pares |
| [01_union.csv](../results/tables/01_union.csv) | 123 | 5 | Pertenencia a los cuatro contrastes con control |
| [01_welch.csv](../results/tables/01_welch.csv) | 12,810 | 9 | Cambio log₂, p, q y filtro por proteína y contraste |
| [02_counts.csv](../results/tables/02_counts.csv) | 5 | 3 | Número de accesiones y símbolos en Xu por filtro |
| [02_membership.csv](../results/tables/02_membership.csv) | 2,135 | 16 | Reglas aplicadas a cada proteína del contraste primario |
| [02_pools.csv](../results/tables/02_pools.csv) | 205 | 3 | Genes de entrada por estrategia antes de seleccionar |
| [02_strict_hits.csv](../results/tables/02_strict_hits.csv) | 45 | 19 | Contraste estricto unido con las correspondencias humanas |
| [03_consensus.csv](../results/tables/03_consensus.csv) | 6 | 2 | Listas fijas y panel A |
| [03_folds.csv](../results/tables/03_folds.csv) | 810 | 7 | Proteínas de cada ajuste por pliegue |
| [03_oof.csv](../results/tables/03_oof.csv) | 18,078 | 15 | Predicciones fuera de pliegue, etiqueta y probabilidades por clase |
| [04_ablation.csv](../results/tables/04_ablation.csv) | 5 | 15 | Efecto de retirar una proteína del panel A |
| [04_comparison.csv](../results/tables/04_comparison.csv) | 26 | 16 | Medias históricas, recalculadas y diferencias |
| [04_metrics.csv](../results/tables/04_metrics.csv) | 212 | 14 | Métricas por clase y promedios multiclase |
| [04_repeats.csv](../results/tables/04_repeats.csv) | 636 | 11 | AUC, sensibilidad y especificidad de cada repetición |
| [04_selection.csv](../results/tables/04_selection.csv) | 182 | 6 | Frecuencia por gen en 15 ajustes de abundancia |
| [05_coverage.csv](../results/tables/05_coverage.csv) | 356 | 9 | Proporción por proteína y subtipo sobre cada criterio de cobertura |
| [05_panel_coverage.csv](../results/tables/05_panel_coverage.csv) | 4 | 3 | Muestras con el panel A completo por encima del mínimo |
| [05_xu_pairs.csv](../results/tables/05_xu_pairs.csv) | 4 | 14 | Pares ordenados, empatados e invertidos de Xu |
| [05_xu_samples.csv](../results/tables/05_xu_samples.csv) | 228 | 6 | Mínimos y recuentos por muestra con y sin el panel A |
| [06_cfl2_pairs.csv](../results/tables/06_cfl2_pairs.csv) | 3 | 9 | Concordancia y empates de CFL2 por cohorte y dentro del mismo set |
| [06_cfl2_values.csv](../results/tables/06_cfl2_values.csv) | 214 | 5 | Valores procesados originales de CFL2 antes de excluir ausencias |
| [06_hyon_sets.csv](../results/tables/06_hyon_sets.csv) | 58 | 5 | CFL2 por conjunto y subtipo con recuento del valor modal global |
| [08_LumA.csv](../results/tables/08_LumA.csv) | 9,384 | 3 | Todas las combinaciones exploratorias para Luminal A |
| [08_TNBC.csv](../results/tables/08_TNBC.csv) | 9,384 | 3 | Todas las combinaciones exploratorias para TNBC |

## 03 · Referencias históricas

| Archivo | Filas | Columnas | Contenido |
|---|---:|---:|---|
| [ablacion_panel_A.csv](../data/reference/ablacion_panel_A.csv) | 15 | 5 | Rendimiento del panel A al retirar genes |
| [cruce_combinaciones_cribado_completo.csv](../data/reference/cruce_combinaciones_cribado_completo.csv) | 9,384 | 6 | Cribado original para TNBC con identidad de secuencia |
| [cruce_combinaciones_nulo.csv](../data/reference/cruce_combinaciones_nulo.csv) | 40 | 3 | Máximos bajo permutación para TNBC |
| [cruce_combinaciones_top.csv](../data/reference/cruce_combinaciones_top.csv) | 45 | 20 | Combinaciones priorizadas para TNBC y comparaciones |
| [diagnostico_deteccion.csv](../data/reference/diagnostico_deteccion.csv) | 18 | 5 | AUC utilizando presencia en lugar de abundancia |
| [diagnostico_univariado.csv](../data/reference/diagnostico_univariado.csv) | 142 | 5 | Cobertura y discriminación descriptiva por proteína |
| [importancia_por_pliegue.csv](../data/reference/importancia_por_pliegue.csv) | 405 | 6 | Importancia Gini y por permutación |
| [luminal_a_cribado_completo.csv](../data/reference/luminal_a_cribado_completo.csv) | 9,384 | 6 | Cribado original para Luminal A con identidad de secuencia |
| [luminal_a_nulo.csv](../data/reference/luminal_a_nulo.csv) | 40 | 3 | Máximos bajo permutación para Luminal A |
| [luminal_a_top.csv](../data/reference/luminal_a_top.csv) | 50 | 16 | Combinaciones priorizadas para Luminal A y comparaciones |
| [metricas_globales_resumen.csv](../data/reference/metricas_globales_resumen.csv) | 41 | 12 | Métricas globales de listas fijas |
| [metricas_por_clase_resumen.csv](../data/reference/metricas_por_clase_resumen.csv) | 164 | 17 | Métricas por subtipo de listas fijas |
| [overlap_analysis.csv](../data/reference/overlap_analysis.csv) | 123 | 4 | Clasificación previa del solapamiento murino por etapas |
| [panel_a_mas_nuevas.csv](../data/reference/panel_a_mas_nuevas.csv) | 10 | 10 | Ampliaciones exploratorias del panel A |
| [panel_comun_resumen.csv](../data/reference/panel_comun_resumen.csv) | 4 | 7 | Rendimiento del panel común por cohorte |
| [paneles_blast_provisionales.csv](../data/reference/paneles_blast_provisionales.csv) | 6 | 7 | Consenso y frecuencia para candidatas con secuencia |
| [paneles_blast_seleccion_por_pliegue.csv](../data/reference/paneles_blast_seleccion_por_pliegue.csv) | 90 | 7 | Selecciones históricas de las rutas con BLAST |
| [rendimiento_por_pliegue.csv](../data/reference/rendimiento_por_pliegue.csv) | 90 | 7 | Métricas originales desglosadas por pliegue |
| [v8_auc.csv](../data/reference/v8_auc.csv) | 26 | 6 | Referencia normalizada para la comparación de 26 AUC |

## Claves de las tablas de modelado

- `cohort` identifica la matriz. `experiment` separa las estrategias A, B, C, binaria, individual, ablación y extensión. `route` identifica el filtro, la lista o el gen.
- `mode` distingue abundancia y detección. `seed` identifica la repetición y `fold` el pliegue apartado.
- `sample` identifica la fila dentro de la cohorte. `truth` y `prediction` contienen etiqueta observada y predicha. Las columnas con nombres de clase contienen las probabilidades.
- `target` es la clase positiva en la comparación frente al resto. `delta` es AUC reproducida menos AUC histórica. En ablación, `delta_full_minus_without` es la AUC completa menos la AUC al quitar una proteína.
- `pairs` es el total de pares comparables. En CFL2, `greater` cuenta los pares con valor mayor en TNBC y `tied` los empates. En la auditoría de Xu, `ordered` cuenta pares con menos mínimos en TNBC.
