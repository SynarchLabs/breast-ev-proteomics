# Fuentes, decisiones y límites

## Fuentes

| Estudio | Material utilizado | Archivo incluido |
|---|---|---|
| [Shen et al., 2023](https://doi.org/10.3390/ijms24044033) · [PXD038553](https://www.ebi.ac.uk/pride/archive/projects/PXD038553) | Matriz murina limpia en log₂, 2,135 proteínas × 20 muestras. Cinco grupos de cuatro mediciones. Tablas suplementarias S4 y S7. | [mouse.csv](../data/input/mouse.csv), [S4](../data/input/shen_s4.csv), [S7](../data/input/shen_s7.csv) |
| [Xu et al., 2024](https://doi.org/10.1158/0008-5472.CAN-23-3998) · iProX IPX0003429000 | Vesículas extracelulares de suero. S3 procesada, 114 muestras y 356 proteínas. | [xu.csv](../data/input/xu.csv) |
| [Hyon et al., 2025](https://doi.org/10.1002/jev2.70089) | Vesículas extracelulares de plasma. S2, hoja Protein ID. Subconjunto de 18 proteínas, 100 tumores y 30 controles normales. | [hyon.csv](../data/input/hyon.csv) |
| [Mertins et al., 2016](https://doi.org/10.1038/nature18003) · [UCSC Xena](https://xenabrowser.net/) | Tejido tumoral CPTAC, tabla 03 Global-Proteome-G3. Subconjunto de 16 proteínas en 80 tumores, con etiquetas PAM50 de la tabla de Xena. | [cptac.csv](../data/input/cptac.csv) |

Las fuentes conservan sus condiciones de uso. Este repositorio no concede una licencia sobre datos de terceros. Antes de abrir el repositorio al público, confirma que las condiciones de cada suplemento permiten redistribuir estas tablas derivadas y que el equipo autoriza difundir las figuras del manuscrito. Al reutilizar los datos, cita los estudios originales.

Las filas humanas usan códigos locales X, H o C, seguidos del número de fila. No representan personas emparejadas entre estudios. En Hyon se conserva el conjunto de medición en `batch`. La columna `subtype` identifica el grupo. Los campos vacíos indican valores ausentes o campos que no aplican. Los datos de entrada de Xu conservan los valores mínimos, sin reemplazarlos antes de la auditoría.

## Desde las fuentes locales

Los CSV de entrada ya permiten ejecutar la ruta. Si se dispone de la carpeta original `Ruta_computacional_V7`, se pueden generar copias aparte y contrastarlas con las incluidas.

```bash
python scripts/00_import.py /ruta/a/Ruta_computacional_V7 runs/importacion
python scripts/00_reference.py /ruta/a/Ruta_computacional_V7 runs/referencias
python run.py --verify-only
```

El último comando verifica la copia distribuida. [sources.csv](../data/input/sources.csv) registra los diez archivos de origen de la importación. [checksums.sha256](../checksums.sha256) protege las 55 tablas y 22 imágenes incluidas frente a cambios accidentales. La reproducción empieza en matrices procesadas y resultados de búsquedas ya guardados. No se procesaron espectros de masas ni se hicieron nuevas consultas BLAST.

## De la proteína a la predicción

1. El contraste murino compara la media log₂ del grupo con la de la referencia mediante Welch bilateral. Se aplica Benjamini–Hochberg dentro de cada contraste. El filtro estricto exige q < 0.05 y |log₂FC| ≥ 1. El intermedio baja el corte a log₂(1.5). La unión de los cuatro contrastes contra control contiene 123 accesiones distintas.
2. La reconstrucción de S4 usa ANOVA de una vía con p < 0.05 y razones de medias en escala lineal mayores que 1.5 o menores que 0.67 en algún contraste con control. Se verifican las 348 accesiones. Al considerar los diez pares se obtienen 409. La regla posterior evaluada para S7 retiene 223 candidatas, de las que 94 aparecen en S7. Se comprobó su identidad y sus cambios log₂. El criterio adicional que explicaría la reducción sigue abierto.
3. La coincidencia de símbolos incorpora los alias explícitos de [02_candidates.py](../scripts/02_candidates.py). La búsqueda estricta registra 42 accesiones humanas entre 45 candidatas. La tabla focalizada contiene 17 correspondencias verificadas de 18. PPA1 está pendiente. Se exige taxón 9606 y E ≤ 0.001. Un hit de secuencia no establece por sí solo ortología uno a uno.
4. En Xu, el modelado convierte valores inferiores a 0.001 en ausentes y aplica log₂ al resto. Para detección se usa presencia tras ese corte. En Hyon se empareja la accesión exacta dentro de listas separadas por punto y coma. CPTAC utiliza la fila de mayor scoreUnique por gen y muestras primarias con sufijo -01. Las abundancias de cohortes diferentes se evalúan por separado.
5. En A y B se ordenan los genes por la distancia absoluta de su AUC univariada a 0.5 en el entrenamiento. Se toman hasta cinco y los empates se resuelven por símbolo. B añade evidencia de secuencia y cobertura ≥ 25% en cada subtipo del entrenamiento. La ruta común parte de ocho candidatas con cobertura en las matrices. C fija las listas de consenso por frecuencia en 15 pliegues de Xu y también evalúa el panel A histórico. En Xu, la elección previa del consenso impide interpretar C como una estimación independiente de la selección.
6. Los bosques usan pesos balanceados y 300 árboles, salvo el panel B binario con 500. Se imputa la mediana dentro del entrenamiento. Se usan cinco pliegues estratificados para cada semilla 42, 142 y 242. La semilla del bosque es diez veces la semilla de partición más el número de pliegue (1–5). Cada fila OOF contiene una predicción de una muestra apartada del ajuste de ese pliegue.
7. La AUC por clase se calcula frente al resto con todas las predicciones OOF de una repetición. Se informa la media y los extremos de las tres repeticiones. Para la etiqueta predicha se usa la probabilidad máxima en multiclase y el umbral 0.5 en binario. Las repeticiones comparten muestras y sus extremos no constituyen intervalos de confianza.
8. El cribado logístico considera las 9,384 combinaciones de 2 a 5 entre 17 candidatas por objetivo. La imputación y la estandarización se estiman en cada entrenamiento. La búsqueda reutiliza los mismos datos para comparar miles de modelos. Las mejores puntuaciones son exploratorias. Los máximos bajo permutación incluidos en la carpeta histórica proceden de la versión anterior.

| Lista | Proteínas | Comparación |
|---|---|---|
| Panel A | HEXA, H2AZ2, B2M, RPL7, CFL2 | Xu, cuatro subtipos |
| Panel B | RPS10, H1-5, C8A, CD9, B2M | Hyon, 43 TNBC y 30 normales |
| Consenso común | FN1, RPN1, YARS1, UGP2, B2M | Xu, Hyon y CPTAC con ajuste interno independiente. También Hyon binario. |

## Auditorías de la matriz

El mínimo exacto se calcula de nuevo por muestra después de excluir el panel A. El recuento bajo 0.001 se calcula por separado. Los pares se forman entre cada TNBC y cada tumor de otro subtipo. En Xu, las cinco proteínas del panel A superan el mínimo de la muestra en 23 de 23 TNBC y 9 de 91 tumores restantes. La tabla procesada por sí sola no identifica la causa del patrón.

Para CFL2 se usan los valores publicados, sin imputación ni corte. La concordancia es la fracción de pares en los que TNBC tiene el valor mayor, más la mitad de la fracción de empates. En Hyon hay dos tumores sin valor numérico. Entre los 98 evaluables, 94 comparten el valor modal. Dentro del mismo conjunto de medición hay 150 empates y tres pares con valor menor en TNBC. Los pares comparten muestras y no son observaciones independientes.

## Diferencia en el panel B

El reentrenamiento local se realizó en Python 3.9.6 con las [versiones registradas](../requirements-tested.txt). La referencia guardada informa NumPy 2.5.5 y el entorno local utilizó 2.0.2. Al ejecutar la rutina histórica desde el Excel y la ruta actual desde los CSV en el mismo entorno, coincidieron datos, etiquetas y las 219 probabilidades del panel B. La causa exacta de la diferencia con la salida histórica permanece abierta.

| Semilla | AUC histórica | AUC reproducida |
|---|---:|---:|
| 42 | 0.774031 | 0.779457 |
| 142 | 0.682946 | 0.684496 |
| 242 | 0.695736 | 0.693798 |
| Media | 0.717571 | 0.719251 |

La figura S7 conserva la salida histórica. [04_comparison.csv](../results/tables/04_comparison.csv) incluye ambas medias y su diferencia. En los otros 25 contrastes de referencia la diferencia absoluta es inferior a 10⁻⁸. Para nuevas ejecuciones, conserva el entorno y revisa la columna `delta` antes de actualizar el manuscrito.
