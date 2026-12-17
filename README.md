# Proteómica de vesículas extracelulares en cáncer de mama

¿Qué proteínas de un modelo murino podemos estudiar también en humanos? Comparamos cinco filtros de selección y evaluamos cuánto cambia la clasificación de los subtipos de cáncer de mama cuando un modelo usa solo el patrón de detección de proteínas.

[**Abrir en Colab**](https://colab.research.google.com/github/SynarchLabs/breast-ev-proteomics/blob/main/Tesis_EV.ipynb) · [Ver el notebook](Tesis_EV.ipynb) · [Descargar el proyecto](https://github.com/SynarchLabs/breast-ev-proteomics/archive/refs/heads/main.zip) · [Métodos y fuentes](docs/METODOS.md)

![De 2,135 proteínas murinas a cinco filtros de selección y tres cohortes humanas. Xu incluye 114 muestras de suero, Hyon 130 de plasma y CPTAC 80 de tejido.](study_overview.png)

El gráfico de la izquierda muestra el cambio de abundancia entre tumor y control. El morado señala las 37 proteínas que disminuyeron y el verde las 8 que aumentaron con el filtro estricto. De esas 45 proteínas, **3 coinciden por símbolo génico con la matriz de Xu**. Al ampliar la búsqueda a la lista de Shen S4, las coincidencias aumentan a 15.

Las vesículas extracelulares (VE) se estudiaron en suero y plasma. El tejido tumoral de CPTAC aporta una comparación adicional. Los recuentos de la derecha corresponden a las matrices completas de entrada y cada análisis usa el subconjunto adecuado para su pregunta.

## Explorar el estudio

| Si quieres… | Empieza aquí |
|---|---|
| Seguir el análisis paso a paso | [Código por etapa](#recorrido-por-el-código) |
| Identificar una matriz o un resultado | [Inventario de los 55 CSV](docs/ARCHIVOS.md) |
| Comparar abundancia y detección | [Gráficas de los modelos](results/figures/discovery.png) · [Métricas por clase](results/tables/04_metrics.csv) |
| Examinar la cobertura y los empates de CFL2 | [Auditorías de Xu y Hyon](results/figures/audit.png) |
| Consultar las figuras del manuscrito V8.1 | [Figuras 1–8 y S1–S12](docs/FIGURES.md) |

## Empezar en Colab

1. Abre el [notebook en Google Colab](https://colab.research.google.com/github/SynarchLabs/breast-ev-proteomics/blob/main/Tesis_EV.ipynb) y descarga el [ZIP del repositorio](https://github.com/SynarchLabs/breast-ev-proteomics/archive/refs/heads/main.zip).
2. Elige **Ejecutar todas** y selecciona el ZIP completo cuando el cuaderno lo solicite.
3. Deja `REENTRENAR = False` para usar las predicciones guardadas o activa la opción para volver a entrenar los modelos. El cribado exhaustivo y la descarga de resultados tienen casillas independientes.

## Ejecutar en una computadora

En la carpeta principal, con Python 3.11 y un entorno virtual nuevo, ejecuta lo siguiente en macOS o Linux. En Windows PowerShell activa el entorno con `.venv\Scripts\Activate.ps1`.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-tested.txt
python run.py
python -m unittest discover -s tests -v
```

El modo rápido calcula las etapas 01, 02 y 04–07. Solo recupera del paso 03 la lista de consenso, los genes por pliegue y las predicciones de la ejecución incluida. Los resultados se escriben en `runs/current/`. Se pueden repetir los cálculos sin internet después de instalar las dependencias.

Para entrenar de nuevo y guardar una ejecución separada, usa estos comandos.

```bash
python run.py --refit --name nuevo
EV_TEST_RUN=nuevo python -m unittest discover -s tests -v
```

El cribado opcional usa regresión logística y puede tardar varios minutos por subtipo. Las dos tablas completas ya están en [results/tables](results/tables). Para repetirlo, usa los comandos siguientes. Añade `--limit 3` para una prueba corta por tamaño o `--permutations 10` para volver a estimar máximos bajo permutación.

```bash
python scripts/08_screen_protein_panels.py --target TNBC
python scripts/08_screen_protein_panels.py --target LumA
```

## Recorrido por el código

Los pasos 00a y 00b son opcionales. Los CSV ya están preparados para empezar en el paso 01.

| Paso | Pregunta y operación | Archivo para revisar |
|---|---|---|
| [00a_prepare_proteomics_data.py](scripts/00a_prepare_proteomics_data.py) | Preparar las matrices proteómicas desde las fuentes de la V7. | [Huellas de origen](data/input/sources.csv) |
| [00b_collect_reference_results.py](scripts/00b_collect_reference_results.py) | Reunir los resultados de la V7 para comparar las AUC. | [Referencia](data/reference/v8_auc.csv) |
| [01_test_murine_differential_abundance.py](scripts/01_test_murine_differential_abundance.py) | ¿Qué proteínas cambian y cuáles coinciden con Shen? | [Seis contrastes](results/tables/01_counts.csv) |
| [02_map_mouse_to_human_proteins.py](scripts/02_map_mouse_to_human_proteins.py) | ¿Qué se pierde al pasar de ratón a humano? | [Candidatas por filtro](results/tables/02_counts.csv) |
| [03_train_random_forests.py](scripts/03_train_random_forests.py) | ¿Qué proteínas se eligen en cada pliegue? | [Genes elegidos](results/tables/03_folds.csv) |
| [04_evaluate_classifier_performance.py](scripts/04_evaluate_classifier_performance.py) | ¿Qué cambia frente a las AUC históricas? | [Comparación](results/tables/04_comparison.csv) |
| [05_audit_xu_detection_patterns.py](scripts/05_audit_xu_detection_patterns.py) | ¿Se conserva el patrón de mínimos al quitar el panel A? | [Pares en Xu](results/tables/05_xu_pairs.csv) |
| [06_compare_cfl2_across_cohorts.py](scripts/06_compare_cfl2_across_cohorts.py) | ¿Cuántos pares empatan en cada cohorte? | [Pares de CFL2](results/tables/06_cfl2_pairs.csv) |
| [07_plot_discovery_and_audits.py](scripts/07_plot_discovery_and_audits.py) | ¿Cómo se ven estos resultados? | [Vista general](study_overview.png) y [gráficas](results/figures) |
| [08_screen_protein_panels.py](scripts/08_screen_protein_panels.py) | ¿Cómo se comportan las combinaciones de dos a cinco proteínas? | [TNBC](results/tables/08_TNBC.csv) y [Luminal A](results/tables/08_LumA.csv) |

[run.py](run.py) coordina la ejecución y [common.py](scripts/common.py) reúne rutas, paneles y semillas. [Las pruebas](tests/test_analysis.py) revisan el tamaño de las matrices, las identidades y recuentos, los pliegues, las métricas y los controles.

## Cómo interpretar los resultados

- **Xu.** Para el panel A fijo, la AUC media de TNBC frente al resto fue 0.896 con abundancia y 0.934 con indicadores de detección. El número de proteínas en el mínimo de cada muestra ordenó 2,093 de 2,093 pares. Al retirar el panel A se ordenaron 2,091, con un empate y una inversión. Este patrón global de la tabla procesada limita la interpretación biológica de las AUC.
- **CFL2.** En Hyon empataron 2,160 de 2,365 pares comparables. En Xu no hubo empates. La capacidad de ordenar muestras depende de la variación registrada en cada matriz.
- **Cohortes.** La lista común obtuvo AUC de 0.870 en Xu y 0.450 en Hyon para TNBC, y 0.854 en tejido CPTAC para Basal. Se ajustó un clasificador en cada cohorte. Basal por PAM50 y TNBC clínico son definiciones distintas. La utilidad clínica y la transferencia de un modelo congelado permanecen sin evaluar.

## Estado de la reproducción

Se volvieron a entrenar los bosques y se recalcularon los dos cribados. **25 de 26 AUC** de referencia coinciden a cinco decimales. El panel B en Hyon, TNBC frente a controles normales, pasó de 0.71757 a 0.71925. La [nota de reproducción](docs/METODOS.md#diferencia-en-el-panel-b) detalla la comprobación. Las 9,384 combinaciones de cada objetivo coinciden con sus puntuaciones históricas.

Se incluyen matrices derivadas, tablas históricas y resultados con códigos de muestra internos. Las búsquedas de secuencia, los análisis históricos de permutación y las ilustraciones originales se conservan para consulta. No se distribuyen espectros, hojas clínicas originales ni el manuscrito editable. Consulta los [créditos y condiciones de las fuentes](docs/METODOS.md#fuentes) antes de reutilizar los datos.
