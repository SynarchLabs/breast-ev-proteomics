# Proteómica de vesículas extracelulares en cáncer de mama

**Tesis · Análisis computacional V8.1**  
*How discovery filters and matrix coverage shape cross-species prioritization of extracellular vesicle proteins in breast cancer*

¿Cuántas proteínas priorizadas en el modelo murino se encuentran en las matrices humanas? ¿Qué parte de la separación de los subtipos se conserva al usar únicamente el patrón de detección?

[Cuaderno con resultados](Tesis_EV.ipynb) · [Inventario de los 55 CSV](docs/ARCHIVOS.md) · [Figuras 1–8 y S1–S12](docs/FIGURES.md) · [Fuentes y métodos](docs/METODOS.md) · [Guía de GitHub](docs/GITHUB.md)

![Filtros murinos, correspondencia en Xu y AUC para abundancia y detección](results/figures/discovery.png)

La ruta estricta identifica 45 proteínas entre control y tumor primario. Tres tienen una coincidencia por símbolo en Xu. Con la lista de 348 proteínas de Shen S4 aparecen 15. La selección dentro de cada pliegue permite comparar estas rutas bajo el mismo esquema de evaluación.

## Empezar en Colab

1. Descarga el ZIP **completo** y conserva el archivo comprimido. Abre [Google Colab](https://colab.research.google.com/) y carga [Tesis_EV.ipynb](Tesis_EV.ipynb) desde tu equipo. Si solo tienes el ZIP, extrae una copia para obtener el cuaderno.
2. Elige **Ejecutar todas** y selecciona el ZIP cuando aparezca el botón de carga. Usa una copia de confianza porque el cuaderno ejecuta sus scripts.
3. Deja `REENTRENAR = False` para consultar el análisis con las predicciones guardadas. Activa la opción para volver a ajustar los modelos. El cribado exhaustivo y la descarga de resultados tienen casillas independientes.

Desde GitHub puedes leer las tablas y gráficas guardadas en el cuaderno sin ejecutar código.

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
python scripts/08_screen.py --target TNBC
python scripts/08_screen.py --target LumA
```

## Recorrido por el código

| Paso | Pregunta y operación | Archivo para revisar |
|---|---|---|
| 00 · [Importar](scripts/00_import.py) y [reunir referencias](scripts/00_reference.py) | ¿De qué archivos se obtuvieron las matrices? Solo se necesita este paso para recuperar los CSV desde el paquete fuente V7. | [Huellas de origen](data/input/sources.csv) |
| 01 · [Descubrimiento](scripts/01_discovery.py) | ¿Qué proteínas cambian y cuáles coinciden con Shen? | [Seis contrastes](results/tables/01_counts.csv) |
| 02 · [Correspondencias](scripts/02_candidates.py) | ¿Qué se pierde al pasar de ratón a humano? | [Candidatas por filtro](results/tables/02_counts.csv) |
| 03 · [Entrenamiento](scripts/03_fit.py) | ¿Qué proteínas se eligen en cada pliegue? | [Genes elegidos](results/tables/03_folds.csv) |
| 04 · [Evaluación](scripts/04_metrics.py) | ¿Qué cambia frente a las AUC históricas? | [Comparación](results/tables/04_comparison.csv) |
| 05 · [Cobertura](scripts/05_xu.py) | ¿Se conserva el patrón de mínimos al quitar el panel A? | [Pares en Xu](results/tables/05_xu_pairs.csv) |
| 06 · [CFL2](scripts/06_cfl2.py) | ¿Cuántos pares empatan en cada cohorte? | [Pares de CFL2](results/tables/06_cfl2_pairs.csv) |
| 07 · [Gráficas](scripts/07_figures.py) | ¿Cómo se ven estos resultados? | [Gráficas reproducibles](results/figures) |
| 08 · [Cribado](scripts/08_screen.py) | ¿Cómo se comportan las combinaciones de dos a cinco proteínas? | [TNBC](results/tables/08_TNBC.csv) y [Luminal A](results/tables/08_LumA.csv) |

[run.py](run.py) coordina la ejecución y [common.py](scripts/common.py) reúne rutas, paneles y semillas. [Las pruebas](tests/test_analysis.py) revisan el tamaño de las matrices, las identidades y recuentos, los pliegues, las métricas y los controles.

## Cómo interpretar los resultados

![Distribución de mínimos y comparación de CFL2 entre pares de subtipos](results/figures/audit.png)

- **Xu.** Para el panel A fijo, la AUC media de TNBC frente al resto fue 0.896 con abundancia y 0.934 con indicadores de detección. El número de proteínas en el mínimo de cada muestra ordenó 2,093 de 2,093 pares. Al retirar el panel A se ordenaron 2,091, con un empate y una inversión. Este patrón global de la tabla procesada limita la interpretación biológica de las AUC.
- **CFL2.** En Hyon empataron 2,160 de 2,365 pares comparables. En Xu no hubo empates. La capacidad de ordenar muestras depende de la variación registrada en cada matriz.
- **Cohortes.** La lista común obtuvo AUC de 0.870 en Xu y 0.450 en Hyon para TNBC, y 0.854 en tejido CPTAC para Basal. Se ajustó un clasificador en cada cohorte. Basal por PAM50 y TNBC clínico son definiciones distintas. La utilidad clínica y la transferencia de un modelo congelado permanecen sin evaluar.

## Estado de la reproducción

Se volvieron a entrenar los bosques y se recalcularon los dos cribados. **25 de 26 AUC** de referencia coinciden a cinco decimales. El panel B en Hyon, TNBC frente a controles normales, pasó de 0.71757 a 0.71925. La [nota de reproducción](docs/METODOS.md#diferencia-en-el-panel-b) detalla la comprobación. Las 9,384 combinaciones de cada objetivo coinciden con sus puntuaciones históricas.

Se incluyen matrices derivadas, tablas históricas y resultados con códigos de muestra internos. Las búsquedas de secuencia, los análisis históricos de permutación y las ilustraciones originales se conservan para consulta. No se distribuyen espectros, hojas clínicas originales ni el manuscrito editable. Antes de publicar, revisa las [condiciones y los créditos de las fuentes](docs/METODOS.md#fuentes).
