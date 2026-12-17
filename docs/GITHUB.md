# Subir el proyecto a GitHub

## Si tienes el repositorio local con su historial

Crea un repositorio vacío en [GitHub](https://github.com/new) llamado `breast-ev-proteomics`. Conviene empezar en privado mientras revisas los permisos de redistribución de los suplementos y las figuras. Deja desactivadas las opciones de crear README, licencia y .gitignore, ya que el proyecto incluye sus propios archivos.

En la terminal, dentro de la carpeta del proyecto, sustituye `TU_USUARIO` por tu cuenta. Verifica la URL antes del último comando.

```bash
git status
git log --oneline
git remote add origin https://github.com/TU_USUARIO/breast-ev-proteomics.git
git remote -v
git push -u origin main
```

El historial local documenta la preparación del repositorio por etapas. La identidad técnica de esos commits es «Tesis EV». La cronología experimental previa está documentada en las tablas históricas. Para cambios futuros utiliza tu propia identidad de Git.

## Si tienes solo el ZIP

Extrae el archivo y entra en la carpeta que contiene README.md. El ZIP contiene la versión de trabajo sin el directorio oculto de Git. Si quieres conservar el historial original, usa el repositorio local del apartado anterior. Si prefieres empezar un historial nuevo, ejecuta los comandos siguientes y continúa con los de conexión a GitHub.

```bash
git init -b main
git add .
git status
git commit -m "Análisis de proteómica EV, versión 8.1"
```

## Registrar un cambio

1. Modifica un script o crea una etapa nueva. Separa las corridas con `python run.py --name prueba` o `python run.py --refit --name prueba`.
2. Compara `runs/prueba/tables/` con `results/tables/`. Para probar la ejecución en macOS o Linux usa `EV_TEST_RUN=prueba python -m unittest discover -s tests -v`.
3. Añade los archivos que quieras versionar por nombre y revisa `git diff --cached`. Los resultados temporales de `runs/` quedan fuera de Git. Si sustituyes una tabla de referencia de manera deliberada, actualiza su entrada de SHA-256, documenta el cambio y vuelve a ejecutar las pruebas.
4. Después de subir el repositorio, comprueba el flujo **Reproducción rápida** en la pestaña Actions. El flujo vuelve a calcular las métricas con las predicciones incluidas.
