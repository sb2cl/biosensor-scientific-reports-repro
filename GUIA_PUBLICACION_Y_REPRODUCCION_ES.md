# Guia de publicacion y reproduccion (Scientific Reports biosensor)

## Paquete de codigo para GitHub (PUBLICO)

Publica el contenido de `ScientificReports_Biosensor_Code_RC_PUBLIC_GITHUB.zip` en un repositorio nuevo, por ejemplo `sb2cl/biosensor-scientific-reports-repro`, sin arrastrar ningun archivo de los otros ZIP.

El repositorio incluye codigo MATLAB archivado sin modificar, scripts MATLAB nuevos para figuras, funciones y scripts Python para figuras, tests y manifiesto de dependencias. Es una version de trabajo reproducible, **sin DOI nuevo**; BioSensor Feature Studio es otro repositorio con DOI propio.

Este paquete **no incorpora** los archivos `.mat` privados, Excel de Cytation, datos de calibracion ni las secuencias originales OT-2/Flex. Por lo tanto permite repetir los pasos posteriores a la calibracion, pero no documenta por si solo toda la cadena experimental desde el Excel original del lector.

## Uso en GitHub Codespaces

1. Abre el nuevo repositorio: `Code > Codespaces > Create codespace on main`.
2. En la terminal:

   ```bash
   python -m pip install -r requirements.txt
   python -m pip install -r requirements-dev.txt
   python -m pytest -q
   ```

3. Desde el explorador de archivos de Windows arrastra los `.mat` necesarios a la carpeta `private_data/` del Codespace. No uses `Add file / Upload files` de la web de GitHub, porque esa accion crearia archivos versionados en el repositorio publico.
4. Comprueba que Git los ignora:

   ```bash
   git check-ignore -v private_data/Data_pFdeR_Step1.mat
   git status --short
   ```

5. Para generar todas las figuras de Python:

   ```bash
   bash scripts/generate_si_figures.sh
   ```

   Este comando genera las graficas de todas las curvas experimentales, las series temporales, los corner plots de la posterior de 11 parametros y una visualizacion ilustrativa de curvas simuladas desde tres draws del PPC congelado. La parte de ODE puede tardar significativamente mas que el resto.

   Para seleccionar mas curvas simuladas:

   ```bash
   N_EXAMPLE_DRAWS=20 bash scripts/generate_si_figures.sh
   ```

   Algunas muestras hacen la integracion BDF costosa; no cambies el numero de curvas para justificar artificialmente un intervalo creible. Si solo se representan tres realizaciones, la sombra significa maximo-minimo de esas tres, **no** intervalo posterior del 95%.

6. Revisa los `.png` y `.svg` en `outputs/private/`; estos resultados, al contener datos del articulo, no se deben subir automaticamente a Git.

## Si prefieres MATLAB

Los 22 scripts originales finales estan en `matlab/original/core/`. Los cinco predecesores estan en `matlab/original/legacy_not_frozen_final/`, separados para que no se confundan con el ajuste VBMC final de 11 parametros. Las nuevas figuras MATLAB estan en `matlab/new_figures/`, con el lanzador `generate_all_matlab_figures.m`. **Los nuevos scripts MATLAB se han inspeccionado pero no ejecutado**, por falta de licencia. Los originales necesitan las toolboxes y dependencias VBMC descritas en `README.md`.

## Datos imprescindibles para generar figuras ahora

- `Data_pFdeR_Step1.mat`: muestras calibradas de los experimentos FdeR 1 a 3.
- `Data_struct_pLux.mat`: muestras calibradas de las cinco placas LuxR-pLux.
- `Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat`: las 20.000 muestras de los 11 parametros.
- `Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat`: 300 draws del PPC MATLAB con caracteristicas congeladas y vectores de parametros; **no** contiene 300 matrices completas de respuesta temporal.

Esos cuatro archivos estan en el paquete privado entregado por separado. Su publicacion dentro de los Supplementary Data debe acordarse con los autores, no inferirse de su presencia en este ZIP.

## Material adicional para reproducibilidad desde los Excel crudos

Para reconstruir totalmente la cadena `Cytation Excel -> correccion de blanco -> MEFL -> particulas equivalentes -> MEFL/Part -> respuestas por pozo` faltan los Excel originales del lector, las hojas/constantes originales de calibracion y sus scripts de procesamiento. Tambien faltan en este archivo las versiones historicas completas de OT-2/Flex. No se fabrican ni reemplazan datos.

## Figuras suplementarias sugeridas

El SI recibido ya usa **Figura S1** para pLux y **Figura S2** para Feature Studio. Proponemos para decision editorial:
- **Figura S3:** los tres experimentos FdeR, todas las curvas medidas.
- **Figura S4:** un conjunto ilustrativo de trayectorias ODE de la posterior; bandas y numero de muestras deben identificarse de forma precisa.
- **Figura S5:** corner plot conjunto de los 11 parametros, usando las 20.000 filas originales del VBMC.
- **Anexo de datos:** graficas de las 16 series temporales, con once concentraciones por sensor.

Antes de la entrega a Scientific Reports, coteja los scripts y sus figuras con las tablas/leyendas del manuscrito/SI. Los graficos generados son borradores para revision cientifica y tipografica de autores.


## Conjunto final de figuras para Scientific Reports

No subir a GitHub los MAT privados ni los PNG/SVG generados con ellos sin
autorización de los autores. El repositorio público contiene los scripts.
Los pies finales en inglés están en
`docs/SI_FINAL_SELECTION_AND_CAPTIONS.md`; la propuesta de texto
para el manuscrito y los marcadores de DOI están en
`docs/WRITER_REPOSITORY_DESCRIPTION_WITH_DOI_PLACEHOLDERS.md`.

Para generar el conjunto a partir de los MAT congelados, coloca las
cinco entradas que se indican en `scripts/generate_final_supplementary_figures.sh`
en `private_data/` y ejecuta:

```bash
bash scripts/generate_final_supplementary_figures.sh
```

Esta ejecución no requiere MATLAB para dibujar las figuras y no reajusta
la posterior VBMC. Antes de crear un DOI, comprueba los permisos y
contenido de los datos que se depositarán por separado.

La ejecución por defecto reproduce las figuras S3-S5. Para incluir también
la integración temporal completa S6 (potencialmente lenta en SciPy BDF),
ejecuta:

```bash
INCLUDE_MODEL_DYNAMICS=1 bash scripts/generate_final_supplementary_figures.sh
```
