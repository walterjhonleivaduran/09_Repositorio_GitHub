# STEP-Pilot · BRCA-A

Reproducción reducida de STEP con una región Visium FFPE de cáncer de mama y la referencia celular de Wu et al. GAT y LPA-Likelihood comparten el ajuste, las células ancla y la reconstrucción génica. Las métricas comparan las dos reconstrucciones sobre los mismos datos.

## Insumos y entorno

Coloca en `PILOTO DE TESIS DE MAESTRIA/00_Insumos` el ZIP de STEP, la matriz Visium filtrada H5, el archivo `spatial.tar` o `spatial.tar.gz`, el TIFF original y el archivo GEO `GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz`. El PDF es de consulta. El script de preparación verifica barcodes, dimensiones, resolución de la imagen y etiquetas `celltype_major`. Los tres archivos Visium deben provenir de la misma descarga de 10x. [STEP, revisión base](https://github.com/childishHU/STEP/tree/3de35c03c93d834cea21f0a7c3ce60b8ae27ddef) · [Visium FFPE de 10x Genomics](https://www.10xgenomics.com/datasets/human-breast-cancer-ductal-carcinoma-in-situ-invasive-carcinoma-ffpe-1-standard-1-3-0) · [Referencia GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078)

Para recuperar el código original sin el ZIP local, clona STEP en `$ROOT/01_STEP_Original/STEP-main` y selecciona la revisión indicada. La matriz espacial y el TIFF están entre los archivos de salida y suplementarios de 10x. El TAR de Wu está en los archivos suplementarios de GSE176078.

En Ubuntu x86-64 o en WSL, sitúate en el directorio que contiene este README y ejecuta:

```bash
bash install_linux.sh
DEPS="${STEP_DEP_DIR:-${XDG_CACHE_HOME:-$HOME/.cache}/step-pilot}"
PY="$DEPS/venv/bin/python"
ROOT="$(cd .. && pwd)"
"$PY" unpack_inputs.py --root "$ROOT"
"$PY" adapt_step.py --original "$ROOT/01_STEP_Original/STEP-main"
"$PY" prepare.py --root "$ROOT"
```

En una copia independiente del repositorio, puedes definir otra carpeta para `ROOT`. Conserva la estructura `00_Insumos`, `01_STEP_Original` y `02_Datos_Originales` dentro de ella. El código adaptado se genera en `vendor/STEP`. La instalación usa Python 3.11, Torch 2.5.0 CPU, PyG 2.6.1 y los binarios CPU de `torch_sparse` y `torch_scatter`. El entorno se instala en la caché de WSL para manejar dependencias nativas. El script acepta `STEP_DEP_DIR` para seleccionar otra ubicación. `requirements-resolved-linux-cpu.txt` registra las versiones resueltas durante la corrida.

## Segmentación y teselas

1. Descomprime [QuPath 0.5.1 portátil para Windows](https://github.com/qupath/qupath/releases/tag/v0.5.1) en `%LOCALAPPDATA%\STEP-Pilot\tools\qupath` y coloca [`qupath-extension-stardist-0.5.0.jar`](https://github.com/qupath/qupath-extension-stardist/releases/tag/v0.5.0) en `%LOCALAPPDATA%\STEP-Pilot\tools`. Ejecuta `py -3.14 segment_windows.py` desde PowerShell. `--root` permite usar otra carpeta del proyecto. El lanzador guarda la caché de DJL junto a QuPath. Para otra plataforma, ejecuta `segment.groovy` en QuPath con el TIFF de la ROI y tres argumentos en orden: modelo StarDist, clasificador de STEP y ruta de salida `BRCA-A_roi.geojson`.
2. En Ubuntu o WSL, usa CLAM para obtener las teselas de primer plano. El script usa teselas de 256 px y adapta el área mínima de contornos al recorte.

```bash
git clone https://github.com/mahmoodlab/CLAM.git "$DEPS/CLAM"
git -C "$DEPS/CLAM" checkout 53e2409d4a8189c682c173382964a85f114f923c
"$PY" clam_patches.py --clam "$DEPS/CLAM" --image "$ROOT/03_Datos_Procesados/BRCA-A_roi.tif"
```

## Corrida y comparación

```bash
"$PY" run_pilot.py shared --root "$ROOT"
"$PY" run_pilot.py GAT --root "$ROOT"
"$PY" run_pilot.py LPA_Likelihood --root "$ROOT"
"$PY" evaluate.py --root "$ROOT"
```

`STEP_Pilot_Comparison.ipynb` guía estos pasos. Usa `config.json` para el recorte y las semillas. En caso de interrupción del ajuste compartido, `run_pilot.py shared --resume` reutiliza las etapas completas con los mismos insumos. Las dos ramas se ejecutan en procesos independientes para medir su costo. LPA-Likelihood usa CPU y construye matrices densas; conserva la ROI o reduce su tamaño si el límite de memoria impide correrla.

La salida `AllGENE.h5ad` de cada rama guarda las reconstrucciones por célula. Los perfiles contienen tiempo y RSS máximo muestreado. La concordancia en `07_Resultados_Comparativos` mide diferencias entre las ramas. `SearchInType` usa expresión de los spots durante el balance espacial, por lo que las mediciones que alimentan STEP no constituyen una prueba independiente.

## Licencia y atribución

`LICENSE` conserva Apache-2.0 de STEP. `adapt_step.py` documenta las modificaciones a los archivos que genera y conserva los avisos de origen. Los datos se recuperan de sus proveedores. 10x declara CC BY 4.0 para Visium. El repositorio limpio distribuye código y resúmenes agregados de la ejecución. [Artículo STEP](https://www.nature.com/articles/s41588-026-02846-x) · [Wu et al. (2021)](https://doi.org/10.1038/s41588-021-00911-1) · [QuPath](https://doi.org/10.1038/s41598-017-17204-5) · [StarDist](https://arxiv.org/abs/1806.03535) · [CLAM](https://github.com/mahmoodlab/CLAM)


