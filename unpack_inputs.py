"""Unpack the supplied project inputs into the expected folders without editing the archives."""
import argparse
import csv
import hashlib
from pathlib import Path
import tarfile
import zipfile

HERE = Path(__file__).resolve().parent
PREFIX = "Visium_FFPE_Human_Breast_Cancer"


def unpack(root):
    inputs = root / "00_Insumos"
    files = [inputs / f"STEP-main.zip", inputs / f"{PREFIX}_filtered_feature_bc_matrix.h5",
             inputs / f"{PREFIX}_image.tif", inputs / "GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz"]
    spatial = [path for path in inputs.glob(f"{PREFIX}_spatial.tar*") if path.name.endswith((".tar", ".tar.gz"))]
    if len(spatial) != 1:
        raise ValueError("Se requiere un archivo spatial.tar o spatial.tar.gz")
    files += spatial + list(inputs.glob("*Mapping whole-tissue*STEP.pdf"))
    source = root / "01_STEP_Original"
    if not files[0].exists() and (source / "STEP-main/STEP/run.py").is_file():
        files_to_hash = files[1:]
    else:
        files_to_hash = files
    with (inputs / "SHA256.csv").open("w", encoding="utf-8-sig", newline="") as manifest:
        writer = csv.writer(manifest)
        writer.writerow(["Name", "Bytes", "SHA256"])
        for path in files_to_hash:
            with path.open("rb") as stream:
                writer.writerow([path.name, path.stat().st_size, hashlib.file_digest(stream, "sha256").hexdigest()])
    if not (source / "STEP-main/STEP/run.py").exists():
        with zipfile.ZipFile(files[0]) as archive:
            archive.extractall(source)
    for path, folder, sentinel in [
        (files[3], "GSE176078", "Wu_etal_2021_BRCA_scRNASeq/count_matrix_sparse.mtx"),
        (spatial[0], "Visium", "spatial/tissue_positions_list.csv"),
    ]:
        dest = root / "02_Datos_Originales" / folder
        if not (dest / sentinel).exists():
            with tarfile.open(path) as archive:
                archive.extractall(dest, filter="data")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=HERE.parent)
    args = p.parse_args()
    unpack(args.root.resolve())

