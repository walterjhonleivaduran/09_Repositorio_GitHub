"""Build the shared BRCA-A subset from the original 10x and Wu files."""
import argparse
import json
from collections import deque
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from PIL import Image
from scipy import sparse
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
PREFIX = "Visium_FFPE_Human_Breast_Cancer"
GENES_FOR_MAP = ["MUCL1", "IGHG2", "TRBC1", "CORO1A"]


def load_config(path=HERE / "config.json"):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def read_visium(inputs, spatial):
    with h5py.File(inputs / f"{PREFIX}_filtered_feature_bc_matrix.h5") as file:
        m = file["matrix"]
        counts = sparse.csc_matrix(
            (m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:])
        ).T.tocsr()
        barcodes = pd.Index(m["barcodes"].asstr()[:])
        features = pd.DataFrame({
            "symbol": m["features/name"].asstr()[:],
            "id": m["features/id"].asstr()[:],
            "type": m["features/feature_type"].asstr()[:],
        })
    positions = pd.read_csv(
        spatial / "tissue_positions_list.csv", header=None, index_col=0,
        names=["barcode", "in_tissue", "array_row", "array_col", "y", "x"],
    )
    if not (positions.index.is_unique and barcodes.is_unique and barcodes.isin(positions.index).all()):
        raise ValueError("Correspondencia inválida entre posiciones y barcodes")
    positions = positions.loc[barcodes]
    if not positions.in_tissue.eq(1).all():
        raise ValueError("La matriz filtrada incluye spots fuera de tejido")
    return counts, features, positions


def connected_subset(xy, size):
    distance, _ = cKDTree(xy).query(xy, k=2)
    spacing = np.median(distance[:, 1])
    neighbors = cKDTree(xy).query_ball_point(xy, r=1.2 * spacing)
    center = np.linalg.norm(xy - np.median(xy, axis=0), axis=1).argmin()
    queue = deque([center])
    seen = {center}
    selected = []
    while queue and len(selected) < size:
        idx = queue.popleft()
        selected.append(idx)
        for other in sorted(neighbors[idx], key=lambda j: (np.linalg.norm(xy[j] - xy[center]), j)):
            if other not in seen:
                seen.add(other)
                queue.append(other)
    if len(selected) != size:
        raise ValueError(f"El componente espacial central solo contiene {len(selected)} spots")
    return np.asarray(selected), float(spacing)


def read_reference(reference, config):
    ids = pd.Index(pd.read_csv(reference / "count_matrix_barcodes.tsv", header=None)[0], name="barcode")
    genes = pd.Index(pd.read_csv(reference / "count_matrix_genes.tsv", header=None, keep_default_na=False)[0])
    meta = pd.read_csv(reference / "metadata.csv", index_col=0, usecols=[0, 8])
    if not (ids.is_unique and meta.index.is_unique and ids.isin(meta.index).all()):
        raise ValueError("Correspondencia inválida entre barcodes y anotaciones de Wu")
    labels = meta.loc[ids, "celltype_major"]
    if labels.isna().any():
        raise ValueError("Hay células sin anotación mayor")
    rng = np.random.default_rng(config["seed"])
    sampled = np.sort(np.concatenate([
        rng.choice(indices, min(len(indices), config["cells_per_type"]), replace=False)
        for indices in labels.groupby(labels, sort=True).indices.values()
    ]))
    matrix = reference / "count_matrix_sparse.mtx"
    with matrix.open() as file:
        header = file.readline().strip()
        dimensions = file.readline()
        while dimensions.startswith("%"):
            dimensions = file.readline()
        rows, cols, nnz = map(int, dimensions.split())
        if header != "%%MatrixMarket matrix coordinate integer general" or (rows, cols) != (len(genes), len(ids)):
            raise ValueError("Formato o dimensiones inesperadas de la matriz de referencia")
        cell_lookup = np.full(cols, -1, dtype=np.int32)
        cell_lookup[sampled] = np.arange(len(sampled))
        blocks = []
        read_nnz = 0
        for chunk in pd.read_csv(file, sep=" ", header=None, dtype=np.int32, chunksize=2_000_000):
            read_nnz += len(chunk)
            gene, cell, umi = chunk.to_numpy().T
            local = cell_lookup[cell - 1]
            keep = local >= 0
            blocks.append(np.vstack([local[keep], gene[keep] - 1, umi[keep]]))
    if read_nnz != nnz:
        raise ValueError(f"Matriz incompleta: {read_nnz} entradas de {nnz}")
    cell, gene, umi = np.hstack(blocks)
    counts = sparse.csr_matrix((umi, (cell, gene)), shape=(len(sampled), len(genes)))
    return counts, genes, labels.iloc[sampled].to_frame(), labels.value_counts().to_dict(), nnz


def write_spatial_subset(root, config):
    inputs = root / "00_Insumos"
    spatial = root / "02_Datos_Originales/Visium/spatial"
    out = root / "03_Datos_Procesados"
    out.mkdir(parents=True, exist_ok=True)
    counts, features, positions = read_visium(inputs, spatial)
    xy = positions[["x", "y"]].to_numpy()
    selected, spacing = connected_subset(xy, config["spots"])
    centers = xy[selected]
    scales = json.loads((spatial / "scalefactors_json.json").read_text())
    pad = config["halo_px"]
    # The identified 10x source TIFF contains 692,696,316 pixels.
    Image.MAX_IMAGE_PIXELS = 700_000_000
    with Image.open(inputs / f"{PREFIX}_image.tif") as slide:
        width, height = slide.size
        dpi = slide.info.get('dpi')
        if not dpi or not np.allclose(dpi[0], dpi[1]):
            raise ValueError('El TIFF necesita calibración isotrópica')
        pixel_um = 25400 / dpi[0]
        if not (np.all(xy >= 0) and np.all(xy < (width, height))):
            raise ValueError("Coordenadas fuera del TIFF")
        with Image.open(spatial / "tissue_hires_image.png") as hires:
            expected = np.asarray(slide.size) * scales["tissue_hires_scalef"]
            if np.max(np.abs(expected - hires.size)) > 1.5:
                raise ValueError("La escala de Space Ranger no coincide con el TIFF")
        x0, y0 = np.maximum(centers.min(0) - pad, 0)
        x1, y1 = np.minimum(centers.max(0) + pad + 1, (width, height))
        image = slide.crop((x0, y0, x1, y1)).convert("RGB")

    image.save(out / "BRCA-A_roi.tif", compression="raw", dpi=dpi)
    crop = {
        "x0": int(x0), "y0": int(y0), "x1": int(x1), "y1": int(y1),
        "original_width": width, "original_height": height, "pixel_um": pixel_um,
        "spot_spacing_px": spacing,
    }
    (out / "roi.json").write_text(json.dumps(crop, indent=2), encoding="utf-8")
    return counts, features, positions, selected, scales, image, crop


def prepare(root, config, roi_only=False):
    st, features, positions, selected, scales, image, crop = write_spatial_subset(root, config)
    print("Visium", st.shape, "ROI", image.size, flush=True)
    if roi_only:
        return
    out = root / "03_Datos_Procesados"
    reference = root / "02_Datos_Originales/GSE176078/Wu_etal_2021_BRCA_scRNASeq"
    sc, ref_genes, obs_sc, original_types, nnz = read_reference(reference, config)
    valid = features.type.eq("Gene Expression") & ~features.symbol.duplicated(keep=False)
    valid &= features.symbol.isin(ref_genes[~ref_genes.duplicated(keep=False)])
    eligible = features.index[valid].to_numpy()
    coverage = np.asarray((st[selected][:, eligible] > 0).sum(axis=0)).ravel()
    ref_lookup = pd.Series(np.arange(len(ref_genes)), index=ref_genes).loc[~ref_genes.duplicated(keep=False)]
    ref_columns = ref_lookup.loc[features.symbol.iloc[eligible]].to_numpy()
    expressed = np.asarray(sc[:, ref_columns].getnnz(axis=0)) > 0
    eligible = eligible[(coverage > 0) & expressed]
    coverage = coverage[(coverage > 0) & expressed]
    rank = np.lexsort((features.symbol.iloc[eligible], -coverage))
    chosen = list(eligible[rank][:config["genes"]])
    for gene in GENES_FOR_MAP:
        match = eligible[features.symbol.iloc[eligible].eq(gene).to_numpy()]
        if len(match) and match[0] not in chosen:
            chosen.append(match[0])
    var = features.loc[chosen, ["symbol", "id"]].set_index("symbol")
    ref_columns = ref_lookup.loc[var.index].to_numpy()
    local = positions.iloc[selected].copy()
    local["x_fullres"], local["y_fullres"] = local.x, local.y
    local["x"] -= crop["x0"]
    local["y"] -= crop["y0"]
    spatial_data = ad.AnnData(st[selected][:, chosen].astype(np.int32), obs=local, var=var)
    spatial_data.obsm["spatial"] = local[["x", "y"]].to_numpy()
    hires = image.copy()
    hires.thumbnail((900, 900))
    hires_scale = hires.width / image.width
    spatial_data.uns["spatial"] = {"BRCA-A": {
        "images": {"hires": np.asarray(hires)},
        "scalefactors": {**scales, "tissue_hires_scalef": hires_scale},
    }}
    spatial_data.uns["expression_scale"] = "raw_counts"
    ref_data = ad.AnnData(sc[:, ref_columns].astype(np.int32), obs=obs_sc, var=var.copy())
    ref_data.uns["expression_scale"] = "raw_counts"
    for data in (spatial_data, ref_data):
        if data.X.min() < 0 or np.any(data.X.getnnz(axis=1) == 0):
            raise ValueError("Conteos negativos o biblioteca vacía después del recorte")
    spatial_data.write_h5ad(out / "visium.h5ad", compression="gzip")
    ref_data.write_h5ad(out / "reference.h5ad", compression="gzip")
    dims = {
        "visium_original": list(st.shape),
        "visium_pilot": list(spatial_data.shape),
        "reference_original": [sum(original_types.values()), len(ref_genes)],
        "reference_original_nnz": nnz,
        "reference_pilot": list(ref_data.shape),
        "reference_types_original": original_types,
        "reference_types_pilot": obs_sc.celltype_major.value_counts().to_dict(),
        "genes_eligible": len(eligible),
        "seed": config["seed"],
        "roi": crop,
    }
    (out / "dimensions.json").write_text(json.dumps(dims, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(dims, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE.parent)
    parser.add_argument("--config", type=Path, default=HERE / "config.json")
    parser.add_argument("--roi-only", action="store_true")
    args = parser.parse_args()
    prepare(args.root.resolve(), load_config(args.config), args.roi_only)


