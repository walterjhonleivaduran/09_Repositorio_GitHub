"""Compare STEP reconstructions descriptively. Both branches used the measured spots."""
import argparse
from pathlib import Path
import json
import sys

sys.dont_write_bytecode = True
from runtime_paths import configure_python

configure_python(Path(__file__).resolve().parent.parent)

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import pearsonr, spearmanr

from prepare import HERE, GENES_FOR_MAP, load_config


def read(root, config, model):
    folder = root / config["experiments"][model]
    data = ad.read_h5ad(folder / config["tissue"] / "AllGENE.h5ad")
    metadata = json.loads((folder / "run.json").read_text())
    anchors = pd.read_csv(
        folder / config["tissue"] / f"CellTypeLabel_nu{config['nu']}.csv", index_col=0,
    )
    if metadata["model"] != model or not anchors.index.isin(data.obs_names).all():
        raise ValueError(f"Resultados incompatibles para {model}")
    if not np.array_equal(
        data.obs.loc[anchors.index, "discrete_label_ct"].astype(str),
        anchors["discrete_label_ct"].astype(str),
    ):
        raise ValueError(f"{model} modificó anclas celulares")
    return data, anchors, metadata, folder


def profile_tables(output, root, config, groups):
    profiles = {"Común": root / "03_Datos_Procesados/shared/profile.json"}
    profiles.update({name: folder / "profile.json" for name, folder in groups.items()})
    rows = []
    for group, path in profiles.items():
        if not path.exists():
            continue
        rows.extend({"group": group, **row} for row in json.loads(path.read_text()))
    if not rows:
        return
    table = pd.DataFrame(rows)
    table.to_csv(output / "tiempos_recursos.csv", index=False)
    common = table.loc[(table.group == "Común") & table.completed]
    totals = []
    for name in groups:
        branch = table.loc[(table.group == name) & table.completed]
        if len(branch) != 2:
            continue
        totals.append({
            "model": name, "branch_seconds": branch.seconds.sum(),
            "shared_seconds": common.seconds.sum(),
            "total_seconds_including_shared": branch.seconds.sum() + common.seconds.sum(),
            "peak_rss_mib": max(branch.peak_rss_mib.max(), common.peak_rss_mib.max()),
        })
    if totals:
        pd.DataFrame(totals).to_csv(output / "totales.csv", index=False)


def plots(output, image, data_a, data_b, labels_a, labels_b, normalized_a, normalized_b, gene_names, free):
    categories = sorted(set(labels_a) | set(labels_b))
    colors = dict(zip(categories, plt.colormaps["tab10"].colors))
    fig, axes = plt.subplots(1, 3, figsize=(14, 5), layout="constrained")
    coords = data_a.obsm["spatial"]
    for ax, labels, title in zip(axes[:2], (labels_a, labels_b), ("GAT", "LPA-Likelihood")):
        ax.imshow(image, alpha=0.38)
        ax.scatter(*coords.T, c=[colors[x] for x in labels], s=4, linewidths=0)
        ax.set_title(title)
        ax.axis("off")
    axes[2].imshow(image, alpha=0.38)
    differing = free & (labels_a != labels_b)
    axes[2].scatter(*coords[differing].T, c="#b51d44", s=4.5, linewidths=0)
    axes[2].set_title("Células sin ancla con etiquetas distintas")
    axes[2].axis("off")
    handles = [Line2D([], [], marker="o", ls="", color=color, label=label) for label, color in colors.items()]
    fig.legend(handles=handles, loc="outside lower center", ncol=5, frameon=False, fontsize=8)
    fig.savefig(output / "mapas_tipos_celulares.png", dpi=180)
    plt.close(fig)

    genes = [gene for gene in GENES_FOR_MAP if gene in gene_names]
    if not genes:
        return
    fig, axes = plt.subplots(2, len(genes), figsize=(3.2 * len(genes), 6.4), squeeze=False, layout="constrained")
    fig.suptitle("Expresión por célula · log(1 + expresión normalizada a 10 000)")
    for j, gene in enumerate(genes):
        index = gene_names.get_loc(gene)
        a, b = [np.log1p(x[:, index]) for x in (normalized_a, normalized_b)]
        upper = np.quantile(np.r_[a, b], 0.99)
        for i, (name, values) in enumerate(zip(("GAT", "LPA"), (a, b))):
            ax = axes[i, j]
            ax.imshow(image, alpha=0.42)
            scatter = ax.scatter(*coords.T, c=values, s=2, linewidths=0, cmap="magma", vmin=0, vmax=max(upper, 0.01))
            ax.set_title(f"{name} · {gene}")
            ax.axis("off")
        fig.colorbar(scatter, ax=axes[:, j], shrink=0.55)
    fig.savefig(output / "mapas_expresion.png", dpi=180)
    plt.close(fig)


def evaluate(root, config, profiles_only):
    output = root / "07_Resultados_Comparativos"
    output.mkdir(exist_ok=True)
    groups = {model: root / folder for model, folder in config["experiments"].items()}
    dimensions_path = root / "03_Datos_Procesados/dimensions.json"
    if dimensions_path.is_file():
        d = json.loads(dimensions_path.read_text())
        pd.DataFrame([
            {"dataset": dataset, "scope": scope, "observations": d[key][0], "genes": d[key][1]}
            for dataset, prefix in (("Visium", "visium"), ("scRNA-seq", "reference"))
            for scope, key in (("original", f"{prefix}_original"), ("pilot", f"{prefix}_pilot"))
        ]).to_csv(output / "dimensiones.csv", index=False)
    profile_tables(output, root, config, groups)
    if profiles_only:
        return
    a, anchors, meta_a, _ = read(root, config, "GAT")
    b, anchors_b, meta_b, _ = read(root, config, "LPA_Likelihood")
    if not (
        meta_a["input_hashes"] == meta_b["input_hashes"]
        and a.obs_names.equals(b.obs_names) and a.var_names.equals(b.var_names)
        and anchors.equals(anchors_b)
        and np.array_equal(a.obsm["spatial"], b.obsm["spatial"])
    ):
        raise ValueError("Las ramas difieren en los insumos, genes, células o anclas")
    free = ~a.obs_names.isin(anchors.index)
    labels_a, labels_b = [obj.obs["discrete_label_ct"].astype(str).to_numpy() for obj in (a, b)]
    config_rows = [
        {"model": "GAT", "graph": "kNN dirigido; GATConv agrega autoaristas", "iterations": 100, "neighbors": config["neighbors"]},
        {"model": "LPA_Likelihood", "graph": "kNN simetrizado; refinamiento por similitud coseno", "iterations": 100, "neighbors": config["neighbors"]},
    ]
    for row in config_rows:
        row.update(cells=a.n_obs, anchors=len(anchors), genes=a.n_vars, seed=config["seed"])
    pd.DataFrame(config_rows).to_csv(output / "configuraciones.csv", index=False)
    agreement = []
    distributions = []
    for name, mask in [("todas", np.ones(a.n_obs, dtype=bool)), ("sin_ancla", free)]:
        hits = int(np.sum(labels_a[mask] == labels_b[mask]))
        agreement.append({"scope": name, "cells": int(mask.sum()), "matching_labels": hits, "agreement": hits / mask.sum()})
        for model, labels in zip(groups, (labels_a, labels_b)):
            dist = pd.Series(labels[mask]).value_counts()
            distributions.append(dist.rename("cells").rename_axis("cell_type").reset_index().assign(model=model, scope=name))
    pd.DataFrame(agreement).to_csv(output / "concordancia_etiquetas.csv", index=False)
    pd.concat(distributions).to_csv(output / "distribucion_tipos_celulares.csv", index=False)
    pd.crosstab(labels_a[free], labels_b[free], rownames=["GAT"], colnames=["LPA_Likelihood"]).to_csv(output / "cruce_tipos_sin_ancla.csv")

    def normalize(x):
        totals = np.sum(x, axis=1, keepdims=True, dtype=np.float64)
        return x * (10000 / np.maximum(totals, 1)).astype(np.float32)

    x, y = normalize(a.X), normalize(b.X)
    rows = []
    for i, gene in enumerate(a.var_names):
        u, v = x[free, i], y[free, i]
        delta = u - v
        variable = np.ptp(u) > 0 and np.ptp(v) > 0
        rows.append({
            "gene": gene, "mae_between_models": np.abs(delta).mean(),
            "rmse_between_models": np.sqrt(np.square(delta).mean()),
            "pearson_between_models": pearsonr(u, v).statistic if variable else None,
            "spearman_between_models": spearmanr(u, v).statistic if variable else None,
        })
    expression = pd.DataFrame(rows)
    expression.to_csv(output / "concordancia_expresion_sin_ancla.csv", index=False)
    matrix = expression.drop(columns="gene")
    summary = pd.DataFrame({"genes_with_metric": matrix.count(), "median": matrix.median()})
    summary.rename_axis("metric").reset_index().to_csv(output / "resumen_concordancia_expresion.csv", index=False)
    with Image.open(root / "03_Datos_Procesados/BRCA-A_roi.tif") as image:
        plots(output, image, a, b, labels_a, labels_b, x, y, a.var_names, free)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=HERE.parent)
    p.add_argument("--config", type=Path, default=HERE / "config.json")
    p.add_argument("--profiles-only", action="store_true")
    args = p.parse_args()
    evaluate(args.root.resolve(), load_config(args.config), args.profiles_only)



