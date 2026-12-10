"""Run the shared fit and either STEP propagation branch on the same BRCA-A inputs."""
import argparse
from contextlib import contextmanager
import hashlib
import importlib
import json
import os
from pathlib import Path
import pickle
import random
import shutil
import sys
import threading
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
from runtime_paths import configure_python


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


class Profile:
    def __init__(self, path):
        self.path = path
        self.stages = []

    @contextmanager
    def stage(self, name, device):
        import psutil
        import torch

        process = psutil.Process()
        stop = threading.Event()
        peak = process.memory_info().rss
        cuda = device.startswith("cuda")
        if cuda:
            torch.cuda.synchronize()
            torch.cuda.reset_peak_memory_stats()

        def sample():
            nonlocal peak
            while not stop.wait(0.05):
                peak = max(peak, process.memory_info().rss)

        start = time.perf_counter()
        thread = threading.Thread(target=sample, daemon=True)
        thread.start()
        ok = False
        print(f"Running {name}", flush=True)
        try:
            yield
            if cuda:
                torch.cuda.synchronize()
            ok = True
        finally:
            elapsed = time.perf_counter() - start
            stop.set()
            thread.join()
            peak = max(peak, process.memory_info().rss)
            self.stages.append({
                "stage": name, "seconds": round(elapsed, 3),
                "peak_rss_mib": round(peak / 1024**2, 1),
                "peak_vram_mib": round(torch.cuda.max_memory_allocated() / 1024**2, 1) if cuda else None,
                "device": device, "completed": ok,
            })
            self.path.write_text(json.dumps(self.stages, indent=2), encoding="utf-8")


def seed_all(value, threads):
    import numpy as np
    import torch

    random.seed(value)
    np.random.seed(value)
    torch.manual_seed(value)
    torch.set_num_threads(threads)
    torch.use_deterministic_algorithms(True, warn_only=True)
    torch.backends.cudnn.benchmark = False


def shared_fit(run, ident, proc, config, device, provenance, resume):
    import anndata as ad
    import numpy as np

    tissue = config["tissue"]
    shared = proc / "shared"
    dest = shared / tissue
    dest.mkdir(parents=True, exist_ok=True)
    profile = Profile(shared / "profile.json")
    profile_path = profile.path
    ef = dest / "sp_adata_ef.h5ad"
    fit = dest / "InitProp.pickle"
    signature_path = shared / "inputs.json"
    old = json.loads(signature_path.read_text()) if signature_path.is_file() else None
    if resume and old != provenance:
        raise ValueError("Los insumos han cambiado. Ejecuta la etapa compartida sin --resume.")
    if resume and profile_path.exists():
        profile.stages = [
            row for row in json.loads(profile_path.read_text())
            if row["completed"] and row["stage"] in {"ExtractFeatures", "CVAE y warm start RCTD"}
        ]
    if not resume:
        for item in (ef, fit, dest / "model/model.pth", dest / "Genes_factors.csv",
                     dest / f"CellTypeLabel_nu{config['nu']}.csv", dest / "anchors.pickle", profile_path):
            item.unlink(missing_ok=True)
    (shared / "complete.json").unlink(missing_ok=True)
    signature_path.write_text(json.dumps(provenance, indent=2), encoding="utf-8")

    completed = {row["stage"] for row in profile.stages}
    if "ExtractFeatures" not in completed or not ef.is_file():
        with profile.stage("ExtractFeatures", device):
            run.ExtractFeatures(
                tissue=tissue, out_dir=str(shared), ST_Data=str(proc / "visium.h5ad"),
                Img_Data=str(proc / "BRCA-A_roi.tif"), CLAM_Data=str(proc / "BRCA-A_roi.h5"),
                Json_Data=str(proc / "BRCA-A_roi.geojson"),
            )
            data = ad.read_h5ad(ef)
            features = data.uns["features"].drop(columns=["polygon"])
            if len(features) <= config["neighbors"] or not np.isfinite(features.to_numpy()).all():
                raise ValueError("Características morfológicas insuficientes o no finitas")
            print(f"Spots: {data.n_obs}. Células segmentadas en el tejido CLAM: {len(features)}", flush=True)

    model = ident.Identification(
        tissue=tissue, out_dir=str(shared), ST_Data=str(ef), SC_Data=str(proc / "reference.h5ad"),
        cell_class_column="celltype_major", device=device,
    )
    if "CVAE y warm start RCTD" not in completed or not fit.is_file():
        (dest / "model/model.pth").unlink(missing_ok=True)
        seed_all(config["seed"], config["threads"])
        with profile.stage("CVAE y warm start RCTD", device):
            model.WarmStart(hs_ST=False)
    seed_all(config["seed"], config["threads"])
    with profile.stage("Identificación discreta compartida", device):
        # The shared fit reads the warm start generated on these same inputs.
        model.InitProp = None
        result, labels = model.CellTypeIdentification(
            nu=config["nu"], n_neighbo=config["neighbors"], VisiumCellsPlot=False,
        )
        if len(labels) == 0 or not labels.index.is_unique:
            raise ValueError("No se obtuvieron anclas celulares válidas")
        model.InitProp["nu"] = config["nu"]
        # Persist derived inputs atomically before making the fit available to either branch.
        with (dest / "anchors.tmp").open("wb") as file:
            pickle.dump((result["label2ct"], labels, model.InitProp), file, protocol=pickle.HIGHEST_PROTOCOL)
        (dest / "anchors.tmp").replace(dest / "anchors.pickle")
        (shared / "complete.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")


def experiment(run, ident, root, proc, config, device, model_name, provenance):
    import anndata as ad
    import numpy as np

    tissue = config["tissue"]
    nu = config["nu"]
    src = proc / "shared" / tissue
    complete = src.parent / "complete.json"
    if not complete.is_file() or json.loads(complete.read_text()) != provenance:
        raise ValueError("Ejecuta el ajuste compartido con estos insumos antes de las ramas")
    out = root / config["experiments"][model_name]
    dest = out / tissue
    (dest / "model").mkdir(parents=True, exist_ok=True)
    output = dest / "AllGENE.h5ad"
    output.unlink(missing_ok=True)
    (out / "run.json").unlink(missing_ok=True)
    profile = Profile(out / "profile.json")
    ref = proc / "reference.h5ad"
    ef = src / "sp_adata_ef.h5ad"
    with (src / "anchors.pickle").open("rb") as file:
        labels_to_types, anchors, init = pickle.load(file)
    init["config"]["device"] = device
    with (dest / "InitProp.pickle").open("wb") as file:
        pickle.dump(init, file, protocol=pickle.HIGHEST_PROTOCOL)
    for name in (f"CellTypeLabel_nu{nu}.csv", "Genes_factors.csv"):
        shutil.copyfile(src / name, dest / name)
    model = ident.Identification(
        tissue=tissue, out_dir=str(out), ST_Data=str(ef), SC_Data=str(ref),
        cell_class_column="celltype_major", device=device,
    )
    model.InitProp = init
    features = model.sp_adata.uns["features"]
    if not anchors.index.isin(features.index).all() or len(anchors) >= len(features):
        raise ValueError("La difusión requiere anclas válidas y células sin ancla")
    # Original LPA holds several dense float32 N×N buffers at once.
    if model_name == "LPA_Likelihood" and 5 * len(features)**2 * 4 > 2.5 * 1024**3:
        raise MemoryError("La ROI supera el límite del LPA denso. Reduce la región compartida.")
    seed_all(config["seed"], config["threads"])
    with profile.stage("Propagación", "cpu" if model_name == "LPA_Likelihood" else device):
        model.Propagate(labels_to_types, anchors, nu, config["neighbors"], model_name)
    seed_all(config["seed"], config["threads"])
    with profile.stage("GeneEnhancement", device):
        run.GeneEnhancement(
            tissue=tissue, out_dir=str(out), ST_Data=str(ef), SC_Data=str(ref),
            cell_class_column="celltype_major", searchNU=config["search_neighbors"], device=device,
        )
        result = ad.read_h5ad(output)
        if result.n_obs != len(features) or not np.isfinite(result.X).all():
            raise ValueError("Reconstrucción incompleta o con valores no finitos")
    (out / "run.json").write_text(json.dumps({
        "model": model_name, "device": device, "input_hashes": provenance,
        "cells": result.n_obs, "anchors": len(anchors), "genes": result.n_vars,
    }, indent=2), encoding="utf-8")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["shared", "GAT", "LPA_Likelihood"])
    p.add_argument("--root", type=Path, default=HERE.parent)
    p.add_argument("--config", type=Path, default=HERE / "config.json")
    p.add_argument("--device", default="auto")
    p.add_argument("--resume", action="store_true", help="Reuse the matching shared extraction and warm start")
    args = p.parse_args()
    root = args.root.resolve()
    configure_python(root)
    from prepare import load_config

    config = load_config(args.config)
    proc = root / "03_Datos_Procesados"
    os.environ["STEP_ORIGINAL"] = str(root / "01_STEP_Original/STEP-main")
    os.environ["STEP_CVAE_SAMPLES"] = str(config.get("cvae_samples", 5000))
    os.environ["MPLBACKEND"] = "Agg"
    from threadpoolctl import threadpool_limits
    import torch

    sys.path.insert(0, str(HERE / "vendor"))
    run = importlib.import_module("STEP.run")
    ident = importlib.import_module("STEP.Identification")
    device = ("cuda" if torch.cuda.is_available() else "cpu") if args.device == "auto" else args.device
    inputs = ["visium.h5ad", "reference.h5ad", "BRCA-A_roi.tif", "BRCA-A_roi.h5", "BRCA-A_roi.geojson"]
    provenance = {name: digest(proc / name) for name in inputs}
    provenance.update({"config": digest(args.config), "adaptation": digest(HERE / "adapt_step.py"), "device": device})
    seed_all(config["seed"], config["threads"])
    with threadpool_limits(limits=config["threads"]):
        if args.stage == "shared":
            shared_fit(run, ident, proc, config, device, provenance, args.resume)
        else:
            experiment(run, ident, root, proc, config, device, args.stage, provenance)


if __name__ == "__main__":
    main()

