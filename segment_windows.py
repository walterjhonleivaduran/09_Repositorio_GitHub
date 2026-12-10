"""Run the portable QuPath 0.5.1 + StarDist 0.5.0 distribution on Windows."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True
from runtime_paths import external_path, runtime_dir

HERE = Path(__file__).resolve().parent


def segment(root, tools):
    tools = external_path(tools, root)
    qupath = tools / "qupath"
    jar = "qupath-extension-stardist-0.5.0.jar"
    shutil.copyfile(tools / jar, qupath / "app" / jar)
    config = qupath / "app/QuPath-0.5.1 (console).cfg"
    current = config.read_text(encoding="ascii")
    classpath = "app.classpath=$APPDIR\\" + jar
    if classpath not in current.splitlines():
        config.write_text(current.replace("[JavaOptions]", f"{classpath}\n\n[JavaOptions]"), encoding="ascii")
    original = root / "01_STEP_Original/STEP-main/Segmentation"
    proc = root / "03_Datos_Procesados"
    geo = proc / "BRCA-A_roi.geojson"
    temp = proc / "BRCA-A_roi_next.geojson"
    temp.unlink(missing_ok=True)
    command = [
        str(qupath / "QuPath-0.5.1 (console).exe"), "script", "-i", str(proc / "BRCA-A_roi.tif"),
        "-a", str(original / "he_heavy_augment.pb"),
        "-a", str(original / "ANN_StardistSeg3.0CellExp1.0CellConstraint_AllFeatures_LymphClassifier.json"),
        "-a", str(temp), str(HERE / "segment.groovy"),
    ]
    env = {**os.environ, "DJL_CACHE_DIR": str(tools / "djl-cache")}
    start = time.perf_counter()
    with (proc / "qupath.log").open("wb") as file:
        subprocess.run(command, env=env, stdout=file, stderr=subprocess.STDOUT, check=True)
    count = len(json.loads(temp.read_text(encoding="utf-8"))["features"])
    if count < 2:
        raise RuntimeError("QuPath no exportó células utilizables")
    temp.replace(geo)
    print(f"QuPath exportó {count} células en {time.perf_counter() - start:.1f} s")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=HERE.parent)
    p.add_argument("--tools", type=Path, help="Local QuPath directory outside Google Drive")
    args = p.parse_args()
    root = args.root.resolve()
    segment(root, args.tools or runtime_dir(root) / "tools")
