"""Create the local STEP variant from the authors' Apache-2.0 source."""
import argparse
from pathlib import Path
import shutil

HERE = Path(__file__).resolve().parent


def replace_once(code, old, new):
    if code.count(old) != 1:
        raise ValueError(f"Unexpected STEP version near {old[:100]!r}")
    return code.replace(old, new, 1)


def adapt(original, vendor):
    source = original / "STEP"
    for path in source.rglob("*.py"):
        output = vendor / "STEP" / path.relative_to(source)
        output.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, output)
    shutil.copyfile(original / "LICENSE", vendor / "LICENSE")

    def edit(name, changes):
        path = vendor / "STEP" / name
        code = path.read_text(encoding="utf-8-sig")
        for old, new in changes:
            code = replace_once(code, old, new)
        path.write_text("# Modified for STEP-Pilot. See README and adapt_step.py.\n" + code, encoding="utf-8")

    edit("Identification.py", [
        ("import GAT_LPA", "from . import GAT_LPA"),
        ("import ray\n", ""),
        ('''# Initialize global Ray cluster upfront.
num_cpus = psutil.cpu_count(logical=False)
os.environ["PYTHONPATH"] = os.getcwd() + ":" + os.environ.get("PYTHONPATH", "")
ray.shutdown()
ray.init(num_cpus=100, _temp_dir='/tmp/ray')''', ""),
        ("\n        ray.shutdown()", ""),
        ("if sp_adata.X.max() < 30:", "if sp_adata.uns.get('expression_scale') != 'raw_counts' and sp_adata.X.max() < 30:"),
        ("if sc_adata.X.max() < 30:", "if sc_adata.uns.get('expression_scale') != 'raw_counts' and sc_adata.X.max() < 30:"),
        ("base_dir = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))",
         "base_dir = os.environ['STEP_ORIGINAL']"),
        ('''        if not hs_ST:
            features_uns''', '''        return CellTypeLabel, discrete_label

    def Propagate(self, label2ct, discrete_label, nu, n_neighbo, model):
        if model in ('GAT', 'LPA_Likelihood'):
            features_uns'''),
    ])
    edit("utils_pyRCTD.py", [
        ("import ray\n", ""),
        ("@ray.remote\n", ""),
        ("weights = ray.get([decompose_full_ray.remote(arg) for arg in inp_args])",
         "weights = [decompose_full_ray(arg) for arg in inp_args]"),
        ("    args.beta = beta", "    args.beta = beta\n    args.n_samples = int(os.environ.get('STEP_CVAE_SAMPLES', args.n_samples))"),
        ("cvae = torch.load(model_path)", "cvae = torch.load(model_path, map_location=args.device, weights_only=False)"),
    ])
    edit("utils_Identification.py", [
        ("@ray.remote\n", ""),
        ('''        xbeta_ref = ray.put(X_Beta.values)
        init_update_res = ray.get([UpdateCellLabel_Greedy.remote(args, xbeta_ref) for args in inp_args])''',
         '''        init_update_res = []
        for args in inp_args:
            indices = args[1]
            saved = init['k'][indices].copy()
            init_update_res.append(UpdateCellLabel_Greedy(args, X_Beta.values))
            init['k'][indices] = saved'''),
    ])
    edit("run.py", [
        ("if sc_adata.X.max() < 30:", "if sc_adata.uns.get('expression_scale') != 'raw_counts' and sc_adata.X.max() < 30:"),
        ("    sl.CellTypeIdentification(", "    cell_type_label, labels = sl.CellTypeIdentification("),
        ("    dir = os.path.join(out_dir, tissue)",
         "    if not hs_ST:\n        sl.Propagate(cell_type_label['label2ct'], labels, nu, n_neighbo, model)\n    dir = os.path.join(out_dir, tissue)"),
    ])
    edit("Extract_Features.py", [
        ("features_template = list(self.geojson['features'][1]['properties']['measurements'].keys())",
         '''features_template = list(next(
                feat['properties']['measurements'] for feat in self.geojson['features']
                if feat.get('properties', {}).get('measurements')
            ).keys())'''),
        ("len(self.geojson[\"features\"]) - 1", "len(self.geojson[\"features\"])"),
    ])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--original", type=Path, default=HERE.parent / "01_STEP_Original/STEP-main")
    p.add_argument("--vendor", type=Path, default=HERE / "vendor")
    args = p.parse_args()
    adapt(args.original.resolve(), args.vendor.resolve())

