#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
project="$(cd .. && pwd -P)"
dep_dir="$(realpath -m -- "${STEP_DEP_DIR:-${XDG_CACHE_HOME:-$HOME/.cache}/step-pilot}")"
case "${dep_dir,,}/" in
    "${project,,}/"*|*"/tesis unmsm/"*)
        echo "STEP_DEP_DIR debe estar fuera de la carpeta sincronizada." >&2
        exit 1
        ;;
esac
mkdir -p "$dep_dir/tmp"
export UV_PYTHON_INSTALL_DIR="$dep_dir/python"
export UV_CACHE_DIR="$dep_dir/cache"
export TMPDIR="$dep_dir/tmp"
if [[ ! -x "$dep_dir/uv-x86_64-unknown-linux-gnu/uv" ]]; then
    curl -fLsS --retry 2 https://github.com/astral-sh/uv/releases/download/0.11.6/uv-x86_64-unknown-linux-gnu.tar.gz | tar xz -C "$dep_dir"
fi
uv="$dep_dir/uv-x86_64-unknown-linux-gnu/uv"
python="$dep_dir/venv/bin/python"
if [[ ! -x "$python" ]]; then
    "$uv" venv --python 3.11 "$dep_dir/venv"
fi
"$uv" pip install --python "$python" torch==2.5.0 torchvision==0.20.0 --index https://download.pytorch.org/whl/cpu
"$uv" pip install --python "$python" -r requirements.txt
"$uv" pip install --python "$python" --no-deps torch-sparse==0.6.18+pt25cpu torch-scatter==2.1.2+pt25cpu --find-links https://data.pyg.org/whl/torch-2.5.0+cpu.html
"$python" -B -c 'import torch, torch_sparse, scanpy; print(torch.__version__, scanpy.__version__)'
