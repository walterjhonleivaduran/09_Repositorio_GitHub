"""Choose a machine-local directory for STEP-Pilot tooling and caches."""
import os
from pathlib import Path


def external_path(path, project):
    path = Path(path).expanduser().resolve()
    if path.is_relative_to(project.resolve()) or any(part.casefold() == "tesis unmsm" for part in path.parts):
        raise ValueError(f"La ruta de dependencias debe estar fuera de la carpeta sincronizada: {path}")
    return path


def runtime_dir(project):
    if os.name == "nt":
        default = Path(os.environ["LOCALAPPDATA"]) / "STEP-Pilot"
    else:
        cache = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache")
        default = cache / "step-pilot"
    return external_path(os.environ.get("STEP_DEP_DIR") or default, project)


def configure_python(project):
    runtime = runtime_dir(project)
    for variable, name in (("MPLCONFIGDIR", "matplotlib"), ("NUMBA_CACHE_DIR", "numba")):
        cache = runtime / name
        cache.mkdir(parents=True, exist_ok=True)
        os.environ[variable] = str(cache)
