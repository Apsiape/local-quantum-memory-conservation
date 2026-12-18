"""Re-run four two-engine finite checks on the ordered streams.
Run python -I -B replay.py from this folder. The source programs write
addresses.run.json, signs.run.json, joint.run.json and overlap.run.json.
Keep the program files in one directory.
"""
from pathlib import Path
import runpy
import gc

source = Path(".")
original = runpy.run_path


def read_source(name, *args, **kwargs):
    if name not in {"joint.py", "signs.py", "overlap.py", "addresses.py"}:
        raise ValueError(name)
    return original(str(source / name), *args, **kwargs)


if __name__ == "__main__":
    if not __debug__ or Path.cwd().resolve() != Path(__file__).resolve().parent:
        raise RuntimeError("Enable assertions and run in the directory containing replay.py")
    try:
        runpy.run_path = read_source
        for check in ("addresses.py", "signs.py", "joint.py", "overlap.py"):
            print("Running", check, flush=True)
            read_source(check, run_name="__main__")
            gc.collect()
    finally:
        runpy.run_path = original
