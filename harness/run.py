"""Build a C++ rebuild, run it on every input set and compare it with the original.

    python3 harness/run.py cpp/full_spec            # results go to results/full_spec/

Needs python3 and a C++20 compiler (clang++ or g++).
"""
import gzip, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from compare import compare  # noqa: E402

SETS = ["standard", "hard_a", "hard_b", "background"]


def found(folder, name):
    for p in (folder / name, folder / (name + ".gz")):
        if p.exists():
            return p
    raise SystemExit(f"missing {folder / name}")


def plain(src, dst):
    opener = gzip.open if src.suffix == ".gz" else open
    with opener(src, "rb") as f, open(dst, "wb") as g:
        shutil.copyfileobj(f, g)


def main():
    rebuild = Path(sys.argv[1]).resolve()
    out_dir = HERE.parent / "results" / rebuild.name
    out_dir.mkdir(parents=True, exist_ok=True)
    cxx = os.environ.get("CXX") or shutil.which("clang++") or shutil.which("g++")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        drv = tmp / "drv"
        subprocess.run([cxx, "-std=c++20", "-O2", "-I", str(rebuild), str(rebuild / "rebuilt.cpp"), str(HERE / "driver.cpp"), "-o", str(drv)], check=True)
        rows = []
        for name in SETS:
            work = tmp / name
            work.mkdir()
            plain(found(HERE / name, "cases.json"), work / "cases.json")
            subprocess.run([sys.executable, str(HERE / "to_text.py"), "cases.json", "cases.txt", "null_cases.json"], cwd=work, check=True, stdout=subprocess.DEVNULL)
            subprocess.run([str(drv), "cases.txt", "out.txt"], cwd=work, check=True)
            subprocess.run([sys.executable, str(HERE / "from_text.py"), "out.txt", "null_cases.json", "out.json"], cwd=work, check=True, stdout=subprocess.DEVNULL)
            with open(work / "out.json", "rb") as f, gzip.GzipFile(out_dir / f"{name}_out.json.gz", "wb", mtime=0) as g:
                shutil.copyfileobj(f, g)
            s = compare(str(work / "cases.json"), str(found(HERE / name, "out_original.json")), str(work / "out.json"), str(out_dir / f"{name}_diffs.json"))
            rows.append((name, s))
    with open(out_dir / "summary.json", "w") as f:
        json.dump({n: s for n, s in rows}, f, indent=1)
    print(f"{'set':12s} {'run':>6s} {'values same':>16s} {'refused too':>14s} {'same kind':>14s}")
    for n, s in rows:
        print(f"{n:12s} {s['run']:6d} {s['values_same']:7d} / {s['values']:<6d} {s['refused_too']:5d} / {s['refusals']:<6d} {s['refusals_same_kind']:5d} / {s['refusals']:<6d}")


if __name__ == "__main__":
    main()
