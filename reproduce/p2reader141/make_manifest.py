"""Write MANIFEST.json: sha256 of every file of the package (paths relative to this folder), except MANIFEST.json
itself and the generated out/ folder.  Only needed after an intended change: python -I -B make_manifest.py"""
import hashlib
import json
from pathlib import Path

PKG = Path(__file__).resolve().parent


def main():
    files = {}
    for p in sorted(PKG.rglob("*")):
        rel = p.relative_to(PKG).as_posix()
        if not p.is_file() or rel == "MANIFEST.json" or rel.split("/")[0] == "out" or "__pycache__" in rel:
            continue
        files[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
    (PKG / "MANIFEST.json").write_text(json.dumps(dict(files=files), indent=1, sort_keys=True) + "\n",
                                       encoding="utf-8", newline="\n")
    print("MANIFEST.json:", len(files), "files")


if __name__ == "__main__":
    main()
