#!/usr/bin/env python3
"""List a folder of figure images as a batch the measuring tool can open.

Writes manifest.json into the folder: one task per image (PNG, JPEG, WebP, TIFF) with its sha256. The images are not
changed. Shared fields (citation, taxon, scale value, light) can be given on the command line and edited in the
manifest afterwards. Standard library only.

Usage:
    python3 measure/tools/prepare_batch.py FOLDER [--batch-id ID] [--citation "..."] [--taxon "..."]
           [--scale-value "1000 um"] [--light normal|polarized] [--source-id ID] [--force]
"""
import argparse, hashlib, json, os, sys

EXT = (".tif", ".tiff", ".png", ".jpg", ".jpeg", ".webp", ".bmp")
FIELDS = ("citation", "taxon", "scale_value", "light", "source_id")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("folder")
    ap.add_argument("--batch-id")
    ap.add_argument("--force", action="store_true", help="replace an existing manifest.json")
    for k in FIELDS:
        ap.add_argument("--" + k.replace("_", "-"))
    a = ap.parse_args(argv)
    path = os.path.join(a.folder, "manifest.json")
    if os.path.exists(path) and not a.force:
        sys.exit(f"{path} exists; use --force to replace it")
    shared = {k: getattr(a, k) for k in FIELDS if getattr(a, k)}
    tasks = []
    for name in sorted(os.listdir(a.folder)):
        if name.lower().endswith(EXT) and not name.startswith("."):
            with open(os.path.join(a.folder, name), "rb") as fh:
                sha = hashlib.file_digest(fh, "sha256").hexdigest()
            tasks.append({"figure_id": os.path.splitext(name)[0], "file": name, "sha256": sha, **shared})
    ids = [t["figure_id"] for t in tasks]
    for t in tasks:                                          # same name, different format: keep the ids apart
        if ids.count(t["figure_id"]) > 1:
            t["figure_id"] = t["file"].replace(".", "_")
    man = {"schema_version": "0.1", "batch_id": a.batch_id or os.path.basename(os.path.normpath(a.folder)), "tasks": tasks}
    with open(path, "w") as fh:
        json.dump(man, fh, indent=1)
    print(f"{len(tasks)} images listed in {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
