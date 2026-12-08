"""Index only byte-identical public inputs under explicitly supplied cache roots."""
import argparse
import hashlib
import json
import os
from pathlib import Path
from urllib.parse import unquote, urlsplit


def sha256(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def discover(entries, roots, exclude=()):
    aliases = {}
    for name, item in entries.items():
        names = {name, *(Path(unquote(urlsplit(u).path)).name for u in item["urls"])}
        for alias in names - {""}:
            aliases.setdefault(alias, set()).add(name)
    excluded = {Path(p).resolve() for p in exclude}
    ignored = {".git", ".venv", "__pycache__", "site-packages", "node_modules",
               "R_library", "313_paper3_R_library_v2", "renv", "conda-meta"}
    found, mismatches = {}, {}
    seen = set()
    for root in roots:
        root = Path(root).expanduser().resolve(strict=True)
        if not root.is_dir():
            raise NotADirectoryError(root)
        if root in excluded:
            continue
        for base, dirs, files in os.walk(root, followlinks=False):
            folder = Path(base)
            dirs[:] = sorted(d for d in dirs if d not in ignored and folder / d not in excluded
                             and not (folder / d).is_symlink())
            for f in sorted(aliases.keys() & set(files)):
                pending = aliases[f] - found.keys()
                if not pending:
                    continue
                p = folder / f
                if not p.is_file():
                    continue
                stat = p.stat()
                key = (str(p.resolve()), stat.st_size, stat.st_mtime_ns)
                if key in seen:
                    continue
                seen.add(key)
                digest = sha256(p)
                for name in sorted(pending):
                    if digest == entries[name]["sha256"]:
                        found[name] = p
                    else:
                        mismatches[name] = mismatches.get(name, 0) + 1
            if len(found) == len(entries):
                return found, mismatches
    return found, mismatches


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache-root", action="append", type=Path, required=True)
    p.add_argument("--exclude", action="append", type=Path, default=[])
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    entries = json.loads(Path(__file__).with_name("sources.json").read_bytes())
    existing, rejected = discover(entries, a.cache_root, a.exclude)
    report = {n: {"path": str(existing[n]) if n in existing else None, "sha256": v["sha256"],
                  "mismatched_candidates": rejected.get(n, 0)} for n, v in entries.items()}
    with a.output.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2)
    print(f"Verified cached inputs: {len(existing)}/{len(entries)}; missing: {len(entries)-len(existing)}")
