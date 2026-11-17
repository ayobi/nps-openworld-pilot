#!/usr/bin/env python3
"""Write a run manifest: what produced the numbers currently in results/.

Records the commit, whether the tree was clean, Python and package versions, the
platform, and a SHA-256 for every input under data/ and every output under results/.
Two runs that agree on this file agree on their inputs and their code; two that do
not, say where they differ.

Usage: python scripts/make_manifest.py [--out results/manifest.json] [--data DIR] [--results DIR]
"""
import argparse
import hashlib
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGES = ("pandas", "openpyxl", "xlrd", "matplotlib", "pytest")
SKIP_DIRS = {".git", "__pycache__", ".pytest_cache", ".ipynb_checkpoints"}


def git(*args: str, cwd: Path = ROOT) -> str | None:
    """A git command's output, or None outside a repository or without git installed.

    Only the trailing newline is removed. `git status --porcelain` carries its two
    status columns in the leading characters of every line, so stripping leading
    whitespace here would silently shift every path by one character.
    """
    try:
        result = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return None
    return result.stdout.rstrip("\n") if result.returncode == 0 else None


def token(value: str | None) -> str | None:
    return value.strip() if value else None


def repo_state(root: Path) -> dict:
    status = git("status", "--porcelain", cwd=root)
    return {
        "commit": token(git("rev-parse", "HEAD", cwd=root)),
        "branch": token(git("rev-parse", "--abbrev-ref", "HEAD", cwd=root)),
        "remote": token(git("config", "--get", "remote.origin.url", cwd=root)),
        "clean": (status == "") if status is not None else None,
        # Porcelain v1: two status columns, a space, then the path (or "old -> new" for a rename).
        "modified": sorted(line[3:] for line in status.splitlines()) if status else [],
    }


def versions() -> dict:
    found = {}
    for name in PACKAGES:
        try:
            from importlib.metadata import version
            found[name] = version(name)
        except Exception:
            found[name] = None
    return {"python": sys.version.split()[0], "platform": platform.platform(), "packages": found}


def digest(path: Path, chunk: int = 1 << 20) -> str:
    sha = hashlib.sha256()
    with open(path, "rb") as handle:
        while block := handle.read(chunk):
            sha.update(block)
    return sha.hexdigest()


def inventory(directory: Path, root: Path) -> list[dict]:
    """Every file under directory, by path relative to root, with size and SHA-256."""
    if not directory.exists():
        return []
    files = []
    for path in sorted(directory.rglob("*")):
        if path.is_dir() or any(part in SKIP_DIRS for part in path.parts):
            continue
        files.append({"path": str(path.relative_to(root)), "bytes": path.stat().st_size,
                      "sha256": digest(path)})
    return files


def build(root: Path, data: Path, results: Path) -> dict:
    return {
        "written": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "repository": repo_state(root),
        "environment": versions(),
        "inputs": inventory(data, root),
        "outputs": inventory(results, root),
    }


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--data", type=Path, default=None, help="default: ROOT/data")
    parser.add_argument("--results", type=Path, default=None, help="default: ROOT/results")
    parser.add_argument("--out", type=Path, default=None, help="default: RESULTS/manifest.json")
    args = parser.parse_args(argv)

    root = args.root.resolve()
    data = (args.data or root / "data").resolve()
    results = (args.results or root / "results").resolve()
    out = (args.out or results / "manifest.json").resolve()

    manifest = build(root, data, results)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    repo = manifest["repository"]
    state = "clean" if repo["clean"] else ("modified" if repo["clean"] is False else "not a git repo")
    print(f"Manifest: {out}")
    print(f"  commit {repo['commit'] or 'unknown'} ({state})")
    print(f"  {len(manifest['inputs'])} input file(s), {len(manifest['outputs'])} output file(s)")
    if repo["clean"] is False:
        print("  WARNING: the working tree was modified; these numbers are not from a committed "
              "state of the code", file=sys.stderr)


if __name__ == "__main__":
    main()
