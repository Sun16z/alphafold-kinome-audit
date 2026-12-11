#!/usr/bin/env python3
"""
Preflight environment and data integrity checker for Sun16z/alphafold-kinome-audit (CDL-006 v2.2).

Verifies:
  1. Repository layout and path resolution (`paths_config.py`).
  2. Python runtime and core package availability.
  3. Presence, byte size, and SHA-256 checksums of raw data files listed in `data_manifest.json`.

Usage:
  python3 scripts/preflight_check.py                # Fast check (existence + byte size)
  python3 scripts/preflight_check.py --verify-sha   # Full cryptographic SHA-256 verification
  python3 scripts/preflight_check.py --results-only # Verify only locked JSON results (no raw data needed)
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paths_config as pc


def sha256_file(path: Path, chunk: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(chunk), b""):
            h.update(blk)
    return h.hexdigest()


def check_packages() -> tuple[bool, list[str]]:
    ok = True
    lines = []
    for pkg, required in [("numpy", True), ("scipy", True), ("pandas", False), ("kinase_library", False)]:
        try:
            mod = importlib.import_module(pkg)
            ver = getattr(mod, "__version__", "installed")
            lines.append(f"  [OK]   package {pkg} ({ver})")
        except ImportError:
            tag = "FAIL" if required else "INFO"
            if required:
                ok = False
            lines.append(f"  [{tag}] package {pkg} not installed" + ("" if required else " (optional)"))
    return ok, lines


def main() -> int:
    ap = argparse.ArgumentParser(description="Preflight check for CDL-006 alphafold-kinome-audit")
    ap.add_argument("--verify-sha", action="store_true", help="Compute full SHA-256 digests for all raw files")
    ap.add_argument("--results-only", action="store_true", help="Check only repository JSONs and scripts (skip raw data)")
    args = ap.parse_args()

    print(f"AFK_AUDIT_ROOT   : {pc.AUDIT_ROOT}")
    print(f"AFK_DATA_ROOT    : {pc.DATA_ROOT}")
    print(f"AFK_RESULTS_ROOT : {pc.RESULTS_ROOT}")
    print(f"AFK_FIGURES_ROOT : {pc.FIGURES_ROOT}")

    all_ok = True
    pkg_ok, pkg_lines = check_packages()
    print("\nPython dependencies:")
    for ln in pkg_lines:
        print(ln)
    if not pkg_ok:
        all_ok = False

    manifest_path = pc.AUDIT_ROOT / "data_manifest.json"
    if not manifest_path.exists():
        print(f"\n[FAIL] Missing manifest: {manifest_path}")
        return 1
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    if args.results_only:
        res_files = sorted(pc.RESULTS_ROOT.glob("exp*.json"))
        print(f"\nLocked JSON results ({len(res_files)} files):")
        for rf in res_files:
            try:
                json.loads(rf.read_text(encoding="utf-8"))
                print(f"  [OK]   {rf.name} ({rf.stat().st_size:,} bytes)")
            except Exception as exc:
                print(f"  [FAIL] {rf.name}: {exc}")
                all_ok = False
        return 0 if all_ok else 1

    print(f"\nRaw data verification ({len(manifest['files'])} files, verify_sha={args.verify_sha}):")
    for entry in manifest["files"]:
        rel = entry["relative_path"]
        p = pc.DATA_ROOT / rel
        if not p.exists() and rel.startswith("external/"):
            alt = pc.DATA_ROOT / Path(rel).name
            if alt.exists():
                p = alt
        if not p.exists():
            print(f"  [MISS] {rel} (expected under {pc.DATA_ROOT})")
            all_ok = False
            continue
        actual_bytes = p.stat().st_size
        if actual_bytes != entry["bytes"]:
            print(f"  [FAIL] {rel}: size {actual_bytes} != expected {entry['bytes']}")
            all_ok = False
            continue
        if args.verify_sha:
            digest = sha256_file(p)
            if digest != entry["sha256"]:
                print(f"  [FAIL] {rel}: sha256 {digest} != expected {entry['sha256']}")
                all_ok = False
                continue
            print(f"  [OK]   {rel} ({actual_bytes:,} bytes, SHA-256 verified)")
        else:
            print(f"  [OK]   {rel} ({actual_bytes:,} bytes)")

    print("\nPREFLIGHT STATUS:", "PASS" if all_ok else "FAIL")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
