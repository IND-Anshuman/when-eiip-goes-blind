#!/usr/bin/env python3
"""Zip the code for upload as a private Kaggle dataset (no data, runs, models, results or caches).

Usage:  python kaggle/make_bundle.py            ->  dist/when-eiip-goes-blind-code.zip
"""

from __future__ import annotations

import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INCLUDE = ["pyproject.toml", "README.md", "LICENSE", "DATA_LICENSE_NOTICE.md", ".python-version", "configs", "src",
           "kaggle"]
SKIP_PARTS = {"__pycache__", ".venv", ".ruff_cache", ".mypy_cache", ".pytest_cache"}


def main() -> int:
    out = ROOT / "dist" / "when-eiip-goes-blind-code.zip"
    out.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zf:
        for item in INCLUDE:
            p = ROOT / item
            files = [p] if p.is_file() else sorted(q for q in p.rglob("*") if q.is_file())
            for f in files:
                if SKIP_PARTS & set(f.parts) or f.suffix in {".pyc", ".joblib", ".zip"}:
                    continue
                zf.write(f, Path("when-eiip-goes-blind") / f.relative_to(ROOT))
                n += 1
    print(f"wrote {out} ({n} files, {out.stat().st_size / 1e3:.0f} kB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
