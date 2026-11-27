"""SHA256 helpers and ``sha256sum``-compatible checksum listings."""

from __future__ import annotations

import hashlib
from collections.abc import Iterable
from pathlib import Path

from eiipblind.errors import ChecksumError


def sha256_file(path: Path, chunk: int = 1 << 20) -> str:
    """Return the lower-case hex SHA256 of a file, read in chunks."""
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        while block := fh.read(chunk):
            h.update(block)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    """Return the lower-case hex SHA256 of a UTF-8 string."""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def verify_sha256(path: Path, expected: str) -> None:
    """Raise :class:`ChecksumError` unless ``path`` has SHA256 ``expected``."""
    actual = sha256_file(path)
    if actual != expected.lower():
        raise ChecksumError(f"SHA256 mismatch for {path}: expected {expected}, got {actual}")


def write_checksums(paths: Iterable[Path], out: Path, base: Path | None = None) -> None:
    """Write a ``sha256sum``-format listing (``<hash>  <relative path>``), sorted by path.

    Paths are written relative to ``base`` (default: the listing's parent directory) with forward slashes.
    """
    out = Path(out)
    base = Path(base) if base is not None else out.parent
    rows = []
    for p in paths:
        p = Path(p)
        rel = p.resolve().relative_to(base.resolve()).as_posix()
        rows.append((rel, sha256_file(p)))
    rows.sort()
    out.write_text("".join(f"{digest}  {rel}\n" for rel, digest in rows), encoding="utf-8", newline="\n")


def verify_checksums(listing: Path, base: Path | None = None) -> list[str]:
    """Verify a ``sha256sum`` listing; return the relative paths that are missing or mismatched."""
    listing = Path(listing)
    base = Path(base) if base is not None else listing.parent
    failures: list[str] = []
    for line in listing.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, _, rel = line.partition("  ")
        rel = rel.lstrip("*")
        target = base / rel
        if not target.is_file() or sha256_file(target) != digest.strip().lower():
            failures.append(rel)
    return failures
