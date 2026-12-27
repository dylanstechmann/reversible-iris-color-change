#!/usr/bin/env python3
"""Shared stdlib-only security, path confinement, bounded ZIP, and offline-guard utilities."""
from __future__ import annotations

import contextlib
import os
import socket
import stat
import tempfile
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Callable, Iterator

ALLOWED_ZIP_COMPRESSIONS = frozenset({zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED})
DEFAULT_STREAM_CHUNK_BYTES = 65536


def safe_relative_path(
    root: Path,
    rel: Any,
    *,
    bare_filename: bool = False,
    allow_root: bool = False,
    label: str = "path",
) -> Path:
    """Resolve ``rel`` strictly inside ``root``, rejecting traversal, absolute paths, and symlink escapes."""
    if not isinstance(rel, str) or not rel or "\x00" in rel:
        raise ValueError(f"unsafe {label}: must be a non-empty relative string")
    if "\\" in rel or rel.startswith("/") or Path(rel).is_absolute():
        raise ValueError(f"unsafe {label}: absolute or backslash path rejected: {rel!r}")
    if len(rel) >= 2 and rel[1] == ":" and rel[0].isalpha():
        raise ValueError(f"unsafe {label}: drive-prefixed path rejected: {rel!r}")
    rel_path = Path(rel)
    if any(part == ".." for part in rel_path.parts):
        raise ValueError(f"unsafe {label}: parent traversal rejected: {rel!r}")
    if bare_filename:
        if "/" in rel or rel in {".", ".."} or rel_path.name != rel or len(rel_path.parts) != 1:
            raise ValueError(f"unsafe {label}: bare filename required: {rel!r}")
    root_resolved = Path(root).resolve()
    candidate = (root_resolved / rel_path).resolve()
    if not candidate.is_relative_to(root_resolved):
        raise ValueError(f"unsafe {label}: escapes confinement root: {rel!r}")
    if not allow_root and candidate == root_resolved:
        raise ValueError(f"unsafe {label}: resolves to confinement root: {rel!r}")
    return candidate


def _check_zip_member_metadata(
    info: zipfile.ZipInfo,
    *,
    max_member_bytes: int,
) -> None:
    name = info.filename
    if not name or "\x00" in name or "\\" in name or name.startswith("/") or Path(name).is_absolute():
        raise ValueError(f"unsafe zip member path: {name!r}")
    if len(name) >= 2 and name[1] == ":" and name[0].isalpha():
        raise ValueError(f"unsafe zip member path: {name!r}")
    if any(part == ".." for part in Path(name).parts):
        raise ValueError(f"unsafe zip member traversal: {name!r}")
    mode = info.external_attr >> 16
    file_type = stat.S_IFMT(mode)
    if file_type == stat.S_IFLNK:
        raise ValueError(f"symlink zip member forbidden: {name!r}")
    if file_type and file_type not in (stat.S_IFREG, stat.S_IFDIR):
        raise ValueError(f"special file zip member forbidden: {name!r}")
    if info.compress_type not in ALLOWED_ZIP_COMPRESSIONS:
        raise ValueError(
            f"unsupported zip compression method {info.compress_type} for {name!r}; "
            "only ZIP_STORED and ZIP_DEFLATED are allowed"
        )
    if info.file_size < 0 or info.file_size > max_member_bytes:
        raise ValueError(f"zip member declared size exceeds limit ({info.file_size} > {max_member_bytes}): {name!r}")
    if info.compress_size < 0:
        raise ValueError(f"zip member declared negative compress_size ({info.compress_size}): {name!r}")


def _check_zip_ratio(
    info: zipfile.ZipInfo,
    decompressed_bytes: int,
    *,
    max_ratio: float | None,
    min_ratio_check_bytes: int,
) -> None:
    if max_ratio is None or decompressed_bytes <= 0 or decompressed_bytes < min_ratio_check_bytes:
        return
    if info.compress_size <= 0:
        raise ValueError(
            f"zip member has non-positive compress_size ({info.compress_size}) "
            f"for {decompressed_bytes} decompressed bytes: {info.filename!r}"
        )
    ratio = decompressed_bytes / info.compress_size
    if ratio > max_ratio:
        raise ValueError(
            f"zip compression ratio exceeds limit ({ratio:.1f}x > {max_ratio}x): {info.filename!r}"
        )


def _record_unique_zip_member(
    info: zipfile.ZipInfo,
    seen_names: set[str],
    seen_norm_names: set[str],
) -> None:
    norm_name = "/".join(Path(info.filename.rstrip("/")).parts)
    if info.filename in seen_names or (norm_name and norm_name in seen_norm_names):
        raise ValueError(f"duplicate zip member name: {info.filename!r}")
    seen_names.add(info.filename)
    if norm_name:
        seen_norm_names.add(norm_name)


def inspect_zip_bounded(
    zip_path: Path,
    *,
    max_members: int,
    max_member_bytes: int,
    max_total_bytes: int,
    max_ratio: float | None = None,
    min_ratio_check_bytes: int = 1024 * 1024,
    member_callback: Callable[[zipfile.ZipInfo, bytes], None] | None = None,
    capture_member_names: Callable[[str], bool] | None = None,
) -> dict[str, Any]:
    """Stream-verify every member of a ZIP archive under strict compression and byte caps."""
    members: list[str] = []
    seen_names: set[str] = set()
    seen_norm_names: set[str] = set()
    total_bytes = 0
    captured: dict[str, bytes] = {}
    with zipfile.ZipFile(zip_path, "r") as zf:
        infos = zf.infolist()
        if len(infos) > max_members:
            raise ValueError(f"zip member count {len(infos)} exceeds max_members {max_members}")
        for info in infos:
            _check_zip_member_metadata(info, max_member_bytes=max_member_bytes)
            _record_unique_zip_member(info, seen_names, seen_norm_names)
            if info.is_dir():
                continue
            _check_zip_ratio(
                info,
                info.file_size,
                max_ratio=max_ratio,
                min_ratio_check_bytes=min_ratio_check_bytes,
            )
            members.append(info.filename)
            need_bytes = member_callback is not None or (
                capture_member_names is not None and capture_member_names(info.filename)
            )
            buf = bytearray() if need_bytes else None
            member_bytes = 0
            with zf.open(info, "r") as stream:
                while True:
                    chunk = stream.read(DEFAULT_STREAM_CHUNK_BYTES)
                    if not chunk:
                        break
                    member_bytes += len(chunk)
                    total_bytes += len(chunk)
                    if member_bytes > max_member_bytes:
                        raise ValueError(
                            f"zip member decompressed size exceeds limit ({member_bytes} > {max_member_bytes}): "
                            f"{info.filename!r}"
                        )
                    if total_bytes > max_total_bytes:
                        raise ValueError(
                            f"zip total decompressed size exceeds limit ({total_bytes} > {max_total_bytes})"
                        )
                    _check_zip_ratio(
                        info,
                        member_bytes,
                        max_ratio=max_ratio,
                        min_ratio_check_bytes=min_ratio_check_bytes,
                    )
                    if buf is not None:
                        buf.extend(chunk)
            if buf is not None:
                raw = bytes(buf)
                if member_callback is not None:
                    member_callback(info, raw)
                if capture_member_names is not None and capture_member_names(info.filename):
                    captured[info.filename] = raw
    return {
        "members": sorted(members),
        "member_count": len(members),
        "total_bytes": total_bytes,
        "captured": captured,
    }


def safe_extract_zip(
    zip_path: Path,
    dest: Path,
    *,
    max_members: int,
    max_member_bytes: int,
    max_total_bytes: int,
    max_ratio: float | None = None,
    min_ratio_check_bytes: int = 1024 * 1024,
) -> list[str]:
    """Stream-extract a ZIP archive strictly within ``dest`` with hard decompressed byte caps."""
    dest_root = Path(dest).resolve()
    dest_root.mkdir(parents=True, exist_ok=True)
    extracted: list[str] = []
    seen_names: set[str] = set()
    seen_norm_names: set[str] = set()
    total_bytes = 0
    with zipfile.ZipFile(zip_path, "r") as zf:
        infos = zf.infolist()
        if len(infos) > max_members:
            raise ValueError(f"zip member count {len(infos)} exceeds max_members {max_members}")
        for info in infos:
            _check_zip_member_metadata(info, max_member_bytes=max_member_bytes)
            _record_unique_zip_member(info, seen_names, seen_norm_names)
            if info.is_dir():
                target_dir = safe_relative_path(dest_root, info.filename.rstrip("/"), allow_root=True, label="zip dir")
                target_dir.mkdir(parents=True, exist_ok=True)
                continue
            _check_zip_ratio(
                info,
                info.file_size,
                max_ratio=max_ratio,
                min_ratio_check_bytes=min_ratio_check_bytes,
            )
            target_path = safe_relative_path(dest_root, info.filename, label="zip member")
            target_path.parent.mkdir(parents=True, exist_ok=True)
            member_bytes = 0
            try:
                with zf.open(info, "r") as src, target_path.open("wb") as dst:
                    while True:
                        chunk = src.read(DEFAULT_STREAM_CHUNK_BYTES)
                        if not chunk:
                            break
                        member_bytes += len(chunk)
                        total_bytes += len(chunk)
                        if member_bytes > max_member_bytes:
                            raise ValueError(
                                f"zip member decompressed size exceeds limit ({member_bytes} > {max_member_bytes}): "
                                f"{info.filename!r}"
                            )
                        if total_bytes > max_total_bytes:
                            raise ValueError(
                                f"zip total decompressed size exceeds limit ({total_bytes} > {max_total_bytes})"
                            )
                        _check_zip_ratio(
                            info,
                            member_bytes,
                            max_ratio=max_ratio,
                            min_ratio_check_bytes=min_ratio_check_bytes,
                        )
                        dst.write(chunk)
            except Exception:
                with contextlib.suppress(OSError):
                    if target_path.exists():
                        target_path.unlink()
                raise
            extracted.append(info.filename)
    return sorted(extracted)


@contextlib.contextmanager
def offline_guard(message: str = "offline verification forbids network access") -> Iterator[None]:
    """Temporarily block socket and urllib network calls and restore originals on exit."""
    orig_socket = socket.socket
    orig_create_connection = socket.create_connection
    orig_urlopen = urllib.request.urlopen

    def blocked(*_args: Any, **_kwargs: Any) -> Any:
        raise RuntimeError(message)

    socket.socket = blocked  # type: ignore[assignment]
    socket.create_connection = blocked  # type: ignore[assignment]
    urllib.request.urlopen = blocked  # type: ignore[assignment]
    try:
        yield
    finally:
        socket.socket = orig_socket  # type: ignore[assignment]
        socket.create_connection = orig_create_connection  # type: ignore[assignment]
        urllib.request.urlopen = orig_urlopen  # type: ignore[assignment]


def secure_temp_dir(prefix: str, parent: Path | None = None) -> Path:
    """Create a mode-0700 temporary directory without predictable fixed paths."""
    base = str(parent) if parent is not None else None
    path = Path(tempfile.mkdtemp(prefix=prefix, dir=base))
    os.chmod(path, 0o700)
    return path
