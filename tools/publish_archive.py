#!/usr/bin/env python3
"""Atomically publish a per-configuration libmcu_geo.a under a process-lifetime kernel flock.

Usage:
    python3 tools/publish_archive.py <build_dir> <cfg_lib> <cfg_id>
"""

from __future__ import annotations

import os
import secrets
import sys
from pathlib import Path

try:
    import fcntl
except ImportError:  # pragma: no cover (non-POSIX)
    fcntl = None  # type: ignore[assignment]


def publish(build_dir: Path, cfg_lib: Path, cfg_id: str) -> None:
    build_dir.mkdir(parents=True, exist_ok=True)
    lock_path = build_dir / ".publish.lock"
    dst_lib = build_dir / "libmcu_geo.a"
    active_path = build_dir / ".active"

    fd = os.open(lock_path, os.O_CREAT | os.O_RDWR, 0o644)
    try:
        if fcntl is not None:
            fcntl.flock(fd, fcntl.LOCK_EX)

        cur_id = ""
        if active_path.is_file():
            try:
                cur_id = active_path.read_text(encoding="ascii").strip()
            except OSError:
                cur_id = ""

        src_bytes = cfg_lib.read_bytes()
        needs_update = cur_id != cfg_id or not dst_lib.is_file()
        if not needs_update:
            try:
                needs_update = dst_lib.read_bytes() != src_bytes
            except OSError:
                needs_update = True

        if needs_update:
            nonce = f"{os.getpid()}.{secrets.token_hex(6)}"
            tmp_lib = build_dir / f"libmcu_geo.a.tmp.{nonce}"
            tmp_act = build_dir / f".active.tmp.{nonce}"
            try:
                with open(tmp_lib, "wb") as f:
                    f.write(src_bytes)
                    f.flush()
                os.replace(tmp_lib, dst_lib)

                with open(tmp_act, "w", encoding="ascii") as f:
                    f.write(cfg_id + "\n")
                    f.flush()
                os.replace(tmp_act, active_path)
            except Exception:
                for p in (tmp_lib, tmp_act):
                    try:
                        p.unlink()
                    except OSError:
                        pass
                raise
    finally:
        os.close(fd)


def main() -> None:
    if len(sys.argv) != 4:
        raise SystemExit(f"Usage: {sys.argv[0]} <build_dir> <cfg_lib> <cfg_id>")
    publish(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])


if __name__ == "__main__":
    main()
