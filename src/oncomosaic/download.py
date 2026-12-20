"""Robust HTTP downloads: resume (Range), retries with exponential backoff, timeouts, sha256 check."""
from __future__ import annotations

import hashlib
import logging
import random
import time
import urllib.error
import urllib.request
from pathlib import Path
import ssl


def _ssl_context() -> ssl.SSLContext:
    """System CA store plus the bundled Mozilla CA file (frozen apps on some
    distros cannot locate the system store)."""
    ctx = ssl.create_default_context()
    try:
        from .tools import bundle_dir
        ca = bundle_dir() / "share" / "cacert.pem"
        if ca.is_file():
            ctx.load_verify_locations(cafile=str(ca))
    except Exception:  # pragma: no cover
        pass
    return ctx


_CTX = None


def _ctx() -> ssl.SSLContext:
    global _CTX
    if _CTX is None:
        _CTX = _ssl_context()
    return _CTX

log = logging.getLogger("oncomosaic")
UA = "OncoMOSAIC-downloader"
RETRIES = 12
TIMEOUT = 60


def backoff(attempt: int) -> float:
    return min(120.0, 2 ** attempt) + random.random()


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url: str, dest: Path, expected_sha256: str | None = None, size: int | None = None,
          progress=None) -> Path:
    """Download url to dest, resuming partial files; verified files are never fetched twice."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and (size is None or dest.stat().st_size == size) and \
            (expected_sha256 is None or sha256(dest) == expected_sha256):
        return dest
    part = dest.with_name(dest.name + ".part")
    for attempt in range(RETRIES):
        have = part.stat().st_size if part.exists() else 0
        if size is not None and have > size:
            part.unlink(); have = 0
        req = urllib.request.Request(url, headers={"User-Agent": UA, **({"Range": f"bytes={have}-"} if have else {})})
        try:
            with urllib.request.urlopen(req, timeout=TIMEOUT, context=_ctx()) as r:
                if have and r.status != 206:          # server ignored Range: restart
                    have = 0
                total = have + int(r.headers.get("Content-Length") or 0)
                with part.open("ab" if have else "wb") as out:
                    while chunk := r.read(1 << 20):
                        out.write(chunk)
                        have += len(chunk)
                        if progress:
                            progress(dest.name, have, size or total)
            if size is not None and part.stat().st_size != size:
                raise IOError(f"incomplete: {part.stat().st_size}/{size}")
            if expected_sha256 and sha256(part) != expected_sha256:
                part.unlink()
                raise IOError("checksum mismatch")
            part.replace(dest)
            return dest
        except urllib.error.HTTPError as e:
            if e.code == 416:                         # already complete
                part.replace(dest); return dest
            if e.code in (401, 403, 404):
                raise
            err = e
        except (urllib.error.URLError, OSError, TimeoutError) as e:
            err = e
        wait = backoff(attempt)
        log.warning("download %s failed (%s); retry %d/%d in %.0fs", dest.name, err, attempt + 1, RETRIES, wait)
        time.sleep(wait)
    raise IOError(f"failed to download {url} after {RETRIES} attempts")


def get_json(url: str, data: bytes | None = None, headers: dict | None = None):
    import json
    for attempt in range(RETRIES):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": UA, **(headers or {})})
            with urllib.request.urlopen(req, timeout=TIMEOUT, context=_ctx()) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code in (400, 401, 403, 404):
                raise
            err = e
        except (urllib.error.URLError, OSError, TimeoutError) as e:
            err = e
        wait = backoff(attempt)
        log.warning("request failed (%s); retry %d/%d in %.0fs", err, attempt + 1, RETRIES, wait)
        time.sleep(wait)
    raise IOError(f"request failed after {RETRIES} attempts: {url}")
