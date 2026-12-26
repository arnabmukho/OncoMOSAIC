"""Reference bundle (GRCh38 + GENCODE): per-assay packs, first-run install, BED-sliced known sites."""
from __future__ import annotations

import logging
import os
import subprocess
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .download import backoff, fetch, get_json
from .tools import bundle_dir, find

log = logging.getLogger("oncomosaic")
REPO = "arnabmukho/OncoMOSAIC"
CHROMS = [f"chr{c}" for c in [*range(1, 23), "X", "Y", "M"]]


def default_dir() -> Path:
    if os.environ.get("ONCOMOSAIC_REF"):
        return Path(os.environ["ONCOMOSAIC_REF"])
    from .config import data_home
    return data_home() / "reference"


class Reference:
    def __init__(self, cfg: dict, root: Path | str | None = None):
        self.cfg = cfg["reference"]
        self.root = Path(root) if root else default_dir()
        self.known_dir: Path | None = None       # set by prepare_known_sites()

    def _p(self, rel: str) -> Path:
        return self.root / rel

    @property
    def fasta(self) -> Path: return self._p(self.cfg["genome"])
    @property
    def gtf(self) -> Path: return self._p(self.cfg["annotation"])
    @property
    def gff3(self) -> Path: return self._p(self.cfg["annotation_gff3"])
    @property
    def bwa_index(self) -> Path: return self._p(self.cfg["indexes"]["bwa"])
    @property
    def hisat2_index(self) -> Path: return self._p(self.cfg["indexes"]["hisat2"])

    def known(self, key: str) -> Path:
        base = self.known_dir or (self.root / "knownsites")
        return base / f"{self.cfg['known_sites'][key]}.vcf.gz"

    # ---------- installation ----------
    def base_url(self) -> str:
        return f"https://github.com/{REPO}/releases/download/{self.cfg['bundle_release_tag']}"

    def manifest(self, pack: str) -> dict:
        return get_json(f"{self.base_url()}/manifest-{pack}.json")

    def installed(self, pack: str) -> bool:
        return (self.root / f".{pack}.installed").exists()

    def packs_for(self, assays: set[str], whole_genome_known_sites: bool, funnorm: bool = False) -> list[str]:
        packs: list[str] = []
        for a in sorted(assays):
            key = "DNA" if a in {"WES", "WGS", "TARGETED"} else ("RNA" if a == "RNA" else None)
            for p in self.cfg["packs"].get(key, []) if key else []:
                if p == "knownsites" and not whole_genome_known_sites:
                    continue                      # targeted runs slice remotely instead
                if p not in packs:
                    packs.append(p)
        return packs

    def install(self, packs: list[str], progress=None, workers: int = 4, extract_cmd=None) -> None:
        for pack in packs:
            if self.installed(pack):
                continue
            m = self.manifest(pack)
            log.info("installing reference pack '%s' (%.1f GB)", pack,
                     sum(f["size"] for f in m["files"] if not f["name"].startswith("manifest")) / 2**30)
            if m["kind"] == "tar-parts":
                self._install_tar(pack, m, progress, extract_cmd)
            else:
                self._install_known_sites(m, progress, workers)
            (self.root / f".{pack}.installed").write_text("ok\n")

    def _install_tar(self, pack: str, m: dict, progress, extract_cmd=None) -> None:
        parts = [f for f in m["files"] if ".tar.part" in f["name"]]
        dest_dir = self.root / pack
        dest_dir.mkdir(parents=True, exist_ok=True)
        tmp = self.root / "_download"
        # parts are streamed into tar extraction one by one and deleted => peak extra disk = 1 part
        import io

        class PartStream(io.RawIOBase):
            def __init__(s):
                s.i, s.fh = 0, None
            def readable(s): return True
            def readinto(s, b):
                while True:
                    if s.fh is None:
                        if s.i >= len(parts):
                            return 0
                        f = parts[s.i]
                        path = fetch(f"{self.base_url()}/{f['name']}", tmp / f["name"], f["sha256"], f["size"], progress)
                        s.fh, s.path = path.open("rb"), path
                    n = s.fh.readinto(b)
                    if n:
                        return n
                    s.fh.close(); s.path.unlink(); s.fh = None; s.i += 1

        def stream():
            raw = io.BufferedReader(PartStream(), 1 << 20)
            if m.get("compression") == "xz":         # decompressed on the fly: no compressed copy on disk
                import lzma
                return io.BufferedReader(lzma.LZMAFile(raw), 1 << 20)
            return raw

        if extract_cmd:                 # e.g. Linux tar inside WSL: keeps symlinks and permissions
            import shutil
            import subprocess
            errlog = dest_dir.parent / f".{pack}.unpack.log"
            with errlog.open("wb") as err:          # a file, not a pipe: tar warnings can never block
                p = subprocess.Popen(extract_cmd(dest_dir), stdin=subprocess.PIPE, stderr=err,
                                     creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
                try:
                    shutil.copyfileobj(stream(), p.stdin, 1 << 20)
                finally:
                    p.stdin.close()
                rc = p.wait()
            if rc != 0:
                raise RuntimeError(f"unpacking '{pack}' failed: " + errlog.read_text("utf-8", "ignore")[-500:])
            errlog.unlink(missing_ok=True)
            return
        with tarfile.open(fileobj=stream(), mode="r|") as tf:
            tf.extractall(dest_dir, filter="data")

    def _install_known_sites(self, m: dict, progress, workers: int) -> None:
        d = self.root / "knownsites"
        perchrom = d / "per_chrom"
        files = [f for f in m["files"] if f["name"].startswith("ks.")]
        with ThreadPoolExecutor(workers) as ex:
            list(ex.map(lambda f: fetch(f"{self.base_url()}/{f['name']}", perchrom / f["name"],
                                        f["sha256"], f["size"], progress), files))
        for name in self.cfg["known_sites"].values():
            pieces = [perchrom / f"ks.{name}.{c}.vcf.gz" for c in CHROMS]
            pieces = [p for p in pieces if p.exists()]
            _concat(pieces, d / f"{name}.vcf.gz")
            for p in pieces:
                p.unlink(); Path(str(p) + ".tbi").unlink(missing_ok=True)

    # ---------- BED-sliced known sites for WES / targeted ----------
    def prepare_known_sites(self, bed: Path, workdir: Path, padding: int = 1000) -> Path:
        """Fetch only BED regions of every known-sites resource over HTTP range requests."""
        out = workdir / "knownsites"
        if (out / ".done").exists():
            self.known_dir = out
            return out
        if self.installed("knownsites"):         # whole-genome copy already local: slice locally
            self.known_dir = None
            return self.root / "knownsites"
        out.mkdir(parents=True, exist_ok=True)
        regions = _padded_regions(bed, padding)
        os.environ.setdefault("CURL_CA_BUNDLE", str(bundle_dir() / "share" / "cacert.pem"))
        os.environ.setdefault("HTS_PATH", "")
        bcf = find("bcftools")
        # Only the chromosomes touched by the BED are downloaded (checksummed, resumable,
        # TLS-verified), sliced locally to the padded targets, then deleted.
        files = {f["name"]: f for f in self.manifest("knownsites")["files"]}
        dl = out / "_dl"
        for key, name in self.cfg["known_sites"].items():
            pieces = []
            for chrom, regs in regions.items():
                fn = f"ks.{name}.{chrom}.vcf.gz"
                if fn not in files:
                    continue
                rfile = out / f"{chrom}.regions.txt"
                rfile.write_text("".join(f"{chrom}\t{s}\t{e}\n" for s, e in regs))
                src = dl / fn
                for f in (fn, fn + ".tbi"):
                    if f in files:
                        fetch(f"{self.base_url()}/{f}", dl / f, files[f]["sha256"], files[f]["size"])
                if not Path(str(src) + ".tbi").exists():
                    subprocess.run([find("tabix"), "-p", "vcf", str(src)], check=True)
                piece = out / f"{name}.{chrom}.vcf.gz"
                _retry([bcf, "view", "-R", rfile, "-Oz", "-o", piece, src], f"{name} {chrom}", attempts=2)
                pieces.append(piece)
                src.unlink(missing_ok=True); Path(str(src) + ".tbi").unlink(missing_ok=True)
            _concat(pieces, out / f"{name}.vcf.gz")
            for p in pieces:
                p.unlink(missing_ok=True)
            log.info("known sites ready: %s", name)
        for f in out.glob("*.regions.txt"):
            f.unlink()
        (out / ".done").write_text("ok\n")
        self.known_dir = out
        return out


def _padded_regions(bed: Path, pad: int) -> dict[str, list[tuple[int, int]]]:
    regs: dict[str, list[tuple[int, int]]] = {}
    for line in Path(bed).read_text().splitlines():
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        f = line.split("\t") if "\t" in line else line.split()
        c = f[0] if f[0].startswith("chr") else f"chr{f[0]}"
        if c == "chrMT":
            c = "chrM"
        if c not in CHROMS:
            continue
        regs.setdefault(c, []).append((max(1, int(f[1]) + 1 - pad), int(f[2]) + pad))
    merged = {}
    for c in CHROMS:                               # reference order, merged overlaps
        if c not in regs:
            continue
        out = []
        for s, e in sorted(regs[c]):
            if out and s <= out[-1][1] + 1:
                out[-1] = (out[-1][0], max(out[-1][1], e))
            else:
                out.append((s, e))
        merged[c] = out
    return merged


def _retry(cmd: list, what: str, attempts: int = 10) -> None:
    for i in range(attempts):
        r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
        if r.returncode == 0:
            return
        wait = backoff(i)
        log.warning("remote slice %s failed (%s); retry %d/%d in %.0fs", what,
                    r.stderr.strip().splitlines()[-1:] or "", i + 1, attempts, wait)
        time.sleep(wait)
    raise IOError(f"could not fetch {what} after {attempts} attempts")


def _concat(pieces: list[Path], dest: Path) -> None:
    bcf = find("bcftools")
    subprocess.run([bcf, "concat", "--naive", "-Oz", "-o", str(dest), *map(str, pieces)], check=True)
    subprocess.run([bcf, "index", "-t", "-f", str(dest)], check=True)
