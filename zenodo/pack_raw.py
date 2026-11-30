#!/usr/bin/env python3
"""Pack the raw Faunus outputs into the Zenodo archives (maintainer tool).

    python zenodo/pack_raw.py STAGING OUT [--only NAME ...] [--list]

STAGING holds the full run directories in the repository layout
(ion_binding/, ion_binding_labelswap/, pmf/; symlinks are followed). Each archive unpacks to
raw/<campaign>/..., so `tar -xzf X.tar.gz` in the repository root gives the ./raw tree that
analysis/derive expects. Archives are deterministic (sorted members, fixed mtime/owner), so packing
the same data twice gives byte-identical files.

Writes to OUT:
  <name>.tar.gz     one archive per entry in ARCHIVES (PMFs split per protein, a few GB each)
  MANIFEST.tsv      archive, path, size, sha256 of every file inside the archives
  SHA256SUMS        sha256 of each archive (check with `sha256sum -c SHA256SUMS`)
"""

import argparse
import gzip
import hashlib
import os
import sys
import tarfile
from pathlib import Path

ARCHIVES = {  # archive name -> (campaign dir, glob of run groups inside it)
    "ion_binding": ("ion_binding", "*"),
    "ion_binding_labelswap": ("ion_binding_labelswap", "*"),
    "pmf_lysozyme": ("pmf", "lysozyme_*"),
    "pmf_ribonuclease": ("pmf", "ribonuclease_*"),
    "pmf_acgn": ("pmf", "acgn_*"),
}
MTIME = 1767225600  # 2026-01-01T00:00:00Z, same as SOURCE_DATE_EPOCH in analysis/common.py


def files(staging, campaign, pattern):
    base = staging / campaign
    for group in sorted(base.glob(pattern)):
        found = []
        for d, _, names in os.walk(group, followlinks=True):  # staging trees may be symlinks
            found += [Path(d) / n for n in names if (Path(d) / n).is_file()]
        for f in sorted(found):
            yield f, Path("raw") / campaign / f.relative_to(base)


def sha256(path, buf=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(buf):
            h.update(chunk)
    return h.hexdigest()


def pack(name, members, out):
    arc = out / f"{name}.tar.gz"
    rows = []
    # gzip with mtime=0 and no stored filename -> deterministic bytes
    with (
        open(arc, "wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6) as gz,
        tarfile.open(fileobj=gz, mode="w", format=tarfile.PAX_FORMAT) as tar,
    ):
        for src, arcname in members:
            ti = tar.gettarinfo(str(src.resolve()), arcname=str(arcname))
            ti.mtime, ti.uid, ti.gid, ti.uname, ti.gname, ti.mode = MTIME, 0, 0, "", "", 0o644
            with open(src, "rb") as fh:
                tar.addfile(ti, fh)
            rows.append((name, str(arcname), ti.size, sha256(src)))
    return arc, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("staging", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--only", nargs="+", choices=list(ARCHIVES))
    ap.add_argument("--list", action="store_true", help="only count files and bytes per archive")
    a = ap.parse_args()
    names = a.only or list(ARCHIVES)
    if a.list:
        for n in names:
            m = list(files(a.staging, *ARCHIVES[n]))
            print(f"{n:24s} {len(m):7d} files {sum(s.stat().st_size for s, _ in m)/1e9:7.2f} GB")
        return
    a.out.mkdir(parents=True, exist_ok=True)
    manifest, sums = [], []
    for n in names:
        arc, rows = pack(n, files(a.staging, *ARCHIVES[n]), a.out)
        manifest += rows
        sums.append((sha256(arc), arc.name))
        print(f"{arc.name:28s} {len(rows):7d} files {arc.stat().st_size/1e9:6.2f} GB", flush=True)
    with open(a.out / "MANIFEST.tsv", "w") as fh:
        fh.write("archive\tpath\tsize_bytes\tsha256\n")
        fh.writelines(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\n" for r in manifest)
    with open(a.out / "SHA256SUMS", "w") as fh:
        fh.writelines(f"{h}  {f}\n" for h, f in sums)


if __name__ == "__main__":
    sys.exit(main())
