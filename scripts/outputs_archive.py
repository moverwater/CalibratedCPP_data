#!/usr/bin/env python3
"""Pack the MCMC and simulation outputs (.log and .trees files) into .zip files for Zenodo,
and unpack them again.

The .log and .trees files are not kept in git: they are in the Zenodo record of this repository as
.zip files. The repository keeps their checksums:

  outputs/SHA256SUMS         every .log and .trees file, as unpacked
  outputs/ASSETS.sha256      every .zip file (the zips are deterministic: same files, same zip)

    python3 scripts/outputs_archive.py pack              # outputs -> release-assets/*.zip + checksums
    python3 scripts/outputs_archive.py unpack            # release-assets/*.zip -> outputs (checked)
    python3 scripts/outputs_archive.py unpack --download # fetch the zips from Zenodo first
    python3 scripts/outputs_archive.py verify            # check the unpacked files

Zips are looked for in release-assets/ and at the top of the repository (where a download from
Zenodo may have put them). --download fetches missing ones from ZIPS_URL, by default the Zenodo
record of this version (see below).
"""

import argparse
import hashlib
import os
import sys
import urllib.request
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
ASSETS = REPO / "release-assets"
SUMS = REPO / "outputs" / "SHA256SUMS"
ASSET_SUMS = REPO / "outputs" / "ASSETS.sha256"

# Where the zips can be downloaded: the Zenodo record of this version of the repository
# (https://doi.org/10.5281/zenodo.25383448). A new version of the record has a new number: change it
# here too. The environment variable ZIPS_URL overrides it.
ZIPS_URL = "https://zenodo.org/records/25383448/files"

# zip name -> folders whose .log and .trees files it holds (relative to the repository)
SUFFIXES = (".log", ".trees")
GROUPS = {
    "felids_chains.zip": ["outputs/felids/reruns"],
    "primates_chains.zip": ["outputs/primates/data"],
    "primates_combined.zip": ["outputs/primates/combined"],
    "validation_lphy_vs_mcmc.zip": ["outputs/validation/lphy_vs_mcmc"],
    "validation_calibration_prior.zip": ["outputs/validation/calibration_prior"],
    "ade_gamma_well_calibrated.zip": ["outputs/validation/ade_gamma_well_calibrated_study"],
}
EPOCH = (2026, 1, 1, 0, 0, 0)   # timestamp of every zip entry, so that packing is deterministic


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def members(folders):
    out = []
    for folder in folders:
        d = REPO / folder
        if d.is_dir():
            out += sorted(p for p in d.rglob("*") if p.is_file() and p.name.endswith(SUFFIXES)
                          and ".bak-" not in p.relative_to(d).as_posix())
    return out


def read_sums(path):
    if not path.exists():
        return {}
    return {name: digest for digest, name in (l.split(None, 1) for l in path.read_text().splitlines() if l.strip())}


def write_sums(path, sums):
    path.write_text("".join(f"{d}  {n}\n" for n, d in sorted(sums.items())))


def pack(args):
    ASSETS.mkdir(exist_ok=True)
    file_sums, zip_sums = {}, {}
    for name, folders in GROUPS.items():
        files = members(folders)
        if not files:
            print(f"  {name}: no files, skipped")
            continue
        target = ASSETS / name
        with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
            for f in files:
                rel = f.relative_to(REPO).as_posix()
                info = zipfile.ZipInfo(rel, EPOCH)
                info.compress_type = zipfile.ZIP_DEFLATED
                info.external_attr = 0o644 << 16
                with open(f, "rb") as src, z.open(info, "w") as dst:
                    for block in iter(lambda: src.read(1 << 20), b""):
                        dst.write(block)
                file_sums[rel] = sha256(f)
        size = target.stat().st_size
        zip_sums[name] = sha256(target)
        print(f"  {name}: {len(files)} files, {size / 2**20:.0f} MB")
        if size > 2 * 2**30:
            sys.exit(f"{name} is over 2 GB: split its group")
    write_sums(SUMS, file_sums)
    write_sums(ASSET_SUMS, zip_sums)
    print(f"Wrote {len(zip_sums)} zips to {ASSETS.relative_to(REPO)}/, "
          f"{SUMS.relative_to(REPO)} and {ASSET_SUMS.relative_to(REPO)}")


def find_zip(name):
    for d in (ASSETS, REPO, Path.cwd()):
        if (d / name).is_file():
            return d / name
    return None


def unpack(args):
    zip_sums = read_sums(ASSET_SUMS)
    if not zip_sums:
        sys.exit(f"{ASSET_SUMS.relative_to(REPO)} is missing: nothing to unpack")
    base = os.environ.get("ZIPS_URL", ZIPS_URL).rstrip("/")
    bad = 0
    for name, digest in sorted(zip_sums.items()):
        z = find_zip(name)
        if z is None and args.download:
            ASSETS.mkdir(exist_ok=True)
            print(f"  downloading {base}/{name}")
            part = ASSETS / (name + ".part")   # renamed once complete, so an interrupted download is not used
            try:
                urllib.request.urlretrieve(f"{base}/{name}", part)
                z = part.rename(ASSETS / name)
            except OSError as e:
                print(f"  download failed: {e}")
        if z is None:
            print(f"  MISSING {name}: put it in release-assets/ (from Zenodo) or use --download")
            bad += 1
            continue
        if sha256(z) != digest:
            print(f"  CORRUPT {name}: its checksum differs from {ASSET_SUMS.relative_to(REPO)}")
            bad += 1
            continue
        with zipfile.ZipFile(z) as zf:
            for m in zf.namelist():
                if m.startswith("/") or ".." in Path(m).parts:
                    sys.exit(f"{name}: unsafe path {m}")
            zf.extractall(REPO)
        print(f"  unpacked {name}")
    bad += verify(args)
    sys.exit(1 if bad else 0)


def verify(args=None):
    sums = read_sums(SUMS)
    missing = [n for n in sums if not (REPO / n).is_file()]
    wrong = [n for n in sums if n not in missing and sha256(REPO / n) != sums[n]]
    print(f"{len(sums) - len(missing) - len(wrong)} of {len(sums)} output files present and intact"
          + (f"; {len(missing)} missing" if missing else "") + (f"; {len(wrong)} changed" if wrong else ""))
    for n in wrong[:20]:
        print(f"  changed: {n}")
    if args is not None and getattr(args, "cmd", "") == "verify":
        sys.exit(1 if missing or wrong else 0)
    return int(bool(missing or wrong))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("pack")
    u = sub.add_parser("unpack")
    u.add_argument("--download", action="store_true", help="download missing zips from Zenodo")
    sub.add_parser("verify")
    args = ap.parse_args()
    {"pack": pack, "unpack": unpack, "verify": verify}[args.cmd](args)
