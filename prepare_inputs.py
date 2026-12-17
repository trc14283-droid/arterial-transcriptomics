"""Fetch (or locally stage) the upstream inputs, then verify frozen analysis checksums."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import shutil
import tempfile
from http.client import HTTPException
from pathlib import Path
from urllib.request import Request, urlopen

import pandas as pd

GPL = "GPL17077_platform.txt"
FAMILY = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL17nnn/GPL17077/soft/GPL17077_family.soft.gz"


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def project_platform(stream):
    """Read through the *complete platform table* only; never read sample records."""
    found = False
    for line in stream:
        marker = line.strip()
        if marker.startswith(b"^PLATFORM ="):
            found = marker == b"^PLATFORM = GPL17077"
        elif marker.startswith((b"^SAMPLE =", b"^SERIES =")):
            raise ValueError("Reached sample/series records before the requested platform table")
        if found and marker == b"!platform_table_begin":
            break
    else:
        raise ValueError("GPL17077 platform table was not found")
    lines = []
    for line in stream:
        if line.strip() == b"!platform_table_end":
            break
        lines.append(line)
    else:
        raise ValueError("Missing platform table terminator (truncated input)")
    data = pd.read_csv(io.BytesIO(b"".join(lines)), sep="\t", encoding="utf-8",
                       encoding_errors="replace", low_memory=False)[["ID", "GENE_SYMBOL"]]
    content = data.to_csv(sep="\t", index=False, lineterminator="\n")
    pd.testing.assert_frame_equal(data, pd.read_csv(io.StringIO(content), sep="\t"))
    return ("!platform_table_begin\n" + content + "!platform_table_end\n").encode("utf-8")


def response(url):
    return urlopen(Request(url, headers={"User-Agent": "Python-arterial-transcriptomics/1.0.0"}),
                   timeout=45)


def projection_from_network(row):
    # Family SOFT contains samples after the leading platform. Close HTTPS immediately
    # after reading its platform table; do not download the multi-gigabyte family file.
    errors = []
    for url in [FAMILY, row["url"]]:
        try:
            with response(url) as src:
                if url == FAMILY:
                    with gzip.GzipFile(fileobj=src) as zipped:
                        result = project_platform(zipped)
                else:
                    result = project_platform(src)
            if hashlib.sha256(result).hexdigest() != row["analysis_input_sha256"]:
                raise ValueError("projected analysis checksum differs")
            return result
        except (OSError, ValueError, EOFError, HTTPException) as exc:
            errors.append(f"{url}: {exc}")
    raise ValueError("Could not reconstruct frozen GPL17077 mapping. " + " | ".join(errors))


def stage(root, cache=None, offline=False, verify_only=False):
    raw = root / "work/data/raw"
    if not verify_only:
        raw.mkdir(parents=True, exist_ok=True)
    with (root / "source_files.tsv").open(encoding="utf-8") as manifest:
        rows = list(csv.DictReader(manifest, delimiter="\t"))
    for row in rows:
        name = row["filename"]
        target = raw / name
        allowed = {row["upstream_sha256"], row["analysis_input_sha256"]}
        if target.exists():
            if digest(target) not in allowed:
                raise ValueError(f"Checksum mismatch for existing {name}; no file was overwritten")
            print(f"OK (existing, SHA-256 verified) {name}", flush=True)
            continue
        if verify_only:
            raise ValueError(f"Missing analysis input: {target}")
        source = cache / name if cache else None
        is_cached = source is not None and source.is_file()
        if offline and not is_cached:
            raise ValueError(f"Missing offline source: {name}")
        if is_cached and digest(source) not in allowed:
            raise ValueError(f"Checksum mismatch for supplied cache: {name}")
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(prefix=name + ".", suffix=".part", dir=raw,
                                             delete=False) as dest:
                temporary = Path(dest.name)
                if name == GPL and is_cached:
                    with source.open("rb") as src:
                        if digest(source) == row["analysis_input_sha256"]:
                            shutil.copyfileobj(src, dest)
                        else:
                            dest.write(project_platform(src))
                elif name == GPL:
                    dest.write(projection_from_network(row))
                elif is_cached:
                    with source.open("rb") as src:
                        shutil.copyfileobj(src, dest)
                else:
                    with response(row["url"]) as src:
                        shutil.copyfileobj(src, dest)
            if digest(temporary) != row["analysis_input_sha256"]:
                raise ValueError(f"Analysis input checksum mismatch: {name}")
            temporary.replace(target)
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
        print(f"OK ({'cache' if is_cached else 'download'}, SHA-256 verified) {name}", flush=True)
    print(f"All {len(rows)} analysis inputs verified.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="read frozen upstream files from this directory")
    parser.add_argument("--offline", action="store_true", help="never contact external services")
    parser.add_argument("--verify-only", action="store_true", help="check existing extracted inputs only")
    args = parser.parse_args()
    try:
        stage(Path(__file__).resolve().parent, args.cache, args.offline, args.verify_only)
    except (OSError, ValueError, EOFError, HTTPException) as exc:
        raise SystemExit(str(exc))
