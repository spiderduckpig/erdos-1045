# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Build the typeset draft with a local Tectonic installation and its cache."""

from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def main() -> None:
    root = Path(__file__).resolve().parent
    default = Path.home() / "tools" / "tectonic" / "tectonic.exe"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tectonic", type=Path,
        default=default if default.is_file() else shutil.which("tectonic"),
        help="Path to Tectonic. By default, use ~/tools/tectonic/tectonic.exe or PATH.",
    )
    args = parser.parse_args()
    if not args.tectonic or not Path(args.tectonic).is_file():
        parser.error("Provide the Tectonic executable with --tectonic.")
    engine = Path(args.tectonic).resolve()
    src = root / "Erdos1045.tex"
    dest = src.with_suffix(".pdf")
    env = dict(os.environ)
    env["SOURCE_DATE_EPOCH"] = "1798243200"
    env["RAYON_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(prefix="typeset-", dir=root) as work:
        folder = Path(work)
        shutil.copyfile(src, folder / src.name)
        process = subprocess.run(
            [str(engine), "-C", "--keep-logs", "-r", "2", src.name],
            cwd=folder, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, encoding="utf-8", errors="replace",
        )
        if process.returncode:
            raise SystemExit(process.stdout)
        log = (folder / src.with_suffix(".log").name).read_text(
            encoding="utf-8", errors="replace"
        )
        issues = re.findall(
            r"^.*(?:Overfull \\[hv]box|Missing character:|undefined references|"
            r"multiply defined|LaTeX Error|Font .* not loadable|^FORMULA |"
            r"Label\(s\) may have changed|Rerun to get).*$",
            log, re.MULTILINE,
        )
        if issues:
            raise SystemExit("\n".join(issues))
        pdf = folder / dest.name
        if not pdf.read_bytes().startswith(b"%PDF-"):
            raise SystemExit("The typesetter did not create a PDF.")
        pdf.replace(dest)
    print(f"{dest.name}  {dest.stat().st_size:,} bytes")
    print(f"SHA-256  {hashlib.sha256(dest.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()
