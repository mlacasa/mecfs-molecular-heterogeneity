"""Rebuild 18 graphics using this checkout and the matching aggregate archive."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

ARCHIVE_SHA256 = "dcaa1819adae0007b2f44b16052b68d2ff9c5d9924f92e06105eeb2ed39a4d03"
SOURCE = Path(__file__).resolve().parent / "figure_code"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="D138_Figure_Code.zip")
    parser.add_argument("output", type=Path, help="New directory for the vector PDFs")
    parser.add_argument("--check-only", action="store_true", help="Verify inputs and scripts only")
    opt = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="render_") as folder:
        root = Path(folder)
        with opt.archive.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != ARCHIVE_SHA256:
                parser.error("Use the matching, unmodified D138_Figure_Code.zip.")
            with zipfile.ZipFile(stream) as archive:
                for name in archive.namelist():
                    target = root / name
                    target.parent.mkdir(parents=True, exist_ok=True)
                    if name.endswith(".py"):
                        script = (SOURCE / name).read_bytes()
                        archived = archive.read(name)
                        # Git clients may change line endings on checkout.
                        if script.replace(b"\r\n", b"\n") != archived.replace(b"\r\n", b"\n"):
                            parser.error(f"Source mismatch for {name}.")
                        if script != archived:
                            script = script.replace(b"\r\n", b"\n")
                            if b"\r\n" in archived:
                                script = script.replace(b"\n", b"\r\n")
                        target.write_bytes(script)
                    else:
                        target.write_bytes(archive.read(name))
        command = [sys.executable, "-B", "make_figures.py", "--out", str(opt.output.resolve())]
        if opt.check_only:
            command.append("--check-only")
        subprocess.run(command, cwd=root, check=True)


if __name__ == "__main__":
    main()

