"""Fetch the DL7 systems of Bao, Xu & Huang 2026 from Zenodo and check them.

Downloads heterochiral_helix.zip (Zenodo record 22349124, the newest version of doi:10.5281/zenodo.22313716; 12.4 MB),
checks its sha256, and extracts the six DL7 files the plan reads into data/DL7/ next to this script:

  data/DL7/ol21/mini.pdb, biochem_ol21.prmtop, biochem_ol21.inpcrd   (the minimised duplex; their OL21 system)
  data/DL7/ol24/mini.pdb, biochem_ol24.prmtop, biochem_ol24.inpcrd   (the same for OL24)

each checked against the sha256 recorded in docs/VALIDATION_DL7.md.  Standard library only.

Usage: python3 fetch_dl7.py [--zip heterochiral_helix.zip]   (--zip: a copy already downloaded)
"""

import hashlib
import os
import sys
import urllib.request
import zipfile

URL = "https://zenodo.org/api/records/22349124/files/heterochiral_helix.zip/content"
ZIP_SHA256 = "f1d7aec8b3f8b3fc66a480ef5dc8b3d95a8f7de29d6b7eba3b3a77f960ebaa01"
FILES = {  # path in the archive -> first 16 hex digits of its sha256
    "heterochiral_helix/DL7/ol21/mini.pdb": "dfee57f3436e77e8",
    "heterochiral_helix/DL7/ol21/biochem_ol21.prmtop": "7029945e6b8e3fbf",
    "heterochiral_helix/DL7/ol21/biochem_ol21.inpcrd": "e53fb9a1039aecf3",
    "heterochiral_helix/DL7/ol24/mini.pdb": "157b0deafdd064e7",
    "heterochiral_helix/DL7/ol24/biochem_ol24.prmtop": "cf935fb0c380fc84",
    "heterochiral_helix/DL7/ol24/biochem_ol24.inpcrd": "dc690fe5c103a051",
}
HERE = os.path.dirname(os.path.abspath(__file__))


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main(argv):
    if argv and argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    if len(argv) >= 2 and argv[0] == "--zip":
        with open(argv[1], "rb") as fh:
            blob = fh.read()
    else:
        print(f"downloading {URL}")
        with urllib.request.urlopen(URL, timeout=300) as r:
            blob = r.read()
    if sha256(blob) != ZIP_SHA256:
        print(f"ERROR: the archive's sha256 is {sha256(blob)}, not {ZIP_SHA256} (another version of the record?)",
              file=sys.stderr)
        return 1
    import io

    z = zipfile.ZipFile(io.BytesIO(blob))
    for name, want in FILES.items():
        data = z.read(name)
        if not sha256(data).startswith(want):
            print(f"ERROR: {name}: sha256 {sha256(data)[:16]}, expected {want}", file=sys.stderr)
            return 1
        out = os.path.join(HERE, "data", "DL7", *name.split("/")[2:])
        os.makedirs(os.path.dirname(out), exist_ok=True)
        with open(out, "wb") as fh:
            fh.write(data)
        print(f"{out}  ({len(data):,} bytes, sha256 {want}...)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
