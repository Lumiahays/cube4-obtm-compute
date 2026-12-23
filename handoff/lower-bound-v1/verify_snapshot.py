"""Verify all listed files. Extra files such as build products are ignored."""
from hashlib import sha256
from pathlib import Path
import re

root = Path(__file__).resolve().parent
seen = set()
for line in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
    match = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
    if not match:
        raise SystemExit("Malformed checksum line")
    digest, name = match.groups()
    path = root / name
    if (name in seen or Path(name).is_absolute() or ".." in Path(name).parts
            or Path(name).as_posix() != name or path.resolve() != path):
        raise SystemExit("Invalid path: " + name)
    if not path.is_file() or sha256(path.read_bytes()).hexdigest() != digest:
        raise SystemExit("Missing or changed: " + name)
    seen.add(name)
if not {"HANDOFF.md", "PROMPTS.md", "Makefile", "verify_snapshot.py"} <= seen:
    raise SystemExit("Incomplete manifest")
print("SHA-256 OK:", len(seen), "files")
