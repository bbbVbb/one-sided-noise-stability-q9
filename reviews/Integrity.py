"""Check file bytes against the release manifest. Does not run mathematical tests."""
from pathlib import Path, PurePosixPath
from hashlib import sha256
from re import fullmatch
root = Path(__file__).resolve().parents[1]
seen = set()
for row in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
    digest, name = row.split("  ",1)
    p = PurePosixPath(name)
    if (not fullmatch("[0-9a-f]{64}",digest) or p.is_absolute() or ".." in p.parts
            or ":" in name or "\\" in name or name in seen or p.as_posix()!=name):
        raise ValueError(name)
    f = root / name
    if (not f.is_file() or f.is_symlink() or not f.resolve().is_relative_to(root)
            or sha256(f.read_bytes()).hexdigest()!=digest):
        raise ValueError("File missing or changed: "+name)
    seen.add(name)
if not seen:
    raise ValueError("Empty manifest")
print("PASS",len(seen),"file hashes")

