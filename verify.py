#!/usr/bin/env python3
"""Offline release verifier. Run with Python 3.10+; no third-party packages."""
import hashlib
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
TASKS = (
    "audit/check_tuple.py",
    "audit/check_balance.py",
    "audit/check_dense_divisor.py",
    "methods/analytic_pair.py",
    "methods/soft_exact.py",
    "methods/check_overlap.py",
    "methods/check_schur.py",
    "methods/check_crt.py",
    "methods/check_capacity.py",
    "appendix/matrix-example/witness.py",
    "appendix/matrix-example/joint_exact.py",
)


def check_manifest():
    sums = ROOT / "SHA256SUMS"
    if sums.is_symlink():
        raise SystemExit("Refusing a symlinked manifest")
    expected = {}
    for line in sums.read_text(encoding="ascii").splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  ([.a-zA-Z0-9/_-]+)", line)
        if not match:
            raise SystemExit(f"Malformed manifest line: {line!r}")
        digest, name = match.groups()
        path = ROOT / name
        if (name in expected or Path(name).is_absolute() or ".." in Path(name).parts
                or not path.resolve().is_relative_to(ROOT)):
            raise SystemExit(f"Unsafe or duplicate manifest path: {name}")
        if not path.is_file() or path.is_symlink():
            raise SystemExit(f"Missing or linked: {name}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"SHA-256 mismatch: {name}")
        expected[name] = digest
    needed = {"evidence/" + f for f in TASKS}
    needed.update(("verify.py", "README.md", ".gitattributes"))
    needed.update(f"papers/{stem}-note.{ext}" for stem in ("method", "research")
                  for ext in ("pdf", "tex"))
    if not needed <= set(expected):
        raise SystemExit("The manifest omits release files.")
    if "--strict" in sys.argv:
        found = set()
        for path in ROOT.rglob("*"):
            rel = path.relative_to(ROOT)
            if rel.parts[0] == ".git":
                continue
            if path.is_symlink():
                raise SystemExit(f"Symlink in release: {rel}")
            if path.is_file() and path != sums:
                found.add(rel.as_posix())
        if found != set(expected):
            raise SystemExit(f"Unexpected release files: {sorted(found ^ set(expected))}")
    print(f"SHA-256: {len(expected)} files passed.", flush=True)


def main():
    if sys.version_info < (3, 10) or not __debug__:
        raise SystemExit("Use Python 3.10+ with assertions enabled (no -O).")
    if sys.argv[1:] not in ([], ["--strict"]):
        raise SystemExit("Usage: python3 -I -B verify.py [--strict]")
    check_manifest()
    # Only the task's own directory and Python's standard library are imported.
    runner = (
        "from pathlib import Path; import sys,runpy; "
        "src=Path(sys.argv[1]).resolve(); sys.path.insert(0,str(src.parent)); "
        "runpy.run_path(str(src),run_name='__main__')"
    )
    for i, task in enumerate(TASKS, 1):
        src = ROOT / "evidence" / task
        print(f"\n[{i}/{len(TASKS)}] {task}", flush=True)
        subprocess.run([sys.executable, "-I", "-S", "-B", "-X", "utf8",
                        "-c", runner, str(src)], cwd=ROOT, check=True)
    print(f"\nPASS: {len(TASKS)}/{len(TASKS)} offline checks.")
    print("This checks the released finite evidence, not the analytic hypotheses.")


if __name__ == "__main__":
    main()
