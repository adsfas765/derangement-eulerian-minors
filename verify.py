"""Check integrity and run selected scripts. See checks/README.md."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
GROUPS = {
    "quick": [
        "check_constants.py",
        "Main/mixed.py",
        "Main/marking.py",
        "Main/prefix_boundary.py",
        "Main/wronskian.py",
        "Main/failures.py",
    ],
    "gamma": [
        "Gamma/check_seam.py",
        "GammaB/check_geometry.py",
        "GammaB/check_seam.py",
        "GammaB/check_small.py",
        "GammaC/check_outer.py",
        "GammaC/audit_d.py",
        "GammaC/audit_small.py",
        "GammaD/check_gamma.py",
        "GammaD/secondary_check.py",
        "Main/poles.py",
        "Main/center.py",
    ],
    "backup": [
        "Main/cusp.py",
        "D/near_check.py",
        "C/check_lambert.py",
        "Main/right.py",
        "Main/eight.py",
    ],
    "rebuild": [
        "recompute.py",
    ],
    "cross": [
        "B/audit_algebra.py",
        "B/audit_eight.py",
        "B/audit_lambert.py",
        "C/audit_geometry.py",
        "C/audit_medium.py",
        "C/audit_right.py",
        "D/audit_external.py",
        "Audit2/verify.py",
        "Audit2/stress.py",
        "Audit3/eight_border.py",
        "Audit3/unrounded.py",
        "Main/rebuild.py",
    ],
}

def verify(strict):
    seen = {"SHA256SUMS.txt"}
    for line in (ROOT / "SHA256SUMS.txt").read_text(encoding="ascii").splitlines():
        expected, name = line.split("  ", 1)
        p = (ROOT / name).resolve()
        if not p.is_relative_to(ROOT) or name in seen or not p.is_file():
            raise SystemExit("Invalid or missing entry: " + name)
        if sha256(p.read_bytes()).hexdigest() != expected:
            raise SystemExit("Digest mismatch: " + name)
        seen.add(name)
    if strict:
        actual = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*")
                  if p.is_file() and p.relative_to(ROOT).parts[0] != ".git"}
        if actual != seen:
            raise SystemExit("Unexpected contents: " + str(sorted(actual ^ seen)))
    print("Matched", len(seen)-1, "SHA-256 digests.", flush=True)

def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or newer with assertions enabled.")
    mode = sys.argv[1] if sys.argv[1:] else "quick"
    if len(sys.argv)>2 or mode not in (*GROUPS, "all", "hash", "strict"):
        raise SystemExit("Modes: " + ", ".join([*GROUPS, "all", "hash", "strict"]))
    verify(mode == "strict")
    if mode in ("hash", "strict"):
        return
    count = 0
    for g in (list(GROUPS) if mode=="all" else [mode]):
        for name in GROUPS[g]:
            print("\n[" + g + "]", name, flush=True)
            subprocess.run([sys.executable, "-I", "-B", "-S", "-X", "utf8", name],
                           cwd=ROOT / "checks", check=True)
            count += 1
    print("Completed", count, "scripts. Only finite checks were run.")

if __name__ == "__main__":
    main()
