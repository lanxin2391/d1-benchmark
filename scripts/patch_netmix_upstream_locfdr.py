"""Patch the upstream NetMix2 local FDR for Python 3 / modern pandas.

The upstream checkout (used as a dependency from its own directory, never
copied into this repository) has two defects that stop its local FDR from
running here:

1. two lines divide by a denominator that is exactly zero when the
   "upward" neighbours carry no weight; the neighbouring lines already
   guard the same situation, so the guard is extended to them;
2. the null-type-3 branch reads p0 without ever assigning it (an
   upstream bug); the branch is not reached once (1) is fixed.

Usage:
    python scripts/patch_netmix_upstream_locfdr.py

The patch is applied to the upstream checkout in the temporary working
directory; it is idempotent.
"""
from pathlib import Path

UPSTREAM = Path(r"C:\Users\PC\AppData\Local\Temp\opencode\netmix2")
TARGET = UPSTREAM / "locfdrpython" / "locfdr.py"

OLD = ("    Eright = sum((1 - fdr[iup]) * fdr[iup] * fall[iup])"
       "/sum((1 - fdr[iup]) * fall[iup])\n"
       "    Eright0 = sum((1 - fdr0[iup]) * fdr0[iup] * fall[iup])"
       "/sum((1 - fdr0[iup]) * fall[iup])\n")
NEW = ("    den = sum((1 - fdr[iup]) * fall[iup])\n"
       "    Eright = (0 if den < 1e-10 else\n"
       "              sum((1 - fdr[iup]) * fdr[iup] * fall[iup]) / den)\n"
       "    den0 = sum((1 - fdr0[iup]) * fall[iup])\n"
       "    Eright0 = (0 if den0 < 1e-10 else\n"
       "               sum((1 - fdr0[iup]) * fdr0[iup] * fall[iup]) / den0)\n")


def main() -> int:
    if not TARGET.exists():
        print(f"the upstream checkout is not at {UPSTREAM}")
        return 1
    s = TARGET.read_text(encoding="utf-8", errors="replace")
    if NEW in s:
        print("the patch is already applied")
        return 0
    if OLD not in s:
        print("the upstream text differs: the patch has to be adapted")
        return 1
    TARGET.write_text(s.replace(OLD, NEW, 1), encoding="utf-8")
    print(f"the zero-denominator guard is patched in {TARGET}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
