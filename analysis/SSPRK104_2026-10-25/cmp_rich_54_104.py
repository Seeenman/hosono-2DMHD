# Richardson-extrapolated spatial errors with SSPRK(5,4) against SSPRK(10,4): they should agree wherever the
# leftover time error is small, so the ratio is ~1 except at the round-off floor
import sys
import numpy as np
sys.path.insert(0, "/home/seanriedel/.claude/jobs/741766b7/tmp")
from rich_conv import errors, ORDERS

for p in ORDERS:
    a, b = errors(p, "ssprk54"), errors(p, "ssprk104")
    ns = sorted(set(a) & set(b))
    print(f"GPCT-{p}  N = {ns}")
    for k in ("magy", "vely", "dens"):
        print(f"  {k}: SSPRK54/SSPRK104 " + " ".join(f"{a[n][k][0]/b[n][k][0]:.4f}" for n in ns))
    print("  By |rich - half| SSPRK54 " + " ".join(f"{a[n]['magy'][2]:.1e}" for n in ns))
    print("  By high-k fraction SSPRK54 " + " ".join(f"{a[n]['magy'][3]:.2f}" for n in ns))
