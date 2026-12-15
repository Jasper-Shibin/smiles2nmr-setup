#!/usr/bin/env python3
"""Stand-in for ORCA's orca_plot, used only by the tests: reads the menu answers from stdin and writes a
made-up density cube (<base>.eldens.cube) and ESP cube (<base>.scfp.esp.cube) for the job's geometry."""
import re, sys
from pathlib import Path
import numpy as np

base = Path(sys.argv[1]).stem
if not Path(sys.argv[1]).is_file():
    print("gbw file not found"); sys.exit(1)
ans = sys.stdin.read().split()
grid = int(ans[ans.index("4") + 1]) if "4" in ans else 40
inp = Path(f"{base}.inp").read_text()
xyzname = re.search(r"\*\s*xyzfile\s+-?\d+\s+\d+\s+(\S+)", inp).group(1)
L = Path(xyzname).read_text().splitlines()
n = int(L[0]); syms = [l.split()[0] for l in L[2:2 + n]]
B = 1 / 0.529177210903
xyz = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]) * B
Z = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "S": 16, "Cl": 17, "Br": 35, "I": 53}
rad = {"H": 2.2, "O": 2.9, "N": 3.0, "F": 2.8}
q = {"H": 0.12, "O": -0.45, "N": -0.40, "F": -0.25}
qs = np.array([q.get(s, 0.0) for s in syms]); qs[np.array([s == "C" for s in syms])] -= qs.sum() / max(1, syms.count("C"))
lo, hi = xyz.min(0) - 7, xyz.max(0) + 7
ax = [np.linspace(lo[k], hi[k], grid) for k in range(3)]
step = [(hi[k] - lo[k]) / (grid - 1) for k in range(3)]
X, Y, Zg = np.meshgrid(*ax, indexing="ij")
rho = np.zeros(X.shape); esp = np.zeros(X.shape)
for s, (x, y, z), qi in zip(syms, xyz, qs):
    r = np.sqrt((X - x) ** 2 + (Y - y) ** 2 + (Zg - z) ** 2)
    R = rad.get(s, 3.1)
    rho += 0.5 * np.exp(-np.log(500) * r / R)
    esp += qi / np.sqrt(r ** 2 + 1.0)

def write(path, vals, what):
    with open(path, "w") as fh:
        fh.write(f"fake orca_plot\n{what}\n{n:5d} {lo[0]:12.6f} {lo[1]:12.6f} {lo[2]:12.6f}\n")
        for k in range(3):
            v = [0.0, 0.0, 0.0]; v[k] = step[k]
            fh.write(f"{grid:5d} {v[0]:12.6f} {v[1]:12.6f} {v[2]:12.6f}\n")
        for s, (x, y, z) in zip(syms, xyz):
            fh.write(f"{Z.get(s, 6):5d} {float(Z.get(s, 6)):12.6f} {x:12.6f} {y:12.6f} {z:12.6f}\n")
        flat = vals.reshape(-1)
        for i in range(0, len(flat), 6):
            fh.write(" ".join(f"{v:13.5E}" for v in flat[i:i + 6]) + "\n")

# like ORCA 6.1: one plot per "11"; the ESP plot keeps the output name of the density plot (<base>.eldens.cube)
for k, a in enumerate(ans):
    if a == "11":
        typ = ans[max(i for i in range(k) if ans[i] == "1" and i + 1 < k) + 1]
        write(f"{base}.eldens.cube", esp if typ == "43" else rho, "esp" if typ == "43" else "density")
        print("fake orca_plot wrote", f"{base}.eldens.cube", "(ESP)" if typ == "43" else "(density)")
