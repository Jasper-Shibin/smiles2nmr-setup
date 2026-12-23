#!/usr/bin/env python3
"""Stand-in for the ORCA binary, used only by the tests.

It writes files in the layout the pipeline expects from ORCA 6 (finalensemble.xyz,
<base>.xyz, thermochemistry lines, shielding summary table). The numbers are made up.
"""
import hashlib, os, re, sys
from pathlib import Path
import numpy as np

inp = Path(sys.argv[1]); base = inp.stem; text = inp.read_text()
kw = text.splitlines()[0].upper()
xyzname = re.search(r"\*\s*xyzfile\s+-?\d+\s+\d+\s+(\S+)", text).group(1)
lines = Path(xyzname).read_text().splitlines()
n = int(lines[0]); syms = [l.split()[0] for l in lines[2:2+n]]
xyz = np.array([[float(v) for v in l.split()[1:4]] for l in lines[2:2+n]])
seed = int(hashlib.md5(xyz.round(3).tobytes()).hexdigest()[:8], 16)
rng = np.random.default_rng(seed)
print("fake ORCA 6 run of", inp)

def wxyz(fh, s, c, comment):
    fh.write(f"{len(s)}\n{comment}\n" + "".join(f"{a} {x:.8f} {y:.8f} {z:.8f}\n" for a, (x, y, z) in zip(s, c)))

if os.environ.get("FAKE_FAIL") == Path(".").resolve().name and "OPT" in kw:
    print("SCF NOT CONVERGED"); sys.exit(1)

if "GOAT" in kw:
    with open(f"{base}.finalensemble.xyz", "w") as fh:
        for k in range(5):
            c = xyz + (0 if k == 0 else rng.normal(0, 0.05, xyz.shape))
            if k == 3 and os.environ.get("FAKE_MIRROR"):   # a mirror image: tests the stereo check
                c = c * np.array([-1.0, 1.0, 1.0])
            s, cc = list(syms), c
            if k == 2:  # scramble H order to exercise the reordering code
                h = [i for i, a in enumerate(syms) if a == "H"]
                perm = list(range(n)); hp = h[::-1]
                for i, j in zip(h, hp): perm[i] = j
                s = [syms[p] for p in perm]; cc = c[perm]
            wxyz(fh, s, cc, f"-100.{k:02d}123456")
    print("Writing final ensemble to", f"{base}.finalensemble.xyz")
elif "OPT" in kw:
    e = -100.0 - (seed % 1000) / 1e6
    if Path(".").resolve().name == "c003":   # make c003 a duplicate of c001 in energy
        e = -100.000001
    with open(f"{base}.xyz", "w") as fh:
        wxyz(fh, syms, xyz, f"Coordinates from ORCA-job {base} E {e:.8f}")
    print(f"FINAL SINGLE POINT ENERGY      {e:.12f}")
    print("-----------------------\nVIBRATIONAL FREQUENCIES\n-----------------------\n")
    print("   0:         0.00 cm**-1")
    if Path(".").resolve().name == "c002":
        print("   6:       -35.20 cm**-1 ***imaginary mode***")
    print("   7:       311.78 cm**-1\n\n------------\nNORMAL MODES\n------------")
    nm = 3 * n - 6
    print("\n-----------\nIR SPECTRUM\n-----------\n")
    print(" Mode   freq       eps      Int      T**2         TX        TY        TZ")
    print("       cm**-1   L/(mol*cm) km/mol    a.u.")
    print("----------------------------------------------------------------------------")
    for k in range(nm):
        f = 1745.3 if k == nm // 2 else 200 + 3000 * k / nm
        it = 250.0 if k == nm // 2 else abs(rng.normal(10, 5))
        print(f"  {k + 6:2d}:   {f:8.2f}   0.012345  {it:7.2f}  0.001234  ( 0.012345 -0.023456  0.001234)")
    print()
    print(f"Final Gibbs free energy         ...   {e + 0.05:.8f} Eh")
elif "SSFC" in text.upper() or "SSALL" in text.upper():
    print("FINAL SINGLE POINT ENERGY      -100.5")
    jn = set(re.findall(r"Nuclei = all (\w+)", text)) or {"H"}
    hs = [i for i, a in enumerate(syms) if a in jn]
    for x, i in enumerate(hs):
        for j in hs[x + 1:]:
            r = np.linalg.norm(xyz[i] - xyz[j])
            if r > 5.0:
                continue
            if syms[i] == syms[j] == "H":
                val = -12.0 if r < 2.0 else (7.0 + rng.normal(0, 0.3) if r < 3.2 else 0.3)
            elif "H" in (syms[i], syms[j]):
                val = 140.0 if r < 1.2 else (-4.0 if r < 2.3 else (5.0 + rng.normal(0, 0.5) if r < 3.4 else 0.2))
            else:
                val = 35.0 if r < 1.6 else (1.0 if r < 2.6 else 3.0)
            print(f" NUCLEUS A = {syms[i]} {i:4d} NUCLEUS B = {syms[j]} {j:4d}")
            print(" Fermi contact contribution (Hz)")
            print(f" Total            0.000    0.000    0.000     iso= {val:10.4f}")
elif "%TDDFT" in text.upper():
    print("FINAL SINGLE POINT ENERGY      -100.4")
    for title, col in (("ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS", "fosc(D2)"),
                       ("CD SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS", "R")):
        print("-" * 100 + "\n                     " + title + "\n" + "-" * 100)
        print("     Transition      Energy     Energy  Wavelength " + col + "      D2        DX        DY        DZ")
        print("                      (eV)      (cm-1)    (nm)                 (au**2)    (au)      (au)      (au)")
        print("-" * 100)
        for k in range(1, 7):
            ev = 5.0 + 0.4 * k
            v = 0.05 * k if col != "R" else (rng.normal(0, 20))
            print(f"  0-1A  ->  {k}-1A    {ev:.6f}   {ev * 8065.544:.1f}   {1239.84 / ev:.1f}   {v:.9f}   0.55690   0.74464   0.00916  -0.04823")
        print()
elif "FREQ" in kw:
    print("FINAL SINGLE POINT ENERGY      -100.2")
    print("--------------\nRAMAN SPECTRUM\n--------------\n")
    print(" Mode    freq (cm**-1)   Activity   Depolarization")
    print("-------------------------------------------------------------------")
    for k in range(3 * n - 6):
        print(f"  {k + 6:2d}:   {300 + 2900 * k / (3 * n - 6):10.2f}   {abs(rng.normal(8, 4)):11.6f}   0.749994")
    print()
elif "NMR" in kw:
    Path(f"{base}.gbw").write_bytes(b"fake gbw")
    Path(f"{base}.densities").write_bytes(b"fake densities")
    REQ = set(re.findall(r"Nuclei = all (\w+)", text)) or {"H", "C"}
    e = -100.5
    print(f"FINAL SINGLE POINT ENERGY      {e:.12f}")
    print("----------------\nORBITAL ENERGIES\n----------------\n\n  NO   OCC          E(Eh)            E(eV) ")
    nel = sum({"H": 1, "C": 6, "O": 8, "N": 7, "Si": 14, "F": 9, "P": 15, "Cl": 17}.get(a, 6) for a in syms)
    for k in range(nel // 2 + 6):
        occ = 2.0 if k < nel // 2 else 0.0
        ee = (-0.4 + 0.01 * (k - nel // 2)) if occ else (0.02 + 0.01 * (k - nel // 2))
        print(f"  {k:3d}   {occ:.4f}     {ee:12.6f}    {ee * 27.2114:10.4f} ")
    print("\n-----------------------\nMULLIKEN ATOMIC CHARGES\n-----------------------")
    for i, a in enumerate(syms):
        print(f"   {i} {a:2s}:   {rng.normal(0, 0.2):9.6f}")
    print("Sum of atomic charges:    0.0000000\n")
    print("----------------------\nLOEWDIN ATOMIC CHARGES\n----------------------")
    for i, a in enumerate(syms):
        print(f"   {i} {a:2s}:   {rng.normal(0, 0.1):9.6f}")
    print("\nMagnitude (Debye)      :      1.912345")
    print("\n--------------------------\nCHEMICAL SHIELDING SUMMARY (ppm)\n--------------------------\n\n")
    print("  Nucleus  Element    Isotropic     Anisotropy\n  -------  -------  ------------   ------------")
    for i, a in enumerate(syms):
        if a in REQ:
            # crude: shielding falls with number of heavy neighbours within 1.6 A
            d = np.linalg.norm(xyz - xyz[i], axis=1)
            heavy = sum(1 for j in range(n) if j != i and syms[j] not in ("H",) and d[j] < 1.6)
            o = sum(1 for j in range(n) if syms[j] == "O" and d[j] < 2.2)
            sig = (31.9 - 1.2 * o - 0.1 * heavy if a == "H" else 188.0 - 45 * o - 6 * heavy) + rng.normal(0, 0.05)
            print(f"  {i:5d}       {a:2s}   {sig:12.3f}   {abs(rng.normal(20, 5)):12.3f}")
    print()
print("\n                             ****ORCA TERMINATED NORMALLY****")
