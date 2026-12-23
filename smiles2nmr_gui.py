"""
smiles2nmr_gui.py  -  a window for setting up and running smiles2nmr_vscode.py
==============================================================================

Put this file in the SAME folder as smiles2nmr_vscode.py and run it (VS Code: open it and press Run,
or in a terminal:  python smiles2nmr_gui.py). It needs nothing beyond what the pipeline needs
(rdkit, numpy, pillow); the window itself is Tkinter, which comes with Python on Windows.

What it does
  * You enter the candidate molecules (name, SMILES, solvent). Each SMILES is checked with RDKit and
    drawn with the atom numbers the pipeline uses.
  * You pick the level of theory from dropdowns (a quick "recipe", or your own method / basis set
    for each step), the conformer search, J couplings, ORCA path, working folder and parallel jobs.
  * "Start run" starts the pipeline in the background with exactly those settings. The window shows
    an overall progress bar, each molecule's stage, the ORCA jobs running now, and the full log.
  * The settings are applied to the pipeline when the run starts. smiles2nmr_vscode.py itself is
    NOT changed, so a run you started from VS Code keeps its own settings. If you want a .py
    that contains your choices, use "Save as a .py with these settings" on the Computer & run tab.

Your last settings are remembered (in %APPDATA%\\smiles2nmr_gui\\last_settings.json).
"""

import base64
import contextlib
import copy
import datetime
import io
import json
import os
import re
import subprocess
import sys
import threading
import time
import traceback
from pathlib import Path

# These imports are only here so that PyInstaller (the .exe build) bundles everything the pipeline
# file needs; the pipeline itself is loaded from smiles2nmr_vscode.py at run time.
import csv  # noqa: F401
import signal  # noqa: F401
import shutil  # noqa: F401
import ctypes  # noqa: F401
import concurrent.futures  # noqa: F401
import importlib.util

APP_NAME = "smiles2nmr setup"
PIPELINE_FILE = "smiles2nmr_vscode.py"
FROZEN = getattr(sys, "frozen", False)
HERE = Path(sys.executable).resolve().parent if FROZEN else Path(__file__).resolve().parent
SETTINGS_DIR = Path(os.environ.get("APPDATA") or Path.home() / ".config") / "smiles2nmr_gui"
LAST_SETTINGS = SETTINGS_DIR / "last_settings.json"
QUEUE_FILE = SETTINGS_DIR / "run_queue.json"
MULTIWFN_URL = "http://sobereva.com/multiwfn/"
TDDFT_METHODS = ["CAM-B3LYP", "wB97X-D3", "PBE0", "B3LYP", "M06-2X"]
TDDFT_BASES = ["def2-SVP", "def2-TZVP", "ma-def2-TZVP", "def2-TZVPD"]
ELEMENT_COLOUR = {"H": "#e8e8e8", "C": "#555555", "N": "#3050f8", "O": "#ff2010", "F": "#70d050", "Si": "#f0c8a0",
                  "P": "#ff8000", "S": "#e0c020", "Cl": "#1ff01f", "Br": "#a62929", "I": "#940094"}
COVALENT_R = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02,
              "Br": 1.20, "I": 1.39}
NAME_RE = re.compile(r"[A-Za-z0-9_.-]+")
PROGRESS_TAG = "@@PROGRESS "
END_TAG = "@@END "


# =================================================================================================
#  Choices shown in the dropdowns.  value = what goes into ORCA, text = the short explanation.
# =================================================================================================
SOLVENTS = [  # (label in the list, ORCA CPCM name, note)
    ("Chloroform  (CDCl3)", "chloroform", "Most common NMR solvent."),
    ("DMSO  (DMSO-d6)", "dmso", ""),
    ("Methanol  (CD3OD)", "methanol", ""),
    ("Water  (D2O)", "water", "Exchangeable OH/NH protons are not seen in D2O."),
    ("Acetone  (acetone-d6)", "acetone", ""),
    ("Acetonitrile  (CD3CN)", "acetonitrile", ""),
    ("Benzene  (C6D6)", "benzene", "CPCM does not capture the aromatic solvent shift (ASIS) of C6D6."),
    ("Toluene  (toluene-d8)", "toluene", "CPCM does not capture aromatic solvent shifts."),
    ("Dichloromethane  (CD2Cl2)", "ch2cl2", ""),
    ("THF  (THF-d8)", "thf", ""),
    ("DMF  (DMF-d7)", "dmf", ""),
    ("Pyridine  (pyridine-d5)", "pyridine", "xtb (GOAT) may not know pyridine; use RDKit conformers if GOAT stops."),
    ("Ethanol", "ethanol", "xtb (GOAT) may not know ethanol; use RDKit conformers if GOAT stops."),
    ("Gas phase  (no solvent)", "", "No solvent model at all. Shifts are usually worse."),
]
SOLVENT_BY_LABEL = {l: (v, n) for l, v, n in SOLVENTS}
SOLVENT_LABEL = {v: l for l, v, n in SOLVENTS}

RECIPES = [  # (label, pipeline PRESET key or None, explanation)
    ("Recommended: r2SCAN-3c geometry, PBE0/pcSseg-2 NMR", "pcsseg2",
     "A good modern default for organic molecules (H to Kr). Use this unless you have a reason not to."),
    ("Fast screening: r2SCAN-3c, PBE0/pcSseg-1", "fast",
     "About 3x cheaper NMR step. Good for a first look at many candidates; less accurate 13C."),
    ("DP4+ level: B3LYP/6-31G(d), mPW1PW91/6-31+G(d,p)", "dp4plus",
     "The level the DP4+ probability method was built for. Pick this if you will calculate DP4+."),
    ("CHESHIRE: B3LYP/6-31+G(d,p), mPW1PW91/6-311+G(2d,p)", "cheshire",
     "Uses the CHESHIRE linear scaling for chloroform instead of TMS. Only for CDCl3 samples."),
    ("CENSO level: r2SCAN-3c, PBE0-D4/def2-TZVP", "censo",
     "The defaults of the CENSO/ANMR workflow. def2-TZVP covers H to Rn."),
    ("Heavy atoms (I, Sn, ...): relativistic X2C", "heavy-x2c",
     "All-electron X2C on every atom. The most reliable choice for molecules with iodine etc."),
    ("Heavy atoms (I, Sn, ...): cheaper, with ECP", "heavy-ecp",
     "pcSseg-2 on light atoms, def2-TZVP + ECP on heavy ones. Cheaper; misses spin-orbit effects."),
    ("Custom: my own choices below", None,
     "Pick each method and basis set yourself in the boxes below."),
]
RECIPE_BY_LABEL = {l: (k, n) for l, k, n in RECIPES}
RECIPE_LABEL = {k: l for l, k, n in RECIPES}

GEOMETRY = [  # "method / basis" (as typed into ORCA), note
    ("r2SCAN-3c", "Recommended. Fast composite method with built-in basis and dispersion."),
    ("B97-3c", "Even cheaper composite method; slightly less accurate geometries."),
    ("B3LYP D3BJ / def2-SVP", "Classic hybrid, small basis. Cheap."),
    ("B3LYP / 6-31G(d)", "The DP4+ geometry level (no dispersion correction)."),
    ("B3LYP / 6-31+G(d,p)", "The CHESHIRE geometry level."),
    ("PBE0 D3BJ / def2-TZVP", "Accurate but slow for optimisation + frequencies."),
]
NMR_FUNCTIONALS = [
    ("PBE0", "Recommended. Reliable hybrid for 1H and 13C shieldings."),
    ("mPW1PW", "mPW1PW91: used by DP4+ and CHESHIRE."),
    ("B3LYP", "Very common; a little worse for 13C than PBE0."),
    ("TPSSh", "Meta-GGA hybrid; often good for 1H."),
    ("wB97X-D3", "Range-separated hybrid; more expensive."),
    ("PBE0 D4", "PBE0 with D4 dispersion (CENSO style); dispersion barely changes shieldings."),
    ("PBE0 X2C", "PBE0 with the scalar-relativistic X2C Hamiltonian, for heavy atoms."),
]
NMR_BASES = [
    ("pcSseg-1", "Double-zeta, made for shieldings. Fast; fine for screening (H to Kr)."),
    ("pcSseg-2", "Recommended. Triple-zeta, made for shieldings (H to Kr)."),
    ("pcSseg-3", "Quadruple-zeta. Very accurate, very slow; small molecules only."),
    ("def2-TZVP", "General triple-zeta, H to Rn (ECP beyond Kr)."),
    ("6-31+G(d,p)", "Pople basis used by DP4+."),
    ("6-311+G(2d,p)", "Pople basis used by CHESHIRE (no iodine)."),
    ("x2c-TZVPall-s", "For heavy atoms with X2C. Use together with 'PBE0 X2C'."),
    ("Jorge-TZP-DKH", "All-electron, H to Lr. For heavy atoms with a relativistic method (DKH or X2C)."),
]
J_BASES = [
    ("pcJ-1", "Recommended. Made for spin-spin couplings (H to Ar)."),
    ("pcJ-2", "Larger and more accurate, several times slower (H to Ar)."),
    ("x2c-TZVPall-s", "All-electron, H to Rn: for molecules with Br, I or heavier. Use with 'PBE0 X2C'."),
    ("Jorge-TZP-DKH", "All-electron, H to Lr, relativistic contraction. Alternative for heavy atoms."),
]
CONFORMER_METHODS = [
    ("rdkit", "RDKit + MMFF  (no extra software)",
     "Hundreds of RDKit structures, cleaned up with the MMFF force field. Works out of the box."),
    ("goat", "ORCA GOAT + xtb  (more thorough)",
     "ORCA's global conformer search with GFN2-xTB. Needs otool_xtb.exe in the ORCA folder."),
]
CONF_BY_LABEL = {l: (k, n) for k, l, n in CONFORMER_METHODS}
CONF_LABEL = {k: l for k, l, n in CONFORMER_METHODS}

NOTES = {v: n for v, n in GEOMETRY + NMR_FUNCTIONALS + NMR_BASES + J_BASES}
NUCLEI = [("H", "1H"), ("C", "13C"), ("F", "19F"), ("P", "31P"), ("N", "15N"), ("Si", "29Si")]
NUCLEUS_NOTE = ("Each nucleus is referenced to its usual standard, computed at the same level and in the same "
                "solvent: TMS (1H, 13C, 29Si), CFCl3 (19F), nitromethane (15N; add 380.5 ppm for the liquid-NH3 "
                "scale) and PH3 for 31P (put on the 85 % H3PO4 scale with delta(PH3) = -266.1 ppm). Molecules "
                "without that element are not affected. 15N/31P/19F shifts are less accurate than 1H/13C.")


EXP_HELP = ("One shift per line. Short form:  C5, 17.5   or   H@5, 3.80  (H@5 = the H atom(s) on atom 5; "
            "two H on one carbon are averaged). Long form, like the pipeline's CSV:  nucleus, atoms, shift, label "
            "(e.g.  H, 12 13, 1.25, CH2). Atom numbers are the ones on tab 1's picture (shown for every "
            "candidate; diastereomers written from the same SMILES share them). Lines starting with # and lines "
            "without a shift are ignored. Fill in a template to start.")


def parse_exp_text(text: str) -> list:
    """Experimental shifts typed or pasted in the window -> [(nucleus, atoms, shift, label)]."""
    rows = []
    for k, raw in enumerate(text.splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        parts = [p.strip() for p in re.split(r"[,;\t]", line)] if re.search(r"[,;\t]", line) else line.split()
        while parts and parts[-1] == "" and len(parts) > 2:
            parts.pop()
        try:
            if len(parts) >= 3:                                   # nucleus, atoms, shift[, label]
                nuc, atoms, shift = parts[0], parts[1], parts[2]
                label = parts[3] if len(parts) > 3 and parts[3] else atoms.replace(" ", "_")
                if not shift:
                    continue
                if not re.fullmatch(r"[A-Z][a-z]?", nuc) or not re.fullmatch(r"(H@\d+|\d+)(\s+(H@\d+|\d+))*", atoms):
                    raise ValueError
            elif len(parts) == 2 or len(parts) == 1:              # C5, 17.5   /   H@5 3.80
                tok = parts[0]
                shift = parts[1] if len(parts) == 2 else ""
                if not shift:
                    continue
                m = re.fullmatch(r"H@(\d+)", tok)
                if m:
                    nuc, atoms = "H", tok
                else:
                    m = re.fullmatch(r"([A-Z][a-z]?)(\d+)", tok)
                    if not m:
                        raise ValueError
                    nuc, atoms = m.group(1), m.group(2)
                label = tok
            else:
                raise ValueError
            rows.append((nuc, atoms, float(shift), label))
        except ValueError:
            raise ValueError(f"Experimental data, line {k}: cannot read '{raw.strip()}'. {EXP_HELP.split('.')[0]}.")
    return rows


def write_exp_csv(rows, path: Path) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["nucleus", "atoms", "shift", "label"])
        for nuc, atoms, shift, label in rows:
            w.writerow([nuc, atoms, shift, label])


def molecules_from_file(Chem, path: str) -> list:
    """[(name, SMILES)] from a .mol / .sdf / .xyz file; stereo is taken from the 3D coordinates if there are any."""
    p = Path(path)
    ext = p.suffix.lower()
    out = []
    if ext == ".xyz":
        from rdkit.Chem import rdDetermineBonds
        mol = Chem.MolFromXYZFile(str(p))
        if mol is None:
            raise ValueError("RDKit could not read the .xyz file.")
        last = None
        for ch in (0, 1, -1, 2, -2):
            try:
                m = Chem.Mol(mol)
                rdDetermineBonds.DetermineBonds(m, charge=ch)
                last = m
                break
            except Exception:
                continue
        if last is None:
            raise ValueError("Could not work out the bonds from the .xyz coordinates.")
        Chem.AssignStereochemistryFrom3D(last)
        out.append((p.stem, Chem.MolToSmiles(Chem.RemoveHs(last))))
    elif ext in (".sdf", ".sd"):
        for k, m in enumerate(Chem.SDMolSupplier(str(p), removeHs=False)):
            if m is None:
                continue
            if m.GetNumConformers() and m.GetConformer().Is3D():
                Chem.AssignStereochemistryFrom3D(m)
            name = m.GetProp("_Name").strip() if m.HasProp("_Name") else ""
            out.append((name or f"{p.stem}_{k + 1}", Chem.MolToSmiles(Chem.RemoveHs(m))))
    else:
        m = Chem.MolFromMolFile(str(p), removeHs=False)
        if m is None:
            raise ValueError("RDKit could not read the file.")
        if m.GetNumConformers() and m.GetConformer().Is3D():
            Chem.AssignStereochemistryFrom3D(m)
        out.append((p.stem, Chem.MolToSmiles(Chem.RemoveHs(m))))
    clean = []
    for name, smi in out:
        name = re.sub(r"[^A-Za-z0-9_.-]+", "_", name).strip("_") or "Candidate"
        clean.append((name, smi))
    return clean


def aux_for(basis: str) -> str:
    """Matching RI/COSX keywords for a basis (none for composite -3c methods)."""
    b = basis.strip().lower()
    if not b:
        return ""
    # Same spelling and order as the pipeline's own defaults and presets: a finished job is re-used only
    # if its input file is unchanged line by line, so "RIJCOSX AutoAux" would re-run finished jobs.
    return "def2/J RIJCOSX" if b.startswith(("def2", "ma-def2")) else "AutoAux RIJCOSX"


def split_level(text: str):
    """'B3LYP D3BJ / def2-SVP' -> ('B3LYP D3BJ', 'def2-SVP');  'r2SCAN-3c' -> ('r2SCAN-3c', '')"""
    if "/" in text:
        m, b = text.split("/", 1)
        return m.strip(), b.strip()
    return text.strip(), ""


def join_level(method: str, basis: str) -> str:
    return f"{method} / {basis}" if basis else method


# =================================================================================================
#  Loading the pipeline and turning the window's settings into pipeline settings
# =================================================================================================
def logo_file(name: str):
    """The app logo (assets/<name>) next to the script or inside the .exe, or None."""
    dirs = [HERE / "assets", HERE]
    if FROZEN and hasattr(sys, "_MEIPASS"):
        dirs.insert(0, Path(sys._MEIPASS) / "assets")
    for d in dirs:
        if (d / name).is_file():
            return d / name
    return None


def set_app_icon(win):
    """Window and taskbar icon. Never stops the program if the logo is missing."""
    try:
        if sys.platform == "win32":
            import ctypes   # own taskbar button instead of Python's
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("smiles2nmr.setup")
            ico = logo_file("logo.ico")
            if ico:
                win.iconbitmap(default=str(ico))
        png = logo_file("logo.png")
        if png:
            import tkinter as tk
            win._app_icon = [tk.PhotoImage(file=str(png))]
            small = logo_file("logo_64.png")
            if small:
                win._app_icon.append(tk.PhotoImage(file=str(small)))
            win.iconphoto(True, *win._app_icon)
    except Exception:
        pass


def find_pipeline() -> Path:
    """The pipeline next to this program wins (so you can update it without rebuilding the .exe);
    the copy bundled inside the .exe is the fallback."""
    cands = [HERE / PIPELINE_FILE]
    if FROZEN and hasattr(sys, "_MEIPASS"):
        cands.append(Path(sys._MEIPASS) / PIPELINE_FILE)
    for p in cands:
        if p.is_file():
            return p
    raise FileNotFoundError(f"{PIPELINE_FILE} was not found next to this program ({HERE}).\n"
                            f"Put {PIPELINE_FILE} in the same folder.")


def load_pipeline(path: Path = None):
    path = path or find_pipeline()
    spec = importlib.util.spec_from_file_location("smiles2nmr_pipeline", str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["smiles2nmr_pipeline"] = mod
    spec.loader.exec_module(mod)
    return mod


def overrides(s: dict) -> list:
    """The pipeline settings for a settings dict from the window.
    Returns [(VARIABLE, value, how)] where how is "set" (VARIABLE = value) or "update" (dict.update)."""
    mols = {}
    for m in s["molecules"]:
        extra = [x for x in m.get("more_solvents", []) if x != m["solvent"]]
        spec = {"smiles": m["smiles"].strip(), "solvent": [m["solvent"]] + extra if extra else m["solvent"]}
        if m.get("charge") not in (None, "", "auto"):
            spec["charge"] = int(m["charge"])
        if str(m.get("mult", "1")) not in ("", "1"):
            spec["multiplicity"] = int(m["mult"])
        mols[m["name"].strip()] = spec
    geo_m, geo_b = split_level(s["geometry"])
    preset = s["recipe"] if not benchmark_levels(s)["opt"] else None
    out = [
        ("WORKING_DIR", s["working_dir"], "set"),
        ("ORCA_PATH", s["orca_path"], "set"),
        ("MOLECULES", mols, "set"),
        ("MAX_PARALLEL_JOBS", int(s["parallel_jobs"]), "set"),
        ("MAXCORE", int(s["maxcore"]), "set"),
        ("SOLVENT", (s["molecules"][0]["solvent"] if s["molecules"] else "chloroform"), "set"),
        ("TEMPERATURE", float(s["temperature"]), "set"),
        ("PRESET", preset, "set"),
        ("EXPERIMENTAL_CSV", s["experimental_csv"] or None, "set"),
        ("MEASURED_SPECTRA", {"1H": (s.get("measured_1h") or "").strip(),
                              "13C": (s.get("measured_13c") or "").strip()}, "update"),
        ("WRITE_STEP_REPORT", bool(s["step_report"]), "set"),
        ("SPECTRA", {"enabled": True, "mhz": float(s.get("mhz", 400) or 400)}, "update"),
        ("EXCEL_EXPORT", bool(s.get("excel", True)), "set"),
        ("CONFORMERS", {"method": s["conformer_method"], "max_conformers": int(s["max_conformers"])}, "update"),
        ("STEREO", {"unspecified": s.get("stereo_unspecified", "stop"),
                    "freeze_amides": bool(s.get("freeze_amides", False))}, "update"),
        ("OPT", {"method": geo_m, "basis": geo_b, "aux": aux_for(geo_b), "window": float(s["energy_window"])},
         "update"),
        ("SOLVATION", s.get("solvation", "cpcm"), "set"),
        ("LEVELS", benchmark_levels(s), "set"),
        ("NMR", {"method": s["nmr_method"], "basis": s["nmr_basis"], "aux": aux_for(s["nmr_basis"]),
                 "nuclei": list(s.get("nuclei") or ["H", "C"])}, "update"),
        ("COUPLINGS", {"enabled": bool(s["couplings"]), "method": s["j_method"], "basis": s["j_basis"],
                       "aux": aux_for(s["j_basis"]),
                       "nuclei": ["H", "C"] if s.get("j_ch") else ["H"]}, "update"),
    ]
    pr = s.get("props") or {}
    if pr:
        out.append(("PROPERTIES", {"ir": bool(pr.get("ir", True)), "raman": bool(pr.get("raman", False)),
                                   "uv_ecd": bool(pr.get("uv_ecd", False)), "orbitals": bool(pr.get("orbitals", True)),
                                   "esp_map": bool(pr.get("esp_map", False)),
                                   "tddft_method": pr.get("tddft_method", "CAM-B3LYP"),
                                   "tddft_basis": pr.get("tddft_basis", "def2-TZVP"),
                                   "nroots": int(pr.get("nroots", 20) or 20)}, "update"))
    if "pdf" in s:
        out.append(("PDF_REPORT", bool(s["pdf"]), "set"))
    if "dp4plus" in s:
        out.append(("DP4PLUS", {"enabled": bool(s["dp4plus"]), "nuclei": s.get("rank_nuclei", "H+C")}, "update"))
        out.append(("CLIENT_REPORT", {"enabled": True, "sample": s.get("client_sample", ""),
                                      "prepared_by": s.get("client_prepared_by", ""),
                                      "client": s.get("client_name", ""),
                                      "technical_appendix": bool(s.get("client_appendix", True))}, "update"))
    return out


def benchmark_levels(s: dict) -> dict:
    geos = s.get("geometries") or [s["geometry"]]
    nms = s.get("nmr_methods") or [s["nmr_method"]]
    nbs = s.get("nmr_bases") or [s["nmr_basis"]]
    if len(geos) * len(nms) * len(nbs) <= 1:
        return {"opt": [], "nmr": []}
    return {"opt": list(geos), "nmr": [join_level(m, b) for m in nms for b in nbs]}


def apply_settings(mod, s: dict, action: str = "run") -> None:
    for var, val, how in overrides(s):
        if how == "update":
            if not isinstance(getattr(mod, var, None), dict):
                setattr(mod, var, {})
            getattr(mod, var).update(copy.deepcopy(val))
        else:
            setattr(mod, var, copy.deepcopy(val))
    mod.ACTION = action
    mod.SHOW_PROGRESS_BAR = False      # the window draws its own progress bar


def settings_block(s: dict) -> str:
    lines = ["", "# ---- Settings chosen in smiles2nmr_gui on "
                 f"{datetime.datetime.now():%Y-%m-%d %H:%M}. They replace the values above. ----"]
    for var, val, how in overrides(s):
        lines.append(f"{var}.update({val!r})" if how == "update" else f"{var} = {val!r}")
    return "\n".join(lines) + "\n\n"


def write_py_copy(pipeline: Path, s: dict, target: Path) -> None:
    """A copy of the pipeline with the window's settings inserted at the end of USER SETTINGS."""
    text = pipeline.read_text(encoding="utf-8")
    lines = text.splitlines(keepends=True)
    idx = next(i for i, l in enumerate(lines) if "END OF USER SETTINGS" in l)
    if idx > 0 and lines[idx - 1].startswith("# ===="):
        idx -= 1
    target.write_text("".join(lines[:idx]) + settings_block(s) + "".join(lines[idx:]), encoding="utf-8")


def default_settings(mod) -> dict:
    """Start-up values taken from the USER SETTINGS of smiles2nmr_vscode.py."""
    mols = []
    for n, spec in mod.MOLECULES.items():
        spec = {"smiles": spec} if isinstance(spec, str) else spec
        solv = spec.get("solvent", mod.SOLVENT) or ""
        solv = list(solv) if isinstance(solv, (list, tuple)) else [solv]
        mols.append({"name": n, "smiles": spec["smiles"], "solvent": solv[0] if solv else "",
                     "more_solvents": solv[1:],
                     "charge": "auto" if spec.get("charge") is None else str(spec["charge"]),
                     "mult": str(spec.get("multiplicity", mod.MULTIPLICITY))})
    preset = mod.PRESET if mod.PRESET in mod.PRESETS else None
    return {
        "molecules": mols,
        "recipe": preset if preset else ("pcsseg2" if (mod.NMR["basis"], mod.OPT["method"]) ==
                                         ("pcSseg-2", "r2SCAN-3c") and mod.NMR["method"] == "PBE0" else None),
        "conformer_method": mod.CONFORMERS["method"],
        "max_conformers": mod.CONFORMERS["max_conformers"],
        "stereo_unspecified": (getattr(mod, "STEREO", {}) or {}).get("unspecified", "stop"),
        "freeze_amides": bool((getattr(mod, "STEREO", {}) or {}).get("freeze_amides", False)),
        "energy_window": mod.OPT["window"],
        "geometry": join_level(mod.OPT["method"], mod.OPT["basis"]),
        "nmr_method": mod.NMR["method"], "nmr_basis": mod.NMR["basis"],
        "nuclei": list(mod.NMR.get("nuclei", ["H", "C"])), "solvation": getattr(mod, "SOLVATION", "cpcm"),
        "couplings": mod.COUPLINGS["enabled"], "j_method": mod.COUPLINGS["method"], "j_basis": mod.COUPLINGS["basis"],
        "j_ch": "C" in mod.COUPLINGS.get("nuclei", ["H"]),
        "working_dir": mod.WORKING_DIR, "orca_path": mod.ORCA_PATH,
        "parallel_jobs": mod.MAX_PARALLEL_JOBS, "maxcore": mod.MAXCORE, "temperature": mod.TEMPERATURE,
        "step_report": bool(getattr(mod, "WRITE_STEP_REPORT", True)),
        "mhz": getattr(mod, "SPECTRA", {}).get("mhz", 400.0), "excel": bool(getattr(mod, "EXCEL_EXPORT", True)),
        "experimental_text": "",
        "experimental_csv": mod.EXPERIMENTAL_CSV or "",
        "measured_1h": (getattr(mod, "MEASURED_SPECTRA", {}) or {}).get("1H", "") or "",
        "measured_13c": (getattr(mod, "MEASURED_SPECTRA", {}) or {}).get("13C", "") or "",
        "props": {k: v for k, v in getattr(mod, "PROPERTIES", {}).items()
                  if k in ("ir", "raman", "uv_ecd", "orbitals", "esp_map", "tddft_method", "tddft_basis", "nroots")},
        "pdf": bool(getattr(mod, "PDF_REPORT", True)),
        "multiwfn": "",
        "dp4plus": bool(getattr(mod, "DP4PLUS", {}).get("enabled", True)),
        "rank_nuclei": getattr(mod, "DP4PLUS", {}).get("nuclei", "H+C"),
        "client_sample": getattr(mod, "CLIENT_REPORT", {}).get("sample", ""),
        "client_prepared_by": getattr(mod, "CLIENT_REPORT", {}).get("prepared_by", ""),
        "client_name": getattr(mod, "CLIENT_REPORT", {}).get("client", ""),
        "client_appendix": bool(getattr(mod, "CLIENT_REPORT", {}).get("technical_appendix", True)),
    }


# =================================================================================================
#  xtb for ORCA's GOAT conformer search
# =================================================================================================
# ORCA 6.1 calls xtb as "otool_xtb.exe" from its own folder and wants xtb 6.7.1 or later; on Windows
# libiomp5md.dll (Intel OpenMP, shipped with xtb) must be there too (ORCA 6.1 manual, "Semiempirical
# Methods"). The official Windows build of 6.7.1 is the newest release (grimme-lab/xtb on GitHub).
XTB_VERSION = "6.7.1"
XTB_URL = ("https://github.com/grimme-lab/xtb/releases/download/v6.7.1/"
           "xtb-6.7.1pre-windows-x86_64.zip")
XTB_SHA256 = "043e578da4a7e114a4d584972959a875e3ffb9f2767a86723b95aa6719d28d9c"
XTB_SIZE_MB = 38
XTB_SOURCE_URL = "https://github.com/grimme-lab/xtb/releases/tag/v6.7.1"
XTB_DOWNLOAD_DIR = Path(os.environ.get("LOCALAPPDATA") or Path.home() / ".local" / "share") / "smiles2nmr_gui" / "xtb"
XTB_NOTICE = f"""xtb {XTB_VERSION} (official Windows build from the Grimme group, unmodified)

xtb is free software under the GNU Lesser General Public License v3 or later; see COPYING.LESSER and COPYING
in this folder. Source code: {XTB_SOURCE_URL}
(file xtb-6.7.1-source.tar.xz). Download used: {XTB_URL}
libiomp5md.dll is Intel's OpenMP runtime, redistributed as part of the xtb release.

Please cite xtb when you use it (GOAT uses GFN2-xTB):
  C. Bannwarth, S. Ehlert, S. Grimme, J. Chem. Theory Comput. 2019, 15, 1652-1671.
  C. Bannwarth et al., WIREs Comput. Mol. Sci. 2021, 11, e1493.
"""


def xtb_source_dirs() -> list:
    dirs = [HERE / "xtb"]
    if FROZEN and hasattr(sys, "_MEIPASS"):
        dirs.append(Path(sys._MEIPASS) / "xtb")
    dirs.append(XTB_DOWNLOAD_DIR)
    return dirs


def find_xtb_source():
    """Folder with a ready xtb.exe (bundled with the program, or downloaded before), or None."""
    for d in xtb_source_dirs():
        if (d / "xtb.exe").is_file() and (d / "libiomp5md.dll").is_file():
            return d
    return None


def fetch_xtb(dest: Path, report=print) -> Path:
    """Download the official xtb Windows release, check its SHA-256, and unpack xtb.exe,
    libiomp5md.dll and the licence files into dest."""
    import hashlib
    import urllib.request
    import zipfile
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    zpath = dest / "xtb-download.zip"
    report(f"Downloading xtb {XTB_VERSION} (about {XTB_SIZE_MB} MB) from GitHub ...")
    h = hashlib.sha256()
    req = urllib.request.Request(XTB_URL, headers={"User-Agent": "smiles2nmr-gui"})
    with urllib.request.urlopen(req, timeout=60) as r, open(zpath, "wb") as fh:
        total = int(r.headers.get("Content-Length") or 0)
        got, last = 0, 0
        while True:
            block = r.read(1 << 20)
            if not block:
                break
            fh.write(block)
            h.update(block)
            got += len(block)
            if total and got - last > total / 10:
                last = got
                report(f"  {100 * got / total:.0f} %")
    if h.hexdigest() != XTB_SHA256:
        zpath.unlink()
        raise RuntimeError("The downloaded xtb file does not match the official release (SHA-256 differs). "
                           "Nothing was installed. Try again later, or download it by hand from " + XTB_SOURCE_URL)
    with zipfile.ZipFile(zpath) as z:
        for info in z.infolist():
            name = info.filename
            if name.endswith(("/bin/xtb.exe", "/bin/libiomp5md.dll")):
                (dest / Path(name).name).write_bytes(z.read(info))
            elif "/share/licenses/" in name and not name.endswith("/"):
                out = dest / "licenses" / Path(name).relative_to(Path(name).parts[0] + "/share/licenses")
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_bytes(z.read(info))
    zpath.unlink()
    for lic in ("COPYING", "COPYING.LESSER"):
        src = HERE / "xtb_license" / lic
        if src.is_file():
            (dest / lic).write_bytes(src.read_bytes())
    (dest / "README_xtb.txt").write_text(XTB_NOTICE, encoding="utf-8")
    report(f"xtb {XTB_VERSION} is ready in {dest}")
    return dest


def xtb_version(exe: Path) -> str:
    """'6.7.1' etc. from 'otool_xtb --version', or '' if it cannot be told."""
    try:
        kw = {"creationflags": 0x08000000} if os.name == "nt" else {}
        r = subprocess.run([str(exe), "--version"], capture_output=True, text=True, timeout=20,
                           stdin=subprocess.DEVNULL, **kw)
        m = re.search(r"version\s+(\d+\.\d+(?:\.\d+)?)", r.stdout + r.stderr)
        return m.group(1) if m else ""
    except Exception:
        return ""


def install_xtb(src: Path, orca_exe: Path) -> list:
    """Copy xtb.exe -> <ORCA folder>/otool_xtb.exe and libiomp5md.dll (only if missing there).
    Returns what was done. Raises PermissionError if Windows does not allow writing there."""
    orca_dir = Path(orca_exe).parent
    done = []
    target = orca_dir / "otool_xtb.exe"
    if target.exists():
        old = orca_dir / "otool_xtb.exe.old"
        if old.exists():
            old.unlink()
        target.rename(old)
        done.append(f"kept the previous otool_xtb.exe as {old.name}")
    shutil.copy2(src / "xtb.exe", target)
    done.append(f"copied xtb.exe to {target}")
    dll = orca_dir / "libiomp5md.dll"
    if dll.exists():
        done.append("libiomp5md.dll was already in the ORCA folder; left it as it is")
    else:
        shutil.copy2(src / "libiomp5md.dll", dll)
        done.append(f"copied libiomp5md.dll to {dll}")
    return done


# =================================================================================================
#  Worker: runs the pipeline in its own process, writes everything to a log file
# =================================================================================================
def worker(settings_path: str, log_path: str, stop_path: str) -> int:
    logf = open(log_path, "a", encoding="utf-8", buffering=1, errors="replace")
    sys.stdout = sys.stderr = logf
    try:
        s = json.loads(Path(settings_path).read_text(encoding="utf-8"))
        action = s.get("_action", "run")
        mod = load_pipeline(Path(s["_pipeline"]) if s.get("_pipeline") else None)
        apply_settings(mod, s, action)
    except Exception:
        traceback.print_exc()
        print(END_TAG + "1", flush=True)
        return 1

    done = threading.Event()

    def watch():
        stop_sent = False
        while not done.wait(2.0):
            try:
                if Path(stop_path).exists():
                    mod._ABORT.set()
                    if not stop_sent:
                        mod.log("\nStop requested in the window: ending running ORCA jobs. Finished jobs are "
                                "kept; Start run again later to resume.")
                        stop_sent = True
                    mod.kill_all_running()
                if mod._PROGRESS:
                    f, items = mod._overall()
                    now = time.time()
                    with mod._RUNNING_LOCK:
                        running = list(mod._RUNNING.values())
                    info = {
                        "f": f, "elapsed": now - mod._RUN_START[0],
                        "mols": [{"name": n, "state": p["state"],
                                  "stage": mod._STAGE_LABEL.get(p["stage"], p["stage"]),
                                  "done": p["done"], "total": p["total"], "f": mod._fraction(p),
                                  "stages": {mod._STAGE_LABEL.get(k, k): v for k, v in p["per_stage"].items()}}
                                 for n, p in items],
                        "running": [{"label": r["label"], "secs": now - r["start"],
                                     "activity": mod._activity(r["job"] / (r["name"] + ".out")),
                                     "idle": now - mod._last_change(r["job"])} for r in running],
                    }
                    with mod._LOG_LOCK:
                        print(PROGRESS_TAG + json.dumps(info), flush=True)
            except Exception as e:      # the watcher must never kill the run
                print(f"(progress watcher: {e})", flush=True)

    threading.Thread(target=watch, daemon=True).start()
    try:
        rc = mod.main()
    except BaseException:
        traceback.print_exc()
        rc = 1
    done.set()
    print(END_TAG + str(rc), flush=True)
    logf.flush()
    return rc


# =================================================================================================
#  RDKit helpers for the molecule panel
# =================================================================================================
def mol_picture(Chem, rdMolDraw2D, mol, w=380, h=300, numbers=True) -> bytes:
    m = Chem.Mol(mol)
    try:
        from rdkit.Chem import rdDepictor
        rdDepictor.Compute2DCoords(m)
    except Exception:
        pass
    try:
        d = rdMolDraw2D.MolDraw2DCairo(w, h)
        d.drawOptions().addAtomIndices = numbers
        d.drawOptions().addStereoAnnotation = True
        rdMolDraw2D.PrepareAndDrawMolecule(d, m)
        d.FinishDrawing()
        return d.GetDrawingText()
    except Exception:                    # RDKit build without Cairo: draw with Pillow instead
        from rdkit.Chem import Draw
        bio = io.BytesIO()
        Draw.MolToImage(m, size=(w, h)).save(bio, format="PNG")
        return bio.getvalue()


def mol_facts(Chem, mod, mol) -> list:
    """(level, text) lines: level is 'ok', 'warn' or 'err'."""
    from rdkit.Chem import Descriptors, rdMolDescriptors
    facts = []
    mh = Chem.AddHs(mol)
    facts.append(("ok", f"{rdMolDescriptors.CalcMolFormula(mol)}   MW {Descriptors.MolWt(mol):.1f}   "
                        f"{mh.GetNumAtoms()} atoms ({mol.GetNumAtoms()} heavy)   "
                        f"charge {Chem.GetFormalCharge(mol):+d}"))
    nrot = rdMolDescriptors.CalcNumRotatableBonds(mol)
    facts.append(("ok", f"{nrot} rotatable bond(s): " + ("few conformers expected." if nrot <= 3 else
                  "many conformers; the DFT steps will take longer." if nrot <= 8 else
                  "very flexible; expect many conformers and long run times.")))
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    unassigned = [i for i, c in centres if c == "?"]
    if centres:
        txt = ", ".join(f"atom {i} ({c})" for i, c in centres)
        facts.append(("warn" if unassigned else "ok", f"Stereocentres: {txt}"))
    if unassigned:
        facts.append(("warn", f"Stereocentre(s) {unassigned} have no @/@@ in the SMILES. RDKit will pick one "
                              f"at random, so diastereomers cannot be told apart. Add @ or @@."))
    db_unspec = [b.GetIdx() for b in mol.GetBonds() if b.GetStereo() == Chem.BondStereo.STEREOANY]
    try:
        from rdkit.Chem import FindPotentialStereo
        pot = [si for si in FindPotentialStereo(mol) if si.type == Chem.StereoType.Bond_Double
               and si.specified == Chem.StereoSpecified.Unspecified]
        db_unspec += [si.centeredOn for si in pot]
    except Exception:
        pass
    if db_unspec:
        facts.append(("warn", "A C=C double bond has no E/Z (/ and \\ in the SMILES); RDKit will pick one."))
    els = sorted({a.GetSymbol() for a in mh.GetAtoms()}, key=lambda e: Chem.GetPeriodicTable().GetAtomicNumber(e))
    facts.append(("ok", "Elements: " + " ".join(els)))
    heavy = [e for e in els if Chem.GetPeriodicTable().GetAtomicNumber(e) > 36]
    if heavy:
        facts.append(("warn", f"{', '.join(heavy)} is beyond Kr: pcSseg/pcJ basis sets do not cover it. Choose a "
                              f"'Heavy atoms' recipe on the Method tab."))
    hala = [e for e in els if e in mod.HEAVY_ATOMS["hala_elements"]]
    if hala:
        facts.append(("warn", f"{', '.join(hala)}: atoms bonded to it get a HALA flag (spin-orbit shift not "
                              f"included in scalar calculations)."))
    return facts


# =================================================================================================
#  The window
# =================================================================================================
def run_gui() -> None:
    if sys.stdout is None:                # the .exe has no console: give print() somewhere to go
        sys.stdout = sys.stderr = open(os.devnull, "w")
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox

    root = tk.Tk()
    root.title(APP_NAME)
    set_app_icon(root)
    root.geometry("1180x800")
    root.minsize(980, 660)

    try:
        mod = load_pipeline()
        pipeline_path = find_pipeline()
        from rdkit import Chem, RDLogger
        from rdkit.Chem.Draw import rdMolDraw2D
        RDLogger.DisableLog("rdApp.*")
    except SystemExit:
        messagebox.showerror(APP_NAME, "A package is missing. In the VS Code terminal run:\n\n"
                                       "    pip install rdkit numpy pillow")
        return
    except Exception as e:
        messagebox.showerror(APP_NAME, f"Could not load the pipeline:\n\n{e}")
        return

    style = ttk.Style(root)
    if "vista" in style.theme_names():
        style.theme_use("vista")
    elif "clam" in style.theme_names():
        style.theme_use("clam")
    style.configure("Hint.TLabel", foreground="#555555")
    style.configure("Warn.TLabel", foreground="#a15c00")
    style.configure("Err.TLabel", foreground="#b00020")
    style.configure("Ok.TLabel", foreground="#1b6e20")
    style.configure("Big.TButton", font=("Segoe UI", 11, "bold"))
    style.configure("Head.TLabel", font=("Segoe UI", 11, "bold"))

    # ---------------------------------------------------------------- state
    settings = default_settings(mod)
    if LAST_SETTINGS.is_file():
        try:
            settings.update(json.loads(LAST_SETTINGS.read_text(encoding="utf-8")))
        except Exception:
            pass
    molecules = [dict(m) for m in settings["molecules"]]
    V = {k: tk.StringVar(value=str(settings[k])) for k in
         ("working_dir", "orca_path", "parallel_jobs", "maxcore", "temperature", "experimental_csv", "mhz",
          "measured_1h", "measured_13c",
          "max_conformers", "energy_window", "geometry", "nmr_method", "nmr_basis", "j_method", "j_basis")}
    V["solvation"] = tk.StringVar(value=settings.get("solvation", "cpcm"))
    V["stereo_unspecified"] = tk.StringVar(value=settings.get("stereo_unspecified", "stop"))
    V["freeze_amides"] = tk.BooleanVar(value=bool(settings.get("freeze_amides", False)))
    geos0 = settings.get("geometries") or [settings["geometry"]]
    nms0 = settings.get("nmr_methods") or [settings["nmr_method"]]
    nbs0 = settings.get("nmr_bases") or [settings["nmr_basis"]]
    known = lambda items: {v for v, _ in items}
    GEO_V = {v: tk.BooleanVar(value=v in geos0) for v, _ in GEOMETRY}
    NM_V = {v: tk.BooleanVar(value=v in nms0) for v, _ in NMR_FUNCTIONALS}
    NB_V = {v: tk.BooleanVar(value=v in nbs0) for v, _ in NMR_BASES}
    V["geo_other"] = tk.StringVar(value=", ".join(g for g in geos0 if g not in known(GEOMETRY)))
    V["nm_other"] = tk.StringVar(value=", ".join(g for g in nms0 if g not in known(NMR_FUNCTIONALS)))
    V["nb_other"] = tk.StringVar(value=", ".join(g for g in nbs0 if g not in known(NMR_BASES)))
    NUC = {el: tk.BooleanVar(value=el in settings.get("nuclei", ["H", "C"])) for el, _ in NUCLEI}
    V["recipe"] = tk.StringVar(value=RECIPE_LABEL.get(settings["recipe"], RECIPES[-1][0]))
    V["conformer_method"] = tk.StringVar(value=CONF_LABEL.get(settings["conformer_method"], CONFORMER_METHODS[0][1]))
    B = {"couplings": tk.BooleanVar(value=settings["couplings"]),
         "step_report": tk.BooleanVar(value=settings["step_report"]),
         "numbers": tk.BooleanVar(value=True), "excel": tk.BooleanVar(value=settings.get("excel", True)),
         "pdf": tk.BooleanVar(value=settings.get("pdf", True)),
         "dp4plus": tk.BooleanVar(value=settings.get("dp4plus", True)),
         "j_ch": tk.BooleanVar(value=settings.get("j_ch", False)),
         "client_appendix": tk.BooleanVar(value=settings.get("client_appendix", True))}
    for k in ("client_sample", "client_prepared_by", "client_name"):
        V[k] = tk.StringVar(value=str(settings.get(k, "")))
    RANK_NUC = [("1H and 13C", "H+C"), ("1H only (ignore 13C)", "H"), ("13C only (ignore 1H)", "C")]
    V["rank_nuclei"] = tk.StringVar(value=next((l for l, k in RANK_NUC if k == settings.get("rank_nuclei", "H+C")),
                                               RANK_NUC[0][0]))
    PR0 = dict({"ir": True, "raman": False, "uv_ecd": False, "orbitals": True, "esp_map": False,
                "tddft_method": "CAM-B3LYP",
                "tddft_basis": "def2-TZVP", "nroots": 20}, **(settings.get("props") or {}))
    PB = {k: tk.BooleanVar(value=bool(PR0[k])) for k in ("ir", "raman", "uv_ecd", "orbitals", "esp_map")}
    V["tddft_method"] = tk.StringVar(value=PR0["tddft_method"])
    V["tddft_basis"] = tk.StringVar(value=PR0["tddft_basis"])
    V["nroots"] = tk.StringVar(value=str(PR0["nroots"]))
    V["multiwfn"] = tk.StringVar(value=settings.get("multiwfn", ""))
    queue = []
    try:
        queue.extend(json.loads(QUEUE_FILE.read_text(encoding="utf-8")) if QUEUE_FILE.is_file() else [])
    except Exception:
        pass
    queue_on = [False]
    run = {"proc": None, "log": None, "pos": 0, "buf": "", "stop": None, "ended": True, "workdir": None}
    images = {}
    filling = [False]
    exp_box = None

    def ticked(group: dict, other_var) -> list:
        out = [v for v, b in group.items() if b.get()]
        out += [x.strip() for x in other_var.get().split(",") if x.strip() and x.strip() not in out]
        return out

    def levels_now():
        return (ticked(GEO_V, V["geo_other"]), ticked(NM_V, V["nm_other"]), ticked(NB_V, V["nb_other"]))

    def current_settings() -> dict:
        return {
            "molecules": [dict(m) for m in molecules],
            "recipe": RECIPE_BY_LABEL.get(V["recipe"].get(), (None, ""))[0],
            "conformer_method": CONF_BY_LABEL.get(V["conformer_method"].get(), ("rdkit", ""))[0],
            "max_conformers": V["max_conformers"].get(), "energy_window": V["energy_window"].get(),
            "stereo_unspecified": V["stereo_unspecified"].get(), "freeze_amides": bool(V["freeze_amides"].get()),
            "geometry": (levels_now()[0] or [V["geometry"].get()])[0],
            "nmr_method": (levels_now()[1] or [V["nmr_method"].get()])[0],
            "nmr_basis": (levels_now()[2] or [V["nmr_basis"].get()])[0],
            "geometries": levels_now()[0], "nmr_methods": levels_now()[1], "nmr_bases": levels_now()[2],
            "nuclei": [el for el, _ in NUCLEI if NUC[el].get()], "solvation": V["solvation"].get(),
            "couplings": B["couplings"].get(), "j_ch": B["j_ch"].get(), "j_method": V["j_method"].get(), "j_basis": V["j_basis"].get(),
            "working_dir": V["working_dir"].get().strip(), "orca_path": V["orca_path"].get().strip(),
            "parallel_jobs": V["parallel_jobs"].get(), "maxcore": V["maxcore"].get(),
            "temperature": V["temperature"].get(), "step_report": B["step_report"].get(),
            "experimental_csv": V["experimental_csv"].get().strip(),
            "measured_1h": V["measured_1h"].get().strip(), "measured_13c": V["measured_13c"].get().strip(),
            "mhz": V["mhz"].get(), "excel": B["excel"].get(), "pdf": B["pdf"].get(),
            "props": {**{k: PB[k].get() for k in PB}, "tddft_method": V["tddft_method"].get().strip(),
                      "tddft_basis": V["tddft_basis"].get().strip(), "nroots": V["nroots"].get().strip() or "20"},
            "multiwfn": V["multiwfn"].get().strip(),
            "dp4plus": B["dp4plus"].get(),
            "rank_nuclei": next((k for l, k in RANK_NUC if l == V["rank_nuclei"].get()), "H+C"),
            "client_appendix": B["client_appendix"].get(),
            "client_sample": V["client_sample"].get().strip(),
            "client_prepared_by": V["client_prepared_by"].get().strip(),
            "client_name": V["client_name"].get().strip(),
            "experimental_text": exp_box.get("1.0", "end").rstrip() if exp_box is not None else
            settings.get("experimental_text", ""),
        }

    def save_last():
        try:
            SETTINGS_DIR.mkdir(parents=True, exist_ok=True)
            LAST_SETTINGS.write_text(json.dumps(current_settings(), indent=1), encoding="utf-8")
        except Exception:
            pass

    # ---------------------------------------------------------------- small helpers
    class Tip:
        """Hover text for a widget."""
        def __init__(self, w, text):
            self.w, self.text, self.top = w, text, None
            w.bind("<Enter>", self.show)
            w.bind("<Leave>", self.hide)

        def show(self, _=None):
            if self.top or not self.text:
                return
            x, y = self.w.winfo_rootx() + 16, self.w.winfo_rooty() + self.w.winfo_height() + 4
            self.top = tk.Toplevel(self.w)
            self.top.wm_overrideredirect(True)
            self.top.wm_geometry(f"+{x}+{y}")
            tk.Label(self.top, text=self.text, justify="left", background="#ffffe0", relief="solid",
                     borderwidth=1, wraplength=420, padx=6, pady=4).pack()

        def hide(self, _=None):
            if self.top:
                self.top.destroy()
                self.top = None

    def open_path(p):
        p = str(p)
        if not os.path.exists(p):
            messagebox.showinfo(APP_NAME, f"Not there yet:\n{p}")
            return
        try:
            if os.name == "nt":
                os.startfile(p)  # noqa
            else:
                subprocess.Popen(["xdg-open", p], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except OSError as e:
            messagebox.showinfo(APP_NAME, f"Could not open it ({e}). It is here:\n{p}")

    def tick_group(parent, vars_, items, other_var, cols=3, other_tip="", store=None):
        for k, (v, note) in enumerate(items):
            cb = ttk.Checkbutton(parent, text=v, variable=vars_[v], command=lambda: levels_ticked())
            cb.grid(row=k // cols, column=k % cols, sticky="w", padx=(0, 18), pady=1)
            Tip(cb, note)
            if store is not None:
                store[v] = cb
        r = (len(items) - 1) // cols + 1
        ttk.Label(parent, text="Other:").grid(row=r, column=0, sticky="e", padx=(0, 4))
        e = ttk.Entry(parent, textvariable=other_var, width=44)
        e.grid(row=r, column=1, columnspan=max(1, cols - 1), sticky="w", pady=2)
        Tip(e, other_tip)
        other_var.trace_add("write", lambda *_: levels_ticked())

    def labelled_combo(parent, row, label, var, values, notes=None, width=34, tip=""):
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", padx=(8, 6), pady=3)
        cb = ttk.Combobox(parent, textvariable=var, values=values, width=width)
        cb.grid(row=row, column=1, sticky="w", pady=3)
        note = ttk.Label(parent, style="Hint.TLabel", wraplength=470, justify="left")
        note.grid(row=row, column=2, sticky="w", padx=8)
        if tip:
            Tip(cb, tip)

        def upd(*_):
            note.configure(text=(notes or NOTES).get(var.get(), "Your own ORCA keyword (typed in)."))
        var.trace_add("write", upd)
        upd()
        return cb

    # ---------------------------------------------------------------- layout
    bottom = ttk.Frame(root)
    bottom.pack(side="bottom", fill="x", padx=6, pady=6)
    nb = ttk.Notebook(root)
    nb.pack(side="top", fill="both", expand=True, padx=6, pady=(6, 0))

    # ============ tab 1: molecules
    t1 = ttk.Frame(nb)
    nb.add(t1, text="  1  Molecules  ")
    left = ttk.Frame(t1)
    left.pack(side="left", fill="both", expand=True, padx=8, pady=8)
    ttk.Label(left, text="Candidate structures", style="Head.TLabel").pack(anchor="w")
    ttk.Label(left, style="Hint.TLabel", wraplength=520, justify="left",
              text="Each candidate gets its own folder in the working folder, named after it. 2-4 candidates "
                   "is typical (e.g. the diastereomers you want to tell apart). Click a row to edit it.").pack(
        anchor="w", pady=(0, 6))
    tree = ttk.Treeview(left, columns=("name", "solvent", "smiles"), show="headings", height=10,
                        selectmode="browse")
    for c, w, t in (("name", 120, "Name"), ("solvent", 150, "Solvent"), ("smiles", 330, "SMILES")):
        tree.heading(c, text=t)
        tree.column(c, width=w, stretch=(c == "smiles"))
    tree.pack(fill="both", expand=True)
    tb = ttk.Frame(left)
    tb.pack(fill="x", pady=6)

    right = ttk.LabelFrame(t1, text=" Selected candidate ")
    right.pack(side="left", fill="both", padx=8, pady=8)
    ed = {"name": tk.StringVar(), "smiles": tk.StringVar(), "solvent": tk.StringVar(), "charge": tk.StringVar(),
          "mult": tk.StringVar()}
    ttk.Label(right, text="Name").grid(row=0, column=0, sticky="w", padx=8, pady=3)
    e_name = ttk.Entry(right, textvariable=ed["name"], width=24)
    e_name.grid(row=0, column=1, sticky="w", pady=3)
    Tip(e_name, "Becomes the folder name: letters, digits, - _ . only (e.g. Isomer-A). Re-using a name "
                "re-uses its finished ORCA jobs.")
    ttk.Label(right, text="SMILES").grid(row=1, column=0, sticky="w", padx=8, pady=3)
    e_smi = ttk.Entry(right, textvariable=ed["smiles"], width=52)
    e_smi.grid(row=1, column=1, columnspan=2, sticky="we", pady=3)
    Tip(e_smi, "Include stereochemistry (@, @@, / \\) - without it diastereomers are identical to the "
               "program. You can paste from ChemDraw: Edit > Copy As > SMILES.")
    ttk.Label(right, text="Solvent").grid(row=2, column=0, sticky="w", padx=8, pady=3)
    cb_solv = ttk.Combobox(right, textvariable=ed["solvent"], values=[s[0] for s in SOLVENTS], width=30)
    cb_solv.grid(row=2, column=1, sticky="w", pady=3)
    Tip(cb_solv, "The NMR solvent of this sample. Used as CPCM(...) in every DFT step and ALPB(...) in GOAT. "
                 "TMS is calculated once in each solvent you use.")
    sbf = ttk.Frame(right)
    sbf.grid(row=2, column=2, sticky="w", padx=4)
    b_more = ttk.Button(sbf, text="More solvents...")
    b_more.pack(side="left")
    Tip(b_more, "Calculate this candidate in several solvents in the same run. Each extra solvent becomes its own "
                "folder, e.g. Isomer-A_dmso (the first solvent too: Isomer-A_chloroform).")
    b_all = ttk.Button(sbf, text="Use for all")
    b_all.pack(side="left", padx=4)
    ttk.Label(right, text="Charge").grid(row=3, column=0, sticky="w", padx=8, pady=3)
    cb_ch = ttk.Combobox(right, textvariable=ed["charge"], width=14,
                         values=["auto", "-2", "-1", "0", "1", "2"])
    cb_ch.grid(row=3, column=1, sticky="w", pady=3)
    Tip(cb_ch, "auto = the formal charge written in the SMILES (e.g. [NH3+]).")
    mf = ttk.Frame(right)
    mf.grid(row=3, column=2, sticky="w")
    ttk.Label(mf, text="Multiplicity").pack(side="left", padx=(0, 4))
    cb_mu = ttk.Combobox(mf, textvariable=ed["mult"], width=4, values=["1", "2", "3"])
    cb_mu.pack(side="left")
    Tip(cb_mu, "1 = singlet (normal closed-shell molecule), 2 = doublet (radical), 3 = triplet. Shifts of radicals "
               "from this workflow are NOT the paramagnetic NMR shifts you would measure.")
    solv_note = ttk.Label(right, style="Hint.TLabel", wraplength=440, justify="left")
    solv_note.grid(row=4, column=0, columnspan=3, sticky="w", padx=8)
    canvas = tk.Label(right, background="white", width=380, height=300, relief="groove")
    canvas.grid(row=5, column=0, columnspan=3, padx=8, pady=6)
    ttk.Checkbutton(right, text="Show atom numbers (the numbers used in the results and the experimental CSV)",
                    variable=B["numbers"], command=lambda: redraw()).grid(row=6, column=0, columnspan=3,
                                                                          sticky="w", padx=8)
    facts_box = ttk.Frame(right)
    facts_box.grid(row=7, column=0, columnspan=3, sticky="we", padx=8, pady=4)

    def solvent_value(label_or_name: str) -> str:
        if label_or_name in SOLVENT_BY_LABEL:
            return SOLVENT_BY_LABEL[label_or_name][0]
        return label_or_name.strip()

    def short_solvent(v):
        lab = SOLVENT_LABEL.get(v, v or "gas phase")
        return lab.split("  (")[0] if v else "gas phase"

    def solvent_text(m):
        extra = [x for x in m.get("more_solvents", []) if x != m["solvent"]]
        return " + ".join(short_solvent(x) for x in [m["solvent"]] + extra) if extra else \
            SOLVENT_LABEL.get(m["solvent"], m["solvent"] or "gas phase")

    def more_solvents():
        i = selected()
        if i is None:
            return
        m = molecules[i]
        win = tk.Toplevel(root)
        win.title(f"Solvents for {m['name']}")
        win.transient(root)
        ttk.Label(win, text=f"Calculate {m['name']} in these solvents (each becomes its own folder):",
                  padding=8).pack(anchor="w")
        have = {m["solvent"], *m.get("more_solvents", [])}
        vs = {}
        for lab, v, _ in SOLVENTS:
            vs[v] = tk.BooleanVar(value=v in have)
            ttk.Checkbutton(win, text=lab, variable=vs[v]).pack(anchor="w", padx=16)

        def ok():
            chosen = [v for _, v, _ in SOLVENTS if vs[v].get()]
            if not chosen:
                messagebox.showerror(APP_NAME, "Pick at least one solvent.", parent=win)
                return
            first = m["solvent"] if m["solvent"] in chosen else chosen[0]
            m["solvent"] = first
            m["more_solvents"] = [v for v in chosen if v != first]
            win.destroy()
            refresh_tree(select=i)
            load_editor()
        ttk.Button(win, text="OK", command=ok).pack(pady=8)
        win.grab_set()

    b_more.configure(command=more_solvents)

    def refresh_tree(select=None):
        tree.delete(*tree.get_children())
        for i, m in enumerate(molecules):
            tree.insert("", "end", iid=str(i), values=(m["name"], solvent_text(m), m["smiles"]))
        if select is not None and molecules:
            tree.selection_set(str(min(select, len(molecules) - 1)))
            tree.see(str(min(select, len(molecules) - 1)))
        try:
            update_plan()
            basis_guard()
        except NameError:
            pass

    def selected():
        sel = tree.selection()
        return int(sel[0]) if sel else None

    def load_editor(_=None):
        i = selected()
        filling[0] = True
        if i is None:
            for v in ed.values():
                v.set("")
        else:
            m = molecules[i]
            ed["name"].set(m["name"])
            ed["smiles"].set(m["smiles"])
            ed["solvent"].set(SOLVENT_LABEL.get(m["solvent"], m["solvent"]))
            ed["charge"].set(m.get("charge") or "auto")
            ed["mult"].set(str(m.get("mult") or "1"))
        filling[0] = False
        redraw()

    redraw_job = [None]

    def editor_changed(*_):
        if filling[0]:
            return
        i = selected()
        if i is None:
            return
        m = molecules[i]
        m["name"] = ed["name"].get().strip()
        m["smiles"] = ed["smiles"].get().strip()
        m["solvent"] = solvent_value(ed["solvent"].get())
        m["charge"] = ed["charge"].get().strip() or "auto"
        m["mult"] = ed["mult"].get().strip() or "1"
        tree.item(str(i), values=(m["name"], solvent_text(m), m["smiles"]))
        if redraw_job[0]:
            root.after_cancel(redraw_job[0])
        redraw_job[0] = root.after(350, redraw)

    for v in ed.values():
        v.trace_add("write", editor_changed)

    def show_facts(lines):
        for w in facts_box.winfo_children():
            w.destroy()
        for lvl, txt in lines:
            ttk.Label(facts_box, text=("•  " if lvl == "ok" else "⚠  " if lvl == "warn" else "✖  ") + txt,
                      style={"ok": "TLabel", "warn": "Warn.TLabel", "err": "Err.TLabel"}[lvl],
                      wraplength=440, justify="left").pack(anchor="w")

    def redraw():
        redraw_job[0] = None
        sv = solvent_value(ed["solvent"].get())
        solv_note.configure(text=next((n for _, v, n in SOLVENTS if v == sv), "") if ed["solvent"].get() else "")
        i = selected()
        if i is None:
            canvas.configure(image="", text="Add a candidate on the left")
            show_facts([])
            return
        m = molecules[i]
        lines = []
        if not NAME_RE.fullmatch(m["name"] or ""):
            lines.append(("err", "Name: use only letters, digits, - _ . (it becomes a folder name)."))
        if [x["name"] for x in molecules].count(m["name"]) > 1:
            lines.append(("err", "Two candidates have this name."))
        mol = Chem.MolFromSmiles(m["smiles"]) if m["smiles"] else None
        if mol is None:
            canvas.configure(image="", text="Type or paste a SMILES" if not m["smiles"] else
                             "RDKit cannot read this SMILES.\nCheck brackets, ring numbers and charges.")
            if m["smiles"]:
                lines.append(("err", "Not a valid SMILES."))
            show_facts(lines)
            return
        try:
            png = mol_picture(Chem, rdMolDraw2D, mol, numbers=B["numbers"].get())
            images["mol"] = tk.PhotoImage(data=base64.b64encode(png))
            canvas.configure(image=images["mol"], text="")
        except Exception as e:
            canvas.configure(image="", text=f"(could not draw: {e})")
        can = Chem.MolToSmiles(mol)
        for j, o in enumerate(molecules):
            if j != i and o["smiles"]:
                om = Chem.MolFromSmiles(o["smiles"])
                if om is not None and Chem.MolToSmiles(om) == can:
                    lines.append(("warn", f"Same structure (incl. stereo) as {o['name']}."))
        nrad = sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
        mult = str(m.get("mult") or "1")
        if nrad and mult == "1":
            lines.append(("err", f"The SMILES has {nrad} unpaired electron(s): set Multiplicity to {nrad + 1}."))
        elif mult != "1":
            lines.append(("warn", f"Multiplicity {mult}: ORCA uses an open-shell (UKS) calculation. Shieldings of "
                                  f"open-shell molecules are not the paramagnetic NMR shifts you would measure."))
        if m.get("more_solvents"):
            lines.append(("ok", "Solvents: " + solvent_text(m) + " (folders " + ", ".join(
                f"{m['name']}_{x or 'gas'}" for x in [m["solvent"]] + m["more_solvents"]) + ")"))
        try:
            lines += mol_facts(Chem, mod, mol)
        except Exception as e:
            lines.append(("warn", f"(could not analyse: {e})"))
        show_facts(lines)

    def next_name():
        used = {m["name"] for m in molecules}
        for c in "ABCDEFGHIJKLMNOPQRSTUVWXYZ":
            if f"Isomer-{c}" not in used:
                return f"Isomer-{c}"
        return f"Candidate-{len(molecules) + 1}"

    def add_mol(copy_of=None):
        base = molecules[copy_of] if copy_of is not None else None
        solv = base["solvent"] if base else (molecules[-1]["solvent"] if molecules else "chloroform")
        molecules.append({"name": next_name(), "smiles": base["smiles"] if base else "", "solvent": solv,
                          "more_solvents": list(base.get("more_solvents", [])) if base else
                          (list(molecules[-1].get("more_solvents", [])) if molecules else []),
                          "charge": base.get("charge", "auto") if base else "auto",
                          "mult": base.get("mult", "1") if base else "1"})
        refresh_tree(select=len(molecules) - 1)
        load_editor()
        (e_smi if base is None else e_name).focus_set()

    def remove_mol():
        i = selected()
        if i is None:
            return
        del molecules[i]
        refresh_tree(select=i)
        load_editor()

    def all_solvent():
        i = selected()
        sv = solvent_value(ed["solvent"].get())
        extra = list(molecules[i].get("more_solvents", [])) if i is not None else []
        for m in molecules:
            m["solvent"] = sv
            m["more_solvents"] = list(extra)
        refresh_tree(select=selected())

    b_all.configure(command=all_solvent)
    ttk.Button(tb, text="+ Add candidate", command=add_mol).pack(side="left")
    ttk.Button(tb, text="Duplicate", command=lambda: selected() is not None and add_mol(selected())).pack(
        side="left", padx=4)
    ttk.Button(tb, text="Remove", command=remove_mol).pack(side="left")

    def load_file():
        paths = filedialog.askopenfilenames(filetypes=[("Structures", "*.mol *.sdf *.sd *.xyz *.mol2"),
                                                       ("All files", "*")])
        added = 0
        for path in paths:
            try:
                found = molecules_from_file(Chem, path)
            except Exception as e:
                messagebox.showerror(APP_NAME, f"{Path(path).name}: {e}")
                continue
            for name, smi in found:
                used = {x["name"] for x in molecules}
                base, k = name, 2
                while name in used:
                    name, k = f"{base}-{k}", k + 1
                molecules.append({"name": name, "smiles": smi, "mult": "1", "charge": "auto",
                                  "solvent": molecules[-1]["solvent"] if molecules else "chloroform",
                                  "more_solvents": []})
                added += 1
        if added:
            refresh_tree(select=len(molecules) - 1)
            load_editor()
    b_load = ttk.Button(tb, text="Load .mol / .sdf / .xyz...", command=load_file)
    b_load.pack(side="left", padx=4)
    Tip(b_load, "Adds the structures in the file as candidates (an .sdf may hold several). Stereochemistry is "
                "read from 3D coordinates. To draw a structure: draw it in ChemDraw (or any editor), then "
                "Edit > Copy As > SMILES and paste it here, or save it as .mol and load it.")
    tree.bind("<<TreeviewSelect>>", load_editor)

    # ============ tab 2: method
    t2_outer = ttk.Frame(nb)
    nb.add(t2_outer, text="  2  Method & basis set  ")
    t2_canvas = tk.Canvas(t2_outer, highlightthickness=0)
    t2_scroll = ttk.Scrollbar(t2_outer, orient="vertical", command=t2_canvas.yview)
    t2 = ttk.Frame(t2_canvas)
    t2_win = t2_canvas.create_window((0, 0), window=t2, anchor="nw")
    t2_canvas.configure(yscrollcommand=t2_scroll.set)
    t2_scroll.pack(side="right", fill="y")
    t2_canvas.pack(side="left", fill="both", expand=True)
    t2.bind("<Configure>", lambda e: t2_canvas.configure(scrollregion=t2_canvas.bbox("all")))
    t2_canvas.bind("<Configure>", lambda e: t2_canvas.itemconfigure(t2_win, width=e.width))
    t2_canvas.bind_all("<MouseWheel>", lambda e: t2_canvas.yview_scroll(int(-e.delta / 120), "units")
                       if str(nb.select()) == str(t2_outer) else None)
    GEO_CB, NB_CB = {}, {}
    elem_note = ttk.Label(t2, style="Hint.TLabel", wraplength=1050, justify="left")
    elem_note.pack(fill="x", padx=12, pady=(8, 0))
    f = ttk.LabelFrame(t2, text=" Quick choice ")
    f.pack(fill="x", padx=8, pady=8)
    cb_recipe = ttk.Combobox(f, textvariable=V["recipe"], values=[r[0] for r in RECIPES], width=58,
                             state="readonly")
    cb_recipe.grid(row=0, column=0, sticky="w", padx=8, pady=6)
    recipe_note = ttk.Label(f, style="Hint.TLabel", wraplength=560, justify="left")
    recipe_note.grid(row=0, column=1, sticky="w", padx=8)
    ttk.Label(f, style="Hint.TLabel", wraplength=1050, justify="left",
              text="A quick choice fills in the boxes below with a published combination. Changing any box "
                   "switches to Custom. Geometry and NMR are separate steps: a cheap method for the shapes "
                   "and energies, a better one for the shieldings.").grid(row=1, column=0, columnspan=2,
                                                                         sticky="w", padx=8, pady=(0, 6))

    f = ttk.LabelFrame(t2, text=" Step 2 - Conformer search ")
    f.pack(fill="x", padx=8, pady=4)
    for k, (key, lab, note) in enumerate(CONFORMER_METHODS):
        ttk.Radiobutton(f, text=lab, value=lab, variable=V["conformer_method"]).grid(row=k, column=0, sticky="w",
                                                                                      padx=8, pady=2)
        ttk.Label(f, text=note, style="Hint.TLabel").grid(row=k, column=1, columnspan=3, sticky="w", padx=8)
    ttk.Label(f, text="Keep at most").grid(row=2, column=0, sticky="e", padx=8, pady=4)
    sp = ttk.Spinbox(f, from_=1, to=200, textvariable=V["max_conformers"], width=6)
    sp.grid(row=2, column=1, sticky="w")
    Tip(sp, "The lowest-energy N conformers go on to DFT. Each one costs an optimisation + frequency job.")
    ttk.Label(f, text="conformers for DFT").grid(row=2, column=2, sticky="w")
    ttk.Label(f, text="Unspecified stereo").grid(row=3, column=0, sticky="e", padx=8, pady=(6, 2))
    sf = ttk.Frame(f)
    sf.grid(row=3, column=1, columnspan=3, sticky="w", pady=(6, 2))
    ttk.Radiobutton(sf, text="Stop and tell me", value="stop", variable=V["stereo_unspecified"]).pack(side="left")
    ttk.Radiobutton(sf, text="Calculate every stereoisomer (one of each mirror-image pair)", value="expand",
                    variable=V["stereo_unspecified"]).pack(side="left", padx=12)
    ttk.Label(f, text="Each stereoisomer is its own candidate; conformers are averaged only within one. A SMILES "
                      "without @/@@ or / \\ at a stereocentre or C=C would otherwise mix them. 'Every stereoisomer' "
                      "adds candidates named e.g. Cpd_cis-1-4 or Cpd_1R_3S (relative configuration). GOAT or "
                      "optimised structures whose configuration changed are dropped.",
              style="Hint.TLabel", wraplength=1050, justify="left").grid(row=4, column=0, columnspan=4, sticky="w",
                                                                         padx=8)
    cb = ttk.Checkbutton(f, text="GOAT: keep amide bonds as drawn (FREEZEAMIDES; C=C outside rings are always kept)",
                         variable=V["freeze_amides"])
    cb.grid(row=5, column=0, columnspan=4, sticky="w", padx=8, pady=(2, 4))
    Tip(cb, "Use it when amide rotamers show as separate signal sets: give each rotamer as its own candidate.")

    f = ttk.LabelFrame(t2, text=" Step 3 - Geometry optimisation + free energy (Boltzmann weights) ")
    f.pack(fill="x", padx=8, pady=4)
    ttk.Label(f, text="Method / basis").grid(row=0, column=0, sticky="nw", padx=(8, 6), pady=3)
    gf = ttk.Frame(f)
    gf.grid(row=0, column=1, columnspan=2, sticky="w", pady=3)
    tick_group(gf, GEO_V, GEOMETRY, V["geo_other"], cols=3, store=GEO_CB,
               other_tip="More geometry levels, separated by commas, written 'method / basis' "
                         "(e.g. 'TPSS D4 / def2-TZVP'). Composite '-3c' methods have their own basis.")
    ttk.Label(f, text="Energy window").grid(row=1, column=0, sticky="w", padx=(8, 6), pady=3)
    sp = ttk.Spinbox(f, from_=0.5, to=10, increment=0.5, textvariable=V["energy_window"], width=6)
    sp.grid(row=1, column=1, sticky="w")
    ttk.Label(f, text="kcal/mol. Conformers higher than this above the lowest one are dropped before NMR "
                      "(3 is usual; they would get <1 % weight).", style="Hint.TLabel").grid(row=1, column=2,
                                                                                         sticky="w", padx=8)

    f = ttk.LabelFrame(t2, text=" Step 4 - NMR shieldings (1H and 13C) ")
    f.pack(fill="x", padx=8, pady=4)
    ttk.Label(f, text="Functional").grid(row=0, column=0, sticky="nw", padx=(8, 6), pady=3)
    nmf = ttk.Frame(f)
    nmf.grid(row=0, column=1, columnspan=2, sticky="w", pady=3)
    tick_group(nmf, NM_V, NMR_FUNCTIONALS, V["nm_other"], cols=4,
               other_tip="More functionals (ORCA keywords), separated by commas.")
    ttk.Label(f, text="Basis set").grid(row=1, column=0, sticky="nw", padx=(8, 6), pady=3)
    nbf = ttk.Frame(f)
    nbf.grid(row=1, column=1, columnspan=2, sticky="w", pady=3)
    tick_group(nbf, NB_V, NMR_BASES, V["nb_other"], cols=4, store=NB_CB,
               other_tip="More basis sets (ORCA names), separated by commas.")
    ttk.Label(f, text="Nuclei").grid(row=2, column=0, sticky="w", padx=(8, 6), pady=3)
    nf = ttk.Frame(f)
    nf.grid(row=2, column=1, columnspan=2, sticky="w")
    for el, iso in NUCLEI:
        ttk.Checkbutton(nf, text=iso, variable=NUC[el]).pack(side="left", padx=(0, 10))
    ttk.Label(f, text=NUCLEUS_NOTE, style="Hint.TLabel", wraplength=1050, justify="left").grid(
        row=3, column=0, columnspan=3, sticky="w", padx=8, pady=(0, 4))

    f = ttk.LabelFrame(t2, text=" Step 5 - coupling constants (J) ")
    f.pack(fill="x", padx=8, pady=4)
    ttk.Checkbutton(f, text="Calculate J couplings (adds one job per conformer)", variable=B["couplings"]).grid(
        row=0, column=0, columnspan=3, sticky="w", padx=8, pady=3)
    ttk.Checkbutton(f, text="Also 1H-13C and 13C-13C couplings (slower; redoes finished J jobs once)",
                    variable=B["j_ch"]).grid(row=0, column=3, sticky="w", padx=8, pady=3)
    cb_jm = labelled_combo(f, 1, "Functional", V["j_method"], [x[0] for x in NMR_FUNCTIONALS])
    cb_jb = labelled_combo(f, 2, "Basis set", V["j_basis"], [x[0] for x in J_BASES])

    f = ttk.LabelFrame(t2, text=" Step 6 - More properties of the same conformers (optional) ")
    f.pack(fill="x", padx=8, pady=4)
    ttk.Checkbutton(f, text="IR spectrum (free: read from the frequency part of the optimisations)",
                    variable=PB["ir"]).grid(row=0, column=0, columnspan=4, sticky="w", padx=8, pady=2)
    ttk.Checkbutton(f, text="Raman spectrum (one extra Freq job per conformer at the geometry level; slower than "
                            "the optimisation)", variable=PB["raman"]).grid(row=1, column=0, columnspan=4,
                                                                           sticky="w", padx=8, pady=2)
    ttk.Checkbutton(f, text="UV-Vis and ECD by TD-DFT (one extra job per conformer)", variable=PB["uv_ecd"]).grid(
        row=2, column=0, columnspan=4, sticky="w", padx=8, pady=2)
    tf = ttk.Frame(f)
    tf.grid(row=3, column=0, columnspan=4, sticky="w", padx=32, pady=(0, 2))
    ttk.Label(tf, text="Functional").pack(side="left")
    ttk.Combobox(tf, textvariable=V["tddft_method"], values=TDDFT_METHODS, width=12).pack(side="left", padx=4)
    ttk.Label(tf, text="Basis set").pack(side="left", padx=(8, 0))
    cb_tdb = ttk.Combobox(tf, textvariable=V["tddft_basis"], values=TDDFT_BASES, width=13)
    cb_tdb.pack(side="left", padx=4)
    ttk.Label(tf, text="Excited states").pack(side="left", padx=(8, 0))
    ttk.Spinbox(tf, textvariable=V["nroots"], from_=3, to=100, width=5).pack(side="left", padx=4)
    ttk.Label(tf, text="CAM-B3LYP/def2-TZVP is a common choice; ECD tells enantiomers and diastereomers apart.",
              style="Hint.TLabel").pack(side="left", padx=8)
    ttk.Checkbutton(f, text="Orbitals and charges (free: HOMO/LUMO energies and gap, dipole moment, Mulliken and "
                            "Loewdin charges from the NMR jobs; open the orbitals in Multiwfn from tab 6)",
                    variable=PB["orbitals"]).grid(row=4, column=0, columnspan=4, sticky="w", padx=8, pady=2)
    ttk.Checkbutton(f, text="ESP map (no extra ORCA job: ORCA's orca_plot reads the NMR wavefunction of the main "
                            "conformer; a few minutes per candidate; red = electron-rich, blue = electron-poor)",
                    variable=PB["esp_map"]).grid(row=5, column=0, columnspan=4, sticky="w", padx=8, pady=2)
    ttk.Label(f, text="All spectra are Boltzmann-weighted over the same conformers as the NMR shifts, and drawn for "
                      "each candidate and side by side for candidates in the same solvent.",
              style="Hint.TLabel", wraplength=1050, justify="left").grid(row=6, column=0, columnspan=4, sticky="w",
                                                                         padx=8, pady=(0, 4))

    f = ttk.LabelFrame(t2, text=" Solvent model (all DFT steps) ")
    f.pack(fill="x", padx=8, pady=4)
    ttk.Radiobutton(f, text="CPCM", value="cpcm", variable=V["solvation"]).grid(row=0, column=0, sticky="w", padx=8)
    ttk.Label(f, text="Recommended. Electrostatics of the solvent; standard for NMR shieldings.",
              style="Hint.TLabel").grid(row=0, column=1, sticky="w", padx=8)
    ttk.Radiobutton(f, text="SMD", value="smd", variable=V["solvation"]).grid(row=1, column=0, sticky="w", padx=8)
    ttk.Label(f, text="Adds cavitation/dispersion terms: better solvation free energies (Boltzmann weights), "
                      "shieldings barely change. GOAT always uses ALPB.",
              style="Hint.TLabel").grid(row=1, column=1, sticky="w", padx=8)

    f = ttk.LabelFrame(t2, text=" What will run ")
    f.pack(fill="x", padx=8, pady=4)
    plan_label = ttk.Label(f, justify="left", wraplength=1080)
    plan_label.pack(anchor="w", padx=8, pady=4)

    ttk.Label(t2, style="Hint.TLabel", wraplength=1100, justify="left",
              text="Reference: the reference compounds (TMS etc.) are calculated at the same level in the same "
                   "solvent, so shift = sigma(reference) - sigma. Each candidate uses its own solvent(s) from tab 1.").pack(
        anchor="w", padx=12, pady=6)

    guard_busy = [False]

    def candidate_elements() -> list:
        els = set()
        for m in molecules:
            mol = Chem.MolFromSmiles(m.get("smiles") or "")
            if mol is not None:
                els |= {a.GetSymbol() for a in Chem.AddHs(mol).GetAtoms()}
        return sorted(els, key=mod.z)

    def basis_guard(*_):
        """Grey out every basis set that has no functions for an element of the candidates (element lists from
        the Basis Set Exchange, in the pipeline's BSE_COVERAGE). Per-element bases of the chosen quick choice
        (e.g. 'Heavy atoms ... with ECP') count as covering their elements."""
        if guard_busy[0]:
            return
        guard_busy[0] = True
        try:
            els = candidate_elements()
            try:
                apply_settings(mod, current_settings(), "run")
                with contextlib.redirect_stdout(io.StringIO()):
                    cfg = mod.build_config()
            except Exception:
                cfg = {}

            def missing(stage, basis):
                eb = ((cfg.get(stage) or {}).get("element_basis") or {}) if cfg else {}
                return [e for e in mod.basis_covers(basis, els) if not mod.per_element(eb, e)]

            off = []
            for items, store, vars_, stage in ((GEOMETRY, GEO_CB, GEO_V, "opt"), (NMR_BASES, NB_CB, NB_V, "nmr")):
                for v, _note in items:
                    meth, bas = mod.split_level(v) if stage == "opt" else ("", v)
                    miss = missing(stage, bas or meth)
                    cb = store.get(v)
                    if cb is None:
                        continue
                    if miss:
                        if vars_[v].get():
                            vars_[v].set(False)
                        cb.state(["disabled"])
                        cb.configure(text=f"{v}  (no {', '.join(miss)})")
                        off.append(v)
                    else:
                        cb.state(["!disabled"])
                        cb.configure(text=v)
            for var, combo, all_, stage in ((V["j_basis"], cb_jb, [x[0] for x in J_BASES], "couplings"),
                                            (V["tddft_basis"], cb_tdb, TDDFT_BASES, "tddft")):
                ok = [b for b in all_ if not missing(stage, b)]
                combo.configure(values=ok)
                off += [b for b in all_ if b not in ok]
                if var.get() in all_ and var.get() not in ok and ok:
                    var.set(ok[0])
            if not any(NB_V[v].get() for v in NB_V) and not V["nb_other"].get().strip():
                first = next((v for v, _ in NMR_BASES if v not in off), None)
                if first:
                    NB_V[first].set(True)
            if not any(GEO_V[v].get() for v in GEO_V) and not V["geo_other"].get().strip():
                GEO_V[GEOMETRY[0][0]].set(True)
            heavy = [e for e in els if mod.z(e) > 18]
            elem_note.configure(
                text=(f"Elements in your candidates: {', '.join(els)}.  " if els else "") +
                     ("Basis sets without functions for them are greyed out (element lists from the Basis Set "
                      "Exchange)." if off else "Every basis set listed covers them (Basis Set Exchange).") +
                     (f"  Greyed: {', '.join(off)}." if off else "") +
                     ("  For heavy atoms pick a 'Heavy atoms' quick choice." if heavy and off else ""),
                style="Err.TLabel" if off else "Hint.TLabel")
            levels_ticked()
        finally:
            guard_busy[0] = False

    def recipe_changed(*_):
        key, note = RECIPE_BY_LABEL.get(V["recipe"].get(), (None, ""))
        recipe_note.configure(text=note)
        if key is None:
            return
        st = mod.PRESETS[key]["settings"]
        filling[0] = True
        g, nm, nb_ = join_level(st["opt"]["method"], st["opt"]["basis"]), st["nmr"]["method"], st["nmr"]["basis"]
        V["geometry"].set(g)
        V["nmr_method"].set(nm)
        V["nmr_basis"].set(nb_)
        for grp, other, val in ((GEO_V, V["geo_other"], g), (NM_V, V["nm_other"], nm), (NB_V, V["nb_other"], nb_)):
            for v, b in grp.items():
                b.set(v == val)
            other.set("" if val in grp else val)
        c = st.get("couplings", {})
        V["j_method"].set(c.get("method", "PBE0"))
        V["j_basis"].set(c.get("basis", "pcJ-1"))
        filling[0] = False

    def levels_ticked():
        if filling[0]:
            return
        g, nm, nb_ = levels_now()
        key = RECIPE_BY_LABEL.get(V["recipe"].get(), (None,))[0]
        if key is not None:
            st = mod.PRESETS[key]["settings"]
            want = ([join_level(st["opt"]["method"], st["opt"]["basis"])], [st["nmr"]["method"]], [st["nmr"]["basis"]])
            if (g, nm, nb_) != want:
                V["recipe"].set(RECIPES[-1][0])
        update_plan()

    def update_plan(*_):
        try:
            g, nm, nb_ = levels_now()
            nconf = int(V["max_conformers"].get() or 1)
        except (ValueError, tk.TclError):
            return
        cands = [m for m in molecules if m.get("smiles")]
        ncs = sum(1 + len([x for x in m.get("more_solvents", []) if x != m["solvent"]]) for m in cands)
        solvs = {x for m in cands for x in [m["solvent"]] + list(m.get("more_solvents", []))}
        G, L = max(1, len(g)), max(1, len(nm) * len(nb_))
        opt = ncs * G * nconf
        nmr = ncs * G * L * nconf
        j = ncs * G * nconf if B["couplings"].get() else 0
        refs = len(solvs) * G * (1 + L)
        ram = ncs * G * nconf if PB["raman"].get() else 0
        td = ncs * G * nconf if PB["uv_ecd"].get() else 0
        txt = (f"{len(g)} geometry level(s) x {len(nm)} functional(s) x {len(nb_)} basis set(s) = {G * L} "
               f"level combination(s), for {len(cands)} candidate(s) in {ncs} candidate-solvent pair(s).\n"
               f"Up to {opt + nmr + j + refs + ram + td} ORCA jobs: {opt} optimisations (the slowest kind; shared by all NMR "
               f"levels), {nmr} NMR, {j} J-coupling" + (f", {refs} for the reference compounds" if refs else "")
               + (f", {ram} Raman" if ram else "") + (f", {td} TD-DFT (UV-Vis/ECD)" if td else "") +
               ". 'Up to' because conformers above the energy window are dropped.")
        if G * L > 1:
            txt += ("\nBenchmark folders: <working folder>\\<candidate>\\<solvent>\\<geometry level>\\NMR_<functional>_<basis>"
                    "\\; at the end benchmark.csv compares every combination.")
        if not g or not nm or not nb_:
            txt = "Tick at least one geometry level, one NMR functional and one NMR basis set."
        plan_label.configure(text=txt, style="Err.TLabel" if not (g and nm and nb_) else "TLabel")

    def level_changed(*_):
        if not filling[0] and RECIPE_BY_LABEL.get(V["recipe"].get(), (None,))[0] is not None:
            key = RECIPE_BY_LABEL[V["recipe"].get()][0]
            st = mod.PRESETS[key]["settings"]
            want = (join_level(st["opt"]["method"], st["opt"]["basis"]), st["nmr"]["method"], st["nmr"]["basis"],
                    st.get("couplings", {}).get("method", "PBE0"), st.get("couplings", {}).get("basis", "pcJ-1"))
            now = (V["geometry"].get(), V["nmr_method"].get(), V["nmr_basis"].get(), V["j_method"].get(),
                   V["j_basis"].get())
            if want != now:
                V["recipe"].set(RECIPES[-1][0])

    V["recipe"].trace_add("write", recipe_changed)
    V["recipe"].trace_add("write", basis_guard)
    for k in ("geometry", "nmr_method", "nmr_basis", "j_method", "j_basis"):
        V[k].trace_add("write", level_changed)
    recipe_note.configure(text=RECIPE_BY_LABEL.get(V["recipe"].get(), (None, ""))[1])
    for k in ("max_conformers",):
        V[k].trace_add("write", update_plan)
    B["couplings"].trace_add("write", update_plan)
    PB["raman"].trace_add("write", update_plan)
    PB["uv_ecd"].trace_add("write", update_plan)

    # ============ tab 3: experimental data
    t_exp = ttk.Frame(nb)
    nb.add(t_exp, text="  3  Experiment (optional)  ")
    mf = ttk.LabelFrame(t_exp, text=" Measured spectra: JCAMP-DX files (.dx / .jdx, e.g. from Bruker TopSpin) ")
    mf.pack(fill="x", padx=8, pady=(8, 4))
    ttk.Label(mf, text="Give your measured 1H and/or 13C spectrum and the run compares it with every candidate: the "
                       "peaks are picked, solvent, water and TMS peaks are left out, each computed shift is matched "
                       "to a measured peak (automatic assignment in order of shift), and you get the errors, a DP4 "
                       "probability per candidate and your spectrum drawn under the simulated ones. In TopSpin type "
                       "tojdx and save the processed spectrum (not the FID). 'Generate report' on tab 6 redoes the "
                       "comparison without new ORCA jobs.",
              style="Hint.TLabel", wraplength=1100, justify="left").grid(row=0, column=0, columnspan=4, sticky="w",
                                                                         padx=8, pady=(2, 4))
    meas_notes = {}

    def check_measured(nuc, key):
        f = V[key].get().strip()
        lab = meas_notes[key]
        if not f:
            lab.configure(text="none", style="Hint.TLabel")
            return
        if not Path(f).is_file():
            lab.configure(text="file not found", style="Err.TLabel")
            return
        try:
            sp = mod.read_jcamp(Path(f), nuc)
            pk = mod.pick_peaks(sp, float((getattr(mod, "MEASURED_SPECTRA", {}) or {}).get("peak_threshold", 0.01)))
        except Exception as e:
            lab.configure(text=str(e)[:160], style="Err.TLabel")
            return
        warn = sp["nucleus"] and sp["nucleus"] != nuc
        lab.configure(text=(f"WARNING: this is a {sp['nucleus']} spectrum.  " if warn else "") +
                      f"{sp['nucleus'] or '?'} {sp['kind']}, {sp['mhz'] or '?'} MHz, solvent {sp['solvent'] or '?'}, "
                      f"{sp['ppm'].min():.1f} to {sp['ppm'].max():.1f} ppm, {len(pk)} peaks",
                      style="Warn.TLabel" if warn else "Ok.TLabel")

    for r, (nuc, key) in enumerate((("1H", "measured_1h"), ("13C", "measured_13c")), start=1):
        ttk.Label(mf, text=f"{nuc} spectrum").grid(row=2 * r - 1, column=0, sticky="w", padx=8, pady=2)
        e = ttk.Entry(mf, textvariable=V[key], width=80)
        e.grid(row=2 * r - 1, column=1, sticky="we", pady=2)

        def browse(key=key):
            p = filedialog.askopenfilename(filetypes=[("JCAMP-DX", "*.dx *.jdx *.jcamp *.DX *.JDX"),
                                                      ("All files", "*")])
            if p:
                V[key].set(str(Path(p)))
        ttk.Button(mf, text="Browse...", command=browse).grid(row=2 * r - 1, column=2, padx=4)
        ttk.Button(mf, text="Clear", command=lambda key=key: V[key].set("")).grid(row=2 * r - 1, column=3, padx=4)
        meas_notes[key] = ttk.Label(mf, style="Hint.TLabel")
        meas_notes[key].grid(row=2 * r, column=1, columnspan=3, sticky="w", pady=(0, 4))
        V[key].trace_add("write", lambda *_, n=nuc, k=key: check_measured(n, k))
        check_measured(nuc, key)
    mf.columnconfigure(1, weight=1)
    ttk.Label(t_exp, text="Experimental shifts", style="Head.TLabel").pack(anchor="w", padx=8, pady=(8, 0))
    ttk.Label(t_exp, text="With experimental shifts the run also gives: errors (MAE, max. error, RMSD) for every "
                          "candidate, a linear-scaling fit, DP4 probabilities for candidates in the same solvent, "
                          "the input file for the DP4+ Excel sheet, and the experimental lines under the "
                          "simulated spectra.", style="Hint.TLabel", wraplength=1100, justify="left").pack(
        anchor="w", padx=8)
    ttk.Label(t_exp, text=EXP_HELP, style="Hint.TLabel", wraplength=1100, justify="left").pack(anchor="w", padx=8,
                                                                                              pady=(4, 4))
    ef = ttk.Frame(t_exp)
    ef.pack(fill="x", padx=8, pady=4)
    exp_status = ttk.Label(t_exp, style="Hint.TLabel")

    def fill_template():
        mol_ok = [m for m in molecules if Chem.MolFromSmiles(m["smiles"] or "") is not None]
        if not mol_ok:
            messagebox.showinfo(APP_NAME, "Add a candidate with a valid SMILES first (tab 1).")
            return
        m = mol_ok[0]
        mol = Chem.MolFromSmiles(m["smiles"])
        nucs = [el for el, _ in NUCLEI if NUC[el].get()]
        lines = [f"# Template from {m['name']} - type each experimental shift after the comma.",
                 "# Delete lines you have no value for (or leave them empty)."]
        for el in [e for e in nucs if e != "H"]:
            for a in mol.GetAtoms():
                if a.GetSymbol() == el:
                    lines.append(f"{el}{a.GetIdx()}, ")
        if "H" in nucs:
            for a in mol.GetAtoms():
                if a.GetTotalNumHs() > 0:
                    lines.append(f"H@{a.GetIdx()}, ")
        if exp_box.get("1.0", "end").strip() and not messagebox.askyesno(APP_NAME, "Replace what is in the box?"):
            return
        exp_box.delete("1.0", "end")
        exp_box.insert("1.0", "\n".join(lines) + "\n")
        check_exp()

    def check_exp(*_):
        txt = exp_box.get("1.0", "end")
        try:
            rows = parse_exp_text(txt)
        except ValueError as e:
            exp_status.configure(text=str(e), style="Err.TLabel")
            return
        by = {}
        for nuc, *_r in rows:
            by[nuc] = by.get(nuc, 0) + 1
        exp_status.configure(text=("Read: " + ", ".join(f"{n} {nuc}" for nuc, n in by.items()) +
                                   " shifts. They are used in the next run.") if rows else
                             "No experimental shifts entered: the run gives calculated shifts only.",
                             style="Ok.TLabel" if rows else "Hint.TLabel")

    ttk.Button(ef, text="Fill in a template", command=fill_template).pack(side="left")
    ttk.Button(ef, text="Load a CSV file...", command=lambda: load_exp_csv()).pack(side="left", padx=6)
    ttk.Button(ef, text="Clear", command=lambda: (exp_box.delete("1.0", "end"), check_exp())).pack(side="left")
    xf2 = ttk.Frame(t_exp)
    xf2.pack(fill="both", expand=True, padx=8, pady=4)
    exp_box = tk.Text(xf2, height=12, font=("Consolas", 10), undo=True)
    ys2 = ttk.Scrollbar(xf2, orient="vertical", command=exp_box.yview)
    exp_box.configure(yscrollcommand=ys2.set)
    ys2.pack(side="right", fill="y")
    exp_box.pack(fill="both", expand=True)
    exp_box.insert("1.0", settings.get("experimental_text", ""))
    exp_box.bind("<KeyRelease>", check_exp)
    exp_status.pack(anchor="w", padx=8, pady=(0, 8))
    check_exp()

    def load_exp_csv():
        p = filedialog.askopenfilename(filetypes=[("CSV", "*.csv *.txt"), ("All files", "*")])
        if not p:
            return
        exp_box.delete("1.0", "end")
        exp_box.insert("1.0", "\n".join(l for l in Path(p).read_text(encoding="utf-8", errors="replace").splitlines()
                                        if not l.lower().startswith("nucleus")))
        check_exp()

    # ============ tab 3: computer & run settings
    t3 = ttk.Frame(nb)
    nb.add(t3, text="  4  Computer & run  ")
    f = ttk.LabelFrame(t3, text=" Programs and folders ")
    f.pack(fill="x", padx=8, pady=8)

    def path_row(r, label, var, kind, tip):
        ttk.Label(f, text=label).grid(row=r, column=0, sticky="w", padx=8, pady=4)
        e = ttk.Entry(f, textvariable=var, width=70)
        e.grid(row=r, column=1, sticky="we", pady=4)
        Tip(e, tip)

        def browse():
            if kind == "dir":
                p = filedialog.askdirectory(initialdir=var.get() or None)
            elif kind == "exe":
                p = filedialog.askopenfilename(filetypes=[("ORCA", "orca.exe orca"), ("All files", "*")])
            elif kind == "multiwfn":
                p = filedialog.askopenfilename(filetypes=[("Multiwfn", "Multiwfn.exe Multiwfn*"), ("All files", "*")])
            else:
                p = filedialog.askopenfilename(filetypes=[("CSV", "*.csv"), ("All files", "*")])
            if p:
                var.set(str(Path(p)))
        ttk.Button(f, text="Browse...", command=browse).grid(row=r, column=2, padx=6)
        note = ttk.Label(f, style="Hint.TLabel")
        note.grid(row=r + 1, column=1, sticky="w")
        return note

    orca_note = path_row(0, "ORCA program (orca.exe)", V["orca_path"], "exe",
                         "Full path of orca.exe, e.g. C:\\ORCA_6.1.1\\orca.exe")
    xf = ttk.Frame(f)
    xf.grid(row=2, column=1, sticky="w", pady=(0, 4))
    b_xtb = ttk.Button(xf, text="Set up xtb for GOAT...")
    b_xtb.pack(side="left")
    Tip(b_xtb, f"Puts the official xtb {XTB_VERSION} into the ORCA folder as otool_xtb.exe (plus libiomp5md.dll), "
               f"which ORCA's GOAT conformer search needs. Uses the copy that came with this program, or "
               f"downloads it ({XTB_SIZE_MB} MB) from the xtb GitHub page.")
    xtb_note = ttk.Label(xf, style="Hint.TLabel")
    xtb_note.pack(side="left", padx=8)
    wd_note = path_row(3, "Working folder", V["working_dir"], "dir",
                       "All job folders, outputs, pictures and reports go here (one sub-folder per candidate).")
    exp_note = path_row(5, "Experimental shifts (optional)", V["experimental_csv"], "csv",
                        "CSV with header nucleus,atoms,shift[,label]. Leave empty to skip the comparison.")
    mw_note = path_row(7, "Multiwfn (optional)", V["multiwfn"], "multiwfn",
                       "Multiwfn.exe, for looking at orbitals (tab 6). Free from " + MULTIWFN_URL)
    mw_note.configure(text="Free program for orbitals and densities: download from " + MULTIWFN_URL +
                           " (it cannot be included here; its author distributes it).")
    f.columnconfigure(1, weight=1)

    def check_paths(*_):
        p = Path(V["orca_path"].get().strip() or "-")
        if p.is_file():
            xtb = any(p.parent.glob("otool_xtb*"))
            orca_note.configure(text="Found. " + ("otool_xtb found, so GOAT can run." if xtb else
                                                  "No otool_xtb in this folder: GOAT cannot run yet. Use "
                                                  "RDKit conformers, or press 'Set up xtb for GOAT'."),
                                style="Ok.TLabel" if xtb else "Warn.TLabel")
        else:
            orca_note.configure(text="orca.exe not found at this path.", style="Err.TLabel")
        src = find_xtb_source()
        xtb_note.configure(text=(f"xtb {XTB_VERSION} came with this program." if src and src != XTB_DOWNLOAD_DIR
                                 else f"xtb {XTB_VERSION} downloaded earlier." if src else
                                 f"Downloads xtb {XTB_VERSION} ({XTB_SIZE_MB} MB) when needed."), style="Hint.TLabel")
        w = V["working_dir"].get().strip()
        wd_note.configure(text=("Exists. Finished jobs of candidates with the same name and settings are "
                                "re-used." if w and Path(w).is_dir() else "Will be created." if w else
                                "Empty = a folder smiles2nmr_work next to the pipeline file."), style="Hint.TLabel")
        e = V["experimental_csv"].get().strip()
        exp_note.configure(text="" if not e else ("Found." if Path(e).is_file() else "File not found."),
                           style="Hint.TLabel" if not e or Path(e).is_file() else "Err.TLabel")
    for k in ("orca_path", "working_dir", "experimental_csv"):
        V[k].trace_add("write", check_paths)

    xtb_job = {"note": None, "done": None}      # filled by the download thread, read by the window

    def xtb_busy(text):
        xtb_job["note"] = text

    def set_up_xtb():
        orca = Path(V["orca_path"].get().strip() or "-")
        if not orca.is_file():
            messagebox.showerror(APP_NAME, "First set the path of orca.exe (above).")
            return
        cur = orca.parent / "otool_xtb.exe"
        if cur.exists():
            ver = xtb_version(cur)
            if not messagebox.askyesno(APP_NAME, f"There is already an otool_xtb.exe in\n{orca.parent}\n"
                                                 f"(version {ver or 'unknown'}).\n\nReplace it with xtb "
                                                 f"{XTB_VERSION}? The old file is kept as otool_xtb.exe.old."):
                return
        src = find_xtb_source()
        if src is None:
            if not messagebox.askyesno(APP_NAME, f"xtb {XTB_VERSION} did not come with this copy of the program.\n\n"
                                                 f"Download the official Windows release ({XTB_SIZE_MB} MB) from the "
                                                 f"xtb GitHub page now?\n\nxtb is free software (LGPL-3.0)."):
                return
        b_xtb.configure(state="disabled")

        def work():
            s_ = src
            try:
                if s_ is None:
                    s_ = fetch_xtb(XTB_DOWNLOAD_DIR, report=xtb_busy)
                done = install_xtb(s_, orca)
                ver = xtb_version(orca.parent / "otool_xtb.exe")
                msg = "Done:\n- " + "\n- ".join(done) + (f"\n\nIt answers as xtb {ver}." if ver else "")
                xtb_job["done"] = (True, msg, None)
            except PermissionError:
                xtb_job["done"] = (False, None, s_)
            except Exception as e:
                xtb_job["done"] = (False, f"Could not set up xtb:\n\n{e}", None)

        def watch():          # Tk may only be used from the main thread, so poll the thread's results
            if xtb_job["note"]:
                xtb_note.configure(text=xtb_job["note"], style="Hint.TLabel")
                xtb_job["note"] = None
            if xtb_job["done"]:
                res, xtb_job["done"] = xtb_job["done"], None
                finish(*res)
            else:
                root.after(300, watch)

        def finish(ok, msg, src_dir=None):
            b_xtb.configure(state="normal")
            check_paths()
            if msg is None:
                messagebox.showwarning(
                    APP_NAME, f"Windows did not allow this program to write into\n{orca.parent}\n\nCopy the "
                              f"files by hand (both folders open now):\n- xtb.exe -> rename the copy to "
                              f"otool_xtb.exe\n- libiomp5md.dll (if it is not there yet)")
                if src_dir:
                    open_path(src_dir)
                open_path(orca.parent)
                return
            if ok:
                if CONF_BY_LABEL.get(V["conformer_method"].get(), ("",))[0] != "goat" and messagebox.askyesno(
                        APP_NAME, msg + "\n\nUse GOAT for the conformer search now (tab 2)?"):
                    V["conformer_method"].set(CONF_LABEL["goat"])
                elif CONF_BY_LABEL.get(V["conformer_method"].get(), ("",))[0] == "goat":
                    messagebox.showinfo(APP_NAME, msg)
            else:
                messagebox.showerror(APP_NAME, msg)

        xtb_job.update(note=None, done=None)
        threading.Thread(target=work, daemon=True).start()
        watch()

    b_xtb.configure(command=set_up_xtb)

    f = ttk.LabelFrame(t3, text=" Speed and memory ")
    f.pack(fill="x", padx=8, pady=4)
    ncpu = os.cpu_count() or 4
    ram = mod._ram()
    ttk.Label(f, text="ORCA jobs at the same time").grid(row=0, column=0, sticky="w", padx=8, pady=4)
    sp = ttk.Spinbox(f, from_=1, to=max(64, ncpu), textvariable=V["parallel_jobs"], width=6)
    sp.grid(row=0, column=1, sticky="w")
    ttk.Label(f, text=f"Each job uses 1 core (no MPI). This computer has {ncpu} logical cores; use about the "
                      f"number of physical cores.", style="Hint.TLabel").grid(row=0, column=2, sticky="w", padx=8)
    ttk.Label(f, text="Memory per job (MB)").grid(row=1, column=0, sticky="w", padx=8, pady=4)
    sp = ttk.Spinbox(f, from_=500, to=64000, increment=500, textvariable=V["maxcore"], width=8)
    sp.grid(row=1, column=1, sticky="w")
    mem_note = ttk.Label(f, style="Hint.TLabel")
    mem_note.grid(row=1, column=2, sticky="w", padx=8)
    ttk.Label(f, text="Temperature (K)").grid(row=2, column=0, sticky="w", padx=8, pady=4)
    ttk.Spinbox(f, from_=150, to=450, increment=1, textvariable=V["temperature"], width=8).grid(row=2, column=1,
                                                                                                 sticky="w")
    ttk.Label(f, text="For the Boltzmann weights (298.15 K = 25 °C, the usual NMR temperature).",
              style="Hint.TLabel").grid(row=2, column=2, sticky="w", padx=8)

    def check_mem(*_):
        try:
            need = int(V["parallel_jobs"].get()) * int(V["maxcore"].get()) / 1000
        except ValueError:
            mem_note.configure(text="Enter whole numbers.", style="Err.TLabel")
            return
        if ram:
            bad = need > 0.6 * ram[0]
            mem_note.configure(text=f"{V['parallel_jobs'].get()} jobs x {V['maxcore'].get()} MB = {need:.1f} GB "
                                    f"of {ram[0]:.0f} GB RAM." + (" Too much: ORCA can use more than this, and "
                                                                 "Windows then swaps and the run crawls."
                                                                 if bad else " OK."),
                               style="Warn.TLabel" if bad else "Hint.TLabel")
        else:
            mem_note.configure(text=f"{need:.1f} GB in total; keep it below ~60 % of your RAM.")
    for k in ("parallel_jobs", "maxcore"):
        V[k].trace_add("write", check_mem)

    f = ttk.LabelFrame(t3, text=" Output ")
    f.pack(fill="x", padx=8, pady=4)
    ttk.Checkbutton(f, text="Write the detailed step-by-step report (step_report.md for each candidate, "
                            "run_report.md for the run)", variable=B["step_report"]).pack(anchor="w", padx=8, pady=4)
    ttk.Checkbutton(f, text="Write all tables into one Excel workbook (results_all.xlsx in the working folder)",
                    variable=B["excel"]).pack(anchor="w", padx=8, pady=2)
    ttk.Checkbutton(f, text="Write one PDF report with every table and picture (report.pdf in the working folder)",
                    variable=B["pdf"]).pack(anchor="w", padx=8, pady=2)
    ttk.Checkbutton(f, text="DP4+ ranking: extra NMR job per conformer at mPW1PW91/6-31+G(d,p) and the Excel sheet "
                            "for experimental shifts (experimental_input.xlsx)",
                    variable=B["dp4plus"]).pack(anchor="w", padx=8, pady=2)
    of = ttk.Frame(f)
    of.pack(anchor="w", padx=8, pady=(2, 6))
    ttk.Label(of, text="Simulated spectra for a").pack(side="left")
    ttk.Combobox(of, textvariable=V["mhz"], values=["300", "400", "500", "600", "700", "800"], width=6).pack(
        side="left", padx=4)
    ttk.Label(of, text="MHz spectrometer (1H multiplets are first order; 13C proton-decoupled).",
              style="Hint.TLabel").pack(side="left")

    f = ttk.Frame(t3)
    f.pack(fill="x", padx=8, pady=10)
    b_check = ttk.Button(f, text="Check settings and show the ORCA inputs")
    b_check.pack(side="left")
    b_py = ttk.Button(f, text="Save as a .py with these settings...")
    b_py.pack(side="left", padx=8)
    Tip(b_py, "Writes a copy of smiles2nmr_vscode.py with your choices filled into its USER SETTINGS, so you "
              "can run it from VS Code without this window. The original file is not changed.")
    ttk.Button(f, text="Save settings...", command=lambda: save_as()).pack(side="left")
    ttk.Button(f, text="Load settings...", command=lambda: load_from()).pack(side="left", padx=8)
    ttk.Label(t3, text=f"Pipeline used: {pipeline_path}", style="Hint.TLabel").pack(anchor="w", padx=12)

    f = ttk.LabelFrame(t3, text=" Run queue: runs one after another, each with the settings it was added with ")
    f.pack(fill="both", expand=True, padx=8, pady=6)
    qb = ttk.Frame(f)
    qb.pack(side="top", fill="x", padx=8, pady=(6, 2))
    qlist = tk.Listbox(f, height=4, exportselection=False)
    qlist.pack(side="top", fill="both", expand=True, padx=8, pady=(0, 6))
    queue_note = ttk.Label(t3, style="Hint.TLabel")
    queue_note.pack(anchor="w", padx=12)

    def queue_label(q):
        s_ = q["settings"]
        g_, nm_, nb2 = (s_.get("geometries") or [s_.get("geometry")]), (s_.get("nmr_methods") or [s_.get("nmr_method")]), \
            (s_.get("nmr_bases") or [s_.get("nmr_basis")])
        mols_ = ", ".join(m["name"] for m in s_["molecules"])
        return (f"{q['added']}   {mols_}   |   {', '.join(g_)} // {', '.join(nm_)} / {', '.join(nb2)}   |   "
                f"{s_['working_dir']}")

    def queue_save():
        try:
            SETTINGS_DIR.mkdir(parents=True, exist_ok=True)
            QUEUE_FILE.write_text(json.dumps(queue, indent=1), encoding="utf-8")
        except Exception:
            pass
        qlist.delete(0, "end")
        for q in queue:
            qlist.insert("end", queue_label(q))
        queue_note.configure(text=(f"{len(queue)} run(s) waiting." if queue else "The queue is empty.") +
                             (" The queue is running." if queue_on[0] else ""))

    def queue_add():
        probs = validate(for_run=True)
        errs = [m for l, m in probs if l == "err"]
        if errs:
            messagebox.showerror(APP_NAME, "Please fix these first:\n\n• " + "\n• ".join(errs))
            return
        queue.append({"added": datetime.datetime.now().strftime("%m-%d %H:%M"), "settings": current_settings()})
        queue_save()

    def queue_move(d):
        sel = qlist.curselection()
        if not sel:
            return
        i = sel[0]
        j = i + d
        if 0 <= j < len(queue):
            queue[i], queue[j] = queue[j], queue[i]
            queue_save()
            qlist.selection_set(j)

    def queue_remove():
        sel = qlist.curselection()
        if sel:
            queue.pop(sel[0])
            queue_save()

    def queue_load():
        sel = qlist.curselection()
        if sel:
            apply_to_window(queue[sel[0]]["settings"])

    def queue_next():
        if not queue:
            queue_on[0] = False
            queue_save()
            status.configure(text="Queue finished.")
            return
        q = queue.pop(0)
        queue_save()
        launch("run", q["settings"], confirm=False)

    def queue_start():
        if not queue:
            messagebox.showinfo(APP_NAME, "The queue is empty. Set up a run, then press 'Add current settings'.")
            return
        if run["proc"] and run["proc"].poll() is None:
            messagebox.showinfo(APP_NAME, "A run is going; the queue starts when you press this after it ends.")
            return
        if not messagebox.askokcancel(APP_NAME, f"Run the {len(queue)} queued run(s) one after another?\n\n"
                                                f"Stop ends the current run and pauses the queue."):
            return
        queue_on[0] = True
        queue_next()

    for txt, cmd in (("Add current settings", queue_add), ("Start queue", queue_start), ("Up", lambda: queue_move(-1)),
                     ("Down", lambda: queue_move(1)), ("Show in window", queue_load), ("Remove", queue_remove)):
        ttk.Button(qb, text=txt, command=cmd).pack(side="left", padx=(0, 6))

    # ============ tab 4: progress
    t4 = ttk.Frame(nb)
    nb.add(t4, text="  5  Progress & log  ")
    f = ttk.Frame(t4)
    f.pack(fill="x", padx=8, pady=8)
    pbar = ttk.Progressbar(f, maximum=100, length=600)
    pbar.pack(side="left", fill="x", expand=True)
    plabel = ttk.Label(f, text="Not running", width=46)
    plabel.pack(side="left", padx=10)
    pw = ttk.PanedWindow(t4, orient="vertical")
    pw.pack(fill="both", expand=True, padx=8, pady=(0, 8))
    top = ttk.Frame(pw)
    mt = ttk.Treeview(top, columns=("state", "stage", "jobs", "pct"), height=5)
    mt.heading("#0", text="Molecule")
    for c, t, w in (("state", "State", 90), ("stage", "Now", 330), ("jobs", "Jobs done in this step", 150),
                    ("pct", "Progress", 80)):
        mt.heading(c, text=t)
        mt.column(c, width=w, stretch=(c == "stage"))
    mt.column("#0", width=200)
    mt.pack(side="left", fill="both", expand=True)
    rt = ttk.Treeview(top, columns=("time", "doing", "idle"), height=5)
    rt.heading("#0", text="ORCA job running now")
    for c, t, w in (("time", "Running for", 90), ("doing", "Doing", 230), ("idle", "Output last changed", 140)):
        rt.heading(c, text=t)
        rt.column(c, width=w)
    rt.column("#0", width=250)
    rt.pack(side="left", fill="both", expand=True, padx=(8, 0))
    pw.add(top, weight=1)
    lf = ttk.Frame(pw)
    logbox = tk.Text(lf, wrap="none", font=("Consolas", 9), height=20, background="#fbfbfb")
    ys = ttk.Scrollbar(lf, orient="vertical", command=logbox.yview)
    xs = ttk.Scrollbar(lf, orient="horizontal", command=logbox.xview)
    logbox.configure(yscrollcommand=ys.set, xscrollcommand=xs.set)
    ys.pack(side="right", fill="y")
    xs.pack(side="bottom", fill="x")
    logbox.pack(fill="both", expand=True)
    logbox.tag_configure("err", foreground="#b00020")
    logbox.tag_configure("warn", foreground="#a15c00")
    logbox.tag_configure("ok", foreground="#1b6e20")
    logbox.tag_configure("head", font=("Consolas", 9, "bold"))
    pw.add(lf, weight=3)
    f = ttk.Frame(t4)
    f.pack(fill="x", padx=8, pady=(0, 6))
    ttk.Button(f, text="Open working folder", command=lambda: open_path(V["working_dir"].get())).pack(side="left")
    ttk.Button(f, text="Open run report",
               command=lambda: open_path(Path(V["working_dir"].get()) / "run_report.md")).pack(side="left", padx=6)
    ttk.Button(f, text="Open log file", command=lambda: run["log"] and open_path(run["log"])).pack(side="left")
    follow = tk.BooleanVar(value=True)
    ttk.Checkbutton(f, text="Follow the end of the log", variable=follow).pack(side="right")

    def log_line(text, tag=None):
        if tag is None:
            u = text.upper()
            tag = ("err" if ("ERROR" in u or "FAILED" in u or "!!" in text or "STOPPED" in u or "Traceback" in text)
                   else "warn" if "WARNING" in u else "ok" if text.strip().startswith(("done", "Done")) else
                   "head" if text.startswith("==") else None)
        logbox.insert("end", text + "\n", tag or ())
        if follow.get():
            logbox.see("end")

    # ============ tab 6: results
    t6 = ttk.Frame(nb)
    nb.add(t6, text="  6  Results  ")
    rf = ttk.Frame(t6)
    rf.pack(fill="x", padx=8, pady=6)
    ttk.Button(rf, text="Load results from the working folder", command=lambda: load_results()).pack(side="left")
    ttk.Button(rf, text="Open Excel workbook",
               command=lambda: open_path(Path(V["working_dir"].get()) / "results_all.xlsx")).pack(side="left", padx=6)
    ttk.Button(rf, text="Open working folder", command=lambda: open_path(V["working_dir"].get())).pack(side="left")
    ttk.Button(rf, text="Open PDF report",
               command=lambda: open_path(Path(V["working_dir"].get()) / "report.pdf")).pack(side="left", padx=6)
    cf = ttk.LabelFrame(t6, text=" DP4+ ranking and client report ")
    cf.pack(fill="x", padx=8, pady=(0, 6))
    ttk.Label(cf, text="1. Open the Excel sheet and type your measured shifts into the yellow column, save and close "
                       "it.   2. Press Generate report (no ORCA job is started).", style="Hint.TLabel").grid(
        row=0, column=0, columnspan=6, sticky="w", padx=8, pady=(4, 2))
    for c_, (lab, key) in enumerate((("Sample", "client_sample"), ("Prepared by", "client_prepared_by"),
                                     ("For (client)", "client_name"))):
        ttk.Label(cf, text=lab).grid(row=1, column=2 * c_, sticky="e", padx=(8, 2))
        ttk.Entry(cf, textvariable=V[key], width=24).grid(row=1, column=2 * c_ + 1, sticky="w")
    ttk.Checkbutton(cf, text="Add the technical appendix (DP4+ numbers, methods, references)",
                    variable=B["client_appendix"]).grid(row=2, column=0, columnspan=3, sticky="w", padx=8, pady=2)
    ttk.Label(cf, text="Rank with").grid(row=2, column=3, sticky="e", padx=(8, 2))
    ttk.Combobox(cf, textvariable=V["rank_nuclei"], values=[l for l, _ in RANK_NUC], state="readonly",
                 width=22).grid(row=2, column=4, columnspan=2, sticky="w")
    cbf = ttk.Frame(cf)
    cbf.grid(row=3, column=0, columnspan=6, sticky="w", padx=8, pady=(2, 6))
    ttk.Button(cbf, text="Open experimental sheet (Excel)",
               command=lambda: open_path(Path(V["working_dir"].get()) / "experimental_input.xlsx")).pack(side="left")
    ttk.Button(cbf, text="Generate report", style="Big.TButton",
               command=lambda: launch("report")).pack(side="left", padx=6)
    ttk.Button(cbf, text="Open client report",
               command=lambda: open_path(Path(V["working_dir"].get()) / "client_report.pdf")).pack(side="left")
    b_mw = ttk.Button(rf, text="Orbitals in Multiwfn...", command=lambda: open_multiwfn())
    b_mw.pack(side="left")
    Tip(b_mw, "Pick an ORCA .gbw file (e.g. <candidate>\\4_NMR\\c001\\nmr.gbw). It is converted with ORCA's "
              "orca_2mkl to a Molden file and opened in Multiwfn (set its path on tab 4).")
    res_note = ttk.Label(rf, style="Hint.TLabel")
    res_note.pack(side="left", padx=10)
    rpw = ttk.PanedWindow(t6, orient="horizontal")
    rpw.pack(fill="both", expand=True, padx=8, pady=(0, 8))
    rleft = ttk.Frame(rpw)
    res_text = tk.Text(rleft, wrap="none", font=("Consolas", 9), width=60)
    rys = ttk.Scrollbar(rleft, orient="vertical", command=res_text.yview)
    res_text.configure(yscrollcommand=rys.set)
    rys.pack(side="right", fill="y")
    res_text.pack(fill="both", expand=True)
    rpw.add(rleft, weight=1)
    rright = ttk.Frame(rpw)
    pics = tk.Listbox(rright, height=8, exportselection=False)
    pics.pack(fill="x")
    pic_label = tk.Label(rright, background="white", text="Pick a picture above", anchor="center")
    pic_label.pack(fill="both", expand=True, pady=(6, 0))
    rpw.add(rright, weight=2)
    pic_paths = []

    def show_pic(_=None):
        sel = pics.curselection()
        if not sel:
            return
        p = pic_paths[sel[0]]
        try:
            img = tk.PhotoImage(file=str(p))
            w = max(200, pic_label.winfo_width() - 10)
            h = max(200, pic_label.winfo_height() - 10)
            k = max(1, -(-img.width() // w), -(-img.height() // h))
            images["result"] = img.subsample(k, k) if k > 1 else img
            pic_label.configure(image=images["result"], text="")
        except Exception as e:
            pic_label.configure(image="", text=f"Cannot show {p.name}: {e}")

    pics.bind("<<ListboxSelect>>", show_pic)
    pics.bind("<Double-Button-1>", lambda _: pics.curselection() and open_path(pic_paths[pics.curselection()[0]]))

    def glob_escape(t: str) -> str:
        return re.sub(r"([\[\]*?])", r"[\1]", t)

    def read_csv_rows(p: Path):
        with open(p, newline="", encoding="utf-8", errors="replace") as fh:
            return list(csv.reader(fh))

    def table_text(rows) -> str:
        if not rows:
            return ""
        wid = [max(len(str(r[c])) if c < len(r) else 0 for r in rows) for c in range(len(rows[0]))]
        return "\n".join("  ".join(str(v).ljust(wid[c]) for c, v in enumerate(r)) for r in rows)

    def load_results():
        wd = Path(V["working_dir"].get().strip() or ".")
        res_text.delete("1.0", "end")
        pics.delete(0, "end")
        pic_paths.clear()
        if not wd.is_dir():
            res_note.configure(text="The working folder does not exist yet.")
            return
        out = []
        if (wd / "dp4.csv").is_file():
            out += ["DP4 probabilities (%), candidates in the same solvent", "-" * 52,
                    table_text(read_csv_rows(wd / "dp4.csv")), ""]
        if (wd / "summary.csv").is_file():
            out += ["Errors vs experiment (ppm): TMS = referenced, fit = linear scaling on your data", "-" * 52,
                    table_text(read_csv_rows(wd / "summary.csv")), ""]
        names = [m["name"] for m in molecules]
        if (wd / "benchmark.csv").is_file():
            out += ["Benchmark: errors vs experiment for every level combination (ppm)", "-" * 52,
                    table_text(read_csv_rows(wd / "benchmark.csv")), ""]
        folders = []
        for n in names:
            for rep_ in sorted(wd.glob(f"{glob_escape(n)}*/**/results/nmr_report.txt")) + \
                    sorted(wd.glob(f"{glob_escape(n)}*/results/nmr_report.txt")):
                d = rep_.parent.parent
                rel = d.relative_to(wd).as_posix()
                if (rel == n or rel.startswith(n + "_") or rel.startswith(n + "/")) and d not in folders:
                    folders.append(d)
        for d in folders:
            out += [f"==== {d.relative_to(wd).as_posix()}",
                    (d / "results" / "nmr_report.txt").read_text(encoding="utf-8", errors="replace"), ""]
            for fn, title in (("orbitals.csv", "Frontier orbitals and dipole per conformer (NMR level)"),
                              ("charges.csv", "Atomic charges (most populated conformer)"),
                              ("esp.csv", "Electrostatic potential on the density surface (kcal/mol)")):
                if (d / "results" / fn).is_file():
                    out += [title, "-" * len(title), table_text(read_csv_rows(d / "results" / fn)), ""]
        res_text.insert("1.0", "\n".join(out) if out else "No results in this working folder yet.")
        for p in sorted(wd.glob("*.png")):
            pic_paths.append(p)
        for d in folders:
            pic_paths.extend(sorted((d / "results").glob("*.png")))
        for p in pic_paths:
            pics.insert("end", str(p.relative_to(wd)))
        res_note.configure(text=f"{len(folders)} candidate result folder(s), {len(pic_paths)} picture(s). "
                                f"Double-click a picture to open it full size.")
        if pic_paths:
            pics.selection_set(0)
            root.after(100, show_pic)


    # ---------------------------------------------------------------- Multiwfn
    def open_multiwfn():
        exe = Path(V["multiwfn"].get().strip() or "-")
        if not exe.is_file():
            if messagebox.askyesno(APP_NAME, "Multiwfn is not set up. It is free, but its author distributes it "
                                             "himself, so it cannot come with this program.\n\nOpen the Multiwfn "
                                             "download page? After unzipping it, set Multiwfn.exe on tab 4."):
                import webbrowser
                webbrowser.open(MULTIWFN_URL)
            return
        f = filedialog.askopenfilename(initialdir=V["working_dir"].get() or None,
                                       title="ORCA wavefunction, e.g. <candidate>\\4_NMR\\c001\\nmr.gbw",
                                       filetypes=[("ORCA wavefunction", "*.gbw"), ("Molden", "*.molden"),
                                                  ("All files", "*")])
        if not f:
            return
        f = Path(f)
        molden = f
        if f.suffix.lower() == ".gbw":
            tool = Path(V["orca_path"].get().strip()).parent / ("orca_2mkl.exe" if os.name == "nt" else "orca_2mkl")
            if not tool.is_file():
                messagebox.showerror(APP_NAME, f"orca_2mkl was not found next to ORCA:\n{tool}")
                return
            kw = {"creationflags": 0x08000000} if os.name == "nt" else {}
            try:
                subprocess.run([str(tool), f.stem, "-molden"], cwd=str(f.parent), timeout=600,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, **kw)
            except Exception as e:
                messagebox.showerror(APP_NAME, f"orca_2mkl failed: {e}")
                return
            made = f.parent / (f.stem + ".molden.input")
            if not made.is_file():
                messagebox.showerror(APP_NAME, f"orca_2mkl did not write {made.name}.")
                return
            molden = f.parent / (f.stem + ".molden")
            shutil.copyfile(made, molden)
        kw = {"creationflags": 0x00000010} if os.name == "nt" else {}      # its own console window
        try:
            subprocess.Popen([str(exe), str(molden)], cwd=str(exe.parent), **kw)
        except Exception as e:
            messagebox.showerror(APP_NAME, f"Multiwfn could not be started: {e}")
            return
        messagebox.showinfo(APP_NAME, f"Multiwfn opened {molden.name}.\n\nIn its window: type 0 and press Enter "
                                      "for the 3D view, then pick 'Orbital info.' or type the orbital number "
                                      "(the HOMO/LUMO numbers are in the results, orbitals.csv). For pictures: "
                                      "main menu 200 > 3 or 5 > 4 (grid data of an orbital).")

    # ============ tab 7: 3D viewer
    t7 = ttk.Frame(nb)
    nb.add(t7, text="  7  3D viewer  ")
    vf = ttk.Frame(t7)
    vf.pack(fill="x", padx=8, pady=6)
    V3 = {"file": tk.StringVar(), "conf": tk.StringVar(value="1"), "h": tk.BooleanVar(value=True),
          "num": tk.BooleanVar(value=False)}
    ttk.Label(vf, text="Structure").pack(side="left")
    cb3 = ttk.Combobox(vf, textvariable=V3["file"], width=70, state="readonly")
    cb3.pack(side="left", padx=4)
    ttk.Button(vf, text="Refresh list", command=lambda: scan3d()).pack(side="left")
    ttk.Button(vf, text="Open .xyz...", command=lambda: open3d()).pack(side="left", padx=4)
    ttk.Label(vf, text="Conformer").pack(side="left", padx=(10, 2))
    sp3 = ttk.Spinbox(vf, textvariable=V3["conf"], from_=1, to=1, width=5, command=lambda: draw3d(reset=False))
    sp3.pack(side="left")
    ttk.Checkbutton(vf, text="H atoms", variable=V3["h"], command=lambda: draw3d(reset=False)).pack(side="left", padx=6)
    ttk.Checkbutton(vf, text="Atom numbers", variable=V3["num"], command=lambda: draw3d(reset=False)).pack(side="left")
    info3 = ttk.Label(t7, style="Hint.TLabel", text="Drag to rotate, mouse wheel to zoom. Atom numbers are the "
                                                    "0-based numbers used in all tables.")
    info3.pack(anchor="w", padx=12)
    cv = tk.Canvas(t7, background="white", highlightthickness=0)
    cv.pack(fill="both", expand=True, padx=8, pady=8)
    S3 = {"files": {}, "structs": [], "rot": None, "zoom": 1.0, "last": None, "notes": {}}

    def scan3d():
        wd = Path(V["working_dir"].get().strip() or ".")
        files = {}
        if wd.is_dir():
            for pat in ("**/2_Conformer_search/ensemble.xyz", "**/2_Conformer_search/goat/goat.finalensemble.xyz",
                        "**/3_Optimization"):
                for f in sorted(wd.glob(pat)):
                    files[f.relative_to(wd).as_posix() + ("  (optimised conformers)" if f.is_dir() else "")] = f
        S3["files"] = files
        cb3["values"] = list(files)
        if files and V3["file"].get() not in files:
            V3["file"].set(next(iter(files)))
            load3d()

    def open3d():
        f = filedialog.askopenfilename(filetypes=[("xyz", "*.xyz"), ("All files", "*")])
        if f:
            S3["files"][f] = Path(f)
            cb3["values"] = list(S3["files"])
            V3["file"].set(f)
            load3d()

    def load3d(_=None):
        p_ = S3["files"].get(V3["file"].get())
        S3["structs"], S3["notes"] = [], {}
        if p_ is None:
            return
        try:
            if p_.is_dir():                       # 3_Optimization: one opt.xyz per conformer + selected.csv
                sel = {}
                if (p_ / "selected.csv").is_file():
                    sel = {r["conf"]: r for r in csv.DictReader(open(p_ / "selected.csv", newline=""))}
                for d in sorted(p_.glob("c*/")):
                    x = d / "opt.xyz"
                    if x.is_file():
                        _, sy, xyz = mod.read_multixyz(x)[0]
                        r = sel.get(d.name, {})
                        S3["structs"].append((sy, xyz, f"{d.name}: " + (f"{float(r['rel_kcal']):.2f} kcal/mol, "
                                                                        f"{r['status']}" if r else "not finished")))
            else:
                for k, (e, sy, xyz) in enumerate(mod.read_multixyz(p_)):
                    S3["structs"].append((sy, xyz, f"structure {k + 1}" + (f", energy {e}" if e is not None else "")))
        except Exception as e:
            info3.configure(text=f"Cannot read {p_}: {e}")
            return
        sp3.configure(to=max(1, len(S3["structs"])))
        V3["conf"].set("1")
        draw3d(reset=True)

    cb3.bind("<<ComboboxSelected>>", load3d)

    def _rot(ax, ay):
        import numpy as _np
        cx, sx, cy, sy_ = _np.cos(ax), _np.sin(ax), _np.cos(ay), _np.sin(ay)
        rx = _np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
        ry = _np.array([[cy, 0, sy_], [0, 1, 0], [-sy_, 0, cy]])
        return ry @ rx

    def draw3d(reset=False):
        import numpy as _np
        cv.delete("all")
        if not S3["structs"]:
            cv.create_text(20, 20, anchor="nw", text="No structure yet. Structures appear here once the conformer "
                                                     "search or the optimisations have run.", fill="#555")
            return
        try:
            k = min(max(1, int(V3["conf"].get())), len(S3["structs"])) - 1
        except ValueError:
            k = 0
        sy, xyz, note = S3["structs"][k]
        xyz = _np.asarray(xyz, float)
        if reset or S3["rot"] is None:
            S3["rot"] = _np.eye(3)
            S3["zoom"] = 1.0
        c = xyz - xyz.mean(axis=0)
        P = c @ S3["rot"].T
        w, h = max(cv.winfo_width(), 200), max(cv.winfo_height(), 200)
        span = max(1e-6, _np.abs(c).max())
        sc = 0.42 * min(w, h) / span * S3["zoom"]
        show = [i for i, a in enumerate(sy) if V3["h"].get() or a != "H"]
        bonds = []
        for ii, i in enumerate(show):
            for j in show[ii + 1:]:
                lim = 1.25 * (COVALENT_R.get(sy[i], 0.8) + COVALENT_R.get(sy[j], 0.8))
                if _np.linalg.norm(xyz[i] - xyz[j]) < lim:
                    bonds.append((i, j))
        X = lambda i: (w / 2 + P[i, 0] * sc, h / 2 - P[i, 1] * sc)
        items = [(P[i, 2], "a", i) for i in show] + [((P[i, 2] + P[j, 2]) / 2 - 0.01, "b", (i, j)) for i, j in bonds]
        for _, kind, v in sorted(items, key=lambda t: t[0]):
            if kind == "b":
                i, j = v
                (x1, y1), (x2, y2) = X(i), X(j)
                xm, ym = (x1 + x2) / 2, (y1 + y2) / 2
                for (xa, ya, xb, yb, el) in ((x1, y1, xm, ym, sy[i]), (xm, ym, x2, y2, sy[j])):
                    cv.create_line(xa, ya, xb, yb, width=max(2, sc * 0.12), fill=ELEMENT_COLOUR.get(el, "#c080ff"),
                                   capstyle="round")
            else:
                i = v
                x, y = X(i)
                r = sc * (0.18 if sy[i] == "H" else 0.28) * (1 + 0.08 * P[i, 2] / span)
                cv.create_oval(x - r, y - r, x + r, y + r, fill=ELEMENT_COLOUR.get(sy[i], "#c080ff"),
                               outline="#333333")
                if V3["num"].get():
                    cv.create_text(x, y, text=str(i), fill="black" if sy[i] in ("H", "F", "Cl", "S", "Si") else "white",
                                   font=("Segoe UI", 8, "bold"))
        cv.create_text(10, 10, anchor="nw", text=f"{V3['file'].get()}   |   {note}   ({k + 1} of {len(S3['structs'])})",
                       fill="#333")

    def drag_start(e):
        S3["last"] = (e.x, e.y)

    def drag(e):
        if S3["last"] is None or S3["rot"] is None:
            return
        dx, dy = e.x - S3["last"][0], e.y - S3["last"][1]
        S3["last"] = (e.x, e.y)
        S3["rot"] = _rot(dy * 0.01, dx * 0.01) @ S3["rot"]
        draw3d()

    def wheel(e):
        d = 1 if (getattr(e, "delta", 0) > 0 or getattr(e, "num", 0) == 4) else -1
        S3["zoom"] = min(8.0, max(0.2, S3["zoom"] * (1.12 if d > 0 else 1 / 1.12)))
        draw3d()

    cv.bind("<Button-1>", drag_start)
    cv.bind("<B1-Motion>", drag)
    cv.bind("<MouseWheel>", wheel)
    cv.bind("<Button-4>", wheel)
    cv.bind("<Button-5>", wheel)
    cv.bind("<Configure>", lambda _: draw3d())
    nb.bind("<<NotebookTabChanged>>", lambda _: nb.select() == str(t7) and not S3["files"] and scan3d(), add="+")

    # ============ tab 8: interactive spectra
    t8 = ttk.Frame(nb)
    nb.add(t8, text="  8  Spectra  ")
    SV = {"kind": tk.StringVar(value="1H"), "mhz": tk.StringVar(value=str(settings.get("mhz", 400))),
          "lw": tk.StringVar(value=""), "exp": tk.BooleanVar(value=True), "stack": tk.BooleanVar(value=True),
          "sticks": tk.BooleanVar(value=False), "meas": tk.BooleanVar(value=True)}
    LW_DEFAULT = {"1H": ("1.0", "Hz"), "13C": ("0.08", "ppm"), "IR": ("20", "cm-1"), "Raman": ("20", "cm-1"),
                  "UV-Vis": ("0.25", "eV"), "ECD": ("0.25", "eV")}
    side = ttk.Frame(t8)
    side.pack(side="left", fill="y", padx=(8, 4), pady=8)
    ttk.Label(side, text="Candidates (Ctrl+click for several)").pack(anchor="w")
    sv_list = tk.Listbox(side, selectmode="extended", exportselection=False, width=38, height=12)
    sv_list.pack(fill="x")
    ttk.Button(side, text="Reload from working folder", command=lambda: sv_scan()).pack(fill="x", pady=(4, 8))
    ttk.Label(side, text="Spectrum").pack(anchor="w")
    sv_kind = ttk.Combobox(side, textvariable=SV["kind"], state="readonly", width=12,
                           values=["1H", "13C", "IR", "Raman", "UV-Vis", "ECD"])
    sv_kind.pack(anchor="w")
    mf = ttk.Frame(side)
    mf.pack(anchor="w", pady=(8, 0))
    ttk.Label(mf, text="Spectrometer").pack(side="left")
    ttk.Combobox(mf, textvariable=SV["mhz"], width=6, values=["60", "300", "400", "500", "600", "700", "800", "900"]).pack(
        side="left", padx=4)
    ttk.Label(mf, text="MHz").pack(side="left")
    lf_ = ttk.Frame(side)
    lf_.pack(anchor="w", pady=(6, 0))
    ttk.Label(lf_, text="Line width").pack(side="left")
    ttk.Entry(lf_, textvariable=SV["lw"], width=7).pack(side="left", padx=4)
    lw_unit = ttk.Label(lf_, text="Hz")
    lw_unit.pack(side="left")
    ttk.Checkbutton(side, text="Experimental lines (from tab 3)", variable=SV["exp"]).pack(anchor="w", pady=(8, 0))
    ttk.Checkbutton(side, text="Measured spectrum (.dx file, tab 3)", variable=SV["meas"]).pack(anchor="w")
    ttk.Checkbutton(side, text="Stack candidates (off = overlay)", variable=SV["stack"]).pack(anchor="w")
    ttk.Checkbutton(side, text="Show stick lines", variable=SV["sticks"]).pack(anchor="w")
    ttk.Button(side, text="Draw", command=lambda: sv_draw()).pack(fill="x", pady=(8, 2))
    ttk.Button(side, text="Export CSV...", command=lambda: sv_export()).pack(fill="x", pady=2)
    ttk.Button(side, text="Save picture...", command=lambda: sv_save()).pack(fill="x", pady=2)
    sv_note = ttk.Label(side, style="Hint.TLabel", wraplength=260, justify="left",
                        text="Use the toolbar under the plot to zoom (magnifier: drag a box) and pan (arrows); the "
                             "house button resets. Point at a peak to see which atom it is; click to keep the label.")
    sv_note.pack(anchor="w", pady=8)
    plot_frame = ttk.Frame(t8)
    plot_frame.pack(side="left", fill="both", expand=True, padx=(4, 8), pady=8)
    SVS = {"files": [], "data": [], "fig": None, "canvas": None, "ax": None, "peaks": [], "curves": [], "ann": None,
           "pinned": []}

    def sv_setup():
        if SVS["fig"] is not None:
            return True
        try:
            import matplotlib
            matplotlib.use("TkAgg")
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        except Exception as e:
            ttk.Label(plot_frame, text=f"matplotlib is needed for the spectrum viewer ({e}).").pack()
            return False
        fig = Figure(figsize=(8, 5), dpi=100)
        canvas = FigureCanvasTkAgg(fig, master=plot_frame)
        tb = NavigationToolbar2Tk(canvas, plot_frame, pack_toolbar=False)
        tb.update()
        tb.pack(side="bottom", fill="x")
        canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        SVS.update(fig=fig, canvas=canvas)
        canvas.mpl_connect("motion_notify_event", sv_hover)
        canvas.mpl_connect("button_press_event", sv_click)
        return True

    def sv_scan():
        wd = Path(V["working_dir"].get().strip() or ".")
        files = sorted(wd.glob("**/results/spectra.json")) if wd.is_dir() else []
        SVS["files"] = files
        sv_list.delete(0, "end")
        for f in files:
            sv_list.insert("end", f.parent.parent.relative_to(wd).as_posix())
        if files and not sv_list.curselection():
            sv_list.selection_set(0, min(len(files), 4) - 1)
        if not files:
            sv_note.configure(text="No spectra in this working folder yet: they appear after a finished run "
                                   "(results\\spectra.json).")
        sv_draw()

    def sv_kind_changed(*_):
        v, u = LW_DEFAULT[SV["kind"].get()]
        SV["lw"].set(v)
        lw_unit.configure(text=u)
        sv_draw()

    SV["kind"].trace_add("write", sv_kind_changed)

    def _num(var, default):
        try:
            return float(var.get())
        except ValueError:
            return default

    def _h_lines(H, mhz):
        """First-order multiplet lines [(ppm, intensity, env)] at this spectrometer frequency."""
        from math import comb
        out = []
        for e in H:
            lines = [(0.0, float(e["n"]))]
            for j, n, _ in e["couplings"]:
                new = []
                for off, inten in lines:
                    for k in range(n + 1):
                        new.append((off + (k - n / 2.0) * j, inten * comb(n, k) / 2 ** n))
                lines = new
            out += [(e["delta"] + off / mhz, inten, e) for off, inten in lines]
        return out

    def _mult_text(e):
        if not e["couplings"]:
            return "s"
        letters = {1: "d", 2: "t", 3: "q", 4: "quint", 5: "sext", 6: "sept"}
        cs = sorted(e["couplings"], key=lambda c: -abs(c[0]))
        return "".join(letters.get(n, "m") for _, n, _ in cs[:3]) + ("..." if len(cs) > 3 else "") + \
            ", J = " + ", ".join(f"{abs(j):.1f}" for j, _, _ in cs[:4]) + " Hz"

    def sv_curves(d, kind, mhz, lw):
        """(x, y, peaks) for one candidate; peaks = [(x, height, label)]."""
        import numpy as _np
        if kind == "1H":
            if not d["H"]:
                return None
            lines = _h_lines(d["H"], mhz)
            lo, hi = min(p for p, _, _ in lines) - 0.5, max(p for p, _, _ in lines) + 0.5
            x = _np.arange(lo, hi, 0.1 / mhz)
            y = mod._lorentz(x, [p for p, _, _ in lines], [i for _, i, _ in lines], lw / mhz)
            peaks = [(e["delta"], float(_np.interp(e["delta"], x, y)),
                      f"{e['name']}  {e['delta']:.2f} ppm  {e['n']}H, {_mult_text(e)}") for e in d["H"]]
            return x, y, peaks
        if kind == "13C":
            cs = d["nuclei"].get("C") or []
            if not cs:
                return None
            pos = [c["delta"] for c in cs]
            x = _np.arange(min(pos) - 5, max(pos) + 5, 0.005)
            y = mod._lorentz(x, pos, [1.0] * len(pos), lw)
            return x, y, [(c["delta"], float(_np.interp(c["delta"], x, y)), f"{c['name']}  {c['delta']:.1f} ppm")
                          for c in cs]
        key = {"IR": "ir", "Raman": "raman", "UV-Vis": "uv", "ECD": "ecd"}[kind]
        st = d["sticks"].get(key)
        if not st:
            return None
        if kind in ("IR", "Raman"):
            x, y = mod._ir_curve([(a, b) for a, b in st], lw, 0.0 if kind == "Raman" else 400.0, 4000.0)
            top = sorted(st, key=lambda t: -t[1])[:40]
            return x, y, [(a, float(_np.interp(a, x, y)), f"{a:.0f} cm-1, intensity {b:.1f}") for a, b in top]
        fn = mod.uv_curve if kind == "UV-Vis" else mod.ecd_curve
        x, y = fn([tuple(v) for v in st], lw)
        o = _np.argsort(x)
        x, y = x[o], y[o]
        return x, y, [(nm, float(_np.interp(nm, x, y)), f"{nm:.0f} nm ({ev:.2f} eV), "
                       + ("f" if kind == "UV-Vis" else "R") + f" = {v:.4g}") for ev, nm, v in st]

    def sv_selected():
        out = []
        for i in sv_list.curselection():
            try:
                out.append(json.loads(SVS["files"][i].read_text(encoding="utf-8")))
            except Exception:
                pass
        return out

    def sv_draw():
        if not sv_setup():
            return
        fig = SVS["fig"]
        fig.clear()
        ax = fig.add_subplot(111)
        SVS.update(ax=ax, peaks=[], curves=[], ann=None, pinned=[])
        kind = SV["kind"].get()
        mhz = _num(SV["mhz"], 400.0)
        lw = _num(SV["lw"], float(LW_DEFAULT[kind][0]))
        ds = sv_selected()
        if not ds:
            ax.text(0.5, 0.5, "Pick one or more candidates on the left", ha="center", va="center",
                    transform=ax.transAxes, color="0.4")
            SVS["canvas"].draw_idle()
            return
        nmr = kind in ("1H", "13C")
        off = 0.0
        drawn = 0
        for d in ds:
            c = sv_curves(d, kind, mhz, lw)
            if c is None:
                continue
            x, y, peaks = c
            if nmr and SV["stack"].get():
                y = y / (y.max() or 1)
            label = d["name"].replace("/", " / ")
            line, = ax.plot(x, y + off, lw=1.1, label=label)
            SVS["curves"].append((label, x, y + off))
            for px, h, txt in peaks:
                SVS["peaks"].append((px, h / ((c[1].max() or 1) if nmr and SV["stack"].get() else 1) + off,
                                     f"{label}: {txt}"))
            if SV["sticks"].get():
                if kind == "1H":
                    ls = _h_lines(d["H"], mhz)
                    mx = max(i for _, i, _ in ls)
                    ax.vlines([p for p, _, _ in ls], off, [off + 0.9 * i / mx for _, i, _ in ls], color=line.get_color(),
                              lw=0.6, alpha=0.6)
                elif kind == "13C":
                    ax.vlines([c_["delta"] for c_ in d["nuclei"].get("C", [])], off, off + 0.9, color=line.get_color(),
                              lw=0.6, alpha=0.6)
            drawn += 1
            if nmr and SV["stack"].get():
                off += 1.15
        if not drawn:
            ax.text(0.5, 0.5, f"No {kind} data for these candidates (switch it on in tab 2, step 6, and run).",
                    ha="center", va="center", transform=ax.transAxes, color="0.4")
        if SV["exp"].get() and nmr:
            nuc = "H" if kind == "1H" else "C"
            ex = {}
            for d in ds:
                for v, lab in d["exp"].get(nuc, []):
                    ex[(v, lab)] = 1
            if not ex:
                try:
                    for r in parse_exp_text(exp_box.get("1.0", "end")):
                        if r[0] == nuc:
                            ex[(float(r[2]), r[3] or r[1])] = 1
                except Exception:
                    pass
            if ex:
                lo = -0.35 if SV["stack"].get() else -0.1 * max((c[2].max() for c in SVS["curves"]), default=1)
                ax.vlines([v for v, _ in ex], lo, 0, color="black", lw=1.2, label="experiment")
                for v, lab in ex:
                    SVS["peaks"].append((v, lo, f"experiment: {lab}  {v:.2f} ppm"))
        if SV["meas"].get() and nmr:
            sv_draw_measured(ax, ds, kind)
        if nmr:
            ax.invert_xaxis()
            ax.set_xlabel("chemical shift (ppm)")
            ax.set_yticks([])
            ttl = f"{kind} at {mhz:.0f} MHz, line width {lw:g} {LW_DEFAULT[kind][1]}" if kind == "1H" else \
                f"13C (proton-decoupled), line width {lw:g} ppm"
        elif kind in ("IR", "Raman"):
            ax.invert_xaxis()
            ax.set_xlabel("wavenumber (cm$^{-1}$)" if kind == "IR" else "Raman shift (cm$^{-1}$)")
            ax.set_ylabel("intensity (broadened)")
            ttl = f"{kind}, line width {lw:g} cm-1"
        else:
            ax.set_xlabel("wavelength (nm)")
            ax.set_ylabel(r"$\varepsilon$ (L mol$^{-1}$ cm$^{-1}$)" if kind == "UV-Vis" else r"$\Delta\varepsilon$")
            ax.set_xlim(150, 500)
            if kind == "ECD":
                ax.axhline(0, color="0.5", lw=0.7)
            ttl = f"{kind}, Gaussian half-width {lw:g} eV"
        ax.set_title(ttl, fontsize=10)
        if drawn > 1 or ((SV["exp"].get() or SV["meas"].get()) and nmr):
            ax.legend(fontsize=8, loc="upper left")
        fig.tight_layout()
        SVS["canvas"].draw_idle()

    MEAS_CACHE = {}

    def sv_measured_file(ds, kind):
        key = "measured_1h" if kind == "1H" else "measured_13c"
        f = V[key].get().strip()
        if f and Path(f).is_file():
            return Path(f)
        for d in ds:
            f = ((d.get("measured") or {}).get(kind) or {}).get("file")
            if f and Path(f).is_file():
                return Path(f)
        return None

    def sv_draw_measured(ax, ds, kind):
        """The measured JCAMP-DX spectrum in black under the simulated ones, peaks labelled with the
        automatic assignment of the first selected candidate."""
        import numpy as _np
        f = sv_measured_file(ds, kind)
        if f is None:
            return
        k = (str(f), f.stat().st_mtime)
        try:
            if k not in MEAS_CACHE:
                sp = mod.read_jcamp(f, kind)
                MEAS_CACHE[k] = (sp, mod.pick_peaks(sp, float((getattr(mod, "MEASURED_SPECTRA", {}) or {})
                                                              .get("peak_threshold", 0.01))))
            sp, pk = MEAS_CACHE[k]
        except Exception as e:
            sv_note.configure(text=f"Measured spectrum {f.name} cannot be read: {e}")
            return
        x, y = sp["ppm"], sp["y"]
        if SVS["curves"]:
            pad = 0.5 if kind == "1H" else 5.0
            lo = min(c[1].min() for c in SVS["curves"]) - pad
            hi = max(c[1].max() for c in SVS["curves"]) + pad
            sel = (x >= lo) & (x <= hi)
            x, y = x[sel], y[sel]
        if not len(y):
            return
        solv = []
        for d in ds:
            solv += ((d.get("measured") or {}).get(kind) or {}).get("solvent_peaks", [])
        far = _np.ones(len(x), bool)
        for sv_ in solv:
            far &= _np.abs(x - sv_) > (0.05 if kind == "1H" else 1.0)
        top = (y[far].max() if far.any() else y.max()) or 1.0
        stack = SV["stack"].get()
        scale = 1.0 if stack else max((c[2].max() for c in SVS["curves"]), default=1.0)
        base = -1.6 if stack else 0.0
        yy = _np.clip(y / top, -0.1, 1.15) * scale + base
        ax.plot(x, yy, color="black", lw=0.8, label=f"measured ({f.name})")
        assign = {}
        if ds:
            for row in ((ds[0].get("measured") or {}).get(kind) or {}).get("assign", []):
                lab, calc, meas = row[:3]
                lo_, hi_ = (row[3], row[4]) if len(row) >= 5 else (meas, meas)
                if meas is not None:
                    assign.setdefault((lo_, hi_), []).append(f"{lab} (calc. {calc:.2f})")
        tol = 0.01 if kind == "1H" else 0.2
        for p in pk:
            if x[0] <= p["ppm"] <= x[-1]:
                near = [v for (a, b), v in assign.items() if a - tol <= p["ppm"] <= b + tol]
                txt = f"measured peak {p['ppm']:.3f} ppm" + (": " + "; ".join(near[0]) if near else "")
                h = float(_np.interp(p["ppm"], x, yy))
                SVS["peaks"].append((p["ppm"], h, txt))

    def _nearest(event):
        ax = SVS["ax"]
        if ax is None or event.inaxes is not ax or not SVS["peaks"]:
            return None
        x0, x1 = ax.get_xlim()
        y0, y1 = ax.get_ylim()
        best, bd = None, 1e9
        for px, py, txt in SVS["peaks"]:
            dx = (px - event.xdata) / (x1 - x0)
            dy = (py - event.ydata) / (y1 - y0)
            dd = (dx * dx * 25 + dy * dy) ** 0.5
            if dd < bd:
                best, bd = (px, py, txt), dd
        return best if bd < 0.25 else None

    def sv_hover(event):
        ax = SVS["ax"]
        if ax is None:
            return
        hit = _nearest(event)
        if SVS["ann"] is not None:
            SVS["ann"].remove()
            SVS["ann"] = None
        if hit:
            right = event.x > SVS["fig"].bbox.width * 0.55
            SVS["ann"] = ax.annotate(hit[2], (hit[0], hit[1]), xytext=(-12 if right else 12, 14),
                                     textcoords="offset points", ha="right" if right else "left",
                                     fontsize=8, bbox=dict(boxstyle="round", fc="#fffbe6", ec="0.5"),
                                     arrowprops=dict(arrowstyle="-", color="0.5"))
        SVS["canvas"].draw_idle()

    def sv_click(event):
        hit = _nearest(event)
        if hit and event.button == 1 and SVS["canvas"].toolbar.mode == "":
            SVS["pinned"].append(SVS["ax"].annotate(hit[2].split(": ", 1)[-1], (hit[0], hit[1]), xytext=(0, 18),
                                                    textcoords="offset points", fontsize=7, ha="center",
                                                    arrowprops=dict(arrowstyle="-", color="0.6")))
            SVS["canvas"].draw_idle()
        elif event.button == 3 and SVS["pinned"]:
            SVS["pinned"].pop().remove()
            SVS["canvas"].draw_idle()

    def sv_export():
        if not SVS["curves"]:
            messagebox.showinfo(APP_NAME, "Draw a spectrum first.")
            return
        f = filedialog.asksaveasfilename(defaultextension=".csv", filetypes=[("CSV", "*.csv")],
                                         initialfile=f"spectrum_{SV['kind'].get()}.csv")
        if not f:
            return
        import numpy as _np
        ax = SVS["ax"]
        lo, hi = sorted(ax.get_xlim())
        with open(f, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["x"] + [lab for lab, _, _ in SVS["curves"]])
            x0 = SVS["curves"][0][1]
            xs = x0[(x0 >= lo) & (x0 <= hi)]
            for k, xv in enumerate(xs):
                w.writerow([f"{xv:.5f}"] + [f"{_np.interp(xv, x, y):.6g}" for _, x, y in SVS["curves"]])
            w.writerow([])
            w.writerow(["peak", "position", "height", "assignment"])
            for px, py, txt in SVS["peaks"]:
                w.writerow(["", f"{px:.4f}", f"{py:.4g}", txt])
        status.configure(text=f"Spectrum written to {f} (the zoomed range).")

    def sv_save():
        if SVS["fig"] is None:
            return
        f = filedialog.asksaveasfilename(defaultextension=".png", initialfile=f"spectrum_{SV['kind'].get()}.png",
                                         filetypes=[("PNG", "*.png"), ("SVG", "*.svg"), ("PDF", "*.pdf")])
        if f:
            SVS["fig"].savefig(f, dpi=300)
            status.configure(text=f"Picture saved: {f}")

    sv_list.bind("<<ListboxSelect>>", lambda _: sv_draw())
    for k in ("exp", "stack", "sticks", "meas"):
        SV[k].trace_add("write", lambda *_: sv_draw())
    for k in ("mhz", "lw"):
        SV[k].trace_add("write", lambda *_: root.after(400, sv_draw))
    SV["lw"].set(LW_DEFAULT["1H"][0])
    nb.bind("<<NotebookTabChanged>>", lambda _: nb.select() == str(t8) and not SVS["files"] and sv_scan(), add="+")

    # ============ bottom bar
    b_start = ttk.Button(bottom, text="▶  Start run", style="Big.TButton")
    b_start.pack(side="left")
    b_stop = ttk.Button(bottom, text="■  Stop", state="disabled")
    b_stop.pack(side="left", padx=6)
    Tip(b_stop, "Ends the running ORCA jobs. Finished jobs are kept: press Start run later to continue.")
    b_status = ttk.Button(bottom, text="Job status")
    b_status.pack(side="left")
    Tip(b_status, "Counts finished and unfinished ORCA jobs in the working folder for these candidates. "
                  "Changes nothing.")
    b_test = ttk.Button(bottom, text="Test setup")
    b_test.pack(side="left", padx=6)
    Tip(b_test, "Runs ethyl acetate (published CDCl3 shifts) through every step with your ORCA at a fast level, "
                "then shows PASS / FAIL for each step: ORCA, xtb/GOAT, optimisation, IR, NMR, TMS, J couplings, "
                "Raman, TD-DFT, orbitals, Excel and PDF. About 20 to 40 minutes.")
    status = ttk.Label(bottom, text="", style="Hint.TLabel")
    status.pack(side="left", padx=12)

    # ---------------------------------------------------------------- checks
    def validate(for_run=True) -> list:
        """(level, message) problems; level 'err' blocks a run."""
        s = current_settings()
        P = []
        if not s["molecules"]:
            P.append(("err", "Add at least one candidate (tab 1)."))
        names = [m["name"] for m in s["molecules"]]
        for m in s["molecules"]:
            if not NAME_RE.fullmatch(m["name"] or ""):
                P.append(("err", f"Candidate name {m['name']!r}: use only letters, digits, - _ ."))
            if Chem.MolFromSmiles(m["smiles"] or "") is None or not m["smiles"]:
                P.append(("err", f"{m['name']}: the SMILES is empty or not valid."))
            if m.get("charge") not in (None, "", "auto"):
                try:
                    int(m["charge"])
                except ValueError:
                    P.append(("err", f"{m['name']}: charge must be 'auto' or a whole number."))
        for n in set(names):
            if names.count(n) > 1:
                P.append(("err", f"Two candidates are called {n}."))
        if not (s["geometries"] and s["nmr_methods"] and s["nmr_bases"]):
            P.append(("err", "Tick at least one geometry level, NMR functional and NMR basis set (tab 2)."))
        if any("x2c" in b.lower() for b in s["nmr_bases"]) and any("X2C" not in m.upper() for m in s["nmr_methods"]):
            P.append(("warn", "x2c basis sets are meant for X2C methods (e.g. 'PBE0 X2C'); some ticked "
                              "combinations mix them with non-relativistic functionals."))
        if not s["nuclei"]:
            P.append(("err", "Tick at least one nucleus (tab 2, step 4)."))
        for m in s["molecules"]:
            mol = Chem.MolFromSmiles(m["smiles"] or "")
            if mol is None:
                continue
            try:
                mult = int(m.get("mult") or 1)
            except ValueError:
                P.append(("err", f"{m['name']}: multiplicity must be 1, 2, 3 ..."))
                continue
            nel = sum(a.GetAtomicNum() for a in Chem.AddHs(mol).GetAtoms())
            ch = Chem.GetFormalCharge(mol) if m.get("charge") in (None, "", "auto") else int(m["charge"]) \
                if str(m["charge"]).lstrip("-").isdigit() else 0
            if (nel - ch) % 2 == (mult % 2):
                P.append(("err", f"{m['name']}: {nel - ch} electrons cannot have multiplicity {mult} "
                                 f"(even electrons need 1 or 3, odd need 2)."))
        for k, lo in (("parallel_jobs", 1), ("maxcore", 100), ("max_conformers", 1)):
            try:
                if int(s[k]) < lo:
                    raise ValueError
            except ValueError:
                P.append(("err", f"{k.replace('_', ' ')}: enter a whole number of at least {lo}."))
        for k in ("energy_window", "temperature"):
            try:
                float(s[k])
            except ValueError:
                P.append(("err", f"{k.replace('_', ' ')}: enter a number."))
        if s.get("stereo_unspecified", "stop") == "stop":
            for m in s["molecules"]:
                mol = Chem.MolFromSmiles(m.get("smiles") or "")
                if mol is None:
                    continue
                miss = [si.centeredOn for si in Chem.FindPotentialStereo(mol)
                        if si.specified == Chem.StereoSpecified.Unspecified]
                if miss:
                    P.append(("err" if for_run else "warn",
                              f"{m['name']}: stereo not given at atom(s) {', '.join(map(str, miss))}. Write @/@@ "
                              f"(or / \\ for C=C) in the SMILES, or choose 'Calculate every stereoisomer' "
                              f"on tab 2."))
        if not Path(s["orca_path"] or "-").is_file():
            P.append(("err" if for_run else "warn", f"orca.exe not found: {s['orca_path']}"))
        elif s["conformer_method"] == "goat" and not any(Path(s["orca_path"]).parent.glob("otool_xtb*")):
            P.append(("err" if for_run else "warn", "GOAT needs otool_xtb.exe in the ORCA folder. Press 'Set up "
                                                    "xtb for GOAT' on tab 4, or choose RDKit conformers on tab 2."))
        try:
            exp_rows = parse_exp_text(s.get("experimental_text", ""))
        except ValueError as e:
            exp_rows = []
            P.append(("err", str(e) + " (tab 3)"))
        if exp_rows:
            import tempfile
            tmp = Path(tempfile.gettempdir()) / "smiles2nmr_exp_check.csv"
            write_exp_csv(exp_rows, tmp)
            for m in s["molecules"]:
                mol = Chem.MolFromSmiles(m["smiles"] or "")
                if mol is None:
                    continue
                try:
                    mod.read_experimental(tmp, Chem.AddHs(mol))
                except Exception as e:
                    P.append(("err", f"Experimental data does not fit {m['name']}: "
                                     f"{str(e).replace(str(tmp) + ': ', '')} (tab 3)"))
            if s["experimental_csv"]:
                P.append(("warn", "The shifts typed on tab 3 are used; the CSV file on tab 4 is ignored."))
        for nuc, key in (("1H", "measured_1h"), ("13C", "measured_13c")):
            f = (s.get(key) or "").strip()
            if not f:
                continue
            if not Path(f).is_file():
                P.append(("err", f"Measured {nuc} spectrum not found: {f} (tab 3)"))
                continue
            try:
                sp = mod.read_jcamp(Path(f), nuc)
                if sp["nucleus"] and sp["nucleus"] != nuc:
                    P.append(("warn", f"The file given as the {nuc} spectrum is a {sp['nucleus']} spectrum (tab 3)."))
            except Exception as e:
                P.append(("err", f"Measured {nuc} spectrum cannot be read: {e} (tab 3)"))
        if s["experimental_csv"] and not exp_rows and not Path(s["experimental_csv"]).is_file():
            P.append(("err", "The experimental CSV was not found (or clear the box)."))
        if not any(l == "err" for l, _ in P):
            P += basis_problems(s)
        if s["recipe"] == "cheshire" and any(m["solvent"] != "chloroform" for m in s["molecules"]):
            P.append(("warn", "CHESHIRE scaling is only for chloroform; other solvents fall back to TMS."))
        if "x2c" in s["nmr_basis"].lower() and "X2C" not in s["nmr_method"].upper() and s["recipe"] is None:
            P.append(("warn", "An x2c basis is meant to be used with an X2C method (e.g. 'PBE0 X2C')."))
        return P

    def basis_problems(s) -> list:
        """The pipeline's own check that every basis set covers every element of every candidate."""
        out = []
        try:
            apply_settings(mod, s, "run")
            with contextlib.redirect_stdout(io.StringIO()):
                cfg = mod.build_config()
                for m in s["molecules"]:
                    els = sorted({a.GetSymbol() for a in Chem.AddHs(Chem.MolFromSmiles(m["smiles"])).GetAtoms()})
                    for stage in ("opt", "nmr") + (("couplings",) if cfg["couplings"]["enabled"] else ()):
                        for e in mod.check_stage(stage, cfg[stage], els):
                            hint = ("  -> In this window: pick a 'Heavy atoms' quick choice on tab 2."
                                    if "has no functions" in e else "")
                            out.append(("err", f"{m['name']}: {e}{hint}"))
        except Exception as e:
            out.append(("err", f"Settings problem: {e}"))
        return out

    def build_inputs_preview() -> str:
        s = current_settings()
        apply_settings(mod, s, "run")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            cfg = mod.build_config()
        txt = []
        for m in s["molecules"][:1]:
            mol = Chem.AddHs(Chem.MolFromSmiles(m["smiles"]))
            els = sorted({a.GetSymbol() for a in mol.GetAtoms()})
            c = copy.deepcopy(cfg)
            key = m["name"] if m["name"] in c["molecules"] else next(k for k in c["molecules"]
                                                                    if k.startswith(m["name"] + "_"))
            spec = c["molecules"][key]
            c["solvent"] = spec.get("solvent", c["solvent"])
            c["solvent_xtb"] = spec.get("solvent_xtb", c["solvent"])
            ch = spec.get("charge", Chem.GetFormalCharge(mol))
            with contextlib.redirect_stdout(buf):
                errs = []
                for stage in ("opt", "nmr") + (("couplings",) if c["couplings"]["enabled"] else ()):
                    errs += mod.check_stage(stage, c[stage], els)
            for e in errs:
                buf.write("PROBLEM " + e + "\n")
            txt.append(f"Example: the ORCA inputs for {key} (charge {ch}, solvent "
                       f"{c['solvent'] or 'gas phase'}).  Same for the other candidates, with their own "
                       f"solvent and charge.\n")
            if c["conformers"]["method"] == "goat":
                txt.append("---- Step 2: conformer search (2_Conformer_search\\goat.inp)\n"
                           + mod.goat_input(c, ch, 1, "start.xyz"))
            else:
                txt.append(f"---- Step 2: conformer search with RDKit ({c['conformers']['rdkit_num_confs']} "
                           f"ETKDG structures, MMFF, {c['conformers']['rdkit_window']} kcal/mol window) - "
                           f"no ORCA job\n")
            txt.append("---- Step 3: optimisation + frequencies (3_Optimization\\cNNN\\opt.inp)\n"
                       + mod.opt_input(c, ch, 1, "start.xyz", els))
            txt.append("---- Step 4: NMR shieldings (4_NMR\\cNNN\\nmr.inp)\n" + mod.nmr_input(c, ch, 1, "opt.xyz", els))
            if c["couplings"]["enabled"]:
                txt.append("---- Step 5: J couplings (5_J_coupling\\cNNN\\j.inp)\n" + mod.j_input(c, ch, 1, "opt.xyz",
                                                                                               els))
            if c["reference"].get("scaling"):
                txt.append(f"Shifts: linear scaling {c['reference']['scaling']}\n")
            else:
                txt.append("Shifts: TMS computed with the same steps 3 and 4 in each solvent used.\n")
        notes = buf.getvalue().strip()
        return ("Messages from the pipeline's checks:\n" + notes + "\n\n" if notes else "") + "\n".join(txt)

    def show_check():
        probs = validate(for_run=False)
        win = tk.Toplevel(root)
        win.title("Settings check")
        win.geometry("900x640")
        t = tk.Text(win, wrap="word", font=("Consolas", 9))
        t.pack(fill="both", expand=True)
        t.tag_configure("err", foreground="#b00020")
        t.tag_configure("warn", foreground="#a15c00")
        t.tag_configure("ok", foreground="#1b6e20")
        if not probs:
            t.insert("end", "No problems found.\n\n", "ok")
        for lvl, msg in probs:
            t.insert("end", ("PROBLEM: " if lvl == "err" else "Note: ") + msg + "\n", lvl)
        if not any(l == "err" and ("SMILES" in m or "Add at least" in m or "name" in m) for l, m in probs):
            try:
                t.insert("end", "\n" + build_inputs_preview())
            except Exception as e:
                t.insert("end", f"\n(could not build the input preview: {e})\n", "err")
        t.configure(state="disabled")

    b_check.configure(command=show_check)

    def save_py():
        probs = [m for l, m in validate(for_run=False) if l == "err"]
        if probs:
            messagebox.showerror(APP_NAME, "Fix these first:\n\n" + "\n".join(probs))
            return
        p = filedialog.asksaveasfilename(defaultextension=".py", initialdir=str(pipeline_path.parent),
                                         initialfile="smiles2nmr_myrun.py", filetypes=[("Python", "*.py")])
        if not p:
            return
        if Path(p).resolve() == pipeline_path.resolve():
            if not messagebox.askyesno(APP_NAME, "This overwrites the pipeline file itself. A run that is "
                                                 "already going keeps its old settings. Continue?"):
                return
        write_py_copy(pipeline_path, current_settings(), Path(p))
        messagebox.showinfo(APP_NAME, f"Written:\n{p}\n\nOpen it in VS Code and press Run, or use it from "
                                      f"here: it behaves exactly like this window's settings.")

    b_py.configure(command=save_py)

    def save_as():
        p = filedialog.asksaveasfilename(defaultextension=".json", filetypes=[("Settings", "*.json")])
        if p:
            Path(p).write_text(json.dumps(current_settings(), indent=1), encoding="utf-8")

    def load_from():
        p = filedialog.askopenfilename(filetypes=[("Settings", "*.json")])
        if p:
            apply_to_window(json.loads(Path(p).read_text(encoding="utf-8")))

    def apply_to_window(s):
        molecules[:] = [dict(m) for m in s.get("molecules", molecules)]
        filling[0] = True
        for k in V:
            if k in s and k not in ("recipe", "conformer_method", "solvation"):
                V[k].set(str(s[k]))
        filling[0] = False
        if "recipe" in s:
            V["recipe"].set(RECIPE_LABEL.get(s["recipe"], RECIPES[-1][0]))
            for k in ("geometry", "nmr_method", "nmr_basis", "j_method", "j_basis"):
                if k in s:
                    V[k].set(str(s[k]))
        if "conformer_method" in s:
            V["conformer_method"].set(CONF_LABEL.get(s["conformer_method"], CONFORMER_METHODS[0][1]))
        for k in ("couplings", "step_report"):
            if k in s:
                B[k].set(bool(s[k]))
        if "nuclei" in s:
            for el, _ in NUCLEI:
                NUC[el].set(el in s["nuclei"])
        if "geometries" in s:
            filling[0] = True
            for grp, other, key in ((GEO_V, V["geo_other"], "geometries"), (NM_V, V["nm_other"], "nmr_methods"),
                                    (NB_V, V["nb_other"], "nmr_bases")):
                vals = s.get(key) or []
                for v, b in grp.items():
                    b.set(v in vals)
                other.set(", ".join(x for x in vals if x not in grp))
            filling[0] = False
            update_plan()
        if "experimental_text" in s:
            exp_box.delete("1.0", "end")
            exp_box.insert("1.0", s["experimental_text"])
            check_exp()
        if "excel" in s:
            B["excel"].set(bool(s["excel"]))
        if "solvation" in s:
            V["solvation"].set(s["solvation"])
        if "pdf" in s:
            B["pdf"].set(bool(s["pdf"]))
        for k, v in (s.get("props") or {}).items():
            if k in PB:
                PB[k].set(bool(v))
            elif k in ("tddft_method", "tddft_basis", "nroots"):
                V[k].set(str(v))
        refresh_tree(select=0)
        load_editor()

    # ---------------------------------------------------------------- running
    def recent_activity(wd: Path, names) -> float:
        """Seconds since any ORCA .out of these candidates last changed (inf if none)."""
        newest = 0.0
        for n in names:
            d = wd / n
            if d.is_dir():
                for out in d.glob("*/**/*.out"):
                    try:
                        newest = max(newest, out.stat().st_mtime)
                    except OSError:
                        pass
        return time.time() - newest if newest else float("inf")

    def launch(action: str, s=None, confirm=True):
        if run["proc"] and run["proc"].poll() is None:
            messagebox.showinfo(APP_NAME, "A run is already going from this window.")
            return
        if action == "selftest":
            if not Path(V["orca_path"].get().strip() or "-").is_file():
                messagebox.showerror(APP_NAME, "Set the ORCA program on tab 4 first.")
                return
        elif s is None:
            probs = validate(for_run=(action == "run"))
            errs = [m for l, m in probs if l == "err"]
            if errs:
                messagebox.showerror(APP_NAME, "Please fix these first:\n\n• " + "\n• ".join(errs))
                return
        else:
            probs = []
        s = dict(s) if s is not None else current_settings()
        mod_cfg_wd = s["working_dir"] or str(pipeline_path.parent / "smiles2nmr_work")
        wd = Path(mod_cfg_wd)
        if action == "selftest":
            if not messagebox.askokcancel(
                    APP_NAME, "Test setup\n\nRuns ethyl acetate in CDCl3 through every step with your ORCA at a "
                              "fast level (r2SCAN-3c // PBE0/pcSseg-1, J with pcJ-1, Raman, TD-DFT PBE0/def2-SVP), "
                              "using GOAT too if xtb is set up. Each step is checked: did ORCA finish, and can this "
                              "program read the output. Shifts are compared with the published values.\n\n"
                              f"Folder: {wd / '_setup_test'}\n{s['parallel_jobs']} ORCA jobs at a time, about 20 to "
                              "40 minutes. Your own candidates are not touched."):
                return
        if action == "run" and confirm:
            idle = recent_activity(wd, [m["name"] for m in s["molecules"]] +
                                   [f"{m['name']}_{x or 'gas'}" for m in s["molecules"]
                                    for x in [m["solvent"]] + list(m.get("more_solvents", []))])
            if idle < 180:
                if not messagebox.askyesno(
                        APP_NAME, f"ORCA output files of these candidates in\n{wd}\nchanged {idle:.0f} s ago.\n\n"
                                  f"If another run (e.g. from VS Code) is still working on them, starting here "
                                  f"too would make both runs write the same files. Use another working folder "
                                  f"or other names in that case.\n\nStart anyway?", icon="warning"):
                    return
            warns = [m for l, m in probs if l == "warn"]
            mols = ", ".join(m["name"] for m in s["molecules"])
            if not messagebox.askokcancel(
                    APP_NAME, f"Start the calculation?\n\nCandidates: {mols}\nLevel: "
                              f"{V['recipe'].get()}\nWorking folder: {wd}\n{s['parallel_jobs']} ORCA jobs at a time"
                    + ("\n\nNotes:\n• " + "\n• ".join(warns) if warns else "")):
                return
        try:
            wd.mkdir(parents=True, exist_ok=True)
        except OSError as e:
            messagebox.showerror(APP_NAME, f"The working folder cannot be created:\n{wd}\n\n{e}")
            return
        if s is None or confirm:
            save_last()
        try:
            exp_rows = parse_exp_text(s.get("experimental_text", ""))
        except ValueError:
            exp_rows = []
        if exp_rows and action == "run":
            ep = wd / "experimental_from_window.csv"
            write_exp_csv(exp_rows, ep)
            s["experimental_csv"] = str(ep)
        stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        logdir = wd / "gui_logs"
        logdir.mkdir(exist_ok=True)
        s["_action"] = action
        s["_pipeline"] = str(pipeline_path)
        sp_ = logdir / f"{action}_{stamp}_settings.json"
        sp_.write_text(json.dumps(s, indent=1), encoding="utf-8")
        lp = logdir / f"{action}_{stamp}.log"
        lp.write_text("", encoding="utf-8")
        stop = logdir / f"{action}_{stamp}.stop"
        cmd = ([sys.executable] if FROZEN else [sys.executable, str(Path(__file__).resolve())]) + \
              ["--worker", str(sp_), str(lp), str(stop)]
        kw = {}
        if os.name == "nt":
            kw["creationflags"] = 0x08000000            # CREATE_NO_WINDOW: no black console windows
        else:
            kw["start_new_session"] = True
        try:
            proc = subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                    stderr=subprocess.DEVNULL, cwd=str(pipeline_path.parent), **kw)
        except Exception as e:
            messagebox.showerror(APP_NAME, f"Could not start the pipeline:\n{e}")
            return
        run.update(proc=proc, log=lp, pos=0, buf="", stop=stop, ended=False, workdir=wd, action=action,
                   t0=time.time())
        logbox.delete("1.0", "end")
        for i in mt.get_children():
            mt.delete(i)
        for i in rt.get_children():
            rt.delete(i)
        pbar["value"] = 0
        log_line(f"{ {'run': 'Run', 'selftest': 'Setup test', 'report': 'Report'}.get(action, 'Job status')} started "
                 f"{datetime.datetime.now():%Y-%m-%d %H:%M}. Log file: {lp}", "head")
        b_start.configure(state="disabled")
        b_status.configure(state="disabled")
        b_test.configure(state="disabled")
        b_stop.configure(state="normal" if action in ("run", "selftest", "report") else "disabled", text="■  Stop")
        status.configure(text={"run": "Running...", "selftest": "Testing the setup...",
                               "report": "Writing the DP4+ ranking and client report..."}.get(action, "Counting jobs..."))
        if action in ("run", "selftest", "report"):
            nb.select(t4)
        poll()

    def show_progress(info):
        f_ = info["f"]
        pbar["value"] = min(99.99, 100 * f_)
        el = info["elapsed"]
        eta = f", about {mod._hms(el * (1 - f_) / f_)} left" if 0.03 < f_ < 1 else ""
        plabel.configure(text=f"{100 * f_:.0f} %   {mod._hms(el)} elapsed{eta}")
        status.configure(text=f"Running: {100 * f_:.0f} %, {len(info['running'])} ORCA job(s) busy")
        have = set(mt.get_children())
        for m in info["mols"]:
            iid = "m_" + m["name"]
            vals = (m["state"], m["stage"] if m["state"] == "running" else "", f"{m['done']}/{m['total']}"
                    if m["total"] else "", f"{100 * m['f']:.0f} %")
            name = m["name"]
            if "-reference_" in name:
                comp, solv = name.split("-reference_", 1)
                name = f"{comp} reference ({solv})"
            if iid in have:
                mt.item(iid, values=vals)
                have.discard(iid)
            else:
                mt.insert("", "end", iid=iid, text=name, values=vals)
        rt.delete(*rt.get_children())
        for r in info["running"]:
            idle = r["idle"]
            rt.insert("", "end", text=r["label"], values=(mod._hms(r["secs"]), r["activity"],
                                                          f"{mod._hms(idle)} ago" + ("  (stuck?)" if idle > 3600
                                                                                     else "")))

    def poll():
        if run["log"] is None:
            return
        try:
            with open(run["log"], "r", encoding="utf-8", errors="replace") as fh:
                fh.seek(run["pos"])
                chunk = fh.read()
                run["pos"] = fh.tell()
        except OSError:
            chunk = ""
        if chunk:
            data = run["buf"] + chunk
            lines = data.split("\n")
            run["buf"] = lines.pop()
            last_info = None
            for ln in lines:
                ln = ln.rstrip("\r")
                if ln.startswith(PROGRESS_TAG):
                    try:
                        last_info = json.loads(ln[len(PROGRESS_TAG):])
                    except ValueError:
                        pass
                elif ln.startswith(END_TAG):
                    run["rc"] = ln[len(END_TAG):].strip()
                else:
                    log_line(ln)
            if last_info:
                show_progress(last_info)
        alive = run["proc"] is not None and run["proc"].poll() is None
        if alive:
            root.after(700, poll)
            return
        if not run["ended"]:
            run["ended"] = True
            if run["buf"]:
                log_line(run["buf"])
                run["buf"] = ""
            rc = run.get("rc", "?")
            b_start.configure(state="normal")
            b_status.configure(state="normal")
            b_stop.configure(state="disabled", text="■  Stop")
            b_test.configure(state="normal")
            if run["action"] == "selftest":
                status.configure(text="Setup test finished: see the result window.")
                plabel.configure(text="Setup test finished")
                show_selftest(run["workdir"] / "_setup_test")
            elif run["action"] == "report":
                rp = run["workdir"] / "client_report.pdf"
                if rc == "0" and rp.is_file() and rp.stat().st_mtime >= run["t0"] - 5:
                    status.configure(text="Client report written.")
                    log_line(f"Client report: {rp}", "ok")
                    open_path(rp)
                else:
                    msg = ("No report: fill in experimental_input.xlsx first (see the log)" if rc == "0"
                           else "Report ended with problems: see the red lines in the log.")
                    status.configure(text=msg)
                    log_line(msg, "err")
            elif run["action"] == "run":
                ok = rc == "0"
                stopped = run["stop"] and run["stop"].exists()
                msg = ("Stopped. Finished jobs are kept; press Start run to continue." if stopped else
                       "Finished. Results are in each candidate's 'results' folder." if ok else
                       "Ended with problems: see the red lines in the log.")
                if ok:
                    pbar["value"] = 99.99      # exactly the maximum shows an empty bar in some Tk themes
                plabel.configure(text=msg if len(msg) < 50 else ("Finished" if ok else "Ended"))
                status.configure(text=msg)
                log_line(msg, "ok" if ok else "err")
                if ok or not stopped:
                    load_results()
                if ok and not queue_on[0]:
                    nb.select(t6)
                if queue_on[0]:
                    if stopped:
                        queue_on[0] = False
                        queue_save()
                        log_line("Queue paused because the run was stopped.", "warn")
                    else:
                        root.after(1500, queue_next)
            else:
                status.configure(text="Job status: see the log (tab 5).")
                nb.select(t4)

    def stop_run():
        p = run["proc"]
        if not p or p.poll() is not None:
            return
        if b_stop.cget("text").startswith("■"):
            if not messagebox.askyesno(APP_NAME, "Stop the run? Running ORCA jobs are ended; finished jobs are "
                                                 "kept and re-used when you start again."):
                return
            run["stop"].write_text("stop", encoding="utf-8")
            status.configure(text="Stopping... (ending the running ORCA jobs)")
            b_stop.configure(text="Force stop")
            log_line("Stop requested...", "warn")
        else:
            if os.name == "nt":
                subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL, creationflags=0x08000000)
            else:
                try:
                    os.killpg(p.pid, 9)
                except Exception:
                    p.kill()
            log_line("Force-stopped.", "err")

    def show_selftest(d: Path):
        f = d / "setup_test_report.json"
        if not f.is_file():
            messagebox.showerror(APP_NAME, "The setup test ended without a report. See the log on tab 5.")
            return
        checks = json.loads(f.read_text(encoding="utf-8"))["checks"]
        win = tk.Toplevel(root)
        win.title("Setup test result")
        set_app_icon(win)
        win.geometry("980x560")
        fails = [c for c in checks if c["state"] == "FAIL"]
        ttk.Label(win, text="All checks passed: this computer is ready." if not fails else
                  f"{len(fails)} check(s) failed. The details say what to look at.",
                  style="Ok.TLabel" if not fails else "Err.TLabel", font=("Segoe UI", 12, "bold")).pack(
            anchor="w", padx=10, pady=8)
        tv = ttk.Treeview(win, columns=("state", "detail"), height=20)
        tv.heading("#0", text="Check")
        tv.heading("state", text="Result")
        tv.heading("detail", text="Details")
        tv.column("#0", width=300)
        tv.column("state", width=70, anchor="center")
        tv.column("detail", width=580)
        tv.tag_configure("FAIL", foreground="#b00020")
        tv.tag_configure("WARN", foreground="#a15c00")
        tv.tag_configure("PASS", foreground="#1b6e20")
        for c in checks:
            tv.insert("", "end", text=c["name"], values=(c["state"], c["detail"]), tags=(c["state"],))
        tv.pack(fill="both", expand=True, padx=10)
        bf = ttk.Frame(win)
        bf.pack(fill="x", padx=10, pady=8)
        ttk.Button(bf, text="Open the test folder", command=lambda: open_path(d)).pack(side="left")
        ttk.Button(bf, text="Open report.txt", command=lambda: open_path(d / "setup_test_report.txt")).pack(
            side="left", padx=6)
        ttk.Label(bf, text="WARN on the shifts is normal at this fast level; FAIL means a step needs attention.",
                  style="Hint.TLabel").pack(side="left", padx=8)

    b_start.configure(command=lambda: launch("run"))
    b_test.configure(command=lambda: launch("selftest"))
    b_status.configure(command=lambda: launch("status"))
    b_stop.configure(command=stop_run)

    def on_close():
        save_last()
        p = run["proc"]
        if p and p.poll() is None and run.get("action") == "run":
            ans = messagebox.askyesnocancel(
                APP_NAME, "A run is still going.\n\nYes = stop it and close.\nNo = close this window and let "
                          "the run carry on in the background (its log is in the working folder, gui_logs).\n"
                          "Cancel = keep the window open.")
            if ans is None:
                return
            if ans:
                run["stop"].write_text("stop", encoding="utf-8")
        root.destroy()

    root.protocol("WM_DELETE_WINDOW", on_close)
    queue_save()

    # ---------------------------------------------------------------- start
    refresh_tree(select=0)
    load_editor()
    update_plan()
    basis_guard()
    check_paths()
    check_mem()
    root.mainloop()


def main() -> int:
    if len(sys.argv) >= 3 and sys.argv[1] == "--fetch-xtb":       # used by build_windows_exe.bat
        try:
            fetch_xtb(Path(sys.argv[2]))
            return 0
        except Exception as e:
            print(f"Could not get xtb: {e}")
            return 1
    if len(sys.argv) >= 5 and sys.argv[1] == "--worker":
        return worker(sys.argv[2], sys.argv[3], sys.argv[4])
    try:
        run_gui()
    except Exception:
        # write the error where it can be found (the .exe has no console)
        msg = traceback.format_exc()
        try:
            SETTINGS_DIR.mkdir(parents=True, exist_ok=True)
            (SETTINGS_DIR / "crash_log.txt").write_text(msg, encoding="utf-8")
        except Exception:
            pass
        try:
            sys.__stderr__ and sys.__stderr__.write(msg)
        except Exception:
            pass
        try:
            import tkinter as tk
            from tkinter import messagebox
            r = tk.Tk()
            r.withdraw()
            messagebox.showerror(APP_NAME, "The program stopped with an error:\n\n" + msg[-1500:] +
                                 f"\n\n(saved in {SETTINGS_DIR / 'crash_log.txt'})")
        except Exception:
            pass
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
