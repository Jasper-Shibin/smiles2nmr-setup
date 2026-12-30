"""
smiles2nmr_vscode.py  -  SMILES -> Boltzmann-averaged 1H/13C shifts and 1H-1H couplings with ORCA 6
=====================================================================================================

ONE FILE. Edit the USER SETTINGS block below, then press Run in VS Code (or: python smiles2nmr_vscode.py).

What it does, for every candidate SMILES:
  1. SMILES -> 3D structure (RDKit)
  2. conformer search (ORCA GOAT with xtb, or RDKit/MMFF if you have no xtb)
  3. DFT optimisation + frequencies of every conformer (free energies for the Boltzmann weights)
  4. NMR shieldings of every conformer inside the energy window
  5. 1H-1H spin-spin couplings of the same conformers (optional)
  6. TMS computed at the same level in the same solvent (or your own TMS sigma / scaling factors)
  7. Boltzmann averaging, equivalent-nuclei averaging (diastereotopic H kept separate, CH3 averaged)
  8. Results: structures labelled with shifts (PNG + SVG), shift and coupling tables, a text report,
     side-by-side picture of all candidates. Optional: comparison with experiment + DP4+ input file.
  9. DP4+ ranking: an extra NMR job per conformer at the DP4+ level, an Excel sheet for your experimental shifts
     (experimental_input.xlsx), then ACTION = "report" gives the probabilities and client_report.pdf.
 10. Measured spectra (optional, MEASURED_SPECTRA): reads your 1H / 13C JCAMP-DX files (.dx from Bruker TopSpin
     and others), picks the peaks, matches them to every candidate, gives errors + DP4 and draws your spectrum
     under the simulated ones.

Rerunning is safe: every ORCA job that already ended with "ORCA TERMINATED NORMALLY" is reused, so
after a crash or a reboot just press Run again.

------------------------------------------------------------------------------------------------
ONE-TIME SETUP (in the VS Code terminal, with the same Python that VS Code uses):

    pip install rdkit numpy pillow openpyxl matplotlib

  * rdkit   - SMILES, 3D structures, symmetry, drawings
  * numpy   - numbers
  * pillow  - the combined candidates_*.png picture
  * openpyxl, matplotlib - the Excel sheet for experimental shifts, PDF reports and spectra pictures
  (that is all; no YAML, no command-line arguments)

ORCA: set ORCA_PATH below to the full path of orca.exe. No MPI is needed: every ORCA job runs on one
      core (no %pal block), and the speed-up comes from running MAX_PARALLEL_JOBS jobs at the same time.
xtb:  the GOAT conformer search calls xtb. Download xtb 6.7.1 or newer
      (github.com/grimme-lab/xtb/releases), copy bin\\xtb.exe into the ORCA folder and rename it
      otool_xtb.exe. No xtb? Set CONFORMERS["method"] = "rdkit".
------------------------------------------------------------------------------------------------
"""

# =================================================================================================
#  USER SETTINGS
# =================================================================================================

# ---- Working directory --------------------------------------------------------------------------
# Every job folder, output, picture and report goes here (one sub-folder per molecule).
# Give a full Windows path; it is created if it does not exist. It does not depend on the folder
# VS Code was started from. Empty r"" = a folder "smiles2nmr_work" next to this script.
WORKING_DIR = r"F:\ORCA\smiles2nmr_work"

# What to do when you press Run:
#   "run"      - run or resume the whole pipeline
#   "status"   - count finished / unfinished ORCA jobs, change nothing
#   "parse"    - show what this script reads from one ORCA .out file (set PARSE_FILE). Do this once
#                on a real NMR output and a real coupling output to check the parsers.
#   "presets"  - list the level-of-theory presets
#   "report"   - after you typed your experimental shifts into experimental_input.xlsx: DP4+ ranking and
#                client_report.pdf from the finished jobs (no ORCA job is started)
#   "selftest" - setup test: runs ethyl acetate through every step with your ORCA at a fast level and prints
#                PASS / FAIL for each step (WORKING_DIR\_setup_test\setup_test_report.txt). 20-40 minutes.
ACTION = "run"
PARSE_FILE = r""            # e.g. r"F:\ORCA\smiles2nmr_work\Isomer-A\4_NMR\c001\nmr.out"

# Candidate structures (2-4 is typical). name: SMILES   or   name: {"smiles": ..., "solvent": ...,
# "charge": ..., "multiplicity": ...}. Names become folder names, so no spaces or special characters.
# Heavy-atom number = position of the atom in the SMILES (see results\<name>_atom_numbers.png).
MOLECULES = {
    "Isomer-A": {"smiles": "C[C@H](O)[C@@H](C)c1ccccc1", "solvent": "chloroform"},
    "Isomer-B": {"smiles": "C[C@H](O)[C@H](C)c1ccccc1", "solvent": "chloroform"},
    # "other_sample": {"smiles": "CCOC(C)=O", "solvent": "dmso"},
}

ORCA_PATH = r"C:\ORCA_6.1.1\orca.exe"

# ---- How many ORCA jobs run at the same time ---------------------------------------------------
# Each ORCA job is serial (1 core, no MPI). This many jobs run side by side, across all molecules
# and all stages (GOAT, optimisation, NMR, couplings). Keep it at or below your number of CPU cores,
# and MAX_PARALLEL_JOBS x MAXCORE below about 75 % of your RAM.
MAX_PARALLEL_JOBS = 4

# ---- Progress display and watching running jobs ------------------------------------------------
# SHOW_PROGRESS_BAR: a live line at the bottom of the terminal, redrawn every few seconds:
#   [#########-----------]  45%  1h12m elapsed, ~1h30m left | Isomer-A Optimization 12/20 | Isomer-B NMR 3/9 | 4 ORCA job(s) running
# Every STATUS_EVERY_MINUTES a fuller update is printed: a bar per molecule and stage, and for each
# running ORCA job what it is doing now (SCF, optimisation cycle n, frequencies, NMR ...), how long
# it has run, when its output last changed, and how much RAM is free. A job whose folder has not changed for
# STALL_WARNING_MINUTES gets a warning. STALL_KILL_MINUTES > 0 stops such a job (it is marked
# failed and the run carries on); 0 = never stop jobs automatically. Big molecules on one core can
# spend a long time in one step (e.g. the frequency part), so do not set the kill time too short.
SHOW_PROGRESS_BAR = True
STATUS_EVERY_MINUTES = 5
STALL_WARNING_MINUTES = 60
STALL_KILL_MINUTES = 0

MAXCORE = 3000              # MB of memory for each ORCA job (%maxcore)

SOLVENT = "chloroform"      # default when a molecule gives none. "" = gas phase.
                            # Used as CPCM(...) (or SMD(...)) for DFT and ALPB(...) for GOAT.
                            # A molecule can also give a LIST of solvents, e.g. "solvent": ["chloroform", "dmso"]:
                            # it is then calculated once per solvent, as <name>_<solvent> (e.g. Isomer-A_dmso).
SOLVATION = "cpcm"          # cpcm | smd   (SMD adds non-electrostatic terms; mostly changes the energies)
SOLVENT_XTB = None          # None = same as SOLVENT. Set this if xtb spells the solvent differently.
CHARGE = None               # None = formal charge from the SMILES
MULTIPLICITY = 1
TEMPERATURE = 298.15        # K, for Boltzmann weights

# Level-of-theory preset. None = use the OPT / NMR / COUPLINGS settings below exactly as written.
# A preset REPLACES the method/basis settings it lists (ACTION = "presets" shows them):
#   "pcsseg2"   r2SCAN-3c // PBE0/pcSseg-2              (default level, H-Kr)
#   "fast"      r2SCAN-3c // PBE0/pcSseg-1              (screening)
#   "censo"     r2SCAN-3c // PBE0-D4/def2-TZVP          (H-Rn)
#   "dp4plus"   B3LYP/6-31G(d) // mPW1PW91/6-31+G(d,p)  (the DP4+ level)
#   "cheshire"  B3LYP/6-31+G(d,p) // mPW1PW91/6-311+G(2d,p) + CHESHIRE CHCl3 scaling
#   "heavy-x2c" iodine etc.: PBE0 X2C / x2c-TZVPall-s on all atoms
#   "heavy-ecp" iodine etc.: pcSseg-2 on H-Kr, def2-TZVP + def2-ECP on heavier atoms
PRESET = None

# Benchmarking: several geometry levels and/or several NMR levels in one run. Every combination is run for
# every molecule and solvent, in folders
#   WORKING_DIR\<molecule>\<solvent>\<geometry level>\          conformers, optimisations, J couplings
#   WORKING_DIR\<molecule>\<solvent>\<geometry level>\NMR_<level>\  NMR jobs and results of that NMR level
# so all NMR levels re-use the same optimised geometries. The reference compounds (TMS ...) get the same
# tree, and benchmark.csv compares all combinations (with EXPERIMENTAL_CSV: errors per level).
# Levels are written "method / basis" ("r2SCAN-3c" for composite methods). Empty lists = no benchmark:
# OPT and NMR below are used and the folders stay WORKING_DIR\<molecule>\... as before.
LEVELS = {
    "opt": [],                  # e.g. ["r2SCAN-3c", "B3LYP D3BJ / def2-SVP"]
    "nmr": [],                  # e.g. ["PBE0 / pcSseg-2", "mPW1PW / 6-311+G(2d,p)", "PBE0 / pcSseg-1"]
}

# Optional experimental data -> comparison tables, MAE/RMSD, and dp4plus_input.csv.
# CSV with header  nucleus,atoms,shift[,label]   atoms = 0-based numbers separated by spaces,
# or H@<i> = all H on heavy atom i. One file, shared by all candidates. None = skip.
EXPERIMENTAL_CSV = None     # e.g. r"F:\ORCA\...\exp.csv"

# ---- Stage settings (used as written when PRESET = None) ---------------------------------------
CONFORMERS = {
    "method": "goat",           # goat (ORCA GOAT + xtb) | rdkit (ETKDG + MMFF, no xtb needed)
    "goat_keywords": "XTB GOAT",
    "goat_block": "MAXEN 6.0",  # extra lines inside %goat ... end ("" for none)
    "max_conformers": 30,       # lowest-N conformers go on to DFT
    "rdkit_num_confs": 300,
    "rdkit_prune_rms": 0.5,
    "rdkit_window": 6.0,        # kcal/mol (MMFF) for the rdkit method
    "seed": 42,
}

# ---- Stereoisomers ------------------------------------------------------------------------------
# Every stereoisomer is its own candidate; conformers are only averaged within one stereoisomer.
# unspecified  "stop"   = a SMILES with a stereocentre or C=C whose configuration is not written (@/@@, / \)
#                         stops the run with a message (otherwise RDKit would mix all stereoisomers in one
#                         conformer set). "expand" = calculate every stereoisomer instead, one of each
#                         mirror-image pair (NMR cannot tell enantiomers apart), named <name>_<configuration>,
#                         e.g. Cpd_1R_3S, Cpd_cis-1-4 (atom numbers = position in the SMILES, relative R*/S*).
# check        drop (and log) any GOAT / RDKit conformer or optimised structure whose configuration no longer
#              matches its SMILES.
# freeze_cistrans / freeze_amides: GOAT keeps C=C outside rings / amide bonds cis or trans as built (ORCA
#              manual, GOAT section: they are not frozen by default). Tertiary amide rotamers that give two
#              signal sets are better given as two candidates with freeze_amides = True.
STEREO = {
    "unspecified": "stop",      # stop | expand
    "max_isomers": 16,          # expand: refuse more than this many (per mirror-image pair)
    "check": True,
    "freeze_cistrans": True,
    "freeze_amides": False,
}

OPT = {                         # geometry + free energy for each conformer
    "method": "r2SCAN-3c",      # functional, or composite method (r2SCAN-3c, B97-3c ...)
    "basis": "",                # leave empty for composite "-3c" methods
    "aux": "",                  # e.g. "RIJCOSX AutoAux" or "def2/J RIJCOSX"
    "keywords": "Opt Freq TightSCF",
    "extra": "",                # extra input lines (blocks)
    "energy": "gibbs",          # gibbs | electronic  (energy used for weights)
    "window": 3.0,              # kcal/mol; conformers above this are dropped before NMR
    "dedup_energy": 0.1,        # kcal/mol
    "dedup_rmsd": 0.25,         # Angstrom, heavy atoms after alignment
    "skip_failed": True,        # drop conformers whose optimisation did not finish
    "element_basis": {},        # per-element basis, e.g. {"I": "def2-TZVP"}
    "element_ecp": {},          # per-element ECP,   e.g. {"I": "def2-ECP"}
}

NMR = {                         # 1H/13C shieldings
    "method": "PBE0",
    "basis": "pcSseg-2",
    "aux": "AutoAux RIJCOSX",
    "keywords": "TightSCF NMR",
    "nuclei": ["H", "C"],       # any of H C F P N Si. Each is referenced to its usual standard, computed
                                # at the same level in the same solvent: TMS (1H 13C 29Si), CFCl3 (19F),
                                # nitromethane (15N, nitromethane scale) and PH3 (31P, put on the 85 % H3PO4
                                # scale with delta(PH3) = -266.1 ppm). Only nuclei present in a molecule are
                                # requested from ORCA, so adding F does not re-run molecules without F.
    "extra": "",
    "element_basis": {},        # e.g. {"I": "x2c-TZVPall-s"} or {"*heavy": "def2-TZVP"} (= every atom beyond Kr)
    "element_ecp": {},          # e.g. {"*heavy": "def2-ECP"}
}

COUPLINGS = {                   # 1H-1H J couplings
    "enabled": True,
    "method": "PBE0",
    "basis": "pcJ-1",           # Jensen pcJ-n covers H-Ar; use element_basis for heavier atoms
    "aux": "AutoAux RIJCOSX",
    "keywords": "TightSCF",
    "nuclei": ["H"],            # ["H", "C"] adds JCH (more expensive)
    "terms": "ssfc",            # ssfc = Fermi contact only (dominant for JHH); ssall = all four terms
    "r_thresh": 5.0,            # Angstrom; pairs further apart are skipped
    "scale": 1.0,               # multiply all J by this
    "extra": "",
    "element_basis": {},
    "element_ecp": {},
    "min_report": 0.5,          # Hz; smaller |J| are left out of the 1H list
}

AVERAGING = {
    "equivalence": "stereo",    # stereo: diastereotopic H separate, CH3 averaged
                                # topological: also averages diastereotopic | methyl | none
    "groups": [],               # extra groups of 0-based atom numbers to average, e.g. [[12, 13]]
}

REFERENCE = {
    "tms_sigma": {},            # e.g. {"H": 31.75, "C": 187.9}. Empty = TMS computed once per solvent
    "scaling": {},              # e.g. {"H": {"slope": -1.0823, "intercept": 31.8486}} (valid only for its level!)
}

HEAVY_ATOMS = {
    # Atoms next to these get a HALA flag: scalar calculations miss their spin-orbit shift.
    "hala_elements": ["Br", "I", "At", "Se", "Te", "Sn", "Pb", "Bi", "Hg", "Sb", "Tl"],
    "exclude_from_stats": ["alpha"],   # alpha = bonded to the heavy atom; beta = two bonds away
}

VALIDATE_BASIS = True           # stop before any ORCA job if a basis has no functions for an element

# Detailed step-by-step report for every molecule (results\step_report.md) and for the whole run
# (WORKING_DIR\run_report.md): settings, ORCA input lines, every job's status and run time, conformers
# kept or dropped and why, energies, Boltzmann weights, TMS values, and the final shifts.
# Set to False, or comment the line out, to skip it.
WRITE_STEP_REPORT = True

# Simulated spectra (needs: pip install matplotlib). 1H: first-order multiplets from the computed J values
# (strong coupling / roofing is not simulated), Lorentzian lines. 13C: proton-decoupled. With experimental
# data the experimental shifts are drawn as sticks pointing down under the simulated spectrum.
SPECTRA = {"enabled": True, "mhz": 400.0, "linewidth_hz": 1.0, "c13_linewidth_ppm": 0.08}

# Measured spectra to compare with (optional): JCAMP-DX files (.dx / .jdx) of your 1H and/or 13C spectrum.
# Bruker TopSpin: type tojdx in the command line and save the processed spectrum (not the FID); MestReNova,
# ACD and JEOL Delta can also export JCAMP-DX. The file is read (all JCAMP compressions), its peaks are picked,
# solvent / water / TMS peaks are left out, and the rest are matched to each candidate's computed shifts
# (automatic assignment in order of shift; 1H lines are grouped into multiplets and integrated). You get
#   <name>\results\spectrum_match.csv   each computed shift, the measured peak it was matched to, the error
#   WORKING_DIR\spectrum_match.csv      MAE per candidate + DP4 probability from the automatic assignment
#   the spectrum pictures with your measured spectrum drawn under the simulated one.
# CHECK the automatic assignment in spectrum_match.csv; for a final answer type the assigned shifts into
# EXPERIMENTAL_CSV / experimental_input.xlsx. ACTION = "report" redoes the comparison without starting ORCA.
MEASURED_SPECTRA = {
    "1H": r"",                  # e.g. r"F:\NMR\sample1\1H.dx"   ("" = none)
    "13C": r"",                 # e.g. r"F:\NMR\sample1\13C.dx"
    "solvent": "",              # compare only candidates computed in this solvent ("" = all of them)
    "peak_threshold": 0.01,     # ignore peaks smaller than this fraction of the tallest peak
    "multiplet_gap_hz": 20.0,   # 1H lines closer than this belong to one multiplet
    "mhz": None,                # only needed if the file does not give the spectrometer frequency
}

# One Excel workbook with every table of the run (WORKING_DIR\results_all.xlsx; needs: pip install openpyxl)
EXCEL_EXPORT = True

# DP4 probabilities (Smith & Goodman, J. Am. Chem. Soc. 2010, 132, 12946) are worked out automatically when
# EXPERIMENTAL_CSV is given and 2 or more candidates share a solvent: linearly scaled shifts, Student-t error
# model (13C: sigma 2.306 ppm, nu 11.38; 1H: sigma 0.185 ppm, nu 14.18). For DP4+ use dp4plus_input.csv with
# the official DP4+ Excel sheet (its parameters depend on the level of theory).
DP4 = {"C": (2.306, 11.38), "H": (0.185, 14.18)}

# ---- Stage 3: more properties of the same conformers ---------------------------------------------
# ir      IR spectrum from the Freq part of the optimisations: no extra ORCA jobs.
# raman   Raman spectrum: one extra Freq job per kept conformer at the geometry level with the
#         polarisability (%elprop Polar 1). ORCA 6.1 does this analytically; slower than the optimisation.
# uv_ecd  UV-Vis and ECD by TD-DFT: one extra job per kept conformer at the level below (nroots states).
#         ECD distinguishes enantiomers / diastereomers; it is zero for achiral molecules.
# orbitals  HOMO/LUMO energies and gap, dipole moment, Mulliken and Loewdin charges, read from the NMR jobs
#         (no extra jobs). With Multiwfn (free, http://sobereva.com/multiwfn/) the window can open orbitals.
# All spectra are Boltzmann-weighted over the same conformers as the NMR shifts.
# esp_map  electrostatic potential mapped on the electron-density surface (red = electron-rich, blue =
#         electron-poor), for the most populated conformer of each candidate at the NMR level. No new ORCA job:
#         ORCA's orca_plot (next to orca.exe) reads 4_NMR\<conf>\nmr.gbw. A few minutes per molecule
#         (esp_grid points per side; 80 is fine, 100 for publication). esp_iso = density of the surface (a.u.).
#         Turn it on and press Run again after a finished run: the finished ORCA jobs are re-used.
PROPERTIES = {
    "ir": True, "ir_scale": 1.0, "ir_fwhm": 20.0,          # scale factor for frequencies; line width cm-1
    "raman": False,
    "uv_ecd": False, "tddft_method": "CAM-B3LYP", "tddft_basis": "def2-TZVP", "nroots": 20,
    "uv_sigma_ev": 0.25,                                     # Gaussian half-width (1/e) of UV/ECD bands, eV
    "orbitals": True,
    "esp_map": False, "esp_grid": 80, "esp_iso": 0.001,
}

# One PDF with everything (WORKING_DIR\report.pdf): settings, tables, structures and all pictures.
PDF_REPORT = True

# ---- DP4+ ranking, Excel sheet for experimental shifts, client report ---------------------------
# DP4+ (Grimblat, Zanardi, Sarotti, J. Org. Chem. 2015, 80, 12526) ranks the candidates against your measured
# 1H/13C shifts. Its statistics were fitted at fixed levels of theory, so the ranking uses one extra NMR job per
# kept conformer at the recommended DP4+ level, PCM/mPW1PW91/6-31+G(d,p), on the geometries you already have
# (plus TMS at the same level). Your normal NMR level is still used for the labelled structures.
#   1. Press Run: when the shifts are done, WORKING_DIR\experimental_input.xlsx is written. It has one row per
#      carbon and per proton position, the calculated shifts of every candidate, and an empty yellow column.
#   2. Type your experimental shifts into the yellow column (leave unknown ones empty), save, close Excel.
#   3. Set ACTION = "report" and press Run: no ORCA job is started; you get the DP4+ ranking and
#      WORKING_DIR\client_report.pdf (a short report for people without a computational background).
# Values you typed are kept when the sheet is written again.
DP4PLUS = {
    "enabled": True,
    "nmr_level": "mPW1PW / 6-31+G(d,p)",   # must stay one of the DP4+ levels; this is the recommended one
    "nuclei": "H+C",            # which shifts rank the candidates: "H+C", "H" (1H only, 13C ignored) or "C"
}
EXPERIMENTAL_XLSX = r""        # "" = WORKING_DIR\experimental_input.xlsx
CLIENT_REPORT = {
    "enabled": True,
    "title": "Structure confirmation report",
    "sample": "",               # e.g. "Compound 7, batch 2"
    "prepared_by": "",          # e.g. "Shibin Jasper, Christ University"
    "client": "",               # e.g. "for: ACME Pharma"
    "technical_appendix": True, # page with the DP4+ numbers, methods and references (False = 2 pages only)
    "method_pages": True,       # 2 pages: each step, why it is done, its reference, and why the winner wins
}

# =================================================================================================
#  END OF USER SETTINGS - nothing below needs editing
# =================================================================================================

import copy
import csv
import datetime
import json
import re
import subprocess
import sys
import threading
import time
import traceback
import os
import signal
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

try:
    import numpy as np
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, Draw
    from rdkit.Chem.Draw import rdMolDraw2D
except ImportError as _e:
    print(f"Missing package ({_e}). In the VS Code terminal run:\n    pip install rdkit numpy pillow")
    sys.exit(1)

RDLogger.DisableLog("rdApp.warning")

HARTREE_KCAL = 627.509474
R_KCAL = 1.987204259e-3
NORMAL_END = "ORCA TERMINATED NORMALLY"
TMS_SMILES = "C[Si](C)(C)C"
# nucleus -> (reference compound, its SMILES, its shift on the usual experimental scale in ppm)
REF_COMPOUNDS = {
    "H": ("TMS", TMS_SMILES, 0.0), "C": ("TMS", TMS_SMILES, 0.0), "Si": ("TMS", TMS_SMILES, 0.0),
    "F": ("CFCl3", "FC(Cl)(Cl)Cl", 0.0),
    "N": ("CH3NO2", "C[N+](=O)[O-]", 0.0),       # nitromethane scale (liquid NH3 scale: add 380.5 ppm)
    "P": ("PH3", "P", -266.1),                   # secondary reference; delta(PH3) vs 85 % H3PO4
}
ISOTOPE = {"H": "1H", "C": "13C", "F": "19F", "P": "31P", "N": "15N", "Si": "29Si"}
# folder names inside WORKING_DIR\<molecule>\ (old names from earlier versions are renamed on start)
DIR_SETUP, DIR_CONF, DIR_OPT, DIR_NMR, DIR_J = ("1_Setup", "2_Conformer_search", "3_Optimization", "4_NMR",
                                                "5_J_coupling")
_OLD_DIRS = {"00_setup": DIR_SETUP, "01_conf": DIR_CONF, "02_opt": DIR_OPT, "03_nmr": DIR_NMR, "04_j": DIR_J}
JOB_LABEL = {"goat": "Conformer search", "opt": "Optimization", "nmr": "NMR", "j": "J-coupling"}
STAGES = ("setup", "conformers", "opt", "nmr", "couplings")

_LOG_LOCK = threading.Lock()
_ORCA_SLOTS = threading.BoundedSemaphore(1)


_BAR = {"text": "", "shown": 0}   # the live progress line at the bottom of the terminal


def _bar_clear() -> None:
    if _BAR["shown"]:
        sys.stdout.write("\r" + " " * _BAR["shown"] + "\r")
        _BAR["shown"] = 0


def _bar_draw() -> None:
    if _BAR["text"]:
        import shutil
        width = max(20, shutil.get_terminal_size((120, 20)).columns - 1)
        t = _BAR["text"][:width]
        sys.stdout.write("\r" + t)
        _BAR["shown"] = len(t)
    sys.stdout.flush()


def log(msg: str = "") -> None:
    """Print a message above the live progress line."""
    with _LOG_LOCK:
        _bar_clear()
        print(msg)
        _bar_draw()


# ================================================================================ presets
_CHESHIRE_CHCL3 = {"H": {"slope": -1.0823, "intercept": 31.8486},
                   "C": {"slope": -1.0448, "intercept": 186.0596}}

PRESETS = {
    "pcsseg2": {
        "about": "Default. r2SCAN-3c geometries + PBE0/pcSseg-2 shieldings (H-Kr only).",
        "settings": {
            "opt": {"method": "r2SCAN-3c", "basis": "", "aux": ""},
            "nmr": {"method": "PBE0", "basis": "pcSseg-2", "aux": "AutoAux RIJCOSX"},
        },
    },
    "fast": {
        "about": "Screening many candidates: r2SCAN-3c + PBE0/pcSseg-1 (double-zeta shielding basis).",
        "settings": {
            "opt": {"method": "r2SCAN-3c", "basis": "", "aux": ""},
            "nmr": {"method": "PBE0", "basis": "pcSseg-1", "aux": "AutoAux RIJCOSX"},
        },
    },
    "censo": {
        "about": "CENSO defaults: r2SCAN-3c geometries + PBE0-D4/def2-TZVP shieldings (H-Rn via def2-ECP).",
        "settings": {
            "opt": {"method": "r2SCAN-3c", "basis": "", "aux": ""},
            "nmr": {"method": "PBE0 D4", "basis": "def2-TZVP", "aux": "def2/J RIJCOSX"},
        },
    },
    "dp4plus": {
        "about": "DP4+ recommended level: mPW1PW91/6-31+G(d,p) CPCM // B3LYP/6-31G(d).",
        "settings": {
            "opt": {"method": "B3LYP", "basis": "6-31G(d)", "aux": "RIJCOSX AutoAux"},
            "nmr": {"method": "mPW1PW", "basis": "6-31+G(d,p)", "aux": "RIJCOSX AutoAux"},
        },
    },
    "cheshire": {
        "about": "CHESHIRE: mPW1PW91/6-311+G(2d,p) // B3LYP/6-31+G(d,p), with CHESHIRE chloroform scaling.",
        "settings": {
            "opt": {"method": "B3LYP", "basis": "6-31+G(d,p)", "aux": "RIJCOSX AutoAux"},
            "nmr": {"method": "mPW1PW", "basis": "6-311+G(2d,p)", "aux": "RIJCOSX AutoAux"},
            "reference": {"scaling": _CHESHIRE_CHCL3},
        },
        "scaling_solvent": "chloroform",
    },
    "heavy-x2c": {
        "about": "Iodine/heavy atoms, all-electron scalar X2C: PBE0/x2c-TZVPall-s on every atom.",
        "settings": {
            "opt": {"method": "r2SCAN-3c", "basis": "", "aux": ""},
            "nmr": {"method": "PBE0 X2C", "basis": "x2c-TZVPall-s", "aux": "AutoAux RIJCOSX",
                    "extra": "%rel\n  PictureChange 1\nend"},
            "couplings": {"method": "PBE0 X2C", "basis": "pcJ-1", "extra": "%rel\n  PictureChange 1\nend",
                          "element_basis": {"Br": "x2c-TZVPall-s", "Se": "x2c-TZVPall-s",
                                            "*heavy": "x2c-TZVPall-s"}},
        },
    },
    "heavy-ecp": {
        "about": "Iodine/heavy atoms, cheaper: pcSseg-2 on H-Kr, def2-TZVP + def2-ECP on heavier atoms.",
        "settings": {
            "opt": {"method": "r2SCAN-3c", "basis": "", "aux": ""},
            "nmr": {"method": "PBE0", "basis": "pcSseg-2", "aux": "AutoAux RIJCOSX",
                    "element_basis": {"*heavy": "def2-TZVP"}, "element_ecp": {"*heavy": "def2-ECP"}},
            "couplings": {"element_basis": {"Br": "def2-TZVP", "Se": "def2-TZVP", "*heavy": "def2-TZVP"},
                          "element_ecp": {"*heavy": "def2-ECP"}},
        },
    },
}


# ================================================================================ benchmark levels
SHARED_DIRS = {"1_Setup", "2_Conformer_search", "3_Optimization", "5_J_coupling"}


def level_aux(basis: str) -> str:
    b = basis.strip().lower()
    if not b:
        return ""
    return "def2/J RIJCOSX" if b.startswith(("def2", "ma-def2")) else "AutoAux RIJCOSX"


def split_level(text: str):
    if "/" in text:
        m, b = text.split("/", 1)
        return m.strip(), b.strip()
    return text.strip(), ""


def level_slug(text: str) -> str:
    """'B3LYP D3BJ / def2-SVP' -> 'B3LYP-D3BJ_def2-SVP';  'mPW1PW / 6-311+G(2d,p)' -> 'mPW1PW_6-311+G2dp'"""
    m, b = split_level(text)
    clean = lambda t: re.sub(r"[^A-Za-z0-9+.-]", "", t.replace(" ", "-").replace("*", "s"))
    return clean(m) + ("_" + clean(b) if b else "")


def benchmark_mode(cfg) -> bool:
    lv = cfg.get("levels") or {}
    return len(lv.get("opt") or []) > 1 or len(lv.get("nmr") or []) > 1 or \
        (bool(lv.get("opt")) and bool(lv.get("nmr")) and bool(lv.get("force")))


def combinations(cfg) -> list:
    """Every molecule x level combination: dicts with name (folder of its NMR results, relative to WORKING_DIR),
    shared (folder of conformers/optimisations/J), spec, cfg, group (molecules compared with each other)."""
    out = []
    if not benchmark_mode(cfg):
        for n, spec in cfg["molecules"].items():
            out.append({"name": n, "shared": n, "spec": spec, "cfg": cfg, "group": (_solvent_of(cfg, spec), ""),
                        "level": ""})
        return out
    lv = cfg["levels"]
    opts = lv.get("opt") or [cfg["opt"]["method"] + (" / " + cfg["opt"]["basis"] if cfg["opt"]["basis"] else "")]
    nmrs = lv.get("nmr") or [cfg["nmr"]["method"] + (" / " + cfg["nmr"]["basis"] if cfg["nmr"]["basis"] else "")]
    for n, spec in cfg["base_molecules"].items():
        solvs = spec.get("solvent", cfg["solvent"]) if isinstance(spec, dict) else cfg["solvent"]
        solvs = list(solvs) if isinstance(solvs, (list, tuple)) else [solvs]
        for sv in solvs:
            one = dict(spec, solvent=sv) if isinstance(spec, dict) else {"smiles": spec, "solvent": sv}
            if isinstance(one.get("solvent_xtb"), dict):
                one["solvent_xtb"] = one["solvent_xtb"].get(sv, sv)
            for o in opts:
                for nm in nmrs:
                    c = copy.deepcopy(cfg)
                    om, ob = split_level(o)
                    c["opt"].update(method=om, basis=ob, aux=level_aux(ob))
                    nm_m, nm_b = split_level(nm)
                    c["nmr"].update(method=nm_m, basis=nm_b, aux=level_aux(nm_b))
                    shared = f"{n}/{sv or 'gas'}/{level_slug(o)}"
                    lvl = f"{level_slug(o)} // {level_slug(nm)}"
                    out.append({"name": f"{shared}/NMR_{level_slug(nm)}", "shared": shared, "spec": one, "cfg": c,
                                "group": (sv or "", lvl), "level": lvl, "molecule": n, "opt_level": o,
                                "nmr_level": nm})
    return out


# ================================================================================ configuration
def _merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict) and k != "molecules":
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


def _measured_cfg(here: Path) -> dict:
    ms = copy.deepcopy(globals().get("MEASURED_SPECTRA") or {})
    for nuc in ("1H", "13C"):
        f = (ms.get(nuc) or "").strip()
        if f:
            p = Path(f).expanduser()
            ms[nuc] = str(p if p.is_absolute() else here / p)
    return ms


def build_config() -> dict:
    """Turn the USER SETTINGS variables into one config dict and check them."""
    here = Path(__file__).resolve().parent
    wd = Path(WORKING_DIR).expanduser() if WORKING_DIR.strip() else here / "smiles2nmr_work"
    if not wd.is_absolute():
        wd = here / wd          # a relative path counts from this script's folder, never from VS Code's
    exp_csv = None
    if EXPERIMENTAL_CSV:
        exp_csv = Path(EXPERIMENTAL_CSV).expanduser()
        exp_csv = exp_csv if exp_csv.is_absolute() else here / exp_csv
    cfg = {
        "workdir": str(wd.resolve()),
        "molecules": copy.deepcopy(MOLECULES),
        "charge": CHARGE,
        "multiplicity": MULTIPLICITY,
        "solvent": SOLVENT,
        "solvent_xtb": SOLVENT_XTB,
        "solvation": globals().get("SOLVATION", "cpcm"),
        "temperature": TEMPERATURE,
        "orca": {"command": ORCA_PATH, "nprocs": 1, "maxcore": int(MAXCORE),
                 "parallel_jobs": max(1, int(MAX_PARALLEL_JOBS))},
        "conformers": copy.deepcopy(CONFORMERS),
        "stereo": dict({"unspecified": "stop", "max_isomers": 16, "check": True, "freeze_cistrans": True,
                        "freeze_amides": False}, **(globals().get("STEREO") or {})),
        "opt": copy.deepcopy(OPT),
        "nmr": copy.deepcopy(NMR),
        "couplings": copy.deepcopy(COUPLINGS),
        "averaging": copy.deepcopy(AVERAGING),
        "reference": copy.deepcopy(REFERENCE),
        "heavy_atoms": copy.deepcopy(HEAVY_ATOMS),
        "validate_basis": VALIDATE_BASIS,
        "experimental": str(exp_csv) if exp_csv else None,
        "measured": _measured_cfg(here),
        "spectra": copy.deepcopy(globals().get("SPECTRA", {"enabled": False})),
        "levels": copy.deepcopy(globals().get("LEVELS", {"opt": [], "nmr": []})),
        "properties": copy.deepcopy(globals().get("PROPERTIES", {})),
        "dp4plus": copy.deepcopy(globals().get("DP4PLUS", {"enabled": False})),
        "client_report": copy.deepcopy(globals().get("CLIENT_REPORT", {"enabled": False})),
        "experimental_xlsx": globals().get("EXPERIMENTAL_XLSX", ""),
    }
    if PRESET:
        if PRESET not in PRESETS:
            raise ValueError(f"Unknown PRESET {PRESET!r}; choose from {sorted(PRESETS)}")
        cfg = _merge(cfg, PRESETS[PRESET]["settings"])
        ps = PRESETS[PRESET].get("scaling_solvent")
        if ps and (cfg["solvent"] or "").lower() not in (ps, "chcl3") and not REFERENCE.get("scaling"):
            log(f"WARNING: preset {PRESET} scaling factors are for {ps}; they are dropped because "
                f"SOLVENT is {cfg['solvent']!r}.")
            cfg["reference"]["scaling"] = {}
    if not cfg["molecules"]:
        raise ValueError("MOLECULES is empty: add at least one  name: SMILES  entry.")
    for n, spec in cfg["molecules"].items():
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", n):
            raise ValueError(f"Molecule name {n!r}: use only letters, digits, _ . - (it becomes a folder name)")
        if isinstance(spec, dict):
            bad = set(spec) - {"smiles", "solvent", "solvent_xtb", "charge", "multiplicity"}
            if "smiles" not in spec or bad:
                raise ValueError(f"MOLECULES[{n!r}]: needs 'smiles'; allowed keys smiles/solvent/solvent_xtb/"
                                 f"charge/multiplicity (got {sorted(spec)})")
        elif not isinstance(spec, str):
            raise ValueError(f"MOLECULES[{n!r}] must be a SMILES string or a dict")
    if cfg["solvent_xtb"] is None:
        cfg["solvent_xtb"] = cfg["solvent"] or ""
    if str(cfg["solvation"]).lower() not in ("cpcm", "smd"):
        raise ValueError(f"SOLVATION must be 'cpcm' or 'smd', not {cfg['solvation']!r}")
    bad = [el for el in cfg["nmr"]["nuclei"] if el not in REF_COMPOUNDS]
    if bad:
        raise ValueError(f"NMR['nuclei']: no reference compound known for {bad}; use any of {sorted(REF_COMPOUNDS)}")
    apply_stereo_rules(cfg)
    cfg["base_molecules"] = copy.deepcopy(cfg["molecules"])
    # a list of solvents -> one copy of the molecule per solvent, named <name>_<solvent>
    expanded = {}
    for n, spec in cfg["molecules"].items():
        solv = spec.get("solvent") if isinstance(spec, dict) else None
        if isinstance(solv, (list, tuple)):
            if not solv:
                raise ValueError(f"MOLECULES[{n!r}]: the solvent list is empty")
            for sv in solv:
                one = dict(spec, solvent=sv)
                if isinstance(spec.get("solvent_xtb"), dict):
                    one["solvent_xtb"] = spec["solvent_xtb"].get(sv, sv)
                key = n if len(solv) == 1 else f"{n}_{sv or 'gas'}"
                if not re.fullmatch(r"[A-Za-z0-9_.-]+", key):
                    raise ValueError(f"Solvent name {sv!r} cannot be part of a folder name")
                if key in expanded or key in cfg["molecules"] and key != n:
                    raise ValueError(f"Two molecules would be called {key}")
                expanded[key] = one
        else:
            expanded[n] = spec
    cfg["molecules"] = expanded
    return cfg


def preflight(cfg: dict) -> None:
    """Fail early, before any ORCA job, on the usual Windows setup problems."""
    try:
        Path(cfg["workdir"]).mkdir(parents=True, exist_ok=True)
    except OSError as e:
        raise FileNotFoundError(f"WORKING_DIR could not be created: {cfg['workdir']}\n  ({e})\n"
                                f"  Check the drive letter and folder name in WORKING_DIR.")
    orca = Path(cfg["orca"]["command"])
    if not orca.is_file():
        raise FileNotFoundError(f"ORCA_PATH does not point to a file: {orca}\n"
                                f"  Set ORCA_PATH to the full path of orca.exe.")
    if cfg["conformers"]["method"] == "goat" and "XTB" in cfg["conformers"]["goat_keywords"].upper() \
            and "NATIVE" not in cfg["conformers"]["goat_keywords"].upper():
        if not any(orca.parent.glob("otool_xtb*")):
            raise FileNotFoundError(
                f"GOAT needs xtb, but there is no otool_xtb(.exe) in {orca.parent}.\n"
                f"  Download xtb 6.7.1+ (github.com/grimme-lab/xtb/releases), copy bin\\xtb.exe into\n"
                f"  {orca.parent} and rename it otool_xtb.exe.  Or set CONFORMERS['method'] = 'rdkit'.")
    exp = cfg["experimental"]
    if exp and not Path(exp).is_file():
        raise FileNotFoundError(f"EXPERIMENTAL_CSV not found: {exp}")


# ================================================================================ basis coverage
_PT = Chem.GetPeriodicTable()

BSE_COVERAGE = {   # basis_set_exchange 0.12 (MolSSI, BSD-3): elements (Z ranges) of each basis
    "pcsseg-0": ("1-36", ""),
    "pcsseg-1": ("1-36", ""),
    "pcsseg-2": ("1-36", ""),
    "pcsseg-3": ("1-36", ""),
    "pcsseg-4": ("1-36", ""),
    "aug-pcsseg-1": ("1-36", ""),
    "aug-pcsseg-2": ("1-36", ""),
    "aug-pcsseg-3": ("1-36", ""),
    "pcseg-1": ("1-36", ""),
    "pcseg-2": ("1-36", ""),
    "pcseg-3": ("1-36", ""),
    "pcs-1": ("1-18", ""),
    "pcs-2": ("1-18", ""),
    "pcs-3": ("1-18", ""),
    "pcj-0": ("1-18", ""),
    "pcj-1": ("1-18", ""),
    "pcj-2": ("1-18", ""),
    "pcj-3": ("1-18", ""),
    "pcj-4": ("1-18", ""),
    "aug-pcj-1": ("1-18", ""),
    "aug-pcj-2": ("1-18", ""),
    "ccj-pvdz": ("1-2,5-10", ""),
    "ccj-pvtz": ("1-2,5-10", ""),
    "ccj-pvqz": ("1-2,5-10", ""),
    "6-31g": ("1-36", ""),
    "6-31g(d)": ("1-36", ""),
    "6-31g*": ("1-36", ""),
    "6-31g(d,p)": ("1-36", ""),
    "6-31g**": ("1-36", ""),
    "6-31+g(d)": ("1-18", ""),
    "6-31+g*": ("1-18", ""),
    "6-31+g(d,p)": ("1-18", ""),
    "6-31+g**": ("1-18", ""),
    "6-31++g(d,p)": ("1-18", ""),
    "6-311g(d,p)": ("1-20,31-36,53", ""),
    "6-311g**": ("1-20,31-36,53", ""),
    "6-311+g(d,p)": ("1-20", ""),
    "6-311++g(d,p)": ("1,3-20", ""),
    "6-311+g(2d,p)": ("1-20", ""),
    "6-311++g(2d,2p)": ("1,3-20", ""),
    "6-31g-j": ("1,6-8", ""),
    "6-311g-j": ("1,6-8", ""),
    "6-31+g(d)-j": ("1,6-8", ""),
    "6-311+g(d)-j": ("1,6-8", ""),
    "6-311++g(d,p)-j": ("1,6-8", ""),
    "def2-svp": ("1-86", "37-86"),
    "def2-tzvp": ("1-86", "37-86"),
    "def2-tzvpp": ("1-86", "37-86"),
    "def2-qzvp": ("1-86", "37-86"),
    "def2-qzvpp": ("1-86", "37-86"),
    "def2-tzvpd": ("1-57,72-86", "37-57,72-86"),
    "def2-svpd": ("1-57,72-86", "37-57,72-86"),
    "x2c-svpall": ("1-86", ""),
    "x2c-tzvpall": ("1-86", ""),
    "x2c-tzvpall-s": ("1-86", ""),
    "x2c-qzvpall": ("1-86", ""),
    "x2c-qzvpall-s": ("1-86", ""),
    "cc-pvdz": ("1-18,20-36", ""),
    "cc-pvtz": ("1-18,20-36", ""),
    "cc-pvqz": ("1-18,20-36", ""),
    "aug-cc-pvdz": ("1-18,21-36", ""),
    "aug-cc-pvtz": ("1-18,21-36", ""),
    "iglo-ii": ("1,5-9,13-17", ""),
    "iglo-iii": ("1,5-9,13-17", ""),
    "jorge-dzp-dkh": ("1-103", ""),
    "jorge-tzp-dkh": ("1-103", ""),
    "sarc-zora-tzvp": ("57-86,89-103", ""),
    "sarc-dkh-tzvp": ("57-86,89-103", ""),
    "lanl2dz": ("1,3-57,72-83,92-94", "11-57,72-83,92-94"),
    "dhf-tzvp": ("37-56,72-86", "37-56,72-86"),
}
# ORCA names that differ from the table keys, and ORCA basis sets that are not in the BSE.
BASIS_ALIASES = {"6-31g*": "6-31g(d)", "6-31g**": "6-31g(d,p)", "6-31+g*": "6-31+g(d)", "6-31+g**": "6-31+g(d,p)",
                 "6-311g**": "6-311g(d,p)", "6-311+g**": "6-311+g(d,p)", "6-311++g**": "6-311++g(d,p)",
                 "ma-def2-svp": "def2-svp", "ma-def2-tzvp": "def2-tzvp", "ma-def2-tzvpp": "def2-tzvpp",
                 "ma-def2-qzvpp": "def2-qzvpp", "zora-def2-tzvp": "def2-tzvp", "dkh-def2-tzvp": "def2-tzvp"}
# basis sets to suggest when an element is not covered, per stage (filtered by coverage)
BASIS_SUGGEST = {"opt": ["def2-SVP", "def2-TZVP"], "nmr": ["x2c-TZVPall-s", "Jorge-TZP-DKH", "def2-TZVP"],
                 "couplings": ["x2c-TZVPall-s", "Jorge-TZP-DKH"], "dp4plus": []}


def _zset(text: str) -> set:
    out = set()
    for part in filter(None, text.split(",")):
        a, _, b = part.partition("-")
        out.update(range(int(a), int(b or a) + 1))
    return out


def _zrange_text(zs) -> str:
    zs = sorted(zs)
    if not zs:
        return "none"
    parts, s0 = [], zs[0]
    for a, b in zip(zs, zs[1:] + [None]):
        if b != a + 1:
            sym = lambda q: _PT.GetElementSymbol(q)
            parts.append(sym(s0) if s0 == a else f"{sym(s0)}-{sym(a)}")
            s0 = b
    return ", ".join(parts)


def coverage(basis: str):
    """(elements Z, ECP elements Z, note) of a basis from the Basis Set Exchange table, or None if unknown."""
    b = re.sub(r"\s+", "", basis.strip().lower())
    b = BASIS_ALIASES.get(b, b)
    if b not in BSE_COVERAGE:
        return None
    els, ecp = BSE_COVERAGE[b]
    zs, ezs = _zset(els), _zset(ecp)
    note = f"{basis.strip()}: {_zrange_text(zs)} (Basis Set Exchange)" + (f", ECP for {_zrange_text(ezs)}" if ezs else "")
    return zs, ezs, note


def basis_covers(basis: str, elements) -> list:
    """Elements of `elements` that `basis` has no functions for ([] = all covered or coverage unknown)."""
    if (basis or "").strip().lower() in COMPOSITE:
        lo, hi = COMPOSITE[basis.strip().lower()]
        return [e for e in elements if not lo <= z(e) <= hi]
    cov = coverage(basis or "")
    if cov is None:
        return []
    return sorted({e for e in elements if z(e) not in cov[0]}, key=z)


def suggest_basis(stage: str, elements) -> list:
    return [b for b in BASIS_SUGGEST.get(stage, []) if not basis_covers(b, elements)]


COMPOSITE = {"r2scan-3c": (1, 86), "b97-3c": (1, 86), "pbeh-3c": (1, 86), "hf-3c": (1, 86),
             "wb97x-3c": (1, 86), "b3lyp-3c": (1, 86)}


def z(sym: str) -> int:
    return _PT.GetAtomicNumber(sym)


def per_element(table: dict, el: str):
    """Per-element setting; the key "*heavy" applies to every element beyond Kr."""
    if el in table:
        return table[el]
    if "*heavy" in table and z(el) > 36:
        return table["*heavy"]
    return None


def check_stage(stage: str, sec: dict, elements) -> list:
    errors = []
    els = sorted(set(elements), key=z)
    method = (sec.get("method") or "").strip().lower()
    basis = (sec.get("basis") or "").strip()
    override = {e for e in elements if per_element(sec.get("element_basis", {}), e)}
    if method in COMPOSITE:
        if basis:
            log(f"  WARNING {stage}: {sec['method']} is a composite method with its own basis; "
                f"basis '{basis}' will conflict or be ignored.")
        lo, hi = COMPOSITE[method]
        bad = [e for e in els if not lo <= z(e) <= hi and e not in override]
        if bad:
            errors.append(f"{stage}: {sec['method']} is not parameterised for {bad}")
        return errors
    if not basis:
        log(f"  WARNING {stage}: no basis set given (method '{sec.get('method')}').")
        return errors
    cov = coverage(basis)
    if cov is None:
        log(f"  note {stage}: element coverage of '{basis}' is unknown to this script; ORCA will stop if "
            f"an element is missing.")
        return errors
    zs, _ezs, note = cov
    bad = [e for e in els if z(e) not in zs and e not in override]
    if bad:
        sug = suggest_basis(stage, els)
        errors.append(f"{stage}: basis '{basis}' has no functions for {bad} ({note}). "
                      + (f"Use {' or '.join(sug)}, or give " if sug else "Give ")
                      + f"{bad} their own basis with {stage.upper()}['element_basis'] (plus element_ecp or a "
                        f"relativistic method), or use PRESET = 'heavy-x2c' / 'heavy-ecp'.")
    heavy = [e for e in els if z(e) > 36]
    if stage == "nmr" and heavy and basis.lower().startswith(("def2", "ma-def2")) and not override:
        log(f"  NOTE nmr: {heavy} will get def2-ECP. Shieldings of the ECP atoms themselves are not "
            f"meaningful, and their neighbours miss spin-orbit (HALA) effects.")
    return errors


# ================================================================================ ORCA inputs
def _header(keywords: str, nprocs: int, maxcore: int) -> str:
    """Input header. Jobs are serial (nprocs is always 1), so no %pal block and no MPI."""
    pal = f"%pal nprocs {nprocs} end\n" if nprocs > 1 else ""
    return f"! {keywords}\n{pal}%maxcore {maxcore}\n"


def goat_input(cfg: dict, charge: int, mult: int, xyz_name: str) -> str:
    c = cfg["conformers"]
    kw = c["goat_keywords"]
    if cfg["solvent_xtb"]:
        kw += f" ALPB({cfg['solvent_xtb']})"
    s = _header(kw, cfg["orca"]["nprocs"], cfg["orca"]["maxcore"])
    lines = [l.strip() for l in c["goat_block"].strip().splitlines() if l.strip()]
    st = cfg.get("stereo") or {}
    for key, on in (("FREEZECISTRANS", st.get("freeze_cistrans")), ("FREEZEAMIDES", st.get("freeze_amides"))):
        if on and not any(l.upper().startswith(key) for l in lines):
            lines.append(f"{key} TRUE")
    if lines:
        s += "%goat\n" + "\n".join("  " + l for l in lines) + "\nend\n"
    return s + f"* xyzfile {charge} {mult} {xyz_name}\n"


def basis_block(sec: dict, elements) -> str:
    lines = []
    for el in sorted(set(elements)):
        gto = per_element(sec.get("element_basis", {}), el)
        ecp = per_element(sec.get("element_ecp", {}), el)
        if gto:
            lines.append(f'  NewGTO {el} "{gto}" end')
        if ecp:
            lines.append(f'  NewECP {el} "{ecp}" end')
    return "%basis\n" + "\n".join(lines) + "\nend\n" if lines else ""


def _dft_input(cfg, section, charge, mult, xyz_name, extra_block="", elements=()) -> str:
    sec = cfg[section]
    kw = " ".join(x for x in (sec["method"], sec["basis"], sec["aux"], sec["keywords"]) if x and x.strip())
    if cfg["solvent"]:
        model = "SMD" if str(cfg.get("solvation", "cpcm")).lower() == "smd" else "CPCM"
        kw += f" {model}({cfg['solvent']})"
    s = _header(kw, cfg["orca"]["nprocs"], cfg["orca"]["maxcore"])
    s += basis_block(sec, elements)
    if sec["extra"].strip():
        s += sec["extra"].strip() + "\n"
    s += f"* xyzfile {charge} {mult} {xyz_name}\n"
    # ORCA 6 reads %eprnmr only AFTER the coordinates ("nuclear properties are requested but no
    # coordinates have been read" otherwise), so the NMR / coupling block goes last.
    return s + extra_block


def opt_input(cfg, charge, mult, xyz_name, elements=()):
    return _dft_input(cfg, "opt", charge, mult, xyz_name, elements=elements)


def _present(nuclei, elements):
    """The requested nuclei that the molecule has (all of them if the elements are not known)."""
    have = [el for el in nuclei if not elements or el in set(elements)]
    return have or list(nuclei)


def nmr_input(cfg, charge, mult, xyz_name, elements=()):
    block = "%eprnmr\n" + "".join(f"  Nuclei = all {el} {{ shift }}\n"
                                  for el in _present(cfg["nmr"]["nuclei"], elements)) + "end\n"
    return _dft_input(cfg, "nmr", charge, mult, xyz_name, block, elements)


def j_input(cfg, charge, mult, xyz_name, elements=()):
    c = cfg["couplings"]
    block = "%eprnmr\n" + "".join(f"  Nuclei = all {el} {{ {c['terms']} }}\n" for el in _present(c["nuclei"], elements))
    block += f"  SpinSpinRThresh {c['r_thresh']}\nend\n"
    return _dft_input(cfg, "couplings", charge, mult, xyz_name, block, elements)


# ================================================================================ ORCA outputs
def terminated_normally(out: Path) -> bool:
    if not out.exists():
        return False
    with open(out, "rb") as fh:
        fh.seek(0, 2)
        size = fh.tell()
        fh.seek(max(0, size - 20000))
        tail = fh.read().decode(errors="replace")
    return NORMAL_END in tail


def read_multixyz(path: Path):
    """Multi-structure xyz -> list of (comment_float_or_None, symbols, coords)."""
    lines = Path(path).read_text(errors="replace").splitlines()
    out, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].split()[0])
        comment = lines[i + 1]
        m = re.search(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", comment)
        e = float(m.group()) if m else None
        syms, xyz = [], []
        for l in lines[i + 2: i + 2 + n]:
            p = l.split()
            syms.append(p[0])
            xyz.append([float(v) for v in p[1:4]])
        out.append((e, syms, np.array(xyz)))
        i += 2 + n
    return out


_FSPE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
_GIBBS = re.compile(r"Final Gibbs free energy\s+\.+\s+(-?\d+\.\d+)")
_IMAG = re.compile(r"^\s*\d+:\s+(-\d+\.\d+)\s+cm\*\*-1", re.M)


def parse_energies(out: Path) -> dict:
    text = Path(out).read_text(errors="replace")
    e = _FSPE.findall(text)
    g = _GIBBS.findall(text)
    imag = []
    k = text.rfind("VIBRATIONAL FREQUENCIES")
    if k >= 0:
        block = text[k: k + 200000]
        stop = block.find("NORMAL MODES")
        imag = [float(v) for v in _IMAG.findall(block[: stop if stop > 0 else None])]
    return {"electronic": float(e[-1]) if e else None, "gibbs": float(g[-1]) if g else None, "imaginary": imag}


def parse_shieldings(out: Path, n_atoms: int) -> np.ndarray:
    """Isotropic shieldings (ppm) from the last CHEMICAL SHIELDING SUMMARY table (NaN = not computed)."""
    lines = Path(out).read_text(errors="replace").splitlines()
    start = None
    for i, l in enumerate(lines):
        if "CHEMICAL SHIELDING SUMMARY" in l:
            start = i
    if start is None:
        raise ValueError(f"No CHEMICAL SHIELDING SUMMARY in {out}")
    sig = np.full(n_atoms, np.nan)
    row = re.compile(r"^\s*(\d+)\s+([A-Za-z]{1,2})\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)")
    seen = False
    for l in lines[start + 1:]:
        m = row.match(l)
        if m:
            sig[int(m.group(1))] = float(m.group(3))
            seen = True
        elif seen and (not l.strip() or not l.strip().startswith("-")):
            break
    if not seen:
        raise ValueError(f"Shielding table in {out} is empty")
    return sig


_PAIR = re.compile(r"NUCLEUS\s+A\s*=\s*([A-Za-z]{1,2})\s*(\d+)\s+NUCLEUS\s+B\s*=\s*([A-Za-z]{1,2})\s*(\d+)")
_ISO = re.compile(r"iso\w*\s*[=:]?\s*(-?\d+\.\d+)", re.I)


def parse_couplings(out: Path, n_atoms: int) -> np.ndarray:
    """Isotropic J (Hz) as a symmetric matrix (NaN = not computed). Reads the per-pair blocks
    'NUCLEUS A = H 4 NUCLEUS B = H 5' and the 'Total ... iso=' line. Not yet checked on a real
    ORCA 6.1 output: use ACTION = "parse" on one first."""
    lines = Path(out).read_text(errors="replace").splitlines()
    J = np.full((n_atoms, n_atoms), np.nan)
    starts = [(k, _PAIR.search(l)) for k, l in enumerate(lines) if _PAIR.search(l)]
    if not starts:
        raise ValueError(f"No 'NUCLEUS A = ... NUCLEUS B = ...' coupling blocks in {out}")
    for idx, (k, m) in enumerate(starts):
        end = starts[idx + 1][0] if idx + 1 < len(starts) else min(len(lines), k + 80)
        block = lines[k + 1:end]
        val = None
        for l in block:
            if "total" in l.lower() and _ISO.search(l):
                val = float(_ISO.search(l).group(1))
        if val is None:
            for l in block:
                if _ISO.search(l):
                    val = float(_ISO.search(l).group(1))
                    break
        if val is not None:
            a, b = int(m.group(2)), int(m.group(4))
            J[a, b] = J[b, a] = val
    return J


# ================================================================================ running ORCA
_RUNNING = {}                 # Popen -> {"label", "job", "start", "warned"}
_RUNNING_LOCK = threading.Lock()
_STOP_MONITOR = threading.Event()
_ABORT = threading.Event()    # set on Ctrl+C: no new ORCA job starts
_MONITOR_TICK = 30            # seconds between checks
_BAR_TICK = 3                 # seconds between redraws of the progress line


def _quiet_windows_errors() -> None:
    """On Windows, a program that crashes or misses a DLL normally opens an error dialog and waits,
    with 0 % CPU, until someone clicks it, which can be hidden behind VS Code. This turns those
    dialogs off for ORCA and everything it starts (the setting is inherited), so a crash becomes a
    failed job instead of a frozen run."""
    if os.name == "nt":
        try:
            import ctypes
            SEM_FAILCRITICALERRORS, SEM_NOGPFAULTERRORBOX, SEM_NOOPENFILEERRORBOX = 0x0001, 0x0002, 0x8000
            ctypes.windll.kernel32.SetErrorMode(SEM_FAILCRITICALERRORS | SEM_NOGPFAULTERRORBOX
                                                | SEM_NOOPENFILEERRORBOX)
        except Exception:
            pass


def _kill_tree(proc) -> None:
    """Stop ORCA and every program it started."""
    try:
        if os.name == "nt":
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(proc.pid)], stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL)
        else:
            os.killpg(proc.pid, signal.SIGKILL)
    except Exception:
        try:
            proc.kill()
        except Exception:
            pass


def kill_all_running() -> None:
    with _RUNNING_LOCK:
        procs = list(_RUNNING)
    for p in procs:
        _kill_tree(p)


def _ram():
    """(total GB, free GB) of physical memory, or None."""
    try:
        if os.name == "nt":
            import ctypes

            class MEMSTAT(ctypes.Structure):
                _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                            ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                            ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                            ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                            ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]
            st = MEMSTAT()
            st.dwLength = ctypes.sizeof(MEMSTAT)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(st))
            return st.ullTotalPhys / 1e9, st.ullAvailPhys / 1e9
        page = os.sysconf("SC_PAGE_SIZE")
        return os.sysconf("SC_PHYS_PAGES") * page / 1e9, os.sysconf("SC_AVPHYS_PAGES") * page / 1e9
    except Exception:
        return None


def _last_change(job: Path) -> float:
    """Newest modification time of any file in the job folder (ORCA writes several)."""
    t = 0.0
    try:
        for f in job.iterdir():
            try:
                t = max(t, f.stat().st_mtime)
            except OSError:
                pass
    except OSError:
        pass
    return t


# ---- progress tracking -----------------------------------------------------------------------------
_PROGRESS = {}                 # molecule name -> {"stage", "done", "total", "state", "per_stage": {}}
_PROGRESS_LOCK = threading.Lock()
_STAGE_WEIGHT = {"conf": 0.10, "goat": 0.10, "opt": 0.50, "nmr": 0.25, "j": 0.15}
_STAGE_LABEL = {"conf": "Conformer search", "goat": "Conformer search", "opt": "Optimization", "nmr": "NMR",
                "j": "J-coupling"}
_RUN_START = [time.time()]


def progress_init(names, couplings_for) -> None:
    with _PROGRESS_LOCK:
        _PROGRESS.clear()
        for n in names:
            _PROGRESS[n] = {"stage": "conf", "done": 0, "total": 0, "state": "waiting", "per_stage": {},
                            "j": couplings_for.get(n, False)}


def progress_stage(name: str, stage: str, done: int, total: int) -> None:
    with _PROGRESS_LOCK:
        p = _PROGRESS.get(name)
        if p is not None:
            p.update(stage=stage, done=done, total=total, state="running")
            p["per_stage"][stage] = [done, total]


def progress_job_done(name: str, stage: str) -> None:
    with _PROGRESS_LOCK:
        p = _PROGRESS.get(name)
        if p is not None and stage in p["per_stage"]:
            p["per_stage"][stage][0] += 1
            if p["stage"] == stage:
                p["done"] = p["per_stage"][stage][0]


def progress_state(name: str, state: str) -> None:
    with _PROGRESS_LOCK:
        if name in _PROGRESS:
            _PROGRESS[name]["state"] = state


def _fraction(p) -> float:
    """0..1 for one molecule: finished stages count fully, the current one by jobs done."""
    if p["state"] == "finished":
        return 1.0
    order = ["conf", "opt", "nmr"] + (["j"] if p["j"] else []) + list(p.get("extra", []))
    weights = {k: _STAGE_WEIGHT[k] for k in order}
    tot = sum(weights.values())
    cur = "conf" if p["stage"] == "goat" else p["stage"]
    f = 0.0
    for k in order:
        if k == cur:
            d, t = p["per_stage"].get(p["stage"], [0, 0])
            f += weights[k] * (d / t if t else 0)
            break
        f += weights[k]
    return min(1.0, f / tot)


def _hms(sec: float) -> str:
    sec = int(max(0, sec))
    h, m = sec // 3600, sec % 3600 // 60
    return f"{h}h{m:02d}m" if h else f"{m}m{sec % 60:02d}s"


def _bar(f: float, width: int = 20) -> str:
    n = int(round(f * width))
    return "[" + "#" * n + "-" * (width - n) + "]"


def _overall():
    with _PROGRESS_LOCK:
        items = [(n, dict(p, per_stage={k: list(v) for k, v in p["per_stage"].items()})) for n, p in _PROGRESS.items()]
    if not items:
        return 0.0, items
    return sum(_fraction(p) for _, p in items) / len(items), items


def _activity(out: Path) -> str:
    """What a running ORCA job is doing now, from the end of its .out file."""
    try:
        tail = _tail(out, 40000)
    except OSError:
        return "starting"
    marks = [
        (r"GEOMETRY OPTIMIZATION CYCLE\s+(\d+)", lambda m: f"Optimization cycle {m.group(1)}"),
        (r"ORCA SCF HESSIAN|SCF HESSIAN", lambda m: "frequencies (Hessian)"),
        (r"VIBRATIONAL FREQUENCIES", lambda m: "frequencies done, thermochemistry"),
        (r"THERMOCHEMISTRY", lambda m: "thermochemistry"),
        (r"EPR/NMR|CHEMICAL SHIELDING|SPIN-SPIN COUPLING", lambda m: "NMR property step"),
        (r"SCF ITERATIONS", lambda m: "SCF"),
        (r"GOAT|Global geometry optimization", lambda m: "GOAT conformer search"),
        (r"STARTING OPTIMIZATION", lambda m: "Optimization starting"),
    ]
    best, text = -1, "starting"
    for pat, fmt in marks:
        for m in re.finditer(pat, tail):
            if m.start() > best:
                best, text = m.start(), fmt(m)
    it = re.findall(r"^\s*(\d+)\s+-?\d+\.\d+\s+-?\d", tail[best:] if best >= 0 else tail, re.M)
    if text == "SCF" and it:
        text = f"SCF iteration {it[-1]}"
    cyc = re.findall(r"GEOMETRY OPTIMIZATION CYCLE\s+(\d+)", tail)
    if cyc and text.startswith("SCF"):
        text = f"Optimization cycle {cyc[-1]}, {text}"
    return text


def _status_line() -> str:
    f, items = _overall()
    el = time.time() - _RUN_START[0]
    eta = f" ~{_hms(el * (1 - f) / f)} left" if 0.03 < f < 1 else ""
    parts = []
    for n, p in items:
        n = "TMS" if n.startswith("TMS-reference") else n
        if p["state"] == "finished":
            parts.append(f"{n} done")
        elif p["state"] == "failed":
            parts.append(f"{n} STOPPED")
        elif p["total"]:
            parts.append(f"{n} {_STAGE_LABEL.get(p['stage'], p['stage'])} {p['done']}/{p['total']}")
        else:
            parts.append(f"{n} {p['state']}")
    with _RUNNING_LOCK:
        nrun = len(_RUNNING)
    return (f"{_bar(f)} {100 * f:3.0f}%  {_hms(el)} elapsed,{eta} | {nrun} ORCA job(s) running | "
            + " | ".join(parts))


def _status_block() -> str:
    f, items = _overall()
    now = time.time()
    ram = _ram()
    L = [f"---- [{datetime.datetime.now():%H:%M}] progress {100 * f:.0f}%  {_bar(f, 30)}  "
         f"elapsed {_hms(now - _RUN_START[0])}" + (f", free RAM {ram[1]:.1f} of {ram[0]:.1f} GB" if ram else "")]
    for n, p in items:
        stages = []
        for k in ("goat", "opt", "nmr", "j"):
            if k in p["per_stage"]:
                d, t = p["per_stage"][k]
                stages.append(f"{_STAGE_LABEL[k]} {d}/{t}")
        L.append(f"     {n:<22s} {_bar(_fraction(p), 15)} {p['state']:<9s} " + ", ".join(stages))
    with _RUNNING_LOCK:
        items_run = list(_RUNNING.values())
    if items_run:
        L.append("     running now:")
        for info in items_run:
            L.append(f"       {info['label']:<40s} {_hms(now - info['start']):>7s}  "
                     f"{_activity(info['job'] / (info['name'] + '.out')):<32s} "
                     f"(output changed {_hms(now - _last_change(info['job']))} ago)")
    if ram and ram[1] < 0.1 * ram[0]:
        L.append("     LOW RAM: Windows is swapping to disk, which makes ORCA crawl at ~0 % CPU. "
                 "Lower MAX_PARALLEL_JOBS or MAXCORE.")
    return "\n".join(L)


def _monitor() -> None:
    """Background watcher: status lines, stall warnings, optional stall kill."""
    last_status = time.time()
    last_tick = last_plain = 0.0
    while not _STOP_MONITOR.wait(_BAR_TICK):
        if time.time() - last_tick < _MONITOR_TICK and not globals().get("SHOW_PROGRESS_BAR", False):
            continue
        last_tick = time.time()
        now = time.time()
        with _RUNNING_LOCK:
            items = list(_RUNNING.items())
        for proc, info in items:
            idle = (now - _last_change(info["job"])) / 60
            if STALL_WARNING_MINUTES and idle >= STALL_WARNING_MINUTES and not info["warned"]:
                info["warned"] = True
                log(f"  WARNING {info['label']}: no file in its folder has changed for {idle:.0f} min. "
                    f"If orca*.exe shows 0 % CPU in Task Manager, the job is stuck (see the guide).")
            if STALL_KILL_MINUTES and idle >= STALL_KILL_MINUTES:
                log(f"  STOPPING {info['label']}: nothing changed for {idle:.0f} min (STALL_KILL_MINUTES).")
                info["killed"] = True
                _kill_tree(proc)
        if STATUS_EVERY_MINUTES and now - last_status >= STATUS_EVERY_MINUTES * 60:
            last_status = now
            log(_status_block())
        if globals().get("SHOW_PROGRESS_BAR", False):
            if sys.stdout.isatty():
                with _LOG_LOCK:
                    _BAR["text"] = _status_line()
                    _bar_clear()
                    _bar_draw()
            elif now - last_plain >= 60:          # output is not a terminal: a plain line each minute
                last_plain = now
                log(_status_line())


def _job_owner(cfg, job: Path) -> str:
    try:
        return job.parents[1].relative_to(Path(cfg["workdir"])).as_posix()
    except ValueError:
        return job.parents[1].name


_JOB_LOCKS = {}
_JOB_LOCKS_GUARD = threading.Lock()


def _job_lock(job: Path, name: str):
    key = (str(Path(job).resolve()), name)
    with _JOB_LOCKS_GUARD:
        return _JOB_LOCKS.setdefault(key, threading.Lock())


def _run_one(cfg, job: Path, name: str, owner: str = None) -> None:
    # Folders shared by several NMR levels (optimisation, J, DP4+, TMS) can be asked for by two levels at the
    # same time: the second one waits here and then reuses the finished job instead of starting it again.
    with _job_lock(job, name):
        if terminated_normally(job / f"{name}.out"):
            return
        _run_one_locked(cfg, job, name, owner)


def _run_one_locked(cfg, job: Path, name: str, owner: str = None) -> None:
    with _ORCA_SLOTS:
        if _ABORT.is_set():
            return
        conf = "" if name == "goat" else f" {job.name}"
        label = f"{_job_owner(cfg, job)} | {JOB_LABEL.get(name, name)}{conf}"
        log(f"  START  {label}")
        t0 = time.time()
        killed = False
        with open(job / f"{name}.out", "w") as out:
            kw = {"start_new_session": True} if os.name != "nt" else {}
            proc = subprocess.Popen([cfg["orca"]["command"], f"{name}.inp"], cwd=str(job),
                                    stdout=out, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, **kw)
            info = {"label": label, "job": job, "start": t0, "warned": False, "name": name}
            with _RUNNING_LOCK:
                _RUNNING[proc] = info
            try:
                proc.wait()
            finally:
                with _RUNNING_LOCK:
                    _RUNNING.pop(proc, None)
            killed = info.get("killed", False)
        ok = terminated_normally(job / f"{name}.out")
        progress_job_done(owner or _job_owner(cfg, job), name)
        state = "done " if ok else ("STOPPED (stalled)" if killed else
                                    "STOPPED (Ctrl+C)" if _ABORT.is_set() else "FAILED")
        log(f"  {state} {label}  ({_hms(time.time() - t0)})")


def run_jobs(cfg, jobs: list, name: str, owner: str = None) -> list:
    """Run unfinished jobs (at most MAX_PARALLEL_JOBS ORCA processes at once, across all molecules).
    Returns the jobs that ended normally."""
    if _ABORT.is_set():
        raise RuntimeError("stopped with Ctrl+C")
    todo = [j for j in jobs if not terminated_normally(j / f"{name}.out")]
    if jobs:
        progress_stage(owner or _job_owner(cfg, jobs[0]), name, len(jobs) - len(todo), len(jobs))
    if todo:
        with ThreadPoolExecutor(max_workers=len(todo)) as ex:
            for f in [ex.submit(_run_one, cfg, j, name, owner) for j in todo]:
                f.result()
    if _ABORT.is_set():
        raise RuntimeError("stopped with Ctrl+C")
    return [j for j in jobs if terminated_normally(j / f"{name}.out")]


# ================================================================================ structures (RDKit)
def mol_from_smiles(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES: {smiles}")
    return Chem.AddHs(mol)


def embed(mol, seed: int = 42):
    mol = Chem.Mol(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise RuntimeError("3D embedding failed")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    else:
        AllChem.UFFOptimizeMolecule(mol, maxIters=2000)
    return mol


def rdkit_conformers(mol, n: int, prune: float, window: float, seed: int):
    mol = Chem.Mol(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n, params=params))
    if AllChem.MMFFHasAllMoleculeParams(mol):
        res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=5000)
    else:
        res = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=5000)
    out = sorted((e, cid) for cid, (_, e) in zip(cids, res))
    # remove duplicates after the minimisation: pruning the raw structures can drop the chair of a six-membered
    # ring because it is close to a twist-boat that was found first
    heavy, kept = Chem.RemoveHs(mol), []
    for e, cid in out:
        if e - out[0][0] > window:
            break
        if not any(abs(e - f) < 0.1 and AllChem.GetBestRMS(Chem.Mol(heavy), heavy, cid, k) < prune for f, k in kept):
            kept.append((e, cid))
    return [(e, mol.GetConformer(cid).GetPositions()) for e, cid in kept]


def symbols(mol) -> list:
    return [a.GetSymbol() for a in mol.GetAtoms()]


def write_xyz(path: Path, syms, coords, comment: str = "") -> None:
    with open(path, "w") as fh:
        fh.write(f"{len(syms)}\n{comment}\n")
        for s, (x, y, zz) in zip(syms, coords):
            fh.write(f"{s:2s} {x:14.8f} {y:14.8f} {zz:14.8f}\n")


def attached_heavy(mol, idx: int):
    a = mol.GetAtomWithIdx(idx)
    if a.GetSymbol() != "H":
        return None
    nb = [n.GetIdx() for n in a.GetNeighbors()]
    return nb[0] if nb else None


def hybrid_label(mol, idx: int) -> str:
    """sp2/sp3 label used by DP4+ (for H: hybridisation of the atom it sits on)."""
    a = mol.GetAtomWithIdx(idx)
    if a.GetSymbol() == "H":
        h = attached_heavy(mol, idx)
        if h is None:
            return "sp3"
        a = mol.GetAtomWithIdx(h)
    if a.GetHybridization() in (Chem.HybridizationType.SP2, Chem.HybridizationType.SP) or a.GetIsAromatic():
        return "sp2"
    return "sp3"


def equivalence_groups(mol, mode: str, extra=None) -> list:
    n = mol.GetNumAtoms()
    groups = []
    if mode == "topological":
        ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
        by = {}
        for i, r in enumerate(ranks):
            by.setdefault(r, set()).add(i)
        groups = [g for g in by.values() if len(g) > 1]
    elif mode in ("methyl", "none"):
        if mode == "methyl":
            for a in mol.GetAtoms():
                hs = [nb.GetIdx() for nb in a.GetNeighbors() if nb.GetSymbol() == "H"]
                if a.GetSymbol() == "C" and len(hs) == 3:
                    groups.append(set(hs))
    else:
        raise ValueError(f"Unknown AVERAGING['equivalence']: {mode}")
    for g in extra or []:
        g = set(int(i) for i in g)
        if any(i < 0 or i >= n for i in g):
            raise ValueError(f"Averaging group {sorted(g)} has an atom number outside 0..{n - 1}")
        touching = [x for x in groups if x & g]
        for x in touching:
            groups.remove(x)
            g |= x
        groups.append(g)
    return sorted([sorted(g) for g in groups])


def write_atom_map(mol, groups, out_csv: Path, out_img: Path = None) -> None:
    gid = {i: k for k, g in enumerate(groups) for i in g}
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["index", "element", "attached_to", "hybrid", "avg_group"])
        for a in mol.GetAtoms():
            i = a.GetIdx()
            att = attached_heavy(mol, i)
            w.writerow([i, a.GetSymbol(), "" if att is None else att, hybrid_label(mol, i), gid.get(i, "")])
    if out_img is not None:
        try:
            m2 = Chem.RemoveHs(mol)
            for a in m2.GetAtoms():
                a.SetProp("atomNote", str(a.GetIdx()))
            Draw.MolToFile(m2, str(out_img), size=(600, 450))
        except Exception:
            pass


def heavy_rmsd(syms, a, b) -> float:
    mask = np.array([s != "H" for s in syms])
    if mask.sum() < 3:
        mask[:] = True
    P = a[mask] - a[mask].mean(0)
    Q = b[mask] - b[mask].mean(0)
    U, S, Vt = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    diff = (R @ P.T).T - Q
    return float(np.sqrt((diff ** 2).sum() / len(P)))


def same_connectivity(mol, syms, coords, tol: float = 0.45) -> bool:
    if list(syms) != symbols(mol):
        return False
    n = len(syms)
    rad = np.array([_PT.GetRcovalent(s) for s in syms])
    dist = np.linalg.norm(coords[:, None] - coords[None], axis=-1)
    bonded = dist < (rad[:, None] + rad[None] + tol)
    np.fill_diagonal(bonded, False)
    ref = np.zeros((n, n), bool)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        ref[i, j] = ref[j, i] = True
    return bool((bonded == ref).all())


_SELECTED_LOCK = threading.Lock()   # guards 3_Optimization/selected.csv (shared by parallel NMR levels)


def _chirality_signs(mol, coords) -> np.ndarray:
    """Sign of the signed volume at every atom with 4 neighbours (neighbours in mol's order)."""
    out = []
    for a in mol.GetAtoms():
        if a.GetDegree() != 4:
            continue
        nb = [n.GetIdx() for n in a.GetNeighbors()]
        out.append(np.sign(np.linalg.det(coords[nb[:3]] - coords[a.GetIdx()])))
    return np.array(out)


def _chirality_signs_one(mol, coords, idx: int) -> float:
    a = mol.GetAtomWithIdx(idx)
    nb = [n.GetIdx() for n in a.GetNeighbors()]
    return np.sign(np.linalg.det(coords[nb[:3]] - coords[idx]))


def reorder_to_template(mol, syms, coords, ref=None, max_matches: int = 5000, _checked: bool = False):
    """Coords in SMILES atom order, or None if the bonding changed (e.g. during GOAT).
    When the atom order differs and ref (a geometry in SMILES order, e.g. the setup structure) is given,
    the atom mapping whose 3D handedness agrees with ref at the most atoms is used, so diastereotopic
    atoms (CH2 protons, ring positions) keep the same labels in every conformer."""
    coords = np.asarray(coords, float)
    if not _checked and same_connectivity(mol, syms, coords):
        if ref is None:
            return coords
        out = reorder_to_template(mol, syms, coords + 0.0, ref=ref, max_matches=max_matches, _checked=True)
        return coords if out is None else out
    from rdkit.Chem import rdDetermineBonds
    block = f"{len(syms)}\n\n" + "\n".join(f"{s} {x:.8f} {y:.8f} {zz:.8f}" for s, (x, y, zz) in zip(syms, coords))
    raw = Chem.MolFromXYZBlock(block)
    if raw is None:
        return None
    try:
        rdDetermineBonds.DetermineConnectivity(raw)
    except Exception:
        return None
    tmpl = Chem.Mol(mol)
    for b in tmpl.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in tmpl.GetAtoms():
        a.SetIsAromatic(False)
        a.SetFormalCharge(0)
        a.SetNoImplicit(True)
    q = Chem.AdjustQueryProperties(tmpl, Chem.AdjustQueryParameters.NoAdjustments())
    if raw.GetNumBonds() != mol.GetNumBonds():
        return None
    matches = raw.GetSubstructMatches(q, useChirality=False, uniquify=False, maxMatches=1)
    if not matches or len(matches[0]) != mol.GetNumAtoms():
        return None
    if ref is None:
        return coords[list(matches[0])]
    # Heavy atoms are matched first (few symmetric matches), then the H on each atom are put in the order
    # that gives that atom the same handedness as in ref. Atom-for-atom matching with H would have to try
    # every methyl rotation (6 per CH3) and can run out of matches before it finds the right one.
    want = _chirality_signs(mol, np.asarray(ref, float))
    heavy_t = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() != "H"]
    hq = Chem.RWMol(q)
    for i in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "H"), reverse=True):
        hq.RemoveAtom(i)
    raw_heavy = [i for i, s_ in enumerate(syms) if s_ != "H"]
    rh = Chem.RWMol(raw)
    for i in sorted((i for i, s_ in enumerate(syms) if s_ == "H"), reverse=True):
        rh.RemoveAtom(i)
    hmatches = rh.GetSubstructMatches(hq.GetMol(), useChirality=False, uniquify=False, maxMatches=max_matches)
    four = [a for a in mol.GetAtoms() if a.GetDegree() == 4]
    import itertools
    best, best_bad = None, None
    for hm in hmatches:
        perm = [None] * mol.GetNumAtoms()
        for t, r in zip(heavy_t, hm):
            perm[t] = raw_heavy[r]
        ok = True
        for t in heavy_t:
            th = [n.GetIdx() for n in mol.GetAtomWithIdx(t).GetNeighbors() if n.GetSymbol() == "H"]
            rhs = [n.GetIdx() for n in raw.GetAtomWithIdx(perm[t]).GetNeighbors() if n.GetSymbol() == "H"]
            if len(th) != len(rhs):
                ok = False
                break
            for x, y in zip(th, rhs):
                perm[x] = y
        if not ok or None in perm:
            continue
        out = coords[perm]
        for k, a in enumerate(four):                 # fix CH2/CH3 handedness by reordering its H
            t = a.GetIdx()
            th = [n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() == "H"]
            if len(th) < 2 or _chirality_signs_one(mol, out, t) == want[k]:
                continue
            out[[th[0], th[1]]] = out[[th[1], th[0]]]
        bad = int(np.sum(_chirality_signs(mol, out) != want))
        if best_bad is None or bad < best_bad:
            best, best_bad = out, bad
            if bad == 0:
                break
    return best if best is not None else coords[list(matches[0])]


def hala_flags(mol, heavy_elements) -> dict:
    heavy = {a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in set(heavy_elements)}
    flags = {}
    for h in heavy:
        for nb in mol.GetAtomWithIdx(h).GetNeighbors():
            flags[nb.GetIdx()] = "alpha"
    for h in heavy:
        for nb in mol.GetAtomWithIdx(h).GetNeighbors():
            for nb2 in nb.GetNeighbors():
                j = nb2.GetIdx()
                if j not in heavy and j not in flags:
                    flags[j] = "beta"
    return flags


def _labelled_key(mol3d, idx: int, mirror: bool) -> str:
    m = Chem.Mol(mol3d)
    if mirror:
        conf = m.GetConformer()
        for i in range(m.GetNumAtoms()):
            p = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (-p.x, p.y, p.z))
    m.GetAtomWithIdx(idx).SetIsotope(99)
    Chem.AssignStereochemistryFrom3D(m)
    return Chem.MolToSmiles(m, isomericSmiles=True)


def stereo_equivalence_groups(mol3d) -> list:
    """Homotopic + enantiotopic atoms averaged; diastereotopic kept apart; CH3 protons always averaged."""
    # includeChirality=False: R and S atoms related by a mirror plane (meso, cis rings) must share a rank so
    # the labelled-key test below can find them enantiotopic; diastereotopic atoms are split by that test.
    ranks = list(Chem.CanonicalRankAtoms(mol3d, breakTies=False, includeChirality=False))
    by = {}
    for i, r in enumerate(ranks):
        by.setdefault(r, []).append(i)
    groups = []
    for members in by.values():
        if len(members) < 2:
            continue
        key = {i: _labelled_key(mol3d, i, False) for i in members}
        mkey = {i: _labelled_key(mol3d, i, True) for i in members}
        sub = []
        for i in members:
            for s in sub:
                j = s[0]
                if key[i] == key[j] or key[i] == mkey[j]:
                    s.append(i)
                    break
            else:
                sub.append([i])
        groups += [set(s) for s in sub if len(s) > 1]
    for a in mol3d.GetAtoms():
        hs = {nb.GetIdx() for nb in a.GetNeighbors() if nb.GetSymbol() == "H"}
        if a.GetSymbol() == "C" and len(hs) == 3:
            groups = [g for g in groups if not (g & hs)] + [hs | set().union(*[g for g in groups if g & hs])]
    return groups


def with_coords(mol, coords):
    m = Chem.Mol(mol)
    m.RemoveAllConformers()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, (x, y, zz) in enumerate(coords):
        conf.SetAtomPosition(i, (float(x), float(y), float(zz)))
    m.AddConformer(conf, assignId=True)
    return m


# ================================================================================ stereoisomers
# Each stereoisomer is its own candidate: conformers are Boltzmann-averaged within one stereoisomer only,
# because stereoisomers do not interconvert during the conformer search (Cramer, Essentials of Computational
# Chemistry, 2nd ed., sec. 3.6.5). When the configuration is unknown, every possibility is calculated and
# compared with experiment (Cramer sec. 2.7); NMR in an achiral solvent cannot tell enantiomers apart, so one
# of each mirror-image pair is enough (relative configuration, R*/S*).
def unspecified_stereo(smiles: str) -> list:
    """Stereo elements of a SMILES that are not specified: ['atom 3', 'double bond 1=2', ...]."""
    m = Chem.MolFromSmiles(smiles)
    out = []
    for si in Chem.FindPotentialStereo(m):
        if si.specified != Chem.StereoSpecified.Unspecified:
            continue
        if si.type == Chem.StereoType.Atom_Tetrahedral:
            out.append(f"atom {si.centeredOn} ({m.GetAtomWithIdx(si.centeredOn).GetSymbol()})")
        elif si.type == Chem.StereoType.Bond_Double:
            b = m.GetBondWithIdx(si.centeredOn)
            out.append(f"double bond {b.GetBeginAtomIdx()}={b.GetEndAtomIdx()}")
        else:
            out.append(f"{si.type} at {si.centeredOn}")
    return out


def _mirror(m):
    mm = Chem.Mol(m)
    for a in mm.GetAtoms():
        t = a.GetChiralTag()
        if t == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
            a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        elif t == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
            a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    return mm


def _ring_cis_trans(m, atoms) -> dict:
    """cis/trans of the heavy substituents of stereo atoms that share one ring (e.g. 1,4-cyclohexanes)."""
    out = {}
    ri = m.GetRingInfo()
    try:
        mh = Chem.AddHs(m)
        p = AllChem.ETKDGv3()
        p.randomSeed = 7
        if AllChem.EmbedMolecule(mh, p) != 0:
            return out
        xyz = mh.GetConformer().GetPositions()
    except Exception:
        return out
    for ring in ri.AtomRings():
        st = [a for a in atoms if a in ring]
        if len(st) != 2:
            continue
        c = xyz[list(ring)]
        cen = c.mean(0)
        nrm = np.linalg.svd(c - cen)[2][2]
        side = []
        for a in st:
            ex = sorted((n for n in mh.GetAtomWithIdx(a).GetNeighbors() if n.GetIdx() not in ring),
                        key=lambda n: -n.GetAtomicNum())
            if len(ex) != 2 or ex[0].GetAtomicNum() == ex[1].GetAtomicNum():
                break
            # face of the heavier exocyclic substituent, measured against the other one (works for axial and
            # equatorial positions alike)
            side.append(np.sign((xyz[ex[0].GetIdx()] - xyz[ex[1].GetIdx()]) @ nrm))
        if len(side) == 2:
            lab = "cis" if side[0] == side[1] else "trans"
            out[tuple(st)] = lab
    return out


def stereo_label(smiles: str) -> str:
    """Short, folder-safe name of a configuration, atom numbers = position in the SMILES:
    1R_3S, 3R_1-2E, cis-1-4 (two ring atoms whose substituents are on the same / opposite face) ..."""
    from rdkit.Chem import rdCIPLabeler
    m = Chem.MolFromSmiles(smiles)
    rdCIPLabeler.AssignCIPLabels(m)
    rs, plain = {}, []
    for a in m.GetAtoms():
        if a.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            code = a.GetProp("_CIPCode") if a.HasProp("_CIPCode") else ""
            if code in ("R", "S"):
                rs[a.GetIdx()] = code
            else:
                plain.append(a.GetIdx())        # no R/S (e.g. r/s of a 1,4-disubstituted ring): use cis/trans
    parts = [f"{i}{c}" for i, c in sorted(rs.items())]
    for b in m.GetBonds():
        if b.HasProp("_CIPCode") and b.GetProp("_CIPCode") in ("E", "Z"):
            parts.append(f"{b.GetBeginAtomIdx()}-{b.GetEndAtomIdx()}{b.GetProp('_CIPCode')}")
    for st, lab in _ring_cis_trans(m, plain).items():
        parts.append(f"{lab}-{'-'.join(str(i) for i in st)}")
        plain = [i for i in plain if i not in st]
    for i in plain:
        a = m.GetAtomWithIdx(i)
        parts.append(f"{i}{a.GetProp('_CIPCode') if a.HasProp('_CIPCode') else 'x'}")
    return "_".join(parts)


def _can_exist(iso) -> bool:
    """False for stereoisomers that cannot be built in 3D (e.g. trans-fused bridgeheads in camphor)."""
    if not iso.GetRingInfo().NumRings():
        return True
    m = Chem.AddHs(iso)
    for seed in (42, 7, 2024):
        p = AllChem.ETKDGv3()
        p.randomSeed = seed
        p.maxIterations = 200
        if AllChem.EmbedMolecule(m, p) == 0:
            return True
    return False


def expand_stereoisomers(smiles: str, max_isomers: int = 16) -> list:
    """All stereoisomers of the unspecified elements, one per enantiomer pair: [(label, isomeric SMILES)].
    The SMILES keep the atom order of the input, so atom numbers stay the same for every isomer."""
    try:
        from rdkit.Chem.rdEnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
    except ImportError:
        from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
    m = Chem.MolFromSmiles(smiles)
    nothing_given = not any(si.specified == Chem.StereoSpecified.Specified for si in Chem.FindPotentialStereo(m))
    opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True, maxIsomers=4 * max_isomers + 4)
    seen, out = set(), []
    for iso in EnumerateStereoisomers(m, options=opts):
        if not _can_exist(iso):
            log(f"  {Chem.MolToSmiles(iso)}: cannot be built in 3D (impossible in a bridged ring), skipped")
            continue
        key = Chem.MolToSmiles(iso)
        if key in seen:
            continue
        seen.update({key, Chem.MolToSmiles(_mirror(iso))})   # the mirror image gives the same NMR spectrum
        out.append(iso)
    if len(out) > max_isomers:
        raise ValueError(f"{smiles}: {len(out)} stereoisomers (one per mirror-image pair) is more than "
                         f"STEREO['max_isomers'] = {max_isomers}. Specify the known centres in the SMILES.")
    res = []
    for iso in out:
        s = Chem.MolToSmiles(iso, canonical=False)
        lab = stereo_label(s)
        first = re.match(r"\d+([RS])", lab)
        if nothing_given and first and first.group(1) == "S":     # show the R* mirror image
            s = Chem.MolToSmiles(_mirror(iso), canonical=False)
            lab = stereo_label(s)
        res.append([lab, s])
    labs = [r[0] for r in res]
    for k, r in enumerate(res):
        if not r[0] or labs.count(r[0]) > 1:
            r[0] = f"{r[0]}_{k + 1}" if r[0] else f"s{k + 1}"
    return [tuple(r) for r in res]


def apply_stereo_rules(cfg: dict) -> None:
    """STEREO['unspecified']: 'stop' -> clear error; 'expand' -> one candidate per stereoisomer."""
    st = cfg["stereo"]
    new = {}
    for n, spec in cfg["molecules"].items():
        smi = spec["smiles"] if isinstance(spec, dict) else spec
        miss = unspecified_stereo(smi)
        if not miss:
            new[n] = spec
            continue
        if st.get("unspecified", "stop") != "expand":
            raise ValueError(
                f"MOLECULES[{n!r}] = {smi}: the configuration is not given for {', '.join(miss)} (atom numbers = "
                f"position in the SMILES, from 0).\n  Conformers of different stereoisomers would be mixed. "
                f"Either write @/@@ (centres) and / \\ (double bonds) in the SMILES, one candidate per "
                f"stereoisomer, or set STEREO['unspecified'] = 'expand' to calculate every stereoisomer "
                f"(one of each mirror-image pair).")
        isos = expand_stereoisomers(smi, int(st.get("max_isomers", 16)))
        log(f"{n}: {smi} has unspecified stereo ({', '.join(miss)}) -> {len(isos)} stereoisomer(s) "
            f"(one of each mirror-image pair: NMR cannot tell enantiomers apart; labels are relative, R*/S*):")
        for lab, s in isos:
            key = f"{n}_{lab}" if len(isos) > 1 else n
            if not re.fullmatch(r"[A-Za-z0-9_.-]+", key):
                key = re.sub(r"[^A-Za-z0-9_.-]", "", key)
            if key in new or key in cfg["molecules"] and key != n:
                raise ValueError(f"Two molecules would be called {key}")
            new[key] = dict(spec, smiles=s) if isinstance(spec, dict) else s
            log(f"    {key:<34s} {s}")
    cfg["molecules"] = new


def stereo_matches(mol, coords) -> bool:
    """True if a 3D structure (atoms in the order of mol) has the configuration written in mol's SMILES."""
    want = Chem.MolToSmiles(Chem.RemoveHs(mol))
    if want == Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=False):
        return True                               # nothing stereo to check
    m = with_coords(mol, coords)
    for a in m.GetAtoms():
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for b in m.GetBonds():
        b.SetStereo(Chem.BondStereo.STEREONONE)
    Chem.AssignStereochemistryFrom3D(m)
    got = Chem.MolToSmiles(Chem.RemoveHs(m))
    return got == want


# ================================================================================ analysis
def boltzmann_weights(energies_eh, T: float = 298.15) -> np.ndarray:
    e = (np.asarray(energies_eh, float) - np.min(energies_eh)) * HARTREE_KCAL
    w = np.exp(-e / (R_KCAL * T))
    return w / w.sum()


def average_groups(values, groups):
    out = values.copy()
    for g in groups:
        out[g] = np.nanmean(values[g])
    return out


def average_pairs(J, groups):
    """J(A,B) = mean over i in A, j in B (i != j)."""
    n = J.shape[0]
    gid = list(range(n))
    members = {i: [i] for i in range(n)}
    for g in groups:
        for i in g:
            gid[i] = g[0]
        members[g[0]] = list(g)
    out = J.copy()
    reps = sorted(set(gid))
    for a in reps:
        for b in reps:
            vals = [J[i, j] for i in members[a] for j in members[b] if i != j and not np.isnan(J[i, j])]
            for i in members[a]:
                for j in members[b]:
                    if i != j:
                        out[i, j] = np.mean(vals) if vals else np.nan
    return out


def to_shift_tms(sigma, syms, tms):
    d = np.full_like(sigma, np.nan)
    for i, s in enumerate(syms):
        if tms.get(s) is not None:
            d[i] = tms[s] - sigma[i]
    return d


def to_shift_scaled(sigma, syms, scaling):
    """delta = (intercept - sigma) / (-slope)   (CHESHIRE convention)."""
    d = np.full_like(sigma, np.nan)
    for i, s in enumerate(syms):
        p = scaling.get(s)
        if p:
            d[i] = (p["intercept"] - sigma[i]) / (-p["slope"])
    return d


def fit_scaling(sigma_calc, delta_exp):
    slope, intercept = np.polyfit(delta_exp, sigma_calc, 1)
    return {"slope": float(slope), "intercept": float(intercept)}


def read_experimental(path: Path, mol) -> list:
    rows = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(l for l in fh if l.strip() and not l.lstrip().startswith("#")):
            nuc = r["nucleus"].strip()
            atoms = []
            for tok in r["atoms"].split():
                m = re.fullmatch(r"H@(\d+)", tok)
                if m:
                    heavy = mol.GetAtomWithIdx(int(m.group(1)))
                    hs = [n.GetIdx() for n in heavy.GetNeighbors() if n.GetSymbol() == "H"]
                    if not hs:
                        raise ValueError(f"{path}: atom {m.group(1)} has no H")
                    atoms += hs
                else:
                    atoms.append(int(tok))
            for a in atoms:
                if mol.GetAtomWithIdx(a).GetSymbol() != nuc:
                    raise ValueError(f"{path}: atom {a} is {mol.GetAtomWithIdx(a).GetSymbol()}, not {nuc}")
            label = (r.get("label") or "").strip() or r["atoms"].strip()
            rows.append({"nucleus": nuc, "atoms": atoms, "exp": float(r["shift"]), "label": label})
    return rows


def error_stats(calc, exp) -> dict:
    err = np.asarray(calc) - np.asarray(exp)
    return {"n": len(err), "MAE": float(np.mean(np.abs(err))), "MaxErr": float(np.max(np.abs(err))),
            "RMSD": float(np.sqrt(np.mean(err ** 2)))}


def _f(x) -> str:
    return "" if x is None or np.isnan(x) else f"{x:.3f}"


# ================================================================================ DP4, spectra, Excel
def _betacf(a, b, x):
    """Continued fraction for the incomplete beta function (Numerical Recipes)."""
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
    h = d
    for m in range(1, 300):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1.0 + aa / c if abs(c) > 1e-300 else 1e-300
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1.0 + aa / c if abs(c) > 1e-300 else 1e-300
        de = d * c
        h *= de
        if abs(de - 1.0) < 3e-14:
            break
    return h


def _betai(a, b, x):
    import math
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbt = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    if x < (a + 1) / (a + b + 2):
        return math.exp(lbt) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lbt) * _betacf(b, a, 1 - x) / b


def t_cdf(t: float, nu: float) -> float:
    """Student-t cumulative distribution."""
    x = nu / (nu + t * t)
    p = 0.5 * _betai(nu / 2.0, 0.5, x)
    return 1.0 - p if t > 0 else p


def dp4(errors_by_nucleus: dict) -> dict:
    """{nucleus: [errors per candidate]} -> {nucleus or 'all': [probabilities in %]} (Smith & Goodman)."""
    out, total = {}, None
    for nuc, errs in errors_by_nucleus.items():
        if nuc not in DP4 or not errs or any(len(e) == 0 for e in errs):
            continue
        sig, nu = DP4[nuc]
        logp = np.array([sum(np.log(max(1e-300, 1.0 - t_cdf(abs(x) / sig, nu))) for x in e) for e in errs])
        total = logp if total is None else total + logp
        p = np.exp(logp - logp.max())
        out[nuc] = list(100 * p / p.sum())
    if total is not None and len(out) > 1:
        p = np.exp(total - total.max())
        out["all"] = list(100 * p / p.sum())
    return out


def _lorentz(x, centres, heights, fwhm):
    y = np.zeros_like(x)
    g = fwhm / 2.0
    for c, h in zip(centres, heights):
        y += h * g * g / ((x - c) ** 2 + g * g)
    return y


def h_multiplet_lines(envs, J, thr, mhz):
    """First-order lines for every H environment: [(env, [(ppm, intensity)])]."""
    out = []
    for e in envs:
        lines = [(0.0, float(len(e["atoms"])))]          # offsets in Hz
        for o in envs:
            if o is e:
                continue
            j = J[e["atoms"][0], o["atoms"][0]]
            if np.isnan(j) or abs(j) < thr:
                continue
            new = []
            n = len(o["atoms"])
            from math import comb
            for off, inten in lines:
                for k in range(n + 1):
                    new.append((off + (k - n / 2.0) * j, inten * comb(n, k) / 2 ** n))
            lines = new
        out.append((e, [(e["delta"] + off / mhz, inten) for off, inten in lines]))
    return out


def spectrum_data(m, delta, J, cfg) -> dict:
    """x/y arrays of the simulated 1H and 13C spectra of one molecule."""
    sp = cfg.get("spectra") or {}
    mhz, lw = float(sp.get("mhz", 400.0)), float(sp.get("linewidth_hz", 1.0))
    data = {}
    envs = h_environments(m, delta)
    if envs:
        thr = cfg["couplings"]["min_report"] if J is not None else 1e9
        Jm = J if J is not None else np.full((len(m.syms), len(m.syms)), np.nan)
        lines = [l for _, ls in h_multiplet_lines(envs, Jm, thr, mhz) for l in ls]
        lo, hi = min(p for p, _ in lines) - 0.5, max(p for p, _ in lines) + 0.5
        x = np.arange(lo, hi, 0.2 / mhz)
        data["1H"] = {"x": x, "y": _lorentz(x, [p for p, _ in lines], [i for _, i in lines], lw / mhz),
                      "labels": [(e["delta"], e["name"]) for e in envs]}
    cs = [(delta[i], i) for i in range(len(m.syms)) if m.syms[i] == "C" and not np.isnan(delta[i])]
    if cs:
        lo, hi = min(c for c, _ in cs) - 5, max(c for c, _ in cs) + 5
        x = np.arange(lo, hi, 0.01)
        data["13C"] = {"x": x, "y": _lorentz(x, [c for c, _ in cs], [1.0] * len(cs),
                                                float(sp.get("c13_linewidth_ppm", 0.08))),
                       "labels": [(c, f"C{i}") for c, i in cs]}
    return data


def _merge_labels(labels, gap):
    """Labels closer than `gap` ppm are joined into one, so they do not print on top of each other."""
    out = []
    for c, name in sorted(labels, key=lambda t: -t[0]):
        if out and abs(out[-1][0] - c) < gap:
            out[-1] = (out[-1][0], out[-1][1] + ", " + name)
        else:
            out.append((c, name))
    return out


def plot_spectra(datasets: list, exp: dict, path_base: Path, title: str, measured: dict = None) -> list:
    """datasets: [(label, data)] stacked; exp: {nucleus: [(shift, label)]}; measured: measured_overlay().
    Writes <base>_1H.png etc."""
    measured = measured or {}
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.transforms import blended_transform_factory
    except ImportError:
        return []
    written = []
    for nuc in ("1H", "13C"):
        sets = [(lab, d[nuc]) for lab, d in datasets if nuc in d]
        if not sets:
            continue
        ex = exp.get("H" if nuc == "1H" else "C", [])
        mm = measured.get(nuc)
        mk = [c for c, _ in mm["marks"]] if mm else []
        lo = min([d["x"].min() for _, d in sets] + [c - 0.3 for c, _ in ex] + [c - 0.3 for c in mk])
        hi = max([d["x"].max() for _, d in sets] + [c + 0.3 for c, _ in ex] + [c + 0.3 for c in mk])
        step = (sets[0][1]["x"][1] - sets[0][1]["x"][0]) if len(sets[0][1]["x"]) > 1 else 0.001
        x = np.arange(lo, hi, step)
        gap = 0.04 * (hi - lo) / 12 if nuc == "1H" else 0.012 * (hi - lo)
        fig, ax = plt.subplots(figsize=(13, 1.6 + 1.5 * len(sets) + (1.1 if ex else 0) + (2.8 if mm else 0)))
        tr = blended_transform_factory(ax.transAxes, ax.transData)
        off = 0.0
        for k, (lab, d) in enumerate(reversed(sets)):
            y = np.interp(x, d["x"], d["y"], left=0.0, right=0.0)
            y = y / (y.max() or 1)
            ax.plot(x, y + off, lw=0.9, color=f"C{(len(sets) - 1 - k) % 10}")
            ax.text(-0.005, off + 0.15, lab, transform=tr, ha="right", va="bottom", fontsize=10)
            if len(sets) == 1:
                for c, name in _merge_labels(d["labels"], gap):
                    ax.text(c, off + 1.04, name, rotation=90, ha="center", va="bottom", fontsize=7)
            off += 1.35
        if ex:
            for c, _ in ex:
                ax.plot([c, c], [-0.08, -0.75], color="black", lw=1.2)
            for c, name in _merge_labels(ex, gap):
                ax.text(c, -0.8, name, rotation=90, ha="center", va="top", fontsize=7)
            ax.text(-0.005, -0.45, "experiment", transform=tr, ha="right", va="center", fontsize=10)
        bottom = -1.55 if ex else -0.1
        if mm:
            base = bottom - 1.75
            sel = (mm["x"] >= lo) & (mm["x"] <= hi)
            xm, ym = mm["x"][sel], mm["y"][sel]
            if len(ym):
                far = np.ones(len(xm), bool)        # scale to the tallest peak that is not solvent
                for sv in mm["solvent"]:
                    far &= np.abs(xm - sv) > (0.05 if nuc == "1H" else 1.0)
                top = (ym[far].max() if far.any() else ym.max()) or 1.0
                yn = np.clip(ym / top, -0.1, 1.15)
                if mm["kind"] == "peaks":
                    for xv, yv in zip(xm, yn):
                        ax.plot([xv, xv], [base, base + yv * 1.2], color="black", lw=1.0)
                else:
                    ax.plot(xm, base + yn * 1.2, color="black", lw=0.8)
                for c, name in _merge_labels(mm["marks"], gap):
                    ax.text(c, base - 0.08, name, rotation=90, ha="center", va="top", fontsize=6,
                            color="#7a1fa2")
                for sv in mm["solvent"]:
                    if lo <= sv <= hi:
                        ax.text(sv, base + 1.25, "solv.", ha="center", va="bottom", fontsize=6, color="grey")
            ax.text(-0.005, base + 0.5, "measured", transform=tr, ha="right", va="center", fontsize=10)
            ax.text(-0.005, base + 0.2, mm["name"][:22], transform=tr, ha="right", va="center", fontsize=7,
                    color="grey")
            bottom = base - (1.1 if mm["marks"] else 0.25)
        ax.set_xlim(hi, lo)
        ax.set_ylim(bottom, off + (1.0 if len(sets) == 1 else 0.1))
        ax.set_yticks([])
        ax.set_xlabel(f"{nuc} chemical shift (ppm)")
        ax.set_title(f"{title}: simulated {nuc} spectrum" + (" (first order)" if nuc == "1H" else ""), fontsize=11)
        for sp_ in ("left", "right", "top"):
            ax.spines[sp_].set_visible(False)
        fig.tight_layout()
        out = Path(f"{path_base}_{nuc}.png")
        fig.savefig(out, dpi=130)
        plt.close(fig)
        written.append(out)
    return written


# ================================================================================ measured spectra (JCAMP-DX)
# Reads the measured 1H / 13C spectrum from a JCAMP-DX file (.dx / .jdx, as written by Bruker TopSpin,
# MestReNova, ACD, JEOL Delta ...), picks its peaks and compares them with each candidate's computed shifts.
_SQZ = {"@": 0, **{c: i + 1 for i, c in enumerate("ABCDEFGHI")}, **{c: -(i + 1) for i, c in enumerate("abcdefghi")}}
_DIF = {"%": 0, **{c: i + 1 for i, c in enumerate("JKLMNOPQR")}, **{c: -(i + 1) for i, c in enumerate("jklmnopqr")}}
_DUP = {c: i + 1 for i, c in enumerate("STUVWXYZs")}
_DATA_LABELS = ("XYDATA", "DATATABLE", "XYPOINTS", "PEAKTABLE")


def _jcamp_label(lab: str) -> str:
    """JCAMP labels ignore case, spaces, '-', '/' and '_' (##DATA TYPE = ##DATATYPE)."""
    return re.sub(r"[\s\-/_]", "", lab).upper()


def _jcamp_tokens(line: str) -> list:
    """One data line in AFFN / PAC / SQZ / DIF / DUP form -> [(kind, value)], kind 'abs', 'dif' or 'dup'."""
    toks, i, n = [], 0, len(line)
    while i < n:
        c = line[i]
        if c in _SQZ or c in _DIF or c in _DUP:
            j = i + 1
            while j < n and (line[j].isdigit() or line[j] == "."):
                j += 1
            rest = line[i + 1:j]
            if c in _DUP:
                toks.append(("dup", int(float(f"{_DUP[c]}{rest}"))))
            else:
                v = _SQZ[c] if c in _SQZ else _DIF[c]
                num = float(f"{'-' if v < 0 else ''}{abs(v)}{rest}")
                toks.append(("abs" if c in _SQZ else "dif", num))
            i = j
        elif c.isdigit() or c in "+-.":
            j = i + 1
            while j < n:
                d = line[j]
                if d.isdigit() or d == ".":
                    j += 1
                elif d in "Ee" and j + 1 < n and line[j + 1] in "+-" and j + 2 < n and line[j + 2].isdigit():
                    j += 2       # 1.5E+03 (AFFN exponent; in compressed data E is never followed by a sign)
                else:
                    break
            try:
                toks.append(("abs", float(line[i:j])))
            except ValueError:
                pass
            i = j
        elif c == "?":
            toks.append(("abs", float("nan")))
            i += 1
        else:
            i += 1
    return toks


def _jcamp_xyy(lines: list) -> np.ndarray:
    """Decode (X++(Y..Y)) data lines into the raw Y values (before YFACTOR), Y-check values removed."""
    ys, prev_dif, checks_bad = [], False, 0
    for line in lines:
        toks = _jcamp_tokens(line)
        if len(toks) < 2:
            continue
        vals, last_kind, last_dif = [], None, 0.0
        for kind, v in toks[1:]:                       # toks[0] is the abscissa
            if kind == "abs":
                vals.append(v)
                last_kind = "abs"
            elif kind == "dif":
                base = vals[-1] if vals else (ys[-1] if ys else 0.0)
                vals.append(base + v)
                last_kind, last_dif = "dif", v
            else:                                       # DUP repeats the previous value or difference
                for _ in range(int(v) - 1):
                    vals.append(vals[-1] + last_dif if last_kind == "dif" else vals[-1])
        if prev_dif and ys and vals:                    # DIF form: first Y repeats the last Y (Y check)
            if abs(vals[0] - ys[-1]) > 1e-6 * max(1.0, abs(ys[-1])):
                checks_bad += 1
            vals = vals[1:]
        ys.extend(vals)
        prev_dif = last_kind == "dif"
    if checks_bad:
        log(f"  (JCAMP-DX: {checks_bad} Y-check values did not match; the file may be damaged)")
    return np.asarray(ys, dtype=float)


def _jcamp_pairs(lines: list) -> list:
    """(XY..XY) / (XYW..XYW) tables -> [(x, y)]."""
    out = []
    for line in lines:
        for grp in re.split(r"[;\s]+(?=[-+.\d])", line.strip()) if "," in line else [line]:
            nums = [float(v) for v in re.findall(r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?", grp)]
            if "," in line:
                if len(nums) >= 2:
                    out.append((nums[0], nums[1]))
            else:
                out += [(nums[k], nums[k + 1]) for k in range(0, len(nums) - 1, 2)]
    return out


def _jcamp_blocks(text: str) -> list:
    """Split a JCAMP-DX file into blocks: [{'ldr': {LABEL: value}, 'data': [(label, value, [lines])],
    'pages': [{'ldr':..., 'data':...}]}]. Nested link blocks are flattened."""
    blocks, stack, cur_target, cur_label = [], [], None, None

    def new_block():
        b = {"ldr": {}, "data": [], "pages": []}
        stack.append(b)
        return b

    for raw in text.splitlines():
        line = raw.split("$$", 1)[0].rstrip() if "$$" in raw else raw.rstrip()
        if raw.lstrip().startswith("##"):
            m = re.match(r"\s*##([^=]*)=(.*)", line if line.lstrip().startswith("##") else raw)
            if not m:
                continue
            lab, val = _jcamp_label(m.group(1)), m.group(2).strip()
            if lab == "TITLE":
                new_block()
            if not stack:
                new_block()
            b = stack[-1]
            if lab == "END":
                blocks.append(stack.pop())
                cur_target = cur_label = None
                continue
            tgt = b["pages"][-1] if b["pages"] and lab not in ("ENDNTUPLES",) else b
            if lab == "PAGE":
                b["pages"].append({"ldr": {"PAGE": val}, "data": []})
                cur_target = cur_label = None
                continue
            if lab in _DATA_LABELS:
                tgt["data"].append((lab, val, []))
                cur_target, cur_label = tgt["data"][-1][2], None
            else:
                tgt["ldr"].setdefault(lab, val)
                cur_target, cur_label = None, (tgt, lab)
        elif cur_target is not None:
            if line.strip():
                cur_target.append(line)
        elif cur_label is not None and line.strip():
            t, lab = cur_label
            t["ldr"][lab] = (t["ldr"][lab] + " " + line.strip()).strip()
    while stack:
        blocks.append(stack.pop())
    return blocks


def _num(v, default=None):
    try:
        return float(str(v).strip().split()[0].strip("<>,"))
    except (ValueError, IndexError, AttributeError):
        return default


def _nucleus_name(v: str) -> str:
    s = re.sub(r"[\^<>\s]", "", str(v or ""))
    m = re.match(r"(\d+)([A-Za-z]+)", s)
    if m:
        return m.group(1) + m.group(2).capitalize()
    m = re.match(r"([A-Za-z]+)(\d+)", s)
    return (m.group(2) + m.group(1).capitalize()) if m else s


def read_jcamp(path, want_nucleus: str = None, mhz_fallback: float = None) -> dict:
    """Measured NMR spectrum from a JCAMP-DX file.
    Returns {'ppm', 'y' (both ascending in ppm), 'nucleus' ('1H', '13C' ...), 'mhz', 'solvent', 'title',
    'kind' ('spectrum' or 'peaks'), 'file', 'notes'}."""
    path = Path(path)
    blocks = _jcamp_blocks(path.read_text(encoding="latin-1", errors="replace"))
    found, fid_seen = [], False
    for b in blocks:
        L = b["ldr"]
        dtype = (L.get("DATATYPE", "") + " " + L.get("NTUPLES", "")).upper()
        if "FID" in dtype:
            fid_seen = True
            continue
        if b["data"] or b["pages"]:
            found.append(b)
    nmr = [b for b in found if "NMR" in (b["ldr"].get("DATATYPE", "") + b["ldr"].get("NTUPLES", "")).upper()]
    found = nmr or found
    if want_nucleus:
        same = [b for b in found if _nucleus_name(b["ldr"].get(".OBSERVENUCLEUS") or b["ldr"].get("$NUC1"))
                == want_nucleus]
        found = same or found
    if not found:
        if fid_seen:
            raise ValueError(f"{path.name} holds only the FID (raw time-domain data). Export the processed "
                             f"spectrum instead (TopSpin: command tojdx, choose the processed/real spectrum).")
        raise ValueError(f"{path.name}: no spectrum or peak table found in this JCAMP-DX file")
    # a full spectrum beats a peak table
    found.sort(key=lambda b: 0 if (b["pages"] or any(d[0] == "XYDATA" for d in b["data"])) else 1)
    b = found[0]
    L, notes = b["ldr"], []
    mhz = _num(L.get("$SF")) or _num(L.get(".OBSERVEFREQUENCY")) or _num(L.get("$SFO1")) or _num(L.get("$BF1"))
    kind = "spectrum"
    if b["pages"]:                                       # NTUPLES (Bruker real + imaginary pages)
        def col(key):
            return [s.strip() for s in L.get(key, "").split(",")]
        sym = [s.upper() for s in col("SYMBOL")]
        ix = sym.index("X") if "X" in sym else 0
        page = None
        for p in b["pages"]:
            dt = " ".join(d[1] for d in p["data"]).upper().replace(" ", "")
            if "..R)" in dt or "(R.." in dt or "R..R" in dt:
                page = p
                break
        page = page or b["pages"][0]
        lab, form, lines = page["data"][0]
        ysym = re.search(r"\(\s*X\s*\+\+\s*\(\s*(\w)", form.upper())
        iy = sym.index(ysym.group(1)) if ysym and ysym.group(1) in sym else min(1, len(sym) - 1)
        units = [u.upper() for u in col("UNITS")]
        first, last = _num(col("FIRST")[ix]), _num(col("LAST")[ix])
        fac = col("FACTOR")
        yfac = _num(fac[iy], 1.0) if iy < len(fac) else 1.0
        npts = _num(page["ldr"].get("NPOINTS")) or _num((col("VARDIM") + [""])[ix])
        y = _jcamp_xyy(lines) * yfac
        xunits = units[ix] if ix < len(units) else "HZ"
    else:
        xy = [d for d in b["data"] if d[0] == "XYDATA"]
        if xy:
            y = _jcamp_xyy(xy[0][2]) * _num(L.get("YFACTOR"), 1.0)
            first, last, npts = _num(L.get("FIRSTX")), _num(L.get("LASTX")), _num(L.get("NPOINTS"))
        else:
            lab, form, lines = b["data"][0]
            pairs = _jcamp_pairs(lines)
            xf, yf = _num(L.get("XFACTOR"), 1.0), _num(L.get("YFACTOR"), 1.0)
            x = np.array([p[0] * xf for p in pairs])
            y = np.array([p[1] * yf for p in pairs])
            kind = "peaks" if lab == "PEAKTABLE" else "spectrum"
            first = last = None
            npts = len(y)
        xunits = L.get("XUNITS", "").upper()
    if first is not None:
        if npts and int(npts) != len(y):
            notes.append(f"NPOINTS says {int(npts)} but {len(y)} values were read")
        x = np.linspace(first, last, len(y)) if len(y) > 1 else np.array([first])
    if "HZ" in xunits:
        mhz = mhz or mhz_fallback
        if not mhz:
            raise ValueError(f"{path.name}: the x axis is in Hz but the file does not give the spectrometer "
                             f"frequency. Set MEASURED_SPECTRA['mhz'] (e.g. 400.13).")
        ppm = x / mhz
        off, swp = _num(L.get("$OFFSET")), _num(L.get("$SWP"))
        if off is not None and swp and first is not None and abs(abs(first - last) - swp) < 0.01 * swp \
                and abs(first / mhz - off) > 0.01:
            # Bruker files whose Hz axis runs from SW to 0: $OFFSET is the shift of the first point
            ppm = off - (first - x) / mhz
            notes.append(f"Hz axis placed with Bruker $OFFSET ({off} ppm at the first point)")
    elif "PPM" in xunits or not xunits:
        ppm = x.astype(float)
    else:
        raise ValueError(f"{path.name}: x axis unit {xunits!r} is not an NMR shift axis (HZ or PPM expected)")
    ref = [s.strip() for s in L.get(".SHIFTREFERENCE", "").strip("() ").split(",")]
    if kind == "spectrum" and len(ref) >= 4:
        pt, val = _num(ref[2]), _num(ref[3])
        if pt and val is not None and 1 <= int(pt) <= len(ppm):
            corr = val - ppm[int(pt) - 1]
            if abs(corr) > 1e-4:
                ppm = ppm + corr
                notes.append(f"shift reference applied ({ref[1]} at {val} ppm, {corr:+.3f} ppm)")
    nuc = _nucleus_name(L.get(".OBSERVENUCLEUS") or L.get("$NUC1") or "")
    order = np.argsort(ppm)
    return {"ppm": ppm[order], "y": np.asarray(y, float)[order], "nucleus": nuc or want_nucleus or "",
            "mhz": mhz, "solvent": (L.get(".SOLVENTNAME") or L.get("$SOLVENT") or "").strip("<> "),
            "title": L.get("TITLE", path.stem), "kind": kind, "file": str(path), "notes": notes}


# residual solvent / water / TMS peaks (Fulmer et al., Organometallics 2010, 29, 2176), ppm
# ORCA solvent name -> {"1H": [peaks], "13C": [(peak, half-width of its multiplet)]}
SOLVENT_PEAKS = {
    "chloroform": {"1H": [7.26, 1.56], "13C": [(77.16, 0.45)]},
    "dmso": {"1H": [2.50, 3.33], "13C": [(39.52, 0.75)]},
    "methanol": {"1H": [3.31, 4.87], "13C": [(49.00, 0.75)]},
    "acetone": {"1H": [2.05, 2.84], "13C": [(29.84, 0.75), (206.26, 0.3)]},
    "benzene": {"1H": [7.16, 0.40], "13C": [(128.06, 0.4)]},
    "water": {"1H": [4.79], "13C": []},
    "acetonitrile": {"1H": [1.94, 2.13], "13C": [(1.32, 0.6), (118.26, 0.3)]},
    "ch2cl2": {"1H": [5.32, 1.52], "13C": [(53.84, 0.45)]},
    "dichloromethane": {"1H": [5.32, 1.52], "13C": [(53.84, 0.45)]},
    "thf": {"1H": [3.58, 1.72, 2.46], "13C": [(67.21, 0.45), (25.31, 0.45)]},
    "pyridine": {"1H": [8.74, 7.58, 7.22, 4.96], "13C": [(150.35, 0.4), (135.91, 0.4), (123.87, 0.4)]},
    "toluene": {"1H": [7.09, 7.00, 6.98, 2.09, 0.43], "13C": [(137.48, 0.4), (128.87, 0.4), (127.96, 0.4),
                                                            (125.13, 0.4), (20.43, 0.6)]},
}
_SOLVENT_ALIASES = {"cdcl3": "chloroform", "dmso-d6": "dmso", "dmsod6": "dmso", "cd3od": "methanol",
                    "methanol-d4": "methanol", "acetone-d6": "acetone", "c6d6": "benzene", "d2o": "water",
                    "cd3cn": "acetonitrile", "cd2cl2": "ch2cl2", "thf-d8": "thf", "pyridine-d5": "pyridine",
                    "toluene-d8": "toluene"}


def solvent_key(name: str) -> str:
    """'CDCl3', 'CHLOROFORM-d', 'MeOD', 'DMSO-d6' ... -> the ORCA solvent name used in SOLVENT_PEAKS."""
    k = (name or "").strip().lower()
    k = _SOLVENT_ALIASES.get(k, k)
    k = re.sub(r"-d\d*$", "", k)
    return {"meoh": "methanol", "meod": "methanol", "h2o": "water", "dmso": "dmso", "(cd3)2co": "acetone",
            "acn": "acetonitrile", "mecn": "acetonitrile", "dcm": "ch2cl2", "tol": "toluene"}.get(k, k)


def solvent_peak_list(solvent: str, nucleus: str) -> list:
    """[(ppm, half-width)] of the residual solvent, water and TMS peaks to leave out."""
    key = solvent_key(solvent)
    sp = SOLVENT_PEAKS.get(key, {})
    if nucleus == "1H":
        return [(p, 0.03) for p in sp.get("1H", [])] + [(0.0, 0.03)]
    if nucleus == "13C":
        return list(sp.get("13C", [])) + [(0.0, 0.3)]
    return []


def pick_peaks(spec: dict, threshold: float = 0.01) -> list:
    """Peak maxima of a measured spectrum: [{'ppm', 'height'}], tallest first not guaranteed.
    A peak must stand above `threshold` x the tallest peak and 8 x the noise, and be a real maximum
    (prominence), so ripples on top of a big line are not counted."""
    x, y = spec["ppm"], spec["y"]
    if spec.get("kind") == "peaks" or len(y) < 5:
        top = max(abs(y).max(), 1e-30) if len(y) else 1.0
        return [{"ppm": float(a), "height": float(b) / top if top else 1.0} for a, b in zip(x, y)]
    d = np.diff(y)
    noise = 1.4826 * float(np.median(np.abs(d - np.median(d)))) / np.sqrt(2.0)
    top = float(y.max())
    thr = max(threshold * top, 8.0 * noise)
    i = np.nonzero((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > thr))[0] + 1
    peaks = []
    for k in i:
        left = np.nonzero(y[:k] > y[k])[0]
        right = np.nonzero(y[k + 1:] > y[k])[0]
        lmin = y[(left[-1] if len(left) else 0):k].min()
        rmin = y[k + 1:(k + 1 + right[0]) if len(right) else len(y)].min()
        if y[k] - max(lmin, rmin) < max(4.0 * noise, 0.5 * threshold * top):
            continue
        a, b_, c = y[k - 1], y[k], y[k + 1]
        den = a - 2 * b_ + c
        off = 0.5 * (a - c) / den if den else 0.0
        pos = x[k] + off * (x[k + 1] - x[k - 1]) / 2.0
        peaks.append({"ppm": float(pos), "height": float(b_ / top)})
    return peaks


def h_multiplets(spec: dict, peaks: list, gap_hz: float = 20.0) -> list:
    """Group 1H lines into multiplets: [{'ppm' (centre), 'lo', 'hi', 'lines', 'area', 'solvent'}].
    Lines marked 'solvent' stay single groups, so a CHCl3 line inside an aromatic multiplet is taken out
    without throwing the multiplet away."""
    mhz = spec.get("mhz") or 400.0
    gap = gap_hz / mhz
    pk = sorted((p for p in peaks if not p.get("solvent")), key=lambda p: p["ppm"])
    groups = []
    for p in pk:
        if groups and p["ppm"] - groups[-1][-1]["ppm"] < gap:
            groups[-1].append(p)
        else:
            groups.append([p])
    out = []
    x, y = spec["ppm"], spec["y"].copy()
    for p in peaks:                                     # solvent lines do not count in the integrals
        if p.get("solvent"):
            y[np.abs(x - p["ppm"]) < 1.5 / mhz] = 0.0
    pad = 3.0 / mhz
    for g in groups:
        lo, hi = g[0]["ppm"], g[-1]["ppm"]
        w = np.array([p["height"] for p in g])
        centre = float(np.dot(w, [p["ppm"] for p in g]) / w.sum())
        if spec.get("kind") == "spectrum" and len(x) > 3:
            sel = (x >= lo - pad) & (x <= hi + pad)
            area = float(np.trapezoid(y[sel], x[sel])) if hasattr(np, "trapezoid") else float(np.trapz(y[sel], x[sel]))
        else:
            area = float(w.sum())
        out.append({"ppm": centre, "lo": lo, "hi": hi, "lines": len(g), "area": max(area, 0.0), "solvent": False})
    for p in peaks:
        if p.get("solvent"):
            out.append({"ppm": p["ppm"], "lo": p["ppm"], "hi": p["ppm"], "lines": 1, "area": 0.0, "solvent": True})
    return out


def align_shifts(calc: list, exp: list, skip_calc: float, skip_exp: list, share: float) -> list:
    """Order-preserving assignment of computed shifts to measured peaks (both sorted ascending).
    calc: [ppm]; exp: [ppm]; skip_exp: cost of leaving each measured peak unused; share: cost of a second
    computed shift on the same peak (overlap). Returns, per computed shift, the index of its peak or None."""
    n, m = len(calc), len(exp)
    INF = float("inf")
    dp = np.full((n + 1, m + 1, 2), INF)
    back = {}
    dp[0, 0, 0] = 0.0
    for i in range(n + 1):
        for j in range(m + 1):
            for u in (0, 1):
                c = dp[i, j, u]
                if c == INF:
                    continue
                if i < n and j < m:                     # calc i -> peak j
                    v = c + abs(calc[i] - exp[j]) + (share if u else 0.0)
                    if v < dp[i + 1, j, 1]:
                        dp[i + 1, j, 1], back[(i + 1, j, 1)] = v, (i, j, u, "a")
                if i < n:                               # calc i unassigned
                    v = c + skip_calc
                    if v < dp[i + 1, j, u]:
                        dp[i + 1, j, u], back[(i + 1, j, u)] = v, (i, j, u, "s")
                if j < m:                               # close peak j
                    v = c + (0.0 if u else skip_exp[j])
                    if v < dp[i, j + 1, 0]:
                        dp[i, j + 1, 0], back[(i, j + 1, 0)] = v, (i, j, u, "c")
    res = [None] * n
    state = (n, m, 0)
    while state in back:
        i, j, u, how = back[state]
        if how == "a":
            res[i] = j
        state = (i, j, u)
    return res


def _scaling_fit(calc, exp):
    """Smith-Goodman scaling: fit calc = a*exp + b on the matched pairs -> (a, b); (1, 0) if too few."""
    calc, exp = np.asarray(calc, float), np.asarray(exp, float)
    if len(calc) < 3 or np.ptp(exp) < 1e-6:
        return 1.0, 0.0
    a, b = np.polyfit(exp, calc, 1)
    return (float(a), float(b)) if abs(a) > 1e-6 else (1.0, 0.0)


_MEASURED_CACHE = {}


def load_measured(cfg) -> dict:
    """{nucleus: {'spec', 'peaks', 'multiplets', 'solvent_hits'}} for the MEASURED_SPECTRA files (read once)."""
    ms = cfg.get("measured") or {}
    key = json.dumps({k: v for k, v in ms.items()}, sort_keys=True, default=str)
    stamp = tuple((Path(ms[n]).stat().st_mtime if (ms.get(n) or "").strip() and Path(ms[n]).is_file() else 0)
                  for n in ("1H", "13C"))
    hit = _MEASURED_CACHE.get(key)
    if hit and hit[0] == stamp:
        return hit[1]
    out = {}
    for nuc in ("1H", "13C"):
        f = (ms.get(nuc) or "").strip()
        if not f:
            continue
        p = Path(f).expanduser()
        if not p.is_file():
            log(f"  (measured {nuc} spectrum not found: {p})")
            continue
        try:
            spec = read_jcamp(p, nuc, _num(ms.get("mhz")))
        except Exception as e:
            log(f"  (measured {nuc} spectrum {p.name} could not be read: {e})")
            continue
        if spec["nucleus"] and spec["nucleus"] != nuc:
            log(f"  (WARNING: {p.name} is a {spec['nucleus']} spectrum but was given as {nuc})")
        peaks = pick_peaks(spec, float(ms.get("peak_threshold", 0.01)))
        out[nuc] = {"spec": spec, "peaks": peaks}
        log(f"Measured {nuc} spectrum: {p.name}  ({spec['kind']}, {len(spec['ppm'])} points, "
            f"{spec['ppm'].min():.2f} to {spec['ppm'].max():.2f} ppm, "
            f"{spec['mhz'] or '?'} MHz, solvent {spec['solvent'] or '?'}; {len(peaks)} peaks picked)" +
            ("".join(f"\n    note: {n}" for n in spec["notes"])))
    _MEASURED_CACHE[key] = (stamp, out)
    return out


def compare_measured(cfg, m, delta, out: dict, res: Path) -> dict:
    """Match one candidate's computed shifts to the measured peaks. Writes results/spectrum_match.csv.
    Returns {nucleus: {'rows', 'errors', 'scaled_errors', 'MAE', ...}} (empty without measured spectra)."""
    ms = cfg.get("measured") or {}
    want = (ms.get("solvent") or "").strip().lower()
    if want and solvent_key(want) != solvent_key(m.solvent):
        return {}
    meas = load_measured(cfg)
    if not meas:
        return {}
    excl = set(cfg["heavy_atoms"]["exclude_from_stats"])
    result = {}
    for nuc, md in meas.items():
        spec, peaks = md["spec"], [dict(p) for p in md["peaks"]]
        solv = solvent_peak_list(spec["solvent"] if solvent_key(spec["solvent"]) in SOLVENT_PEAKS else m.solvent, nuc)
        for pk in peaks:
            pk["solvent"] = nuc != "1H" and any(abs(pk["ppm"] - sp) <= hw for sp, hw in solv)
        if nuc == "1H" and peaks:                       # 1H: only the line nearest to each solvent position,
            for sp, hw in solv:                         # so a multiplet next to CHCl3 keeps its other lines
                near = min(peaks, key=lambda q: abs(q["ppm"] - sp))
                if abs(near["ppm"] - sp) <= 0.035:
                    near["solvent"] = True
        if nuc == "1H":
            envs = h_environments(m, delta)
            calc = [{"label": e["name"], "atoms": e["atoms"], "ppm": e["delta"], "n": len(e["atoms"])}
                    for e in envs]
            groups = h_multiplets(spec, peaks, float(ms.get("multiplet_gap_hz", 20.0)))
        else:
            sym = nuc.lstrip("0123456789")
            idx = [i for i in range(len(m.syms)) if m.syms[i] == sym and not np.isnan(delta[i])]
            calc, seen = [], {}
            for i in idx:                               # equivalent atoms (same averaged shift) -> one line
                key = round(float(delta[i]), 3)
                gid = next((g for g in m.groups if i in g), None)
                if gid is not None and tuple(gid) in seen:
                    seen[tuple(gid)]["atoms"].append(i)
                    seen[tuple(gid)]["n"] += 1
                    continue
                c = {"label": f"{sym}{i}", "atoms": [i], "ppm": float(delta[i]), "n": 1}
                calc.append(c)
                if gid is not None:
                    seen[tuple(gid)] = c
            groups = [{"ppm": p["ppm"], "lo": p["ppm"], "hi": p["ppm"], "lines": 1, "area": p["height"],
                       "solvent": p["solvent"]} for p in peaks]
        use = sorted([g for g in groups if not g["solvent"]], key=lambda g: g["ppm"])
        for c in calc:
            c["hala"] = "/".join(sorted({m.hala[a] for a in c["atoms"] if a in m.hala}))
            c["in_stats"] = not ({m.hala[a] for a in c["atoms"] if a in m.hala} & excl)
        cs = sorted(calc, key=lambda c: c["ppm"])
        if nuc == "1H":
            tot = sum(g["area"] for g in use) or 1.0
            nh = sum(c["n"] for c in cs)
            for g in use:
                g["nH"] = g["area"] / tot * nh
            skip_exp = [0.3 * min(max(g["nH"], 0.05), 3.0) for g in use]
            assign = align_shifts([c["ppm"] for c in cs], [g["ppm"] for g in use], 0.8, skip_exp, 0.15)
        else:
            skip_exp = [4.0] * len(use)
            assign = align_shifts([c["ppm"] for c in cs], [g["ppm"] for g in use], 12.0, skip_exp, 2.0)
        for c, j in zip(cs, assign):
            c["peak"] = use[j] if j is not None else None
        ok = [c for c in cs if c["peak"] is not None and c["in_stats"]]
        errs = [c["ppm"] - c["peak"]["ppm"] for c in ok]
        a, b = _scaling_fit([c["ppm"] for c in ok], [c["peak"]["ppm"] for c in ok])
        for c in cs:
            c["scaled"] = (c["ppm"] - b) / a
        serr = [c["scaled"] - c["peak"]["ppm"] for c in ok]
        used = {id(c["peak"]) for c in cs if c["peak"] is not None}
        # DP4 terms, the same measured peaks for every candidate: one term per main measured peak (mean
        # error of the shifts assigned to it, or the nearest computed shift if none was), plus one term per
        # computed shift that found no peak (distance to the nearest main peak).
        stat = [c for c in cs if c["in_stats"]]
        if nuc == "1H":
            major = [g for g in use if g.get("nH", 0) >= 0.5]
        else:
            hs = [c["peak"]["area"] for c in ok] or [g["area"] for g in use]
            major = [g for g in use if g["area"] >= 0.2 * float(np.median(hs))] if hs else []
        dp4_err = []
        for g in major:
            on = [c["scaled"] for c in stat if c["peak"] is g]
            if on:
                dp4_err.append(float(np.mean(on)) - g["ppm"])
            elif stat:
                dp4_err.append(min((c["scaled"] - g["ppm"] for c in stat), key=abs))
        for c in stat:
            if c["peak"] is None and major:
                dp4_err.append(min((c["scaled"] - g["ppm"] for g in major), key=abs))
        result[nuc] = {"rows": cs, "errors": errs, "scaled_errors": serr, "dp4_errors": dp4_err, "groups": groups,
                       "unmatched_peaks": [g for g in use if id(g) not in used],
                       "MAE": float(np.mean(np.abs(errs))) if errs else float("nan"),
                       "MAE_scaled": float(np.mean(np.abs(serr))) if serr else float("nan"),
                       "n": len(errs), "file": spec["file"]}
    if result:
        with open(res / "spectrum_match.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["nucleus", "label", "atoms", "HALA", "in_stats", "calc_ppm", "measured_ppm",
                        "error", "calc_scaled", "error_scaled", "measured_range", "measured_nH", "lines"])
            for nuc, r in result.items():
                for c in sorted(r["rows"], key=lambda c: -c["ppm"]):
                    p = c["peak"]
                    w.writerow([nuc, c["label"], " ".join(map(str, c["atoms"])), c["hala"],
                                "yes" if c["in_stats"] else "no", f"{c['ppm']:.3f}",
                                f"{p['ppm']:.3f}" if p else "not found",
                                f"{c['ppm'] - p['ppm']:+.3f}" if p else "",
                                f"{c['scaled']:.3f}",
                                f"{c['scaled'] - p['ppm']:+.3f}" if p else "",
                                f"{p['hi']:.3f}-{p['lo']:.3f}" if p and p["hi"] != p["lo"] else "",
                                f"{p['nH']:.2f}" if p and "nH" in p else "", p["lines"] if p else ""])
                for g in sorted(r["unmatched_peaks"], key=lambda g: -g["ppm"]):
                    w.writerow([nuc, "(unassigned measured peak)", "", "", "", "", f"{g['ppm']:.3f}", "", "", "",
                                f"{g['hi']:.3f}-{g['lo']:.3f}" if g["hi"] != g["lo"] else "",
                                f"{g['nH']:.2f}" if "nH" in g else "", g["lines"]])
        for nuc, r in result.items():
            log(f"    measured {nuc}: {r['n']} shifts matched, MAE {r['MAE']:.3f} ppm "
                f"(after scaling {r['MAE_scaled']:.3f}); {len(r['unmatched_peaks'])} measured peaks left over")
    return result


def measured_overlay(cfg, match: dict = None) -> dict:
    """{nucleus: {'x', 'y', 'marks': [(ppm, label)], 'solvent': [ppm]}} for drawing under the simulated spectra."""
    meas = load_measured(cfg)
    out = {}
    for nuc, md in meas.items():
        spec = md["spec"]
        marks, solv = [], []
        if match and nuc in match:
            by_peak = {}
            for c in match[nuc]["rows"]:
                if c["peak"] is not None:
                    by_peak.setdefault(id(c["peak"]), (c["peak"]["ppm"], []))[1].append(c["label"])
            marks = [(p, ", ".join(l)) for p, l in by_peak.values()]
            solv = [g["ppm"] for g in match[nuc]["groups"] if g["solvent"]]
        out[nuc] = {"x": spec["ppm"], "y": spec["y"], "kind": spec["kind"], "marks": marks, "solvent": solv,
                    "name": Path(spec["file"]).name}
    return out


def write_excel(cfg, results: dict, extra_tables: dict) -> Path:
    """Every CSV of every molecule's results folder, plus summary tables, in one workbook."""
    from openpyxl import Workbook
    from openpyxl.styles import Font
    wd = Path(cfg["workdir"])
    wb = Workbook()
    ws = wb.active
    ws.title = "Summary"
    bold = Font(bold=True)
    r = 1
    for title, rows in extra_tables.items():
        if not rows:
            continue
        ws.cell(r, 1, title).font = bold
        r += 1
        for row in rows:
            for c, v in enumerate(row, 1):
                ws.cell(r, c, v)
            r += 1
        r += 1
    used = {"Summary"}
    nested = any("/" in n for n in results)
    if nested:                                  # benchmark: numbered sheets, the numbers are listed on Summary
        ws.cell(r, 1, "Sheet numbers").font = bold
        r += 1
        for k, name in enumerate(results, 1):
            ws.cell(r, 1, k)
            ws.cell(r, 2, name)
            r += 1
    for k_mol, name in enumerate(results, 1):
        res = wd / name / "results"
        for csvf in sorted(res.glob("*.csv")):
            sheet = (f"{k_mol}-{csvf.stem}" if nested else f"{name}-{csvf.stem}")[:31]
            sheet = re.sub(r"[\\/*?:\[\]]", "_", sheet)
            k = 2
            while sheet in used:
                sheet = f"{name}-{csvf.stem}"[:28] + f"-{k}"
                k += 1
            used.add(sheet)
            sh = wb.create_sheet(sheet)
            with open(csvf, newline="") as fh:
                for i, row in enumerate(csv.reader(fh), 1):
                    for c, v in enumerate(row, 1):
                        try:
                            v = float(v) if v.strip() and not v.strip().isalpha() else v
                        except ValueError:
                            pass
                        cell = sh.cell(i, c, v)
                        if i == 1:
                            cell.font = bold
    out = wd / "results_all.xlsx"
    wb.save(out)
    return out


# ================================================================================ drawings and tables
def _fmt_list(vals, nd=2):
    u = []
    for v in vals:
        r = round(float(v), nd)
        if r not in u:
            u.append(r)
    return "/".join(f"{x:.{nd}f}" for x in sorted(u))


def h_environments(m, delta):
    """Distinct proton environments, named H@C1, or H@C1a / H@C1b for diastereotopic pairs."""
    gid = {i: tuple(g) for g in m.groups for i in g}
    seen, envs = set(), []
    for i, s in enumerate(m.syms):
        if s != "H" or np.isnan(delta[i]):
            continue
        g = gid.get(i, (i,))
        if g in seen:
            continue
        seen.add(g)
        heavy = sorted({attached_heavy(m.mol, a) for a in g})
        envs.append({"atoms": list(g), "heavy": heavy, "delta": float(delta[i])})
    envs.sort(key=lambda e: (e["heavy"][0], e["delta"]))
    per_heavy = {}
    for e in envs:
        per_heavy.setdefault(tuple(e["heavy"]), []).append(e)
    for key, lst in per_heavy.items():
        base = "H@" + ",".join(f"{m.syms[h]}{h}" for h in key)
        for k, e in enumerate(lst):
            e["name"] = base + ("abcdefgh"[k] if len(lst) > 1 else "")
    return envs


def _draw(mol2d, notes: dict, path_base: Path, legend: str, bond_notes: dict = None):
    m = Chem.Mol(mol2d)
    for a in m.GetAtoms():
        if a.GetIdx() in notes:
            a.SetProp("atomNote", notes[a.GetIdx()])
    for b, txt in (bond_notes or {}).items():
        m.GetBondWithIdx(b).SetProp("bondNote", txt)
    for kind in ("svg", "png"):
        try:
            d = rdMolDraw2D.MolDraw2DSVG(900, 650) if kind == "svg" else rdMolDraw2D.MolDraw2DCairo(1800, 1300)
        except Exception:
            continue    # an RDKit build without Cairo: SVG only
        o = d.drawOptions()
        o.annotationFontScale = 0.9
        o.legendFontSize = 22 if kind == "svg" else 44
        rdMolDraw2D.PrepareAndDrawMolecule(d, m, legend=legend)
        d.FinishDrawing()
        data = d.GetDrawingText()
        with open(f"{path_base}.{kind}", "w" if kind == "svg" else "wb") as fh:
            fh.write(data)
    return m


def labelled_mols(m, delta):
    mol2d = Chem.RemoveHs(m.mol, updateExplicitCount=True)   # heavy atoms keep their numbers
    Chem.rdDepictor.Compute2DCoords(mol2d)
    c_notes, h_notes, idx_notes = {}, {}, {}
    for a in mol2d.GetAtoms():
        i = a.GetIdx()
        idx_notes[i] = str(i)
        if m.syms[i] == "C" and not np.isnan(delta[i]):
            c_notes[i] = f"{delta[i]:.1f}"
        hs = [n.GetIdx() for n in m.mol.GetAtomWithIdx(i).GetNeighbors()
              if n.GetSymbol() == "H" and not np.isnan(delta[n.GetIdx()])]
        if hs:
            h_notes[i] = _fmt_list(delta[hs])
    return mol2d, c_notes, h_notes, idx_notes


_J_COLORS = {1: "#1F77B4", 2: "#2E8B57", 3: "#4B2A7B", 4: "#D9822B", 5: "#C0392B"}


def _coupling_sets(m, J, cfg) -> dict:
    """{(A, B, tag): [(group_i, group_j, nJ, value)]}, one entry per pair of equivalence groups.
    tag: '2J-3J' or '4J' for homonuclear, '1J', '2J', '3J' for heteronuclear (one picture each)."""
    thr = cfg["couplings"]["min_report"]
    dist = Chem.GetDistanceMatrix(m.mol)
    gid = {i: tuple(sorted(g)) for g in m.groups for i in g}
    nuc = [i for i, s in enumerate(m.syms) if not np.all(np.isnan(J[i]))]
    seen, out = set(), {}
    for x, i in enumerate(nuc):
        for j in nuc[x + 1:]:
            v = J[i, j]
            if np.isnan(v) or abs(v) < thr:
                continue
            gi, gj = gid.get(i, (i,)), gid.get(j, (j,))
            if gi == gj:
                continue                    # within one equivalent set: not observable
            key = tuple(sorted((gi, gj)))
            if key in seen:
                continue
            seen.add(key)
            a, b = sorted((m.syms[i], m.syms[j]), key=lambda s: (s != "H", s))
            nb = int(dist[i, j])
            if a == b:
                if nb > 4:
                    continue
                tag = "1J" if nb == 1 else "2J-3J" if nb <= 3 else "4J"
            else:
                if nb > 3:
                    continue
                tag = f"{nb}J"
            ii, jj = (i, j) if m.syms[i] == a else (j, i)
            out.setdefault((a, b, tag), []).append((gid.get(ii, (ii,)), gid.get(jj, (jj,)), nb, float(v)))
    return out


def draw_couplings(m, J, res: Path, cfg) -> dict:
    """One picture per coupling type (1H-1H, 1H-13C one-bond, 1H-13C long-range, ...): structure with all
    H drawn, a double-headed arrow between the coupled nuclei and the J value (Hz) at the middle of the arrow."""
    import io
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image
    sets = _coupling_sets(m, J, cfg)
    if not sets:
        return {}
    mh = Chem.Mol(m.mol)
    try:
        Chem.rdDepictor.SetPreferCoordGen(True)
    except Exception:
        pass
    Chem.rdDepictor.Compute2DCoords(mh)
    for a in mh.GetAtoms():
        if a.GetSymbol() != "H":
            a.SetProp("atomNote", str(a.GetIdx()))
    W, H = 1600, 1200
    d = rdMolDraw2D.MolDraw2DCairo(W, H)
    o = d.drawOptions()
    o.annotationFontScale = 0.6
    o.padding = 0.08
    o.bondLineWidth = 2
    dm = rdMolDraw2D.PrepareMolForDrawing(mh, addChiralHs=False)
    d.DrawMolecule(dm)
    d.FinishDrawing()
    xy = {i: (d.GetDrawCoords(i).x, d.GetDrawCoords(i).y) for i in range(dm.GetNumAtoms())}
    base = Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB")
    written = {}
    for (a, b, tag), pairs in sorted(sets.items()):
        ia, ib = ISOTOPE.get(a, a), ISOTOPE.get(b, b)
        name = f"{ia}-{ib}_{tag}"
        what = f"{ia}-{ib} couplings, " + {"2J-3J": "geminal and vicinal (2J, 3J)", "4J": "long-range (4J)",
                                          "1J": "one-bond (1J)", "2J": "two-bond (2J)",
                                          "3J": "three-bond (3J)"}.get(tag, tag)
        fig = plt.figure(figsize=(W / 150, H / 150 + 0.9), dpi=150)
        ax = fig.add_axes([0, 0.07, 1, 0.86])
        ax.imshow(base)
        ax.set_xlim(0, W)
        ax.set_ylim(H, 0)
        ax.axis("off")
        used = set()
        for ga, gb, nb, v in sorted(pairs, key=lambda t: -abs(t[3])):
            # for an equivalent set (CH3) use the member closest to the partner
            i, j = min(((p, q) for p in ga for q in gb),
                       key=lambda pq: np.hypot(xy[pq[0]][0] - xy[pq[1]][0], xy[pq[0]][1] - xy[pq[1]][1]))
            (x1, y1), (x2, y2) = xy[i], xy[j]
            c = _J_COLORS.get(nb, "#555555")
            rad = 0.0 if nb == 1 else 0.18
            ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                        arrowprops=dict(arrowstyle="<->", color=c, lw=1.5, alpha=0.9, shrinkA=10, shrinkB=10,
                                        mutation_scale=13, connectionstyle=f"arc3,rad={rad}"))
            # label at the middle of the (curved) arrow: half-way to the Bezier control point
            mx = (x1 + x2) / 2 - rad * (y2 - y1) / 2
            my = (y1 + y2) / 2 + rad * (x2 - x1) / 2
            L = max(1.0, np.hypot(x2 - x1, y2 - y1))
            px, py = -(y2 - y1) / L, (x2 - x1) / L                         # unit normal to the arrow
            sgn = 1 if rad >= 0 else -1
            for _ in range(6):        # keep the label off atom symbols and off earlier labels
                near_atom = any(np.hypot(mx - ax_, my - ay_) < 30 for ax_, ay_ in xy.values())
                near_lab = any(np.hypot(mx - lx, my - ly) < 30 for lx, ly in used)
                if not (near_atom or near_lab):
                    break
                mx, my = mx + sgn * 16 * px, my + sgn * 16 * py
            used.add((mx, my))
            ax.text(mx, my, f"{v:.1f}", color=c, fontsize=7.5, ha="center", va="center", weight="bold",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=c, lw=0.6, alpha=0.95))
        fig.text(0.5, 0.965, f"{m.name}: {what}, Hz  ({m.solvent or 'gas phase'})", ha="center", va="center",
                 fontsize=11, weight="bold", color=_BRAND if "_BRAND" in globals() else "#000000")
        ns = sorted({p[2] for p in pairs})
        handles = [plt.Line2D([0], [0], color=_J_COLORS.get(n, "#555555"), lw=2) for n in ns]
        fig.legend(handles, [f"{n}J" for n in ns], loc="lower center", ncol=len(ns), frameon=False, fontsize=9)
        fig.text(0.99, 0.01, f"|J| >= {cfg['couplings']['min_report']} Hz; equivalent H (CH3) drawn once; "
                 "numbers = heavy-atom index", ha="right", va="bottom", fontsize=6.5, color="#777777")
        out = res / f"{m.fname}_J_{name}.png"
        fig.savefig(out, dpi=150)
        plt.close(fig)
        written[f"J_{name}"] = out
    return written


def write_coupling_grids(cfg, per_mol: dict):
    """candidates_J_<type>.png: the coupling pictures of all candidates side by side."""
    from PIL import Image
    wd = Path(cfg["workdir"])
    if any("/" in n for n in per_mol) or len(per_mol) < 2:
        return
    for key in sorted({k for d in per_mol.values() for k in d}):
        ims = [Image.open(d[key]) for d in per_mol.values() if key in d]
        if len(ims) < 2:
            continue
        cols = 2
        w, h = max(i.width for i in ims), max(i.height for i in ims)
        rows = (len(ims) + cols - 1) // cols
        grid = Image.new("RGB", (cols * w, rows * h), "white")
        for k, im in enumerate(ims):
            grid.paste(im, ((k % cols) * w, (k // cols) * h))
        grid.thumbnail((2400, 2400 * rows // cols + 10))
        grid.save(wd / f"candidates_{key}.png")

def write_outputs(m, delta, ref_label, J, res: Path, cfg) -> dict:
    mol2d, c_notes, h_notes, idx_notes = labelled_mols(m, delta)
    title = f"{m.name}  ({m.solvent or 'gas phase'}, {ref_label})"
    drawn = {}
    if c_notes:
        drawn["13C"] = _draw(mol2d, c_notes, res / f"{m.fname}_13C", f"13C shifts (ppm): {title}")
    if h_notes:
        drawn["1H"] = _draw(mol2d, h_notes, res / f"{m.fname}_1H", f"1H shifts (ppm): {title}")
    _draw(mol2d, idx_notes, res / f"{m.fname}_atom_numbers", f"atom numbers: {m.name}")
    others = [el for el in cfg["nmr"]["nuclei"] if el not in ("H", "C")]
    for el in others:
        notes = {i: f"{delta[i]:.1f}" for i in range(mol2d.GetNumAtoms())
                 if m.syms[i] == el and not np.isnan(delta[i])}
        if notes:
            iso = ISOTOPE.get(el, el)
            drawn[iso] = _draw(mol2d, notes, res / f"{m.fname}_{iso}", f"{iso} shifts (ppm): {title}")

    envs = h_environments(m, delta)
    with open(res / "shifts_by_position.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["heavy_atom", "element", "delta_heavy", "H_environment", "H_atoms", "nH", "delta_H", "HALA"])
        for a in mol2d.GetAtoms():
            i = a.GetIdx()
            hen = [e for e in envs if i in e["heavy"]]
            dh = "" if np.isnan(delta[i]) else f"{delta[i]:.2f}"
            if not hen:
                w.writerow([i, m.syms[i], dh, "", "", 0, "", m.hala.get(i, "")])
            for e in hen:
                w.writerow([i, m.syms[i], dh, e["name"], " ".join(map(str, e["atoms"])), len(e["atoms"]),
                            f"{e['delta']:.2f}", m.hala.get(i, "") or m.hala.get(e["atoms"][0], "")])

    lines = [f"{m.name}   {m.smiles}   solvent: {m.solvent or 'gas phase'}   shifts: {ref_label}", ""]
    drawn_j = {}
    if J is not None:
        dist = Chem.GetDistanceMatrix(m.mol)
        rows = []
        for x, ea in enumerate(envs):
            for eb in envs[x + 1:]:
                i, j = ea["atoms"][0], eb["atoms"][0]
                if np.isnan(J[i, j]):
                    continue
                rows.append((ea, eb, int(dist[i, j]), float(J[i, j])))
        with open(res / "couplings.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["env_A", "atoms_A", "delta_A", "env_B", "atoms_B", "delta_B", "nJ_bonds", "J_Hz"])
            for ea, eb, nb, val in rows:
                w.writerow([ea["name"], " ".join(map(str, ea["atoms"])), f"{ea['delta']:.2f}", eb["name"],
                            " ".join(map(str, eb["atoms"])), f"{eb['delta']:.2f}", nb, f"{val:.2f}"])
        thr = cfg["couplings"]["min_report"]
        try:
            drawn_j = draw_couplings(m, J, res, cfg)
        except Exception as e:
            drawn_j = {}
            log(f"  (could not draw the coupling pictures: {e})")
        lines.append(f"1H list (|J| >= {thr} Hz; ORCA coupling terms: {cfg['couplings']['terms']})")
        for e in sorted(envs, key=lambda e: -e["delta"]):
            js = []
            for ea, eb, nb, val in rows:
                if e is ea or e is eb:
                    other = eb if e is ea else ea
                    if abs(val) >= thr:
                        js.append((abs(val), f"{nb}J({other['name']}) = {val:.1f} Hz"))
            js.sort(reverse=True)
            lines.append(f"  {e['delta']:6.2f}  {len(e['atoms'])}H  {e['name']:<12s} "
                         + ("; ".join(t for _, t in js) if js else "-"))
    else:
        lines.append("1H list (no couplings computed)")
        for e in sorted(envs, key=lambda e: -e["delta"]):
            lines.append(f"  {e['delta']:6.2f}  {len(e['atoms'])}H  {e['name']}")
    cs = [(delta[i], i) for i in range(len(m.syms)) if m.syms[i] == "C" and not np.isnan(delta[i])]
    if cs:
        lines += ["", "13C list"]
        seen = set()
        gid = {i: tuple(g) for g in m.groups for i in g}
        for d, i in sorted(cs, reverse=True):
            g = gid.get(i, (i,))
            if g in seen:
                continue
            seen.add(g)
            flag = f"   [HALA {m.hala[i]}: spin-orbit shift not included]" if i in m.hala else ""
            lines.append(f"  {d:7.2f}  C{','.join(map(str, g))}{flag}")
    gid2 = {i: tuple(g) for g in m.groups for i in g}
    for el in others:
        xs = [(delta[i], i) for i in range(len(m.syms)) if m.syms[i] == el and not np.isnan(delta[i])]
        if not xs:
            continue
        comp, _, dref = REF_COMPOUNDS[el]
        lines += ["", f"{ISOTOPE.get(el, el)} list (vs {comp}" + (f", on the scale where {comp} is {dref} ppm" if dref
                                                                  else "") + ")"]
        seen = set()
        for d, i in sorted(xs, reverse=True):
            g = gid2.get(i, (i,))
            if g in seen:
                continue
            seen.add(g)
            flag = f"   [HALA {m.hala[i]}: spin-orbit shift not included]" if i in m.hala else ""
            lines.append(f"  {d:8.2f}  {el}{','.join(map(str, g))}{flag}")
    hala_h = [e["name"] for e in envs if any(a in m.hala for a in e["atoms"])]
    if hala_h:
        lines += ["", "Near a heavy atom (HALA, scalar calculation misses spin-orbit shift): " + ", ".join(hala_h)]
    (res / "nmr_report.txt").write_text("\n".join(lines) + "\n")
    return {"drawn": drawn, "lines": lines, "jpics": drawn_j}


def write_grids(cfg, drawn_by_mol: dict):
    wd = Path(cfg["workdir"])
    if any("/" in n for n in drawn_by_mol):      # benchmark: too many combinations for one picture
        return
    for nuc in sorted({k for d in drawn_by_mol.values() for k in d}):
        mols = [(n, d[nuc]) for n, d in drawn_by_mol.items() if nuc in d]
        if len(mols) < 2:
            continue
        try:
            img = Draw.MolsToGridImage([m for _, m in mols], molsPerRow=2, subImgSize=(700, 500),
                                       legends=[f"{n}  ({'1H-1H J, Hz' if nuc == 'J' else nuc + ' ppm'})"
                                                for n, _ in mols])
            img.save(str(wd / f"candidates_{nuc}.png"))
        except Exception as e:
            log(f"  (could not write candidates_{nuc}.png: {e}; pip install pillow)")


# ================================================================================ pipeline
class Molecule:
    """One candidate (or a TMS reference). Folders under WORKING_DIR/<name>/:
    1_Setup  2_Conformer_search  3_Optimization/cNNN  4_NMR/cNNN  5_J_coupling/cNNN  results"""

    def __init__(self, cfg: dict, name: str, spec, single_conformer: bool = False, shared: str = None):
        spec = {"smiles": spec} if isinstance(spec, str) else dict(spec)
        self.cfg = copy.deepcopy(cfg)
        for k in ("solvent", "solvent_xtb", "charge", "multiplicity"):
            if k in spec:
                self.cfg[k] = spec[k]
        if "solvent" in spec and "solvent_xtb" not in spec:
            self.cfg["solvent_xtb"] = spec["solvent"] or ""
        self.name, self.smiles = name, spec["smiles"]
        self.single = single_conformer
        self.root = Path(cfg["workdir"]) / name
        self.fname = name.split("/")[0]                        # used in file names inside results
        self.sroot = Path(cfg["workdir"]) / (shared or name)     # conformers, optimisations, J (benchmark: shared)
        self.group = (self.cfg["solvent"] or "", "")
        self.level = ""
        self._migrate_old_folders()
        self.mol = mol_from_smiles(self.smiles)
        self.syms = symbols(self.mol)
        self.charge = self.cfg["charge"] if self.cfg["charge"] is not None else Chem.GetFormalCharge(self.mol)
        self.mult = self.cfg["multiplicity"]
        self.solvent = self.cfg["solvent"] or ""
        self.groups = []
        self.hala = hala_flags(self.mol, self.cfg["heavy_atoms"]["hala_elements"])
        self._check_basis()

    def _migrate_old_folders(self):
        """Folders written by earlier versions of this script get their new names, so work is reused."""
        if name_old := (f"_TMS_{self.name[len('TMS-reference_'):]}" if self.name.startswith("TMS-reference_") else None):
            old = self.root.parent / name_old
            if old.is_dir() and not self.root.exists():
                old.rename(self.root)
        for old, new in _OLD_DIRS.items():
            if (self.root / old).is_dir() and not (self.root / new).exists():
                (self.root / old).rename(self.root / new)

    def _reuse_check(self, j: Path, name: str, new_inp: str) -> None:
        """A finished job is reused only if it ran with the same settings as now. Otherwise its output is
        renamed to <name>.out.old_settings and the job runs again."""
        out, inp = j / f"{name}.out", j / f"{name}.inp"
        if not (terminated_normally(out) and inp.exists()):
            return
        norm = lambda t: sorted(l.strip() for l in t.splitlines()
                                if l.strip() and not l.strip().lower().startswith(("%pal", "%maxcore")))
        if norm(inp.read_text(errors="replace")) != norm(new_inp):
            old = j / f"{name}.out.old_settings"
            if old.exists():
                old.unlink()
            out.rename(old)
            log(f"  {self.name} | {JOB_LABEL.get(name, name)} {j.name}: settings changed since it ran, running it again")

    def _check_basis(self):
        if not self.cfg["validate_basis"]:
            return
        errors = []
        for stage in ("opt", "nmr") + (("couplings",) if self.cfg["couplings"]["enabled"] else ()):
            errors += check_stage(stage, self.cfg[stage], self.syms)
        if errors:
            raise ValueError(f"{self.name}: " + "\n  ".join(errors)
                             + "\n  (set VALIDATE_BASIS = False to skip this check)")

    def base(self, stage: str) -> Path:
        return self.sroot if stage in SHARED_DIRS else self.root

    def d(self, *parts) -> Path:
        p = self.base(parts[0] if parts else "").joinpath(*parts)
        p.mkdir(parents=True, exist_ok=True)
        return p

    def _execute(self, jobs, name) -> list:
        done = run_jobs(self.cfg, jobs, name, self.name)
        failed = [j for j in jobs if j not in done]
        if failed:
            log(f"  WARNING {self.name}: {len(failed)} {name} job(s) did not finish normally: "
                + ", ".join(j.name for j in failed) + f"  (see the {name}.out files)")
        return done

    def _make_groups(self):
        a = self.cfg["averaging"]
        extra = [] if self.single else a["groups"]
        if a["equivalence"] == "stereo":
            xyz = read_multixyz(self.sroot / DIR_SETUP / "input.xyz")[0][2]
            base = stereo_equivalence_groups(with_coords(self.mol, xyz))
            self.groups = equivalence_groups(self.mol, "none", [sorted(g) for g in base] + list(extra))
        else:
            self.groups = equivalence_groups(self.mol, a["equivalence"], extra)

    # ---------------------------------------------------------------- stages
    def setup(self):
        d = self.d(DIR_SETUP)
        if (d / "input.xyz").exists():
            lines = (d / "input.xyz").read_text(errors="replace").splitlines()
            old = lines[1].strip() if len(lines) > 1 else ""
            if old and old != self.smiles.strip():
                raise ValueError(f"{self.name}: the folder {self.root} was made for a different SMILES ({old}). "
                                 f"Give this molecule another name, or move that folder out of WORKING_DIR.")
        if not (d / "input.xyz").exists():
            m3d = embed(self.mol, self.cfg["conformers"]["seed"])
            write_xyz(d / "input.xyz", self.syms, m3d.GetConformer().GetPositions(), self.smiles)
        self._make_groups()
        write_atom_map(self.mol, self.groups, d / "atom_map.csv", d / "structure.png")

    def conformers(self):
        d = self.d(DIR_CONF)
        ens = d / "ensemble.xyz"
        if ens.exists():
            return
        c = self.cfg["conformers"]
        notes = {"method": "single RDKit structure" if self.single else c["method"], "found": None,
                 "dropped_bonding": [], "energy_unit": "kcal/mol"}
        if self.single:
            confs = [(0.0, read_multixyz(self.sroot / DIR_SETUP / "input.xyz")[0][2])]
        elif c["method"] == "rdkit":
            confs = rdkit_conformers(self.mol, c["rdkit_num_confs"], c["rdkit_prune_rms"],
                                     c["rdkit_window"], c["seed"])
            if self.cfg["stereo"].get("check", True):
                bad = [k for k, (_, xyz) in enumerate(confs) if not stereo_matches(self.mol, xyz)]
                if bad:
                    log(f"  {self.name}: {len(bad)} RDKit conformer(s) with a different configuration, dropped")
                    notes.setdefault("dropped_stereo", []).extend(k + 1 for k in bad)
                    confs = [cf for k, cf in enumerate(confs) if k not in bad]
            # each conformer is embedded on its own, so the two H of a CH2 (and the two methyls of a CMe2 or
            # isopropyl group) can come out swapped; put them back in the setup structure's handedness
            ref = read_multixyz(self.sroot / DIR_SETUP / "input.xyz")[0][2]
            syms = symbols(self.mol)
            confs = [(e, reorder_to_template(self.mol, syms, xyz, ref=ref)) for e, xyz in confs]
            notes["energy_unit"] = "kcal/mol (MMFF)"
        elif c["method"] == "goat":
            g = self.d(DIR_CONF, "goat")
            (g / "input.xyz").write_text((self.sroot / DIR_SETUP / "input.xyz").read_text())
            (g / "goat.inp").write_text(goat_input(self.cfg, self.charge, self.mult, "input.xyz"))
            if not self._execute([g], "goat"):
                raise RuntimeError(f"{self.name}: GOAT failed, see {g / 'goat.out'}")
            f = g / "goat.finalensemble.xyz"
            if not f.exists():
                raise RuntimeError(f"{self.name}: GOAT finished but {f} is missing")
            confs = []
            notes["energy_unit"] = "Eh (xtb)"
            raw = read_multixyz(f)
            notes["found"] = len(raw)
            ref = read_multixyz(self.sroot / DIR_SETUP / "input.xyz")[0][2]
            for k, (e, syms, xyz) in enumerate(raw):
                fixed = reorder_to_template(self.mol, syms, xyz, ref=ref)
                if fixed is None:
                    log(f"  {self.name}: GOAT structure {k} has different bonding, dropped")
                    notes["dropped_bonding"].append(k + 1)
                    continue
                if self.cfg["stereo"].get("check", True) and not stereo_matches(self.mol, fixed):
                    log(f"  {self.name}: GOAT structure {k} has a different configuration (stereoisomer), dropped")
                    notes.setdefault("dropped_stereo", []).append(k + 1)
                    continue
                confs.append((e if e is not None else float(k), fixed))
            confs.sort(key=lambda t: t[0])
        else:
            raise ValueError(f"Unknown CONFORMERS['method'] {c['method']!r} (goat or rdkit)")
        if not confs:
            raise RuntimeError(f"{self.name}: no usable conformers")
        if notes["found"] is None:
            notes["found"] = len(confs)
        notes["usable"] = len(confs)
        confs = confs[: c["max_conformers"]]
        notes["sent_to_dft"] = len(confs)
        (d / "conformer_notes.json").write_text(json.dumps(notes, indent=1))
        with open(ens, "w") as fh:
            for k, (e, xyz) in enumerate(confs):
                fh.write(f"{len(self.syms)}\n{e:.10f} c{k + 1:03d}\n")
                for s, (x, y, zz) in zip(self.syms, xyz):
                    fh.write(f"{s:2s} {x:14.8f} {y:14.8f} {zz:14.8f}\n")
        log(f"  {self.name}: {len(confs)} conformer(s) -> DFT")

    def opt(self):
        jobs = []
        for k, (_, _, xyz) in enumerate(read_multixyz(self.sroot / DIR_CONF / "ensemble.xyz")):
            j = self.d(DIR_OPT, f"c{k + 1:03d}")
            if not (j / "start.xyz").exists():
                write_xyz(j / "start.xyz", self.syms, xyz)
            new = opt_input(self.cfg, self.charge, self.mult, "start.xyz", self.syms)
            self._reuse_check(j, "opt", new)
            if not terminated_normally(j / "opt.out"):
                # (re)written for every unfinished job, so a fixed input or changed settings take effect
                (j / "opt.inp").write_text(opt_input(self.cfg, self.charge, self.mult, "start.xyz", self.syms))
            if (j / "opt.out").exists() and not terminated_normally(j / "opt.out") and (j / "opt.xyz").exists():
                # an interrupted optimisation restarts from its last geometry, not from the beginning
                try:
                    _, syms, last = read_multixyz(j / "opt.xyz")[0]
                    if same_connectivity(self.mol, syms, last):
                        write_xyz(j / "start.xyz", self.syms, last, "restart from last geometry of opt.xyz")
                        log(f"  {self.name}/{j.name}: restarting the optimisation from its last geometry")
                except Exception:
                    pass
            jobs.append(j)
        done = self._execute(jobs, "opt")
        if len(done) < len(jobs) and not self.cfg["opt"]["skip_failed"]:
            raise RuntimeError(f"{self.name}: some optimisations failed and OPT['skip_failed'] is False")
        self._select(done)

    def _select(self, done):
        o = self.cfg["opt"]
        key = o["energy"]
        recs = []
        for j in done:
            en = parse_energies(j / "opt.out")
            if en[key] is None:
                raise RuntimeError(f"{j / 'opt.out'}: no {key} energy found "
                                   f"(did you drop Freq from OPT['keywords'] while OPT['energy'] = 'gibbs'?)")
            if not (j / "opt.xyz").exists():
                log(f"  {self.name}/{j.name}: opt.xyz missing, dropped")
                continue
            geo = read_multixyz(j / "opt.xyz")[0]
            if not same_connectivity(self.mol, geo[1], geo[2]):
                log(f"  {self.name}/{j.name}: bonding changed during optimisation, dropped")
                continue
            if self.cfg["stereo"].get("check", True) and not stereo_matches(self.mol, geo[2]):
                log(f"  {self.name}/{j.name}: configuration changed during optimisation (stereoisomer), dropped")
                continue
            recs.append({"conf": j.name, "E": en["electronic"], "G": en["gibbs"],
                         "n_imag": len(en["imaginary"]), "imag": en["imaginary"], "xyz": geo[2], "use": en[key]})
            if en["imaginary"]:
                log(f"  WARNING {self.name}/{j.name}: imaginary freq(s) {en['imaginary']} cm-1")
        if not recs:
            raise RuntimeError(f"{self.name}: no optimised conformers")
        recs.sort(key=lambda r: r["use"])
        emin = recs[0]["use"]
        kept = []
        for r in recs:
            r["rel"] = (r["use"] - emin) * HARTREE_KCAL
            r["status"] = "kept"
            if r["rel"] > o["window"]:
                r["status"] = "above window"
            else:
                for k in kept:
                    if abs(r["rel"] - k["rel"]) < o["dedup_energy"] and \
                            heavy_rmsd(self.syms, r["xyz"], k["xyz"]) < o["dedup_rmsd"]:
                        r["status"] = f"duplicate of {k['conf']}"
                        break
            if r["status"] == "kept":
                kept.append(r)
        # several NMR levels can share this geometry folder and run at the same time: write a temporary file
        # and swap it in under a lock, so a reader never sees a half-written file (Windows can't replace an
        # open file, hence the lock around the read too)
        f = self.sroot / DIR_OPT / "selected.csv"
        tmp = f.with_name(f"selected.{os.getpid()}.{threading.get_ident()}.tmp")
        with open(tmp, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["conf", "E_el_Eh", "G_Eh", "rel_kcal", "n_imag", "status"])
            for r in recs:
                w.writerow([r["conf"], r["E"], r["G"], f"{r['rel']:.3f}", r["n_imag"], r["status"]])
        with _SELECTED_LOCK:
            os.replace(tmp, f)
        log(f"  {self.name}: {len(kept)}/{len(recs)} conformer(s) within {o['window']} kcal/mol after dedup")

    def _kept(self):
        with _SELECTED_LOCK, open(self.sroot / DIR_OPT / "selected.csv") as fh:
            return [r for r in csv.DictReader(fh) if r["status"] == "kept"]

    def nmr(self):
        jobs = []
        for r in self._kept():
            j = self.d(DIR_NMR, r["conf"])
            self._reuse_check(j, "nmr", nmr_input(self.cfg, self.charge, self.mult, "geom.xyz", self.syms))
            if not terminated_normally(j / "nmr.out"):
                (j / "geom.xyz").write_text((self.sroot / DIR_OPT / r["conf"] / "opt.xyz").read_text())
                (j / "nmr.inp").write_text(nmr_input(self.cfg, self.charge, self.mult, "geom.xyz", self.syms))
            jobs.append(j)
        if not self._execute(jobs, "nmr"):
            raise RuntimeError(f"{self.name}: all NMR jobs failed")

    def couplings(self):
        if not self.cfg["couplings"]["enabled"]:
            return
        jobs = []
        for r in self._kept():
            j = self.d(DIR_J, r["conf"])
            self._reuse_check(j, "j", j_input(self.cfg, self.charge, self.mult, "geom.xyz", self.syms))
            if not terminated_normally(j / "j.out"):
                (j / "geom.xyz").write_text((self.sroot / DIR_OPT / r["conf"] / "opt.xyz").read_text())
                (j / "j.inp").write_text(j_input(self.cfg, self.charge, self.mult, "geom.xyz", self.syms))
            jobs.append(j)
        if not self._execute(jobs, "j"):
            raise RuntimeError(f"{self.name}: all coupling jobs failed")

    # ---------------------------------------------------------------- averaging
    def _weights(self, stage: str, name: str):
        key = "G_Eh" if self.cfg["opt"]["energy"] == "gibbs" else "E_el_Eh"
        rows = [r for r in self._kept() if terminated_normally(self.base(stage) / stage / r["conf"] / f"{name}.out")]
        return rows, boltzmann_weights([float(r[key]) for r in rows], self.cfg["temperature"])

    def averaged_j(self):
        rows, w = self._weights(DIR_J, "j")
        n = len(self.syms)
        mats = [parse_couplings(self.sroot / DIR_J / r["conf"] / "j.out", n) for r in rows]
        J = np.einsum("c,cij->ij", w, np.array(mats))
        return average_pairs(J, self.groups) * self.cfg["couplings"]["scale"]

    def averaged_sigma(self):
        rows, w = self._weights(DIR_NMR, "nmr")
        sig = [parse_shieldings(self.root / DIR_NMR / r["conf"] / "nmr.out", len(self.syms)) for r in rows]
        for r, wi in zip(rows, w):
            r["weight"] = wi
        sigma = average_groups(np.einsum("c,ca->a", w, np.array(sig)), self.groups)
        return sigma, rows


def ref_name(compound: str, solvent: str) -> str:
    return f"{compound}-reference_{solvent or 'gas'}".replace(" ", "_").replace("/", "_")


def tms_name(solvent: str) -> str:
    return ref_name("TMS", solvent)


def tms_reference(cfg, refs, solvent, level="") -> dict:
    """Per element: the value sigma0 with delta = sigma0 - sigma, i.e. sigma(reference) + delta(reference).
    `refs` is the dict of _tms_refs: (compound, solvent) -> reference Molecule."""
    tms = dict(cfg["reference"]["tms_sigma"])
    for el in cfg["nmr"]["nuclei"]:
        if el in tms:
            continue
        comp, _, dref = REF_COMPOUNDS[el]
        ref_mol = refs.get((comp, solvent or "", level))
        if ref_mol is None:
            continue
        sigma, _ = ref_mol.averaged_sigma()
        vals = [s for s, e in zip(sigma, ref_mol.syms) if e == el]
        if vals and not np.all(np.isnan(vals)):
            tms[el] = float(np.nanmean(vals)) + dref
    return tms


def report(cfg, m: Molecule, tms: dict) -> dict:
    res = m.d("results")
    sigma, confs = m.averaged_sigma()
    d_tms = to_shift_tms(sigma, m.syms, tms)
    d_sc = to_shift_scaled(sigma, m.syms, cfg["reference"]["scaling"])
    with open(res / "conformers.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["conf", "E_el_Eh", "G_Eh", "rel_kcal", "n_imag", "weight"])
        for r in confs:
            w.writerow([r["conf"], r["E_el_Eh"], r["G_Eh"], r["rel_kcal"], r["n_imag"], f"{r['weight']:.4f}"])
    gid = {i: k for k, g in enumerate(m.groups) for i in g}
    with open(res / "shifts.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["index", "element", "attached_to", "hybrid", "avg_group", "HALA", "sigma", "delta_TMS",
                    "delta_scaled"])
        for i, s in enumerate(m.syms):
            if np.isnan(sigma[i]):
                continue
            att = attached_heavy(m.mol, i)
            w.writerow([i, s, "" if att is None else att, hybrid_label(m.mol, i), gid.get(i, ""),
                        m.hala.get(i, ""), f"{sigma[i]:.3f}", _f(d_tms[i]), _f(d_sc[i])])
    scal = cfg["reference"]["scaling"]
    delta = np.where([e in scal for e in m.syms], d_sc, d_tms)
    used = sorted({("scaled" if e in scal else "TMS") for e, v in zip(m.syms, delta) if not np.isnan(v)})
    ref_label = "+".join(used) + " referenced"
    J = m.averaged_j() if cfg["couplings"]["enabled"] else None
    rep = write_outputs(m, delta, ref_label, J, res, cfg)
    log("\n".join("    " + l for l in rep["lines"]))
    out = {"sigma": sigma, "stats": [], "rows": None, "drawn": rep["drawn"], "jpics": rep.get("jpics", {}), "delta": delta,
           "ref_label": ref_label, "J": J, "confs": confs, "lines": rep["lines"]}
    lines = [f"{m.name}  {m.smiles}", f"conformers used: {len(confs)}  "
             f"(top weight {max(r['weight'] for r in confs):.2f})", f"TMS sigma: {tms}", ""]
    if cfg["experimental"]:
        exp = read_experimental(Path(cfg["experimental"]), m.mol)
        excl = set(cfg["heavy_atoms"]["exclude_from_stats"])
        for e in exp:
            flags = {m.hala[a] for a in e["atoms"] if a in m.hala}
            e["hala"] = "/".join(sorted(flags))
            e["in_stats"] = not (flags & excl)
            e["sigma"] = float(np.mean(sigma[e["atoms"]]))
            e["TMS"] = float(np.mean(d_tms[e["atoms"]]))
            e["scaled"] = float(np.mean(d_sc[e["atoms"]]))
        fits = {}
        for nuc in sorted({e["nucleus"] for e in exp}):
            sub = [e for e in exp if e["nucleus"] == nuc and e["in_stats"]]
            if len(sub) >= 3:
                fits[nuc] = fit_scaling([e["sigma"] for e in sub], [e["exp"] for e in sub])
            for e in (x for x in exp if x["nucleus"] == nuc):
                p = fits.get(nuc)
                e["fit"] = (p["intercept"] - e["sigma"]) / (-p["slope"]) if p else float("nan")
        with open(res / "comparison.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["label", "nucleus", "atoms", "HALA", "in_stats", "exp", "sigma", "calc_TMS", "err_TMS",
                        "calc_scaled", "err_scaled", "calc_fit", "err_fit"])
            for e in exp:
                w.writerow([e["label"], e["nucleus"], " ".join(map(str, e["atoms"])), e["hala"],
                            "yes" if e["in_stats"] else "no", e["exp"], f"{e['sigma']:.3f}",
                            _f(e["TMS"]), _f(e["TMS"] - e["exp"]), _f(e["scaled"]), _f(e["scaled"] - e["exp"]),
                            _f(e["fit"]), _f(e["fit"] - e["exp"])])
        dropped = [e["label"] for e in exp if not e["in_stats"]]
        if dropped:
            lines.append(f"excluded from stats (HALA {sorted(excl)}): {', '.join(dropped)}")
        lines.append(f"{'method':<10}{'nuc':<5}{'n':>4}{'MAE':>9}{'MaxErr':>9}{'RMSD':>9}")
        for nuc in sorted({e["nucleus"] for e in exp}):
            sub = [e for e in exp if e["nucleus"] == nuc and e["in_stats"]]
            if not sub:
                continue
            for meth in ("TMS", "scaled", "fit"):
                calc = [e[meth] for e in sub]
                if any(np.isnan(calc)):
                    continue
                s = error_stats(calc, [e["exp"] for e in sub])
                out["stats"].append({"molecule": m.name, "method": meth, "nucleus": nuc, **s})
                lines.append(f"{meth:<10}{nuc:<5}{s['n']:>4}{s['MAE']:>9.3f}{s['MaxErr']:>9.3f}{s['RMSD']:>9.3f}")
            if nuc in fits:
                lines.append(f"          fitted {nuc}: slope {fits[nuc]['slope']:.4f}, "
                             f"intercept {fits[nuc]['intercept']:.3f}")
        out["rows"] = exp
    (res / "summary.txt").write_text("\n".join(lines) + "\n")
    if cfg["experimental"]:
        log("\n".join("    " + l for l in lines[4:]))
    out["summary_lines"] = lines
    out["measured"] = {}
    if any((cfg.get("measured") or {}).get(k) for k in ("1H", "13C")):
        try:
            out["measured"] = compare_measured(cfg, m, delta, out, res)
        except Exception as e:
            log(f"  (measured spectrum could not be compared: {e})")
    if (cfg.get("spectra") or {}).get("enabled"):
        try:
            out["spectrum"] = spectrum_data(m, delta, J, cfg)
            ex = {}
            for e in out["rows"] or []:
                ex.setdefault(e["nucleus"], []).append((e["exp"], e["label"]))
            ov = measured_overlay(cfg, out["measured"]) if out["measured"] else None
            if not plot_spectra([(m.name, out["spectrum"])], ex, res / f"{m.fname}_spectrum", m.name, ov):
                log("  (no spectra pictures: pip install matplotlib)")
        except Exception as e:
            log(f"  (spectra could not be drawn: {e})")
    try:
        out["props"] = properties_report(cfg, m)
    except Exception as e:
        out["props"] = {}
        log(f"  (IR/Raman/UV/orbital results could not be written: {e})")
    try:
        write_spectra_json(cfg, m, delta, J, out, res)
    except Exception as e:
        log(f"  (spectra.json for the spectrum viewer could not be written: {e})")
    return out


def write_spectra_json(cfg, m, delta, J, out, res: Path) -> None:
    """Everything the window's spectrum viewer needs to re-simulate the spectra (results/spectra.json)."""
    envs = h_environments(m, delta)
    thr = cfg["couplings"]["min_report"]
    H = []
    for e in envs:
        cpl = []
        if J is not None:
            for o in envs:
                if o is e:
                    continue
                j = J[e["atoms"][0], o["atoms"][0]]
                if not np.isnan(j) and abs(j) >= thr:
                    cpl.append([round(float(j), 3), len(o["atoms"]), o["name"]])
        H.append({"name": e["name"], "delta": round(e["delta"], 4), "n": len(e["atoms"]), "atoms": e["atoms"],
                  "couplings": cpl})
    other = {}
    for el in sorted({s for s in m.syms if s != "H"}):
        pts = [{"name": f"{el}{i}", "delta": round(float(delta[i]), 3), "atoms": [i]}
               for i in range(len(m.syms)) if m.syms[i] == el and not np.isnan(delta[i])]
        if pts:
            other[el] = pts
    exp = {}
    for e in out.get("rows") or []:
        exp.setdefault(e["nucleus"], []).append([e["exp"], e["label"]])
    sticks = {k: [list(map(float, v)) for v in st] for k, st in ((out.get("props") or {}).get("sticks") or {}).items()}
    meas = {}
    for nuc, r in (out.get("measured") or {}).items():
        meas[nuc] = {"file": r["file"], "MAE": r["MAE"], "n": r["n"],
                     "assign": [[c["label"], round(c["ppm"], 3)] +
                                ([round(c["peak"][k], 3) for k in ("ppm", "lo", "hi")] if c["peak"] else
                                 [None, None, None]) for c in r["rows"]],
                     "solvent_peaks": [round(g["ppm"], 3) for g in r["groups"] if g["solvent"]]}
    data = {"name": m.name, "file_name": m.fname, "solvent": m.solvent, "level": m.level,
            "mhz": float((cfg.get("spectra") or {}).get("mhz", 400.0)), "H": H, "nuclei": other, "exp": exp,
            "sticks": sticks, "smiles": m.smiles, "measured": meas}
    (res / "spectra.json").write_text(json.dumps(data, indent=1))


def write_combined(cfg, results: dict, mols: dict):
    wd = Path(cfg["workdir"])
    write_grids(cfg, {n: r["drawn"] for n, r in results.items()})
    try:
        write_coupling_grids(cfg, {n: r.get("jpics") or {} for n, r in results.items()})
    except Exception as e:
        log(f"  (could not write the coupling grids: {e})")
    tables = {}
    try:
        tables["DP4 (probability in %, per solvent)"] = write_dp4(cfg, results, mols)
    except Exception as e:
        log(f"  (DP4 could not be worked out: {e})")
    try:
        tables["Match with the measured spectra (automatic assignment)"] = write_measured_match(cfg, results, mols)
    except Exception as e:
        log(f"  (measured-spectrum comparison table could not be written: {e})")
    if (cfg.get("spectra") or {}).get("enabled") and len(results) > 1:
        by_solvent = {}
        for n in results:
            by_solvent.setdefault(mols[n].group, []).append(n)
        for (solv, lvl), names in by_solvent.items():
            sets = [(n.split("/")[0], results[n]["spectrum"]) for n in names if results[n].get("spectrum")]
            if len(sets) < 2:
                continue
            first = results[names[0]]
            ex = {}
            for e in first["rows"] or []:
                ex.setdefault(e["nucleus"], []).append((e["exp"], e["label"]))
            ov = None
            matched = [results[n]["measured"] for n in names if results[n].get("measured")]
            if matched:
                ov = measured_overlay(cfg, None)
                for nuc in ov:
                    ov[nuc]["solvent"] = [g["ppm"] for g in matched[0].get(nuc, {}).get("groups", []) if g["solvent"]]
            try:
                tag = f"{solv or 'gas'}" + (f"_{lvl.replace(' // ', '__')}" if lvl else "")
                plot_spectra(sets, ex, wd / f"spectra_{tag}", f"candidates in {solv or 'gas phase'}" +
                             (f", {lvl}" if lvl else ""), ov)
            except Exception as e:
                log(f"  (combined spectra could not be drawn: {e})")
    try:
        combined_properties(cfg, results, mols)
    except Exception as e:
        log(f"  (combined IR/UV/ECD pictures could not be drawn: {e})")
    try:
        _combined_tables(cfg, results, mols, tables)
    finally:
        if globals().get("EXCEL_EXPORT", False):
            try:
                p = write_excel(cfg, results, tables)
                log(f"Excel workbook: {p}")
            except ImportError:
                log("  (no Excel workbook: pip install openpyxl)")
            except Exception as e:
                log(f"  (Excel workbook could not be written: {e})")


def write_measured_match(cfg, results: dict, mols: dict) -> list:
    """Candidates vs the measured spectra: MAE and DP4 from the automatic assignment (spectrum_match.csv)."""
    names = [n for n in results if results[n].get("measured")]
    if not names:
        return []
    wd = Path(cfg["workdir"])
    by_group = {}
    for n in names:
        by_group.setdefault(mols[n].group, []).append(n)
    head = ["solvent", "level", "candidate", "1H matched", "1H MAE", "1H MAE scaled", "13C matched", "13C MAE",
            "13C MAE scaled", "DP4 1H %", "DP4 13C %", "DP4 all %"]
    table = [head]
    lines = []
    for (solv, lvl), grp in by_group.items():
        errs = {}
        for nuc, key in (("1H", "H"), ("13C", "C")):
            if all(nuc in results[n]["measured"] and results[n]["measured"][nuc]["dp4_errors"] for n in grp):
                errs[key] = [results[n]["measured"][nuc]["dp4_errors"] for n in grp]
        prob = dp4(errs) if len(grp) > 1 else {}
        lines.append(f"Measured spectra vs candidates in {solv or 'gas phase'}" + (f" ({lvl})" if lvl else "") +
                     " - automatic assignment, check <name>/results/spectrum_match.csv:")
        lines.append(f"  {'candidate':<20}{'1H n':>6}{'MAE':>8}{'13C n':>7}{'MAE':>8}{'DP4 H':>8}{'DP4 C':>8}"
                     f"{'DP4 all':>9}")
        for k, n in enumerate(grp):
            r = results[n]["measured"]
            h, c = r.get("1H", {}), r.get("13C", {})

            def p(key):
                return f"{prob[key][k]:.1f}" if key in prob else ""
            allp = p("all") or (p("H") if "H" in prob else p("C"))
            table.append([solv, lvl or "", n.split("/")[0], h.get("n", ""), _f(h.get("MAE", float("nan"))),
                          _f(h.get("MAE_scaled", float("nan"))), c.get("n", ""), _f(c.get("MAE", float("nan"))),
                          _f(c.get("MAE_scaled", float("nan"))), p("H"), p("C"), allp])
            lines.append(f"  {n.split('/')[0]:<20}{h.get('n', ''):>6}{_f(h.get('MAE', float('nan'))):>8}"
                         f"{c.get('n', ''):>7}{_f(c.get('MAE', float('nan'))):>8}{p('H'):>8}{p('C'):>8}{allp:>9}")
    with open(wd / "spectrum_match.csv", "w", newline="") as fh:
        csv.writer(fh).writerows(table)
    log("\n" + "\n".join(lines))
    log(f"Comparison with the measured spectra: {wd / 'spectrum_match.csv'}")
    return table


def write_dp4(cfg, results: dict, mols: dict) -> list:
    """DP4 per group of candidates in the same solvent. Writes dp4.csv; returns table rows."""
    if not cfg["experimental"]:
        return []
    wd = Path(cfg["workdir"])
    table = [["solvent", "candidate", "DP4 1H %", "DP4 13C %", "DP4 all %", "n(H)", "n(C)", "shifts used"]]
    by_solvent = {}
    for n in results:
        if results[n]["rows"] is not None:
            by_solvent.setdefault(mols[n].group, []).append(n)
    lines = []
    if any(lvl for _, lvl in by_solvent):
        table[0].insert(1, "level")
    for (solv, lvl), names in by_solvent.items():
        if len(names) < 2:
            continue
        errs, kinds = {}, {}
        for nuc in DP4:
            per = []
            for n in names:
                rows = [e for e in results[n]["rows"] if e["nucleus"] == nuc and e["in_stats"]]
                use_fit = len(rows) >= 3 and all(not np.isnan(e["fit"]) for e in rows)
                kinds[nuc] = "scaled" if use_fit else "unscaled"
                per.append([(e["fit"] if use_fit else e["TMS"]) - e["exp"] for e in rows])
            if per and all(per):
                errs[nuc] = per
        p = dp4(errs)
        if not p:
            continue
        lines.append(f"DP4 in {solv or 'gas phase'}" + (f" at {lvl}" if lvl else "") + " (" +
                     ", ".join(f"{k}: {v}" for k, v in kinds.items()) + "):")
        for k, n in enumerate(names):
            row = [solv or "gas"] + ([lvl] if table[0][1] == "level" else []) + [n.split("/")[0] if lvl else n] + [round(p[key][k], 1) if key in p else "" for key in ("H", "C", "all")] + \
                  [len(errs.get("H", [[]] * len(names))[k]), len(errs.get("C", [[]] * len(names))[k]),
                   ", ".join(f"{kk} {vv}" for kk, vv in kinds.items())]
            table.append(row)
            lines.append(f"  {(n.split('/')[0] if lvl else n):<24s} " + "  ".join(f"{lab} {p[key][k]:5.1f} %" for key, lab in
                                                   (("H", "1H"), ("C", "13C"), ("all", "all")) if key in p))
    if len(table) > 1:
        with open(wd / "dp4.csv", "w", newline="") as fh:
            csv.writer(fh).writerows(table)
        log("\n" + "\n".join(lines) + "\n  (DP4 of Smith & Goodman 2010; for DP4+ use dp4plus_input.csv with the "
                                      "official DP4+ sheet)")
        return table
    return []


def _combined_tables(cfg, results: dict, mols: dict, tables: dict):
    wd = Path(cfg["workdir"])
    if benchmark_mode(cfg):
        rows = [["molecule", "solvent", "geometry level", "NMR level", "nucleus", "n", "MAE (TMS)", "MAE (fit)",
                 "MaxErr (TMS)", "RMSD (TMS)"]]
        for n, r in results.items():
            m = mols[n]
            mol, solv = n.split("/")[0], m.solvent or "gas"
            o, nm = (m.level.split(" // ") + [""])[:2]
            st = {(x["method"], x["nucleus"]): x for x in r["stats"]}
            nucs = sorted({x["nucleus"] for x in r["stats"]})
            if not nucs:
                rows.append([mol, solv, o, nm, "", "", "", "", "", ""])
            for nuc in nucs:
                t, f = st.get(("TMS", nuc)), st.get(("fit", nuc))
                rows.append([mol, solv, o, nm, nuc, t["n"] if t else "", round(t["MAE"], 3) if t else "",
                             round(f["MAE"], 3) if f else "", round(t["MaxErr"], 3) if t else "",
                             round(t["RMSD"], 3) if t else ""])
        with open(wd / "benchmark.csv", "w", newline="") as fh:
            csv.writer(fh).writerows(rows)
        tables["Benchmark (errors vs experiment per level)"] = rows
        log(f"Benchmark table: {wd / 'benchmark.csv'}")
    stats = [s for r in results.values() for s in r["stats"]]
    if stats:
        with open(wd / "summary.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(stats[0]))
            w.writeheader()
            for s in stats:
                w.writerow({k: (f"{v:.3f}" if isinstance(v, float) else v) for k, v in s.items()})
    first = next(iter(results.values()))
    if first["rows"] is None:
        return
    names = list(results)
    with open(wd / "dp4plus_input.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["label", "nucleus", "sp2/sp3", "exp"] + [f"sigma_{n}" for n in names])
        for k, e in enumerate(first["rows"]):
            hyb = hybrid_label(mols[names[0]].mol, e["atoms"][0])
            w.writerow([e["label"], e["nucleus"], hyb, e["exp"]] +
                       [f"{results[n]['rows'][k]['sigma']:.3f}" for n in names])


# ================================================================================ stage 3: properties
DIR_RAMAN, DIR_TD = "6_Raman", "7_UV_ECD"
SHARED_DIRS.update({DIR_RAMAN, DIR_TD})
JOB_LABEL.update({"raman": "Raman", "td": "UV-Vis/ECD"})
_STAGE_WEIGHT.update({"raman": 0.15, "td": 0.10})
_STAGE_LABEL.update({"raman": "Raman", "td": "UV-Vis/ECD"})
EV_CM = 8065.544


def props(cfg) -> dict:
    p = {"ir": False, "raman": False, "uv_ecd": False, "orbitals": False, "ir_scale": 1.0, "ir_fwhm": 20.0,
         "tddft_method": "CAM-B3LYP", "tddft_basis": "def2-TZVP", "nroots": 20, "uv_sigma_ev": 0.25,
         "esp_map": False, "esp_grid": 80, "esp_iso": 0.001}
    p.update(cfg.get("properties") or {})
    return p


def raman_input(cfg, charge, mult, xyz_name, elements=()):
    o = cfg["opt"]
    sec = dict(o, keywords="Freq TightSCF",
               extra=((o.get("extra") or "").strip() + "\n%elprop\n  Polar 1\nend").strip())
    return _dft_input(dict(cfg, raman=sec), "raman", charge, mult, xyz_name, elements=elements)


def td_input(cfg, charge, mult, xyz_name, elements=()):
    p, n = props(cfg), cfg["nmr"]
    sec = {"method": p["tddft_method"], "basis": p["tddft_basis"], "aux": level_aux(p["tddft_basis"]),
           "keywords": "TightSCF", "extra": f"%tddft\n  NRoots {int(p['nroots'])}\nend",
           "element_basis": n.get("element_basis", {}), "element_ecp": n.get("element_ecp", {})}
    return _dft_input(dict(cfg, td=sec), "td", charge, mult, xyz_name, elements=elements)


def _table_after(text: str, title: str, row_re):
    """Rows (regex groups) of the LAST table whose title line contains `title`."""
    k = text.rfind(title)
    if k < 0:
        return None
    rows, started = [], False
    for line in text[k:].splitlines()[1:]:
        m = row_re.match(line)
        if m:
            rows.append(m.groups())
            started = True
        elif started and (not line.strip() or not line.strip().startswith(("-", "Mode", "cm"))):
            break
    return rows


_IR_ROW = re.compile(r"^\s*(\d+):\s+(-?\d+\.\d+)\s+(\S+)\s+(\d+\.\d+)")
_RAMAN_ROW = re.compile(r"^\s*(\d+):\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)")


def parse_ir(out: Path):
    """[(freq cm-1, intensity km/mol)] from the IR SPECTRUM table, or None."""
    rows = _table_after(Path(out).read_text(errors="replace"), "IR SPECTRUM", _IR_ROW)
    return None if rows is None else [(float(r[1]), float(r[3])) for r in rows]


def parse_raman(out: Path):
    """[(freq cm-1, activity A^4/amu)] from the RAMAN SPECTRUM table, or None."""
    rows = _table_after(Path(out).read_text(errors="replace"), "RAMAN SPECTRUM", _RAMAN_ROW)
    return None if rows is None else [(float(r[1]), float(r[2])) for r in rows]


_NUM = re.compile(r"^-?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?$")


def _td_row(line: str):
    """(energy eV, wavelength nm, value) from a TD-DFT spectrum row of ORCA 6 or ORCA 5, else None."""
    if "->" in line:                                         # ORCA 6: "0-1A  ->  1-1A   eV  cm-1  nm  value ..."
        toks = line.split("->", 1)[1].split()[1:]
        nums = [float(t) for t in toks if _NUM.match(t)]
        if len(nums) >= 4 and nums[2] > 0:
            return nums[0], nums[2], nums[3]
        return None
    toks = line.split()                                      # ORCA 5: "state  cm-1  nm  value ..."
    if len(toks) >= 4 and toks[0].isdigit() and all(_NUM.match(t) for t in toks[1:4]):
        cm, nm, val = float(toks[1]), float(toks[2]), float(toks[3])
        if nm > 0:
            return cm / EV_CM, nm, val
    return None


def parse_tddft(out: Path, kind: str):
    """kind 'uv' -> [(eV, nm, f)], 'ecd' -> [(eV, nm, R in 1e-40 cgs)], from the electric-dipole tables."""
    text = Path(out).read_text(errors="replace")
    titles = (["ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"] if kind == "uv" else
              ["CD SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS", "CD SPECTRUM"])
    for title in titles:
        k = text.rfind(title)
        if k < 0:
            continue
        rows, started = [], False
        for line in text[k:].splitlines()[1:]:
            r = _td_row(line)
            if r:
                rows.append(r)
                started = True
            elif started and not line.strip():
                break
            elif started and line.strip() and not line.strip().startswith("-"):
                break
        if rows:
            return rows
    return None


_ORB_ROW = re.compile(r"^\s*(\d+)\s+(\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)")
_DIPOLE = re.compile(r"Magnitude \(Debye\)\s*:\s*(-?\d+\.\d+)")
_CHG_ROW = re.compile(r"^\s*(\d+)\s+([A-Z][a-z]?)\s*:\s*(-?\d+\.\d+)")


def parse_orbitals(out: Path, n_atoms: int = None) -> dict:
    """HOMO/LUMO (eV), gap, dipole (Debye), Mulliken and Loewdin charges. Missing items are None."""
    text = Path(out).read_text(errors="replace")
    res = {"homo": None, "lumo": None, "gap": None, "dipole": None, "levels": [], "mulliken": None,
           "loewdin": None}
    rows = _table_after(text, "ORBITAL ENERGIES", _ORB_ROW)
    if rows:
        orb = [(int(r[0]), float(r[1]), float(r[3])) for r in rows]
        occ = [o for o in orb if o[1] > 0.5]
        virt = [o for o in orb if o[1] < 0.5]
        if occ and virt:
            res.update(homo=occ[-1][2], lumo=virt[0][2], gap=virt[0][2] - occ[-1][2])
            res["levels"] = [(o[2], o[1] > 0.5) for o in occ[-8:] + virt[:8]]
    d = _DIPOLE.findall(text)
    res["dipole"] = float(d[-1]) if d else None
    for key, title in (("mulliken", "MULLIKEN ATOMIC CHARGES"), ("loewdin", "LOEWDIN ATOMIC CHARGES")):
        r = _table_after(text, title, _CHG_ROW)
        if r:
            res[key] = [float(x[2]) for x in r][: n_atoms or None]
    return res


def _lor(x, centres, heights, fwhm):
    hw = fwhm / 2.0
    y = np.zeros_like(x)
    for c, h in zip(centres, heights):
        y += h * hw * hw / ((x - c) ** 2 + hw * hw)
    return y


def _ir_curve(sticks, fwhm, lo=400.0, hi=4000.0):
    x = np.linspace(lo, hi, 3601)
    return x, _lor(x, [s[0] for s in sticks], [s[1] for s in sticks], fwhm)


def uv_curve(sticks, sigma_ev):
    """Molar absorptivity (L mol-1 cm-1) vs wavelength from (eV, nm, f) sticks, Gaussian bands."""
    nu = np.linspace(10000.0, 66000.0, 2801)                 # cm-1 (1000 .. 150 nm)
    s = sigma_ev * EV_CM
    eps = np.zeros_like(nu)
    for ev, _, f in sticks:
        eps += 1.3062974e8 * f / s * np.exp(-((nu - ev * EV_CM) / s) ** 2)
    return 1e7 / nu, eps


def ecd_curve(sticks, sigma_ev):
    """Delta-epsilon (L mol-1 cm-1) vs wavelength from (eV, nm, R[1e-40 cgs]) sticks (Gaussian, in eV)."""
    E = np.linspace(10000.0, 66000.0, 2801) / EV_CM
    de = np.zeros_like(E)
    for ev, _, R in sticks:
        de += ev * R * 1e-40 / (2.296e-39 * np.sqrt(np.pi) * sigma_ev) * np.exp(-((E - ev) / sigma_ev) ** 2)
    return 1e7 / (E * EV_CM), de


def plot_curves(sets, xlabel, ylabel, path, title, xlim=None, invert=False, zero_line=False, sticks=None):
    """sets: [(label, x, y)] drawn in one panel. Returns the path, or None without matplotlib."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    fig, ax = plt.subplots(figsize=(9, 4.2), dpi=110)
    for lab, x, y in sets:
        ax.plot(x, y, lw=1.3, label=lab)
    if sticks:
        ax2 = ax.twinx()
        ax2.vlines([s[0] for s in sticks], 0, [s[1] for s in sticks], color="0.6", lw=0.8)
        ax2.set_yticks([])
    if zero_line:
        ax.axhline(0, color="0.4", lw=0.7)
    if xlim:
        ax.set_xlim(*xlim)
    if invert:
        ax.invert_xaxis()
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    if len(sets) > 1:
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


def plot_levels(levels_by_name: dict, path: Path, title: str):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    names = list(levels_by_name)
    fig, ax = plt.subplots(figsize=(max(4, 1.6 * len(names) + 2), 5), dpi=110)
    for k, n in enumerate(names):
        lv = levels_by_name[n]
        for e, occ in lv:
            ax.hlines(e, k - 0.3, k + 0.3, color="#1f4e9c" if occ else "#c0392b", lw=2)
        occ = [e for e, o in lv if o]
        vir = [e for e, o in lv if not o]
        if occ and vir:
            ax.annotate("", xy=(k, min(vir)), xytext=(k, max(occ)), arrowprops=dict(arrowstyle="<->", color="0.4"))
            ax.text(k + 0.33, (min(vir) + max(occ)) / 2, f"{min(vir) - max(occ):.2f} eV", va="center", fontsize=8)
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(names, rotation=20, fontsize=8)
    ax.set_xlim(-0.6, len(names) - 0.2)
    ax.set_ylabel("orbital energy (eV); blue occupied, red empty")
    ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


def _weighted(rows_w, getter):
    """Boltzmann-weighted sticks: [(x, y*w)] over conformers whose getter() is not None."""
    got = [(w, getter(r)) for r, w in rows_w]
    got = [(w, s) for w, s in got if s]
    if not got:
        return None, 0
    tot = sum(w for w, _ in got)
    out = []
    for w, s in got:
        out += [tuple(v[:-1]) + (v[-1] * w / tot,) for v in s]
    return out, len(got)


def properties_report(cfg, m) -> dict:
    """IR / Raman / UV / ECD / orbitals for one molecule. Writes CSVs and PNGs into results."""
    p = props(cfg)
    if m.single or not any(p[k] for k in ("ir", "raman", "uv_ecd", "orbitals", "esp_map")):
        return {}
    res = m.d("results")
    key = "G_Eh" if cfg["opt"]["energy"] == "gibbs" else "E_el_Eh"
    kept = m._kept()
    w = boltzmann_weights([float(r[key]) for r in kept], cfg["temperature"])
    rw = list(zip(kept, w))
    out = {}
    sb = m.sroot
    if p["ir"]:
        st, n = _weighted(rw, lambda r: parse_ir(sb / DIR_OPT / r["conf"] / "opt.out")
                          if (sb / DIR_OPT / r["conf"] / "opt.out").exists() else None)
        if st:
            st = [(f * p["ir_scale"], i) for f, i in st if f > 0]
            x, y = _ir_curve(st, p["ir_fwhm"])
            out["ir"] = (x, y)
            out.setdefault("sticks", {})["ir"] = st
            with open(res / "ir.csv", "w", newline="") as fh:
                wr = csv.writer(fh)
                wr.writerow(["freq_cm-1 (scaled)", "intensity_km/mol (Boltzmann-weighted)"])
                wr.writerows([(f"{f:.1f}", f"{i:.3f}") for f, i in sorted(st)])
            plot_curves([(m.fname, x, y)], "wavenumber (cm$^{-1}$)", "IR intensity (km/mol, broadened)",
                        res / f"{m.fname}_IR.png", f"{m.name}: IR ({n} conformer(s), scale {p['ir_scale']})",
                        xlim=(400, 4000), invert=True, sticks=st)
    if p["raman"]:
        st, n = _weighted(rw, lambda r: parse_raman(sb / DIR_RAMAN / r["conf"] / "raman.out")
                          if terminated_normally(sb / DIR_RAMAN / r["conf"] / "raman.out") else None)
        if st:
            st = [(f * p["ir_scale"], a) for f, a in st if f > 0]
            x, y = _ir_curve(st, p["ir_fwhm"], 0.0, 4000.0)
            out["raman"] = (x, y)
            out.setdefault("sticks", {})["raman"] = st
            with open(res / "raman.csv", "w", newline="") as fh:
                wr = csv.writer(fh)
                wr.writerow(["shift_cm-1 (scaled)", "activity_A^4/amu (Boltzmann-weighted)"])
                wr.writerows([(f"{f:.1f}", f"{a:.3f}") for f, a in sorted(st)])
            plot_curves([(m.fname, x, y)], "Raman shift (cm$^{-1}$)", "Raman activity (broadened)",
                        res / f"{m.fname}_Raman.png", f"{m.name}: Raman ({n} conformer(s))", xlim=(0, 4000),
                        invert=True, sticks=st)
    if p["uv_ecd"]:
        td = lambda r: sb / DIR_TD / r["conf"] / "td.out"
        uv, n = _weighted(rw, lambda r: parse_tddft(td(r), "uv") if terminated_normally(td(r)) else None)
        ecd, _ = _weighted(rw, lambda r: parse_tddft(td(r), "ecd") if terminated_normally(td(r)) else None)
        rows = []
        if uv:
            out.setdefault("sticks", {})["uv"] = uv
            x, y = uv_curve(uv, p["uv_sigma_ev"])
            out["uv"] = (x, y)
            plot_curves([(m.fname, x, y)], "wavelength (nm)", r"$\varepsilon$ (L mol$^{-1}$ cm$^{-1}$)",
                        res / f"{m.fname}_UV.png", f"{m.name}: UV-Vis, {p['tddft_method']}/{p['tddft_basis']} "
                        f"({n} conformer(s))", xlim=(150, max(450, max(s[1] for s in uv) + 60)))
            rows += [("UV", f"{e:.3f}", f"{nm:.1f}", f"{v:.5f}") for e, nm, v in uv]
        if ecd:
            out.setdefault("sticks", {})["ecd"] = ecd
            x, y = ecd_curve(ecd, p["uv_sigma_ev"])
            out["ecd"] = (x, y)
            plot_curves([(m.fname, x, y)], "wavelength (nm)", r"$\Delta\varepsilon$ (L mol$^{-1}$ cm$^{-1}$)",
                        res / f"{m.fname}_ECD.png", f"{m.name}: ECD, {p['tddft_method']}/{p['tddft_basis']}",
                        xlim=(150, max(450, max(s[1] for s in ecd) + 60)), zero_line=True)
            rows += [("ECD", f"{e:.3f}", f"{nm:.1f}", f"{v:.4f}") for e, nm, v in ecd]
        if rows:
            with open(res / "uv_ecd.csv", "w", newline="") as fh:
                wr = csv.writer(fh)
                wr.writerow(["kind", "energy_eV", "wavelength_nm", "f (UV) or R 1e-40 cgs (ECD), Boltzmann-weighted"])
                wr.writerows(rows)
    if p["orbitals"]:
        recs = []
        for r, wi in rw:
            f = m.root / DIR_NMR / r["conf"] / "nmr.out"
            if terminated_normally(f):
                recs.append((r["conf"], wi, parse_orbitals(f, len(m.syms))))
        if recs:
            with open(res / "orbitals.csv", "w", newline="") as fh:
                wr = csv.writer(fh)
                wr.writerow(["conf", "weight", "HOMO_eV", "LUMO_eV", "gap_eV", "dipole_Debye"])
                for c, wi, o in recs:
                    wr.writerow([c, f"{wi:.4f}", _f(o["homo"] if o["homo"] is not None else np.nan),
                                 _f(o["lumo"] if o["lumo"] is not None else np.nan),
                                 _f(o["gap"] if o["gap"] is not None else np.nan),
                                 _f(o["dipole"] if o["dipole"] is not None else np.nan)])
            best = max(recs, key=lambda t: t[1])
            o = best[2]
            if o["mulliken"] or o["loewdin"]:
                with open(res / "charges.csv", "w", newline="") as fh:
                    wr = csv.writer(fh)
                    wr.writerow(["index", "element", "Mulliken", "Loewdin", f"(conformer {best[0]})"])
                    for i, s in enumerate(m.syms):
                        wr.writerow([i, s, _f(o["mulliken"][i]) if o["mulliken"] and i < len(o["mulliken"]) else "",
                                     _f(o["loewdin"][i]) if o["loewdin"] and i < len(o["loewdin"]) else ""])
            if o["levels"]:
                plot_levels({m.fname: o["levels"]}, res / f"{m.fname}_orbitals.png",
                            f"frontier orbitals\n{m.name} ({best[0]}, NMR level)")
            out["orbitals"] = {"conf": best[0], **{k: o[k] for k in ("homo", "lumo", "gap", "dipole")},
                               "levels": o["levels"]}
    if p["esp_map"]:
        best = max(rw, key=lambda t: t[1])[0]["conf"] if rw else None
        if best and terminated_normally(m.root / DIR_NMR / best / "nmr.out"):
            try:
                out["esp"] = esp_map(cfg, m, best)
            except Exception as e:
                log(f"  (ESP map of {m.name} could not be made: {e})")
    return out


# ================================================================================ ESP maps
# The electrostatic potential (ESP) on the 0.001 a.u. electron-density surface, from the wavefunction the NMR
# job already saved (4_NMR\<conf>\nmr.gbw + nmr.densities): no new ORCA calculation. ORCA's own orca_plot
# (next to orca.exe) writes two cube files, density and ESP; the picture is drawn here with numpy and
# matplotlib only (ray casting through the density grid), so nothing else has to be installed.
HARTREE_KCAL = 627.5095


def _orca_tool(cfg, name: str):
    d = Path(cfg["orca"]["command"]).parent
    for c in ((name + ".exe", name + ".bat") if os.name == "nt" else (name,)) + (name + ".py",):
        if (d / c).is_file():
            return d / c
    return None


def read_cube(path: Path):
    """Gaussian cube file -> (values[nx,ny,nz], origin (bohr), step vectors 3x3 (bohr), atoms [(Z, xyz)])."""
    with open(path) as fh:
        fh.readline(); fh.readline()
        t = fh.readline().split()
        nat, origin = int(t[0]), np.array([float(v) for v in t[1:4]])
        n, axes = [], []
        for _ in range(3):
            t = fh.readline().split()
            n.append(int(t[0]))
            axes.append([float(v) for v in t[1:4]])
        axes = np.array(axes)
        if any(k < 0 for k in n):               # negative count = Angstrom
            n = [abs(k) for k in n]
            axes, origin = axes / 0.529177210903, origin / 0.529177210903
        atoms = []
        for _ in range(abs(nat)):
            t = fh.readline().split()
            atoms.append((int(float(t[0])), np.array([float(v) for v in t[2:5]])))
        if nat < 0:
            fh.readline()                        # orbital-number line
        data = np.array(fh.read().split(), dtype=float)
    return data[:n[0] * n[1] * n[2]].reshape(n), origin, axes, atoms


def _trilinear(vol, idx):
    """vol[nx,ny,nz] at fractional grid indices idx[...,3]; outside the grid -> 0."""
    n = np.array(vol.shape)
    inside = np.all((idx >= 0) & (idx <= n - 1), axis=-1)
    i = np.clip(idx, 0, n - 1 - 1e-9)
    i0 = np.floor(i).astype(int)
    f = i - i0
    i1 = np.minimum(i0 + 1, n - 1)
    out = 0.0
    for dx in (0, 1):
        x = i1[..., 0] if dx else i0[..., 0]
        wx = f[..., 0] if dx else 1 - f[..., 0]
        for dy in (0, 1):
            y = i1[..., 1] if dy else i0[..., 1]
            wy = f[..., 1] if dy else 1 - f[..., 1]
            for dz in (0, 1):
                z = i1[..., 2] if dz else i0[..., 2]
                wz = f[..., 2] if dz else 1 - f[..., 2]
                out = out + vol[x, y, z] * wx * wy * wz
    return np.where(inside, out, 0.0)


def _orca_plot_session(cfg, tool, job: Path, script: str, what: str, logname: str):
    """One orca_plot session fed from stdin. Returns the cube file it wrote (newest *.cube made in this session)."""
    cmd = [str(tool), "nmr.gbw", "-i"]
    if tool.suffix == ".py":
        cmd = [sys.executable] + cmd
    kw = {"creationflags": 0x08000000} if os.name == "nt" else {}
    t0 = time.time()
    before = {f: f.stat().st_mtime for f in job.glob("*.cube")}
    new = lambda: sorted((f for f in job.glob("*.cube") if f.stat().st_mtime > before.get(f, 0) and
                          f.stat().st_mtime >= t0 - 1), key=lambda f: f.stat().st_mtime)
    with open(job / logname, "w") as out:
        proc = subprocess.Popen(cmd, cwd=str(job), stdin=subprocess.PIPE, stdout=out, stderr=subprocess.STDOUT,
                                text=True, **kw)
        try:
            proc.stdin.write(script)
            proc.stdin.close()
        except OSError:
            pass
        last, still = None, 0
        while proc.poll() is None:   # orca_plot ends at "12"; if it waits for input anyway, stop it once done
            time.sleep(2)
            f = new()
            size = f[-1].stat().st_size if f else None
            still = still + 1 if size and size == last else 0
            last = size
            if still >= 15 or time.time() - t0 > 6 * 3600 or _ABORT.is_set():
                proc.kill()
                proc.wait()
    f = new()
    if not f:
        raise RuntimeError(f"orca_plot did not write the {what} cube file (see {job / logname})")
    log(f"  done  {what} grid ({_hms(time.time() - t0)})")
    return f[-1]


def esp_cubes(cfg, job: Path, grid: int = 80) -> tuple:
    """orca_plot on <job>/nmr.gbw: density cube, then ESP cube, in two separate sessions (ORCA 6.1 keeps the
    density's output name for the ESP plot), renamed to nmr_density.cube / nmr_esp.cube. Re-used if present."""
    dens, esp = job / "nmr_density.cube", job / "nmr_esp.cube"
    if dens.is_file() and esp.is_file():
        return dens, esp
    old = job / "nmr.eldens.cube"        # left by the first version: there the ESP overwrote the density cube
    if not esp.is_file() and old.is_file():
        try:
            if float(read_cube(old)[0].min()) < 0:     # a density is never negative, so this is the ESP
                old.replace(esp)
                log(f"  (re-using the ESP grid already computed in {old})")
        except Exception:
            pass
    gbw = job / "nmr.gbw"
    if not gbw.is_file():
        raise FileNotFoundError(f"{gbw} is missing")
    if not (job / "nmr.densities").is_file():
        log(f"  (note: {job / 'nmr.densities'} is missing; orca_plot may not find the SCF density)")
    tool = _orca_tool(cfg, "orca_plot")
    if tool is None:
        raise FileNotFoundError("orca_plot was not found next to ORCA")
    # orca_plot menu (ORCA 6.1, checked on a real run): 4 grid intervals, 5 format -> 7 cube,
    # 1 type -> 2 SCF density (y = use nmr.scfp), 11 generate, 12 exit;  1 type -> 43 ESP of density nmr.scfp.
    with _ORCA_SLOTS:
        log(f"  START  ESP grid (orca_plot, {grid}^3 points; the ESP part can take an hour on one core) in {job}")
        if not dens.is_file():
            f = _orca_plot_session(cfg, tool, job, f"4\n{grid}\n5\n7\n1\n2\ny\n11\n12\n", "density",
                                   "orca_plot_density.log")
            f.replace(dens)
        if not esp.is_file():
            f = _orca_plot_session(cfg, tool, job, f"4\n{grid}\n5\n7\n1\n43\nnmr.scfp\n11\n12\n", "ESP",
                                   "orca_plot_esp.log")
            f.replace(esp)
    return dens, esp


def _principal_frame(atoms):
    xyz = np.array([a[1] for a in atoms])
    c = xyz.mean(axis=0)
    w, v = np.linalg.eigh(np.cov((xyz - c).T) if len(xyz) > 2 else np.eye(3))
    R = v[:, ::-1].T                      # rows: longest, middle, shortest axis -> view along the shortest
    if np.linalg.det(R) < 0:
        R[2] *= -1
    return R, c


def _rot(axis, deg):
    a = np.radians(deg)
    c, s = np.cos(a), np.sin(a)
    if axis == "x":
        return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def esp_render(dens_cube, esp_cube, iso: float = 0.001, views=((0, "y"), (90, "y"), (90, "x"), (180, "y")),
               px: int = 420):
    """Ray-casts the iso-density surface. Returns [(rgb-less data: esp[h,w] in kcal/mol (nan = background),
    shade[h,w])] per view, and all surface ESP values (kcal/mol)."""
    rho, o, ax, atoms = read_cube(dens_cube)
    v, o2, ax2, _ = read_cube(esp_cube)
    if v.shape != rho.shape:
        raise ValueError("density and ESP grids differ")
    inv = np.linalg.inv(ax.T)
    R0, c = _principal_frame(atoms) if atoms else (np.eye(3), o + ax.sum(0) * np.array(rho.shape) / 2)
    pts = np.argwhere(rho >= iso)
    if not len(pts):
        raise ValueError(f"no density above {iso} in {dens_cube.name}")
    world = o + pts @ ax                  # bohr
    step = float(np.min(np.linalg.norm(ax, axis=1)))
    out, allv = [], []
    for deg, axn in views:
        R = _rot(axn, deg) @ R0
        loc = (world - c) @ R.T
        lo, hi = loc.min(0) - 2 * step, loc.max(0) + 2 * step
        span = max(hi[0] - lo[0], hi[1] - lo[1])
        mid = (lo + hi) / 2
        u = np.linspace(mid[0] - span / 2, mid[0] + span / 2, px)
        w_ = np.linspace(mid[1] + span / 2, mid[1] - span / 2, px)
        U, W = np.meshgrid(u, w_)
        ns = int(np.ceil((hi[2] - lo[2]) / (step / 3))) + 1
        zs = np.linspace(hi[2], lo[2], ns)   # from the viewer into the screen
        hit = np.full(U.shape, np.nan)
        prev_val, prev_z = None, None
        to_idx = lambda P: (P - o) @ inv.T
        for z in zs:
            P = c + np.stack([U, W, np.full(U.shape, z)], -1) @ R
            val = _trilinear(rho, to_idx(P))
            new = np.isnan(hit) & (val >= iso)
            if new.any():
                if prev_val is None:
                    hit[new] = z
                else:
                    t = np.clip((iso - prev_val[new]) / np.maximum(val[new] - prev_val[new], 1e-30), 0, 1)
                    hit[new] = prev_z + t * (z - prev_z)
            prev_val, prev_z = val, z
        m = ~np.isnan(hit)
        P = c + np.stack([U[m], W[m], hit[m]], -1) @ R
        e = _trilinear(v, to_idx(P)) * HARTREE_KCAL
        h = step / 2
        g = np.stack([_trilinear(rho, to_idx(P + h * d)) - _trilinear(rho, to_idx(P - h * d)) for d in R], -1)
        nrm = -g / np.maximum(np.linalg.norm(g, axis=-1, keepdims=True), 1e-30)
        light = np.array([-0.35, 0.45, 0.82])
        light /= np.linalg.norm(light)
        shade = np.full(U.shape, np.nan)
        shade[m] = 0.35 + 0.65 * np.clip(nrm @ light, 0, 1)
        espimg = np.full(U.shape, np.nan)
        espimg[m] = e
        allv.append(e)
        out.append((espimg, shade))
    return out, np.concatenate(allv) if allv else np.array([])


def esp_limits(values, pct: float = 2.0) -> float:
    """Symmetric colour range: the larger of the 2nd/98th percentile magnitudes."""
    if not len(values):
        return 1.0
    return float(max(abs(np.percentile(values, pct)), abs(np.percentile(values, 100 - pct)), 1.0))


def plot_esp(rows, path: Path, title: str, vlim: float):
    """rows = [(label, rendered views)]. One row of views per candidate, one shared colour scale (kcal/mol)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    cmap = plt.get_cmap("RdBu")              # red = negative (electron-rich), blue = positive (electron-poor)
    norm = Normalize(-vlim, vlim)
    nv = max(len(r[1]) for r in rows)
    fig, axs = plt.subplots(len(rows), nv, figsize=(2.6 * nv + 0.9, 2.7 * len(rows) + 0.6), squeeze=False)
    for i, (label, views) in enumerate(rows):
        for j in range(nv):
            a = axs[i][j]
            a.axis("off")
            if j >= len(views):
                continue
            espimg, shade = views[j]
            rgb = cmap(norm(np.nan_to_num(espimg)))[..., :3] * np.nan_to_num(shade)[..., None]
            rgba = np.dstack([rgb, (~np.isnan(espimg)).astype(float)])
            a.imshow(rgba, interpolation="bilinear")
            if j == 0:
                a.set_title(label, loc="left", fontsize=9, weight="bold")
            if i == len(rows) - 1 and nv == 4:
                a.text(0.5, -0.04, ("front", "side", "top", "back")[j], transform=a.transAxes, ha="center",
                       va="top", fontsize=7, color="0.4")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=axs, fraction=0.025, pad=0.02)
    cb.set_label("ESP on the 0.001 a.u. density surface (kcal/mol)\nred = electron-rich, blue = electron-poor",
                 fontsize=8)
    fig.suptitle(title, fontsize=10)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def esp_map(cfg, m, conf: str) -> dict:
    """ESP map of one candidate (conformer conf, NMR level). Writes results/<name>_ESP.png and esp.csv."""
    p = props(cfg)
    job = m.root / DIR_NMR / conf
    dens, esp = esp_cubes(cfg, job, int(p["esp_grid"]))
    views, vals = esp_render(dens, esp, float(p["esp_iso"]))
    res = m.d("results")
    vlim = esp_limits(vals)
    plot_esp([(m.name, views)], res / f"{m.fname}_ESP.png",
             f"{m.name}: electrostatic potential ({conf}, NMR level; four views)", vlim)
    st = {"conf": conf, "min": float(vals.min()), "max": float(vals.max()), "mean": float(vals.mean()),
          "vlim": vlim, "density_cube": str(dens), "esp_cube": str(esp)}
    with open(res / "esp.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["conformer", "ESP_min_kcal/mol", "ESP_max_kcal/mol", "ESP_mean_kcal/mol", "density_cube",
                     "esp_cube"])
        wr.writerow([conf, f"{st['min']:.1f}", f"{st['max']:.1f}", f"{st['mean']:.1f}", dens, esp])
    log(f"  ESP map: {res / (m.fname + '_ESP.png')}  (surface min {st['min']:.1f}, max {st['max']:.1f} kcal/mol;"
        f" cube files for Multiwfn/VMD/ChimeraX in {job})")
    st["views"] = views
    return st


def combined_properties(cfg, results: dict, mols: dict) -> None:
    """IR / UV / ECD of all candidates in one picture per solvent (and level)."""
    wd = Path(cfg["workdir"])
    groups = {}
    for n, r in results.items():
        groups.setdefault(mols[n].group, []).append(n)
    for (solv, lvl), names in groups.items():
        if len(names) < 2:
            continue
        tag = f"{solv or 'gas'}" + (f"_{lvl.replace(' // ', '__')}" if lvl else "")
        for key, xl, yl, lim, inv in (("ir", "wavenumber (cm$^{-1}$)", "IR intensity", (400, 4000), True),
                                      ("uv", "wavelength (nm)", r"$\varepsilon$", (150, 500), False),
                                      ("ecd", "wavelength (nm)", r"$\Delta\varepsilon$", (150, 500), False)):
            sets = [(n.split("/")[0],) + results[n]["props"][key] for n in names
                    if key in (results[n].get("props") or {})]
            if len(sets) >= 2:
                plot_curves(sets, xl, yl, wd / f"{key.upper()}_{tag}.png", f"{key.upper()}: candidates in "
                            f"{solv or 'gas phase'}" + (f", {lvl}" if lvl else ""), xlim=lim, invert=inv,
                            zero_line=(key == "ecd"))
        lv = {n.split("/")[0]: results[n]["props"]["orbitals"]["levels"] for n in names
              if (results[n].get("props") or {}).get("orbitals", {}).get("levels")}
        if len(lv) >= 2:
            plot_levels(lv, wd / f"ORBITALS_{tag}.png", f"frontier orbitals in {solv or 'gas phase'}")
        es = [(n.split("/")[0], results[n]["props"]["esp"]) for n in names
              if (results[n].get("props") or {}).get("esp")]
        if len(es) >= 2:
            try:
                vlim = max(e["vlim"] for _, e in es)
                plot_esp([(f"{n} ({e['conf']})", e["views"]) for n, e in es], wd / f"ESP_{tag}.png",
                         f"Electrostatic potential of the candidates in {solv or 'gas phase'} (one colour scale)", vlim)
            except Exception as ex:
                log(f"  (combined ESP picture could not be drawn: {ex})")


# ================================================================================ PDF report
def _pdf_text_pages(pdf, plt, title, lines, per_page=62):
    for k in range(0, max(1, len(lines)), per_page):
        fig = plt.figure(figsize=(8.27, 11.69))
        fig.text(0.06, 0.965, title + ("" if k == 0 else "  (continued)"), fontsize=12, weight="bold", va="top")
        fig.text(0.06, 0.94, "\n".join(l[:118] for l in lines[k:k + per_page]), family="monospace", fontsize=7,
                 va="top")
        pdf.savefig(fig)
        plt.close(fig)


def _pdf_image_page(pdf, plt, path: Path, caption: str):
    img = plt.imread(str(path))
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.06, 0.965, caption, fontsize=10, weight="bold", va="top")
    ax = fig.add_axes([0.05, 0.05, 0.9, 0.88])
    ax.imshow(img)
    ax.axis("off")
    pdf.savefig(fig)
    plt.close(fig)


def write_pdf_report(cfg, results: dict, mols: dict) -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    wd = Path(cfg["workdir"])
    path = wd / "report.pdf"
    p = props(cfg)
    with PdfPages(path) as pdf:
        head = [f"Date            : {datetime.datetime.now():%Y-%m-%d %H:%M}",
                f"Working folder  : {wd}",
                f"Geometry level  : {cfg['opt']['method']} {cfg['opt']['basis']}".rstrip(),
                f"NMR level       : {cfg['nmr']['method']} {cfg['nmr']['basis']}",
                f"J couplings     : " + (f"{cfg['couplings']['method']} {cfg['couplings']['basis']}"
                                         if cfg["couplings"]["enabled"] else "off"),
                f"Solvent model   : {cfg.get('solvation', 'cpcm').upper()}",
                f"Conformers      : {cfg['conformers']['method']}, up to {cfg['conformers']['max_conformers']}",
                f"Properties      : " + ", ".join(k for k in ("ir", "raman", "uv_ecd", "orbitals", "esp_map") if p[k]),
                f"Temperature     : {cfg['temperature']} K", ""]
        if benchmark_mode(cfg):
            head.insert(4, f"Benchmark       : opt {cfg['levels']['opt']}  nmr {cfg['levels']['nmr']}")
        head += ["Candidates", "----------"]
        for n, spec in cfg["base_molecules"].items():
            s = {"smiles": spec} if isinstance(spec, str) else spec
            head.append(f"  {n:<22s} {s['smiles']}   solvent {s.get('solvent', cfg['solvent'])}")
        for fname, label in (("dp4.csv", "DP4 (%)"), ("summary.csv", "Errors vs experiment (ppm)"),
                             ("benchmark.csv", "Benchmark")):
            f = wd / fname
            if f.is_file():
                rows = list(csv.reader(open(f, newline="")))
                wid = [max(len(r[c]) if c < len(r) else 0 for r in rows) for c in range(len(rows[0]))]
                head += ["", label, "-" * len(label)] + ["  ".join(v.ljust(wid[c]) for c, v in enumerate(r))
                                                          for r in rows]
        _pdf_text_pages(pdf, plt, "smiles2nmr report", head)
        for img in sorted(wd.glob("candidates_*.png")) + sorted(wd.glob("spectra_*.png")) + \
                sorted(wd.glob("IR_*.png")) + sorted(wd.glob("UV_*.png")) + sorted(wd.glob("ECD_*.png")) + \
                sorted(wd.glob("ORBITALS_*.png")) + sorted(wd.glob("ESP_*.png")):
            _pdf_image_page(pdf, plt, img, img.stem.replace("_", " "))
        for n, r in results.items():
            m = mols[n]
            lines = list(r.get("summary_lines") or []) + [""] + list(r.get("lines") or [])
            o = (r.get("props") or {}).get("orbitals")
            if o and o.get("gap") is not None:
                lines += ["", f"Frontier orbitals ({o['conf']}): HOMO {o['homo']:.2f} eV, LUMO {o['lumo']:.2f} eV, "
                              f"gap {o['gap']:.2f} eV" + (f"; dipole {o['dipole']:.2f} D" if o["dipole"] is not None else "")]
            _pdf_text_pages(pdf, plt, n, lines)
            for img in sorted((m.root / "results").glob("*.png")):
                _pdf_image_page(pdf, plt, img, f"{n}: {img.name}")
        info = pdf.infodict()
        info["Title"] = "smiles2nmr report"
    return path


# ================================================================================ setup test
SELFTEST_MOL = {"name": "Test-ethyl-acetate", "smiles": "CCOC(C)=O", "solvent": "chloroform"}
# Ethyl acetate in CDCl3: Fulmer et al., Organometallics 2010, 29, 2176 (NMR shifts of trace impurities).
# Atoms of CCOC(C)=O: 0 CH3 (ethyl), 1 OCH2, 2 O, 3 C=O, 4 CH3 (acetyl), 5 O.
SELFTEST_EXP = [("C", "3", 171.36, "C=O"), ("C", "1", 60.49, "OCH2"), ("C", "4", 21.04, "CH3CO"),
                ("C", "0", 14.19, "CH3"), ("H", "H@1", 4.12, "OCH2"), ("H", "H@4", 2.05, "CH3CO"),
                ("H", "H@0", 1.26, "CH3")]
SELFTEST_J = 7.1       # Hz, 3J(OCH2-CH3)


def _check(results, name, ok, detail):
    state = "PASS" if ok is True else "FAIL" if ok is False else str(ok)
    results.append((name, state, detail))
    log(f"  [{state:4s}] {name}: {detail}")


def _set_slots(n: int) -> None:
    global _ORCA_SLOTS
    _ORCA_SLOTS = threading.BoundedSemaphore(n)


def _mol_raman(self):
    if self.single or not props(self.cfg)["raman"]:
        return
    jobs = []
    for r in self._kept():
        j = self.d(DIR_RAMAN, r["conf"])
        new = raman_input(self.cfg, self.charge, self.mult, "geom.xyz", self.syms)
        self._reuse_check(j, "raman", new)
        if not terminated_normally(j / "raman.out"):
            (j / "geom.xyz").write_text((self.sroot / DIR_OPT / r["conf"] / "opt.xyz").read_text())
            (j / "raman.inp").write_text(new)
        jobs.append(j)
    self._execute(jobs, "raman")


def _mol_tddft(self):
    if self.single or not props(self.cfg)["uv_ecd"]:
        return
    jobs = []
    for r in self._kept():
        j = self.d(DIR_TD, r["conf"])
        new = td_input(self.cfg, self.charge, self.mult, "geom.xyz", self.syms)
        self._reuse_check(j, "td", new)
        if not terminated_normally(j / "td.out"):
            (j / "geom.xyz").write_text((self.sroot / DIR_OPT / r["conf"] / "opt.xyz").read_text())
            (j / "td.inp").write_text(new)
        jobs.append(j)
    self._execute(jobs, "td")


Molecule.raman = _mol_raman
Molecule.tddft = _mol_tddft
STAGES = STAGES + ("raman", "tddft")


def action_selftest() -> int:
    """Runs ethyl acetate through every stage on this computer and checks each ORCA output is understood."""
    g = globals()
    base_wd = Path(WORKING_DIR).expanduser() if str(WORKING_DIR).strip() else Path(__file__).resolve().parent / "smiles2nmr_work"
    wd = base_wd / "_setup_test"
    wd.mkdir(parents=True, exist_ok=True)
    exp = wd / "experimental.csv"
    with open(exp, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["nucleus", "atoms", "shift", "label"])
        w.writerows([(n, a, s, l) for n, a, s, l in SELFTEST_EXP])
    g.update(WORKING_DIR=str(wd), PRESET=None, LEVELS={"opt": [], "nmr": []}, EXPERIMENTAL_CSV=str(exp),
             MOLECULES={SELFTEST_MOL["name"]: {"smiles": SELFTEST_MOL["smiles"], "solvent": SELFTEST_MOL["solvent"]}},
             SOLVATION="cpcm", PDF_REPORT=True, EXCEL_EXPORT=True, WRITE_STEP_REPORT=True)
    CONFORMERS.update(method="rdkit", max_conformers=3)
    OPT.update(method="r2SCAN-3c", basis="", aux="", keywords="Opt Freq TightSCF", extra="", energy="gibbs",
               element_basis={}, element_ecp={})
    NMR.update(method="PBE0", basis="pcSseg-1", aux="AutoAux RIJCOSX", nuclei=["H", "C"], extra="",
               element_basis={}, element_ecp={})
    COUPLINGS.update(enabled=True, method="PBE0", basis="pcJ-1", aux="AutoAux RIJCOSX", nuclei=["H"])
    PROPERTIES.update(ir=True, raman=True, uv_ecd=True, orbitals=True, tddft_method="PBE0",
                      tddft_basis="def2-SVP", nroots=6, esp_map=True, esp_grid=40)
    checks = []
    t0 = time.time()
    log("=" * 70)
    log("SETUP TEST: ethyl acetate in CDCl3 through every step, at a fast level")
    log(f"Folder: {wd}")
    log("=" * 70)
    orca = Path(ORCA_PATH)
    _check(checks, "ORCA program", orca.is_file(), str(orca) + ("" if orca.is_file() else " not found"))
    if not orca.is_file():
        return _selftest_end(wd, checks, t0)
    xtb = [p for p in (orca.parent / "otool_xtb.exe", orca.parent / "otool_xtb") if p.is_file()]
    cfg = build_config()
    if xtb:
        gd = wd / "GOAT_check"
        gd.mkdir(exist_ok=True)
        m = mol_from_smiles(SELFTEST_MOL["smiles"])
        write_xyz(gd / "input.xyz", symbols(m), embed(m, 42).GetConformer().GetPositions(), "setup test")
        (gd / "goat.inp").write_text(goat_input(cfg, 0, 1, "input.xyz"))
        _set_slots(1)
        if not terminated_normally(gd / "goat.out"):
            _run_one(cfg, gd, "goat")
        ens = gd / "goat.finalensemble.xyz"
        n = len(read_multixyz(ens)) if ens.exists() else 0
        _check(checks, "GOAT conformer search with xtb", n > 0,
               f"{n} conformer(s) in goat.finalensemble.xyz" if n else f"no ensemble; see {gd / 'goat.out'}")
    else:
        _check(checks, "GOAT conformer search with xtb", "SKIP",
               "otool_xtb.exe is not in the ORCA folder (button 'Set up xtb for GOAT'); this test uses RDKit")
    try:
        rc = action_run(cfg)
    except Exception as e:
        rc = 1
        log(f"!! run stopped: {e}")
    _check(checks, "whole run finished", rc == 0, "all ORCA jobs ended normally" if rc == 0 else
           "some jobs failed; see the checks below and the log")
    root = wd / SELFTEST_MOL["name"]
    tms = wd / tms_name(SELFTEST_MOL["solvent"])
    opts = sorted((root / DIR_OPT).glob("c*/opt.out"))
    good = [o for o in opts if terminated_normally(o)]
    _check(checks, "geometry optimisations (r2SCAN-3c Opt Freq)", bool(good) and len(good) == len(opts),
           f"{len(good)}/{len(opts)} ended normally")
    if good:
        en = parse_energies(good[0])
        _check(checks, "energies read (FINAL SINGLE POINT ENERGY, Gibbs)",
               en["electronic"] is not None and en["gibbs"] is not None,
               f"E = {en['electronic']}, G = {en['gibbs']}, imaginary: {en['imaginary'] or 'none'}")
        _check(checks, "optimised geometry file (opt.xyz)", (good[0].parent / "opt.xyz").exists(),
               str(good[0].parent / "opt.xyz"))
        ir = parse_ir(good[0])
        nat = len(symbols(mol_from_smiles(SELFTEST_MOL["smiles"])))
        if ir:
            top = max(ir, key=lambda t: t[1])
            _check(checks, "IR table read", len(ir) == 3 * nat - 6 and 1650 < top[0] < 1900,
                   f"{len(ir)} modes (expected {3 * nat - 6}); strongest {top[0]:.0f} cm-1 "
                   f"(C=O stretch, exp. ~1740)")
        else:
            _check(checks, "IR table read", False, "no IR SPECTRUM table found in opt.out")
    nmrs = sorted((root / DIR_NMR).glob("c*/nmr.out"))
    if nmrs and terminated_normally(nmrs[0]):
        try:
            sig = parse_shieldings(nmrs[0], 14)
            n_ok = int(np.sum(~np.isnan(sig)))
            _check(checks, "NMR shielding table read", n_ok == 12, f"{n_ok} of 12 H/C shieldings")
        except Exception as e:
            _check(checks, "NMR shielding table read", False, str(e))
        o = parse_orbitals(nmrs[0], 14)
        _check(checks, "orbital energies read", o["gap"] is not None and 4 < o["gap"] < 12,
               f"HOMO {o['homo']} eV, LUMO {o['lumo']} eV, gap {o['gap']}")
        _check(checks, "dipole and charges read", o["dipole"] is not None and bool(o["mulliken"]),
               f"dipole {o['dipole']} D (exp. 1.78 D gas), Mulliken {'yes' if o['mulliken'] else 'no'}, "
               f"Loewdin {'yes' if o['loewdin'] else 'no'}")
    else:
        _check(checks, "NMR shielding table read", False, "no finished nmr.out")
    tn = sorted((tms / DIR_NMR).glob("c*/nmr.out"))
    _check(checks, "TMS reference", bool(tn) and terminated_normally(tn[0]),
           str(tn[0]) if tn else f"no TMS NMR job in {tms}")
    js = sorted((root / DIR_J).glob("c*/j.out"))
    if js and terminated_normally(js[0]):
        try:
            J = parse_couplings(js[0], 14)
            mol = Chem.AddHs(Chem.MolFromSmiles(SELFTEST_MOL["smiles"]))
            h0 = [a.GetIdx() for a in mol.GetAtomWithIdx(0).GetNeighbors() if a.GetSymbol() == "H"]
            h1 = [a.GetIdx() for a in mol.GetAtomWithIdx(1).GetNeighbors() if a.GetSymbol() == "H"]
            vals = [J[a, b] for a in h0 for b in h1 if not np.isnan(J[a, b])]
            mj = float(np.mean(vals)) if vals else float("nan")
            _check(checks, "J coupling table read (pcJ-1)", bool(vals) and 4 < mj < 10,
                   f"3J(OCH2-CH3) = {mj:.2f} Hz averaged over {len(vals)} pairs (exp. {SELFTEST_J} Hz)")
        except Exception as e:
            _check(checks, "J coupling table read (pcJ-1)", False, str(e))
    else:
        _check(checks, "J coupling table read (pcJ-1)", False,
               "no finished j.out (is pcJ-1 in your ORCA basis library? see the j.out file)")
    comp = root / "results" / "comparison.csv"
    if comp.exists():
        rows = list(csv.DictReader(open(comp, newline="")))
        for nuc, lim in (("C", 6.0), ("H", 0.35)):
            errs = [abs(float(r["err_TMS"])) for r in rows if r["nucleus"] == nuc and r["err_TMS"] not in ("", "nan")]
            mae = float(np.mean(errs)) if errs else float("nan")
            _check(checks, f"{'13C' if nuc == 'C' else '1H'} shifts vs literature (CDCl3)",
                   True if mae < lim else "WARN",
                   f"MAE {mae:.2f} ppm over {len(errs)} signals (expected below {lim} at this fast level)")
    else:
        _check(checks, "shifts vs literature", False, "no results/comparison.csv")
    rm = sorted((root / DIR_RAMAN).glob("c*/raman.out"))
    rr = parse_raman(rm[0]) if rm and terminated_normally(rm[0]) else None
    _check(checks, "Raman table read", bool(rr) and any(a > 0 for _, a in rr),
           f"{len(rr)} modes with activities" if rr else "no finished raman.out with a RAMAN SPECTRUM table")
    tdo = sorted((root / DIR_TD).glob("c*/td.out"))
    if tdo and terminated_normally(tdo[0]):
        uv, ecd = parse_tddft(tdo[0], "uv"), parse_tddft(tdo[0], "ecd")
        _check(checks, "TD-DFT UV-Vis table read", bool(uv),
               f"{len(uv)} states, first {uv[0][1]:.0f} nm f={uv[0][2]:.4f}" if uv else "no absorption table")
        _check(checks, "TD-DFT ECD table read", bool(ecd),
               f"{len(ecd)} states (ethyl acetate is achiral, so R is ~0)" if ecd else "no CD SPECTRUM table")
    else:
        _check(checks, "TD-DFT UV-Vis table read", False, "no finished td.out")
    res = root / "results"
    pl = sorted((root / DIR_NMR).glob("c*/orca_plot_*.log"))
    _check(checks, "ESP map (orca_plot density + ESP cubes)", (res / "esp.csv").exists(),
           str(res / "Test-ethyl-acetate_ESP.png") if (res / "esp.csv").exists() else
           (f"no cube files; see {pl[0]}" if pl else "orca_plot was not run (no finished nmr.out / nmr.gbw?)"))
    for f, what in ((res / "shifts.csv", "shift table"), (res / "Test-ethyl-acetate_IR.png", "IR picture"),
                    (res / "Test-ethyl-acetate_UV.png", "UV picture"), (wd / "results_all.xlsx", "Excel workbook"),
                    (wd / "report.pdf", "PDF report")):
        _check(checks, what, f.exists(), str(f))
    return _selftest_end(wd, checks, t0)


def _selftest_end(wd: Path, checks, t0) -> int:
    fails = [c for c in checks if c[1] == "FAIL"]
    lines = [f"smiles2nmr setup test, {datetime.datetime.now():%Y-%m-%d %H:%M}, took {_hms(time.time() - t0)}",
             f"ORCA: {ORCA_PATH}", ""] + [f"[{s:4s}] {n}: {d}" for n, s, d in checks] + \
            ["", "RESULT: " + ("ALL CHECKS PASSED" if not fails else f"{len(fails)} CHECK(S) FAILED")]
    (wd / "setup_test_report.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (wd / "setup_test_report.json").write_text(json.dumps(
        {"checks": [{"name": n, "state": s, "detail": d} for n, s, d in checks]}, indent=1), encoding="utf-8")
    log("\n" + "\n".join(lines))
    log(f"Report: {wd / 'setup_test_report.txt'}")
    return 1 if fails else 0


# ================================================================================ step reports
_RUNTIME = re.compile(r"TOTAL RUN TIME:\s*(\d+)\s*days\s*(\d+)\s*hours\s*(\d+)\s*minutes\s*(\d+)\s*seconds\s*(\d+)\s*msec")


def _tail(path: Path, nbytes: int = 30000) -> str:
    with open(path, "rb") as fh:
        fh.seek(0, 2)
        fh.seek(max(0, fh.tell() - nbytes))
        return fh.read().decode(errors="replace")


def _orca_minutes(out: Path):
    """ORCA's own TOTAL RUN TIME, in minutes (None if absent)."""
    if not out.exists():
        return None
    m = _RUNTIME.search(_tail(out, 5000))
    if not m:
        return None
    d, h, mi, sec, ms = map(int, m.groups())
    return d * 1440 + h * 60 + mi + sec / 60 + ms / 60000


def _job_state(job: Path, name: str) -> str:
    out = job / f"{name}.out"
    if not (job / f"{name}.inp").exists():
        return "not set up"
    if not out.exists():
        return "not run"
    if terminated_normally(out):
        return "finished"
    hint = ""
    for line in reversed(_tail(out).splitlines()):
        if re.search(r"error|abort|not converged", line, re.I):
            hint = ": " + line.strip()[:100].replace("|", "/")
            break
    return "FAILED" + hint


def _keywords(inp: Path) -> str:
    if not inp.exists():
        return ""
    for line in inp.read_text(errors="replace").splitlines():
        if line.startswith("!"):
            return line
    return ""


def _min(x) -> str:
    return "" if x is None else f"{x:.1f}"


def _table(headers, rows) -> list:
    out = ["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return out + [""]


def _atom(m, i: int) -> str:
    return f"{m.syms[i]}{i}"


def write_step_report(cfg, m, error=None, tms=None, res=None, is_ref=False) -> dict:
    """results/step_report.md: what each step did for this molecule. Returns a summary for run_report.md."""
    from rdkit.Chem import rdMolDescriptors
    L = []
    summary = {"name": m.name, "smiles": m.smiles, "solvent": m.solvent or "gas phase", "conf_dft": "",
               "kept": "", "jobs_done": 0, "jobs_total": 0, "minutes": 0.0}

    def jobs_of(stage, name):
        base = m.base(stage) / stage
        return sorted(p.parent for p in base.glob(f"*/{name}.inp")) if base.exists() else []

    def account(job, name):
        summary["jobs_total"] += 1
        if terminated_normally(job / f"{name}.out"):
            summary["jobs_done"] += 1
        t = _orca_minutes(job / f"{name}.out")
        if t:
            summary["minutes"] += t
        return t

    L += [f"# Step report: {m.name}", "",
          f"Written {datetime.datetime.now():%Y-%m-%d %H:%M}. Work folder: `{m.root}`", ""]
    if error:
        L += [f"**Status: stopped.** {error}", "",
              "Fix the cause and press Run again; finished ORCA jobs are reused.", ""]
    elif is_ref:
        L += ["**Status: finished.** This is a reference molecule, used to turn shieldings into shifts.", ""]
    else:
        L += ["**Status: finished.**", ""]

    # ---- step 1
    mol_noH = Chem.RemoveHs(m.mol)
    nH = sum(1 for s in m.syms if s == "H")
    charge_src = "from settings" if m.cfg["charge"] is not None else "formal charge of the SMILES"
    L += ["## Step 1: Input structure (RDKit)", ""]
    L += _table(["Item", "Value"], [
        ["SMILES as given", f"`{m.smiles}`"],
        ["Canonical SMILES", f"`{Chem.MolToSmiles(mol_noH)}`"],
        ["Formula", rdMolDescriptors.CalcMolFormula(m.mol)],
        ["Atoms", f"{len(m.syms)} ({len(m.syms) - nH} heavy, {nH} H); numbers 0-{len(m.syms) - 1}, "
                  f"heavy atoms in SMILES order, then H"],
        ["Charge / multiplicity", f"{m.charge} ({charge_src}) / {m.mult}"],
        ["Solvent", f"{'SMD' if str(m.cfg.get('solvation')).lower() == 'smd' else 'CPCM'}({m.solvent}) for DFT, "
                    f"ALPB({m.cfg['solvent_xtb']}) for GOAT" if m.solvent
         else "gas phase"],
        ["3D structure", "ETKDG v3 embedding + MMFF clean-up (UFF if MMFF lacks parameters), "
                         f"seed {m.cfg['conformers']['seed']}, file `{DIR_SETUP}/input.xyz`"],
    ])
    eq = m.cfg["averaging"]["equivalence"]
    L += [f"**Equivalent nuclei** (mode `{eq}`; averaged in step 8):", ""]
    if m.groups:
        for g in m.groups:
            on = sorted({attached_heavy(m.mol, a) for a in g if attached_heavy(m.mol, a) is not None})
            where = f" (on {', '.join(_atom(m, h) for h in on)})" if on and all(m.syms[a] == "H" for a in g) else ""
            L.append(f"- {', '.join(_atom(m, a) for a in g)}{where}")
    else:
        L.append("- none")
    diastereo = []
    for a in m.mol.GetAtoms():
        hs = [n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() == "H"]
        if len(hs) == 2 and not any(set(hs) <= set(g) for g in m.groups):
            diastereo.append(f"{_atom(m, hs[0])}/{_atom(m, hs[1])} on {_atom(m, a.GetIdx())}")
    if diastereo:
        L.append(f"- kept separate (diastereotopic): {'; '.join(diastereo)}")
    L.append("")
    L.append("**Heavy-atom (HALA) flags:** " + (", ".join(f"{_atom(m, i)} {f}" for i, f in sorted(m.hala.items()))
                                               or "none") + "")
    L.append("")
    L += ["**Basis check** (done before any ORCA job):", ""]
    brows = []
    for stage in ("opt", "nmr") + (("couplings",) if m.cfg["couplings"]["enabled"] and not is_ref else ()):
        sec = m.cfg[stage]
        meth = (sec["method"] or "").strip()
        if meth.lower() in COMPOSITE:
            note = "composite method, own basis, H-Rn"
        else:
            cov = coverage(sec["basis"] or "")
            note = cov[2] if cov else "not in the Basis Set Exchange table: coverage unknown"
        extra = ", ".join(f"{k}: {v}" for k, v in {**sec.get("element_basis", {}),
                                                   **{f"{k} ECP": v for k, v in sec.get("element_ecp", {}).items()}}.items())
        brows.append([stage, f"{meth} {sec['basis']}".strip(), note, extra or "-"])
    L += _table(["Stage", "Level", "Element coverage", "Per-element basis/ECP"], brows)

    # ---- step 2
    L += ["## Step 2: Conformer search", ""]
    ens = m.sroot / DIR_CONF / "ensemble.xyz"
    notes_f = m.sroot / DIR_CONF / "conformer_notes.json"
    notes = json.loads(notes_f.read_text()) if notes_f.exists() else {}
    goat = m.sroot / DIR_CONF / "goat"
    if m.single:
        L += ["Skipped: one RDKit structure is used (TMS has a single relevant conformer).", ""]
    elif (goat / "goat.inp").exists():
        t = account(goat, "goat")
        L += [f"Method: ORCA GOAT on the xtb potential. Input line: `{_keywords(goat / 'goat.inp')}`", "",
              f"GOAT job: {_job_state(goat, 'goat')}, {_min(t) or '?'} min (`{DIR_CONF}/goat/goat.out`)", ""]
    elif m.cfg["conformers"]["method"] == "rdkit":
        c = m.cfg["conformers"]
        L += [f"Method: RDKit ETKDG ({c['rdkit_num_confs']} attempts), MMFF minimised, "
              f"duplicates removed at {c['rdkit_prune_rms']} A RMSD, kept within {c['rdkit_window']} kcal/mol.", ""]
    if ens.exists():
        confs = read_multixyz(ens)
        if notes and not m.single:
            L += [f"- structures found: {notes.get('found')}",
                  f"- dropped because the bonding changed: {len(notes.get('dropped_bonding', []))}"
                  + (f" (structures {notes['dropped_bonding']})" if notes.get("dropped_bonding") else ""),
                  f"- dropped because the configuration changed (another stereoisomer): "
                  f"{len(notes.get('dropped_stereo', []))}"
                  + (f" (structures {notes['dropped_stereo']})" if notes.get("dropped_stereo") else ""),
                  f"- sent to DFT (lowest {m.cfg['conformers']['max_conformers']} at most): "
                  f"{notes.get('sent_to_dft', len(confs))}", ""]
        summary["conf_dft"] = len(confs)
        es = [e for e, _, _ in confs]
        if len(confs) > 1 and all(e is not None for e in es):
            unit = notes.get("energy_unit", "")
            f = HARTREE_KCAL if unit.startswith("Eh") else 1.0
            L += _table(["Conformer", f"Relative energy (kcal/mol, {'xtb' if f != 1 else 'MMFF'})"],
                        [[f"c{k + 1:03d}", f"{(e - min(es)) * f:.2f}"] for k, e in enumerate(es)])
    else:
        L += ["Not reached.", ""]

    # ---- step 3
    L += ["## Step 3: DFT optimisation and frequencies", ""]
    ojobs = jobs_of(DIR_OPT, "opt")
    sel_f = m.sroot / DIR_OPT / "selected.csv"
    if ojobs:
        o = m.cfg["opt"]
        L += [f"Input line: `{_keywords(ojobs[0] / 'opt.inp')}`", "",
              f"Selection: energy used = {o['energy']}; dropped if more than {o['window']} kcal/mol above the "
              f"lowest; duplicates = within {o['dedup_energy']} kcal/mol and {o['dedup_rmsd']} A heavy-atom RMSD.", ""]
        sel = {}
        if sel_f.exists():
            with open(sel_f) as fh:
                sel = {r["conf"]: r for r in csv.DictReader(fh)}
        rows = []
        for j in ojobs:
            t = account(j, "opt")
            r = sel.get(j.name)
            en = parse_energies(j / "opt.out") if (j / "opt.out").exists() else {}
            imag = ", ".join(f"{v:.0f}" for v in en.get("imaginary", [])) or "none"
            state = _job_state(j, "opt")
            if r:
                status = r["status"]
            elif state == "finished":
                status = "dropped (bonding changed or no geometry)" if sel else "-"
            else:
                status = "dropped (job did not finish)"
            rows.append([j.name, state, _min(t),
                         f"{en['electronic']:.6f}" if en.get("electronic") is not None else "",
                         f"{en['gibbs']:.6f}" if en.get("gibbs") is not None else "",
                         f"{float(r['rel_kcal']):.2f}" if r else "", imag if state == "finished" else "", status])
        L += _table(["Conformer", "Job", "Min", "E el (Eh)", "G (Eh)", "Rel. (kcal/mol)", "Imag. freq (cm-1)",
                     "Selection"], rows)
        kept = sum(1 for r in sel.values() if r["status"] == "kept")
        summary["kept"] = kept
        L += [f"**{kept} of {len(ojobs)} conformer(s) kept** for NMR.", ""]
        if any(r[6] not in ("none", "") for r in rows):
            L += ["A conformer with an imaginary frequency is not a true minimum; check it before trusting its "
                  "weight.", ""]
    else:
        L += ["Not reached.", ""]

    # ---- step 4
    L += ["## Step 4: Boltzmann weights", ""]
    if res is not None or (is_ref and not error):
        confs = res["confs"] if res is not None else m.averaged_sigma()[1]
        key = "G_Eh" if m.cfg["opt"]["energy"] == "gibbs" else "E_el_Eh"
        e0 = min(float(r[key]) for r in confs)
        L += [f"From the {'Gibbs free' if key == 'G_Eh' else 'electronic'} energies of step 3 at "
              f"{m.cfg['temperature']} K, over the conformers whose NMR job finished.", ""]
        L += _table(["Conformer", "Rel. energy (kcal/mol)", "Weight (%)"],
                    [[r["conf"], f"{(float(r[key]) - e0) * HARTREE_KCAL:.2f}", f"{100 * r['weight']:.1f}"]
                     for r in confs])
    else:
        L += ["Not reached.", ""]

    # ---- steps 5 and 6
    for title, stage, name, on in (("Step 5: NMR shieldings", DIR_NMR, "nmr", True),
                                   ("Step 6: 1H-1H J couplings", DIR_J, "j",
                                    m.cfg["couplings"]["enabled"] and not is_ref)):
        L += [f"## {title}", ""]
        if not on:
            L += ["Skipped (" + ("not needed for the TMS reference" if is_ref else "COUPLINGS['enabled'] is False")
                  + ").", ""]
            continue
        jobs = jobs_of(stage, name)
        if not jobs:
            L += ["Not reached.", ""]
            continue
        L += [f"Input line: `{_keywords(jobs[0] / f'{name}.inp')}`", ""]
        if name == "nmr":
            L += [f"Nuclei: {', '.join(m.cfg['nmr']['nuclei'])}", ""]
        else:
            c = m.cfg["couplings"]
            L += [f"Terms: {c['terms']}; nuclei: {', '.join(c['nuclei'])}; pairs within {c['r_thresh']} A; "
                  f"scale factor {c['scale']}", ""]
        L += _table(["Conformer", "Job", "Min"], [[j.name, _job_state(j, name), _min(account(j, name))]
                                                   for j in jobs])

    # ---- step 7
    L += ["## Step 7: Referencing", ""]
    if is_ref:
        if not error:
            sig, _ = m.averaged_sigma()
            vals = {el: float(np.nanmean([s for s, e in zip(sig, m.syms) if e == el]))
                    for el in m.cfg["nmr"]["nuclei"] if any(e == el for e in m.syms)}
            L += ["Averaged reference shieldings used for the shift scale of every molecule in "
                  f"{m.solvent or 'gas phase'}: " + ", ".join(f"sigma({k}) = {v:.3f} ppm" for k, v in vals.items()),
                  ""]
        else:
            L += ["Not reached.", ""]
    elif tms is not None:
        given = m.cfg["reference"]["tms_sigma"]
        scal = m.cfg["reference"]["scaling"]
        rows = []
        for el in (e for e in m.cfg["nmr"]["nuclei"] if e in m.syms):
            if el in scal:
                p = scal[el]
                rows.append([el, "linear scaling", f"slope {p['slope']}, intercept {p['intercept']}",
                             "delta = (intercept - sigma) / (-slope)"])
            elif el in tms:
                comp, _, dref = REF_COMPOUNDS[el]
                if el in given:
                    rows.append([el, "TMS", f"sigma(TMS) = {tms[el]:.3f} ppm, from settings", "delta = sigma(TMS) - sigma"])
                elif dref:
                    rows.append([el, comp, f"sigma({comp}) + ({dref}) = {tms[el]:.3f} ppm, computed "
                                           f"({ref_name(comp, m.solvent)})",
                                 f"delta = sigma({comp}) - sigma + ({dref})"])
                else:
                    rows.append([el, comp, f"sigma({comp}) = {tms[el]:.3f} ppm, computed ({ref_name(comp, m.solvent)})",
                                 f"delta = sigma({comp}) - sigma"])
        L += _table(["Nucleus", "Method", "Value", "Formula"], rows)
    else:
        L += ["Not reached.", ""]

    # ---- step 8
    L += ["## Step 8: Averaging and results", ""]
    if res is not None:
        L += ["Shieldings and couplings were Boltzmann-averaged with the step 4 weights, then averaged over the "
              "equivalent nuclei of step 1, then referenced as in step 7.", "",
              f"Shifts are {res['ref_label']}.", "", "```"] + res["lines"] + ["```", ""]
        if res.get("rows") is not None:
            L += ["Comparison with experiment (`comparison.csv`):", "", "```"] + res["summary_lines"][4:] + ["```", ""]
        files = sorted(p.name for p in (m.root / "results").iterdir() if p.name != "step_report.md")
        L += ["Files in `results/`: " + ", ".join(f"`{f}`" for f in files), ""]
    elif is_ref and not error:
        L += ["No results folder for the reference; its shieldings are used in step 7 of each molecule.", ""]
    else:
        L += ["Not reached.", ""]

    L += [f"Total ORCA time for this molecule: {summary['minutes']:.1f} min over {summary['jobs_total']} job(s), "
          f"{summary['jobs_done']} finished normally.", ""]
    out_dir = m.d("results") if not is_ref else m.root
    (out_dir / "step_report.md").write_text("\n".join(L), encoding="utf-8")
    summary["path"] = out_dir / "step_report.md"
    summary["status"] = "stopped" if error else "finished"
    return summary


def write_run_report(cfg, summaries: list, errors: list, started: float) -> Path:
    wd = Path(cfg["workdir"])
    o = cfg["orca"]
    L = ["# Run report", "",
         f"Started {datetime.datetime.fromtimestamp(started):%Y-%m-%d %H:%M}, finished "
         f"{datetime.datetime.now():%Y-%m-%d %H:%M} ({(time.time() - started) / 60:.1f} min wall time).", "",
         f"- Script: `{Path(__file__).resolve()}`",
         f"- Work folder: `{wd}`",
         f"- ORCA: `{o['command']}`, serial jobs (1 core each, no MPI), {o['parallel_jobs']} job(s) at a time, "
         f"{o['maxcore']} MB per job",
         f"- Preset: {PRESET or 'none (settings as written)'}",
         f"- Conformers: {cfg['conformers']['method']}, at most {cfg['conformers']['max_conformers']}",
         "- Optimisation: " + " ".join(x for x in (cfg["opt"]["method"], cfg["opt"]["basis"], cfg["opt"]["keywords"]) if x)
         + ", "
         f"window {cfg['opt']['window']} kcal/mol",
         f"- NMR: {cfg['nmr']['method']} {cfg['nmr']['basis']}, nuclei {', '.join(cfg['nmr']['nuclei'])}",
         "- Couplings: " + (f"{cfg['couplings']['method']} {cfg['couplings']['basis']}, {cfg['couplings']['terms']}"
                            if cfg["couplings"]["enabled"] else "off"),
         f"- Experimental data: {cfg['experimental'] or 'none'}", ""]
    L += _table(["Molecule", "SMILES", "Solvent", "Status", "Conformers to DFT", "Kept for NMR",
                 "ORCA jobs finished", "ORCA time (min)", "Report"],
                [[s["name"], f"`{s['smiles']}`", s["solvent"], s["status"], s["conf_dft"], s["kept"],
                  f"{s['jobs_done']}/{s['jobs_total']}", f"{s['minutes']:.1f}",
                  f"`{s['path'].relative_to(wd)}`"] for s in summaries])
    total = sum(s["minutes"] for s in summaries)
    L += [f"Total ORCA time: {total:.1f} min (sum over all jobs; jobs that ran in parallel overlap).", ""]
    if errors:
        L += ["## Problems", ""] + [f"- {e}" for e in errors] + [""]
    p = wd / "run_report.md"
    p.write_text("\n".join(L), encoding="utf-8")
    return p


# ================================================================================ actions
def _needs_tms(cfg) -> bool:
    return any(el not in cfg["reference"]["tms_sigma"] for el in cfg["nmr"]["nuclei"])


def _elements_of(spec) -> set:
    smi = spec if isinstance(spec, str) else spec["smiles"]
    mol = Chem.MolFromSmiles(smi)
    return {a.GetSymbol() for a in Chem.AddHs(mol).GetAtoms()} if mol is not None else set()


def _needed_refs(cfg) -> list:
    """[(compound, solvent)] reference molecules this run needs."""
    out = []
    for spec in cfg["molecules"].values():
        solv = _solvent_of(cfg, spec)
        els = _elements_of(spec)
        for el in cfg["nmr"]["nuclei"]:
            if el in cfg["reference"]["tms_sigma"] or el not in els:
                continue
            key = (REF_COMPOUNDS[el][0], solv)
            if key not in out:
                out.append(key)
    return out


def _solvent_of(cfg, spec) -> str:
    if isinstance(spec, dict) and "solvent" in spec:
        return spec["solvent"] or ""
    return cfg["solvent"] or ""


def _tms_refs(cfg, mols=None) -> dict:
    """One reference molecule per (reference compound, solvent, level) used: TMS, and CFCl3 / CH3NO2 / PH3 when
    19F / 15N / 31P are asked for and present. References need no couplings. Key: (compound, solvent, level)."""
    smiles = {c: smi for c, smi, _ in REF_COMPOUNDS.values()}
    if mols is None:
        refcfg = copy.deepcopy(cfg)
        refcfg["couplings"]["enabled"] = False
        return {(comp, solv, ""): Molecule(refcfg, ref_name(comp, solv), {"smiles": smiles[comp], "solvent": solv},
                                           single_conformer=True)
                for comp, solv in _needed_refs(cfg)}
    refs = {}
    for m in mols:
        for el in m.cfg["nmr"]["nuclei"]:
            if el in m.cfg["reference"]["tms_sigma"] or el not in m.syms:
                continue
            comp = REF_COMPOUNDS[el][0]
            key = (comp, m.solvent, m.level)
            if key in refs:
                continue
            refcfg = copy.deepcopy(m.cfg)
            refcfg["couplings"]["enabled"] = False
            if not m.level:
                refs[key] = Molecule(refcfg, ref_name(comp, m.solvent), {"smiles": smiles[comp], "solvent": m.solvent},
                                     single_conformer=True)
            else:
                shared = f"{comp}-reference/" + "/".join(m.sroot.relative_to(Path(cfg["workdir"])).parts[1:])
                name = shared + "/" + m.root.name
                r = Molecule(refcfg, name, {"smiles": smiles[comp], "solvent": m.solvent}, single_conformer=True,
                             shared=shared)
                r.level, r.group = m.level, m.group
                refs[key] = r
    return refs


_SHARED_LOCKS = {}
_SHARED_LOCKS_LOCK = threading.Lock()


def _shared_lock(path: Path):
    with _SHARED_LOCKS_LOCK:
        return _SHARED_LOCKS.setdefault(str(path), threading.Lock())


def _run_stages(m: Molecule):
    """All ORCA stages for one molecule. Returns an error message, or None if it finished."""
    try:
        progress_state(m.name, "running")
        for stage in STAGES:
            if m.sroot != m.root and stage in ("conformers", "opt", "couplings", "raman", "tddft"):
                with _shared_lock(m.sroot):      # one molecule at a time; the others then re-use its jobs
                    getattr(m, stage)()
            else:
                getattr(m, stage)()
        progress_state(m.name, "finished")
        log(f"== {m.name}: all ORCA stages finished")
        return None
    except Exception as e:
        msg = str(e)
        if msg.startswith(m.name + ":"):
            msg = msg[len(m.name) + 1:].strip()
        progress_state(m.name, "failed")
        log(f"!! {m.name} stopped: {msg}")
        return f"{m.name}: {msg}"


def _step_reports(cfg, all_mols, refs, errors, results, tms_used, started) -> None:
    """Write step_report.md for every molecule and run_report.md (WRITE_STEP_REPORT)."""
    if not globals().get("WRITE_STEP_REPORT", False):
        return
    summaries = []
    err_of = {e.split(":", 1)[0]: e.split(":", 1)[1].strip() for e in errors}
    items = [(m, False) for m in all_mols.values()] + [(r, True) for r in refs.values()]
    for m, is_ref in items:
        err = err_of.get(m.name)
        if err is None and not is_ref and m.name not in results:
            err = f"not reported because a reference molecule in {m.solvent or 'gas phase'} did not finish"
        try:
            summaries.append(write_step_report(cfg, m, err, tms_used.get(m.name), results.get(m.name), is_ref))
        except Exception as e:
            log(f"  (step report for {m.name} could not be written: {e})")
    try:
        p = write_run_report(cfg, summaries, errors, started)
        log(f"Step reports: results/step_report.md in each molecule folder, and {p}")
    except Exception as e:
        log(f"  (run report could not be written: {e})")


def action_run(cfg) -> int:
    global _ORCA_SLOTS
    started = time.time()
    preflight(cfg)
    _ORCA_SLOTS = threading.BoundedSemaphore(cfg["orca"]["parallel_jobs"])
    _quiet_windows_errors()
    ram = _ram()
    need = cfg["orca"]["parallel_jobs"] * cfg["orca"]["maxcore"] / 1000
    if ram:
        log(f"RAM         : {ram[0]:.1f} GB total, {ram[1]:.1f} GB free; MAX_PARALLEL_JOBS x MAXCORE = {need:.1f} GB")
        if need > 0.6 * ram[0]:
            log("  WARNING: ORCA often uses more than MAXCORE (frequency steps especially). With this many jobs "
                "at once Windows may run out of RAM and swap to disk, which looks like a freeze at 0 % CPU. "
                "Lower MAX_PARALLEL_JOBS or MAXCORE.")
    Path(cfg["workdir"]).mkdir(parents=True, exist_ok=True)
    log(f"Work folder : {cfg['workdir']}")
    log(f"ORCA        : {cfg['orca']['command']}  (serial jobs, {cfg['orca']['parallel_jobs']} at a time)")
    log(f"Levels      : opt {cfg['opt']['method']} {cfg['opt']['basis']} | nmr {cfg['nmr']['method']} "
        f"{cfg['nmr']['basis']}" + (f" | J {cfg['couplings']['method']} {cfg['couplings']['basis']}"
                                    if cfg["couplings"]["enabled"] else "")
        + (f"   (preset {PRESET})" if PRESET else ""))
    all_mols = {}
    bench = benchmark_mode(cfg)
    for c in combinations(cfg):
        s = c["spec"]
        log(f"== {c['name']}: {s if isinstance(s, str) else s['smiles']}")
        mo = Molecule(c["cfg"], c["name"], s, shared=c["shared"])
        mo.group, mo.level = c["group"], c["level"]
        all_mols[c["name"]] = mo
    if bench:
        log(f"Benchmark: {len(cfg['base_molecules'])} molecule(s) x levels -> {len(all_mols)} combination(s); "
            f"geometries and J couplings are shared between NMR levels")
    refs = _tms_refs(cfg, list(all_mols.values()) if bench else None)
    everything = list(all_mols.values()) + list(refs.values())
    log(f"\nRunning {len(everything)} molecule(s) side by side"
        + (f" (incl. reference(s): {', '.join(r.name for r in refs.values())})" if refs else "") + "\n")
    # RDKit steps (3D structure, RDKit conformers) run here, one molecule at a time, before any thread
    # starts: RDKit installs its own Ctrl+C handler while it embeds, and doing that from several
    # threads at once leaves Ctrl+C dead for the rest of the run.
    prep_errors = []
    for m in list(everything):
        try:
            m.setup()
            if m.single or m.cfg["conformers"]["method"] == "rdkit":
                m.conformers()
        except Exception as e:
            msg = str(e)
            if msg.startswith(m.name + ":"):
                msg = msg[len(m.name) + 1:].strip()
            log(f"!! {m.name} stopped: {msg}")
            prep_errors.append(f"{m.name}: {msg}")
            everything.remove(m)
    try:
        signal.signal(signal.SIGINT, signal.default_int_handler)
    except (ValueError, OSError):
        pass
    _RUN_START[0] = started
    progress_init([m.name for m in everything],
                  {m.name: bool(m.cfg["couplings"]["enabled"] and not m.single) for m in everything})
    for m in everything:
        pp = props(m.cfg)
        _PROGRESS[m.name]["extra"] = [] if m.single else \
            [k for k, on in (("raman", pp["raman"]), ("td", pp["uv_ecd"])) if on]
    threading.Thread(target=_monitor, daemon=True).start()
    ex = ThreadPoolExecutor(max_workers=max(1, len(everything)))
    futs = [ex.submit(_run_stages, m) for m in everything]
    try:
        # wait in short steps: on Windows a wait without a timeout cannot be interrupted with Ctrl+C
        while not all(f.done() for f in futs):
            time.sleep(1)
    except KeyboardInterrupt:
        _ABORT.set()
        log("\nCtrl+C: stopping all running ORCA jobs ...")
        kill_all_running()
        ex.shutdown(wait=True)
        raise
    finally:
        _STOP_MONITOR.set()
        time.sleep(0.2)
        with _LOG_LOCK:
            _bar_clear()
            _BAR["text"] = ""
            sys.stdout.flush()
    ex.shutdown(wait=True)
    log(_status_block())
    errors = prep_errors + [e for e in (f.result() for f in futs) if e]
    mols = dict(all_mols)
    results, tms_used = {}, {}
    if errors:
        log("\nSome molecules did not finish:\n  " + "\n  ".join(errors))
        log("Fix the cause (see the .out file named above) and press Run again; finished jobs are reused.")
        failed_refs = {(s, lv) for (_, s, lv), r in refs.items() if any(e.startswith(r.name + ":") for e in errors)}
        mols = {n: m for n, m in mols.items()
                if not any(e.startswith(n + ":") for e in errors) and (m.solvent, m.level) not in failed_refs}
        if not mols:
            _step_reports(cfg, all_mols, refs, errors, results, tms_used, started)
            return 1
        log(f"Writing results for the ones that finished: {', '.join(mols)}")
    for n, m in mols.items():
        tms = tms_reference(m.cfg, refs, m.solvent, m.level)
        tms_used[n] = tms
        log(f"\n== results {n}  (reference sigma in {m.solvent or 'gas phase'}: "
            + ", ".join(f"{k} {v:.3f}" for k, v in tms.items()) + ")")
        results[n] = report(m.cfg, m, tms)
        results[n]["level"] = m.level
    write_combined(cfg, results, mols)
    try:
        dp4plus_and_report(cfg, results, mols, refs)
    except RuntimeError as e:
        log(f"\nDP4+ / client report: {e}")
    except Exception:
        log("  (DP4+ ranking / client report failed:)")
        traceback.print_exc()
    _step_reports(cfg, all_mols, refs, errors, results, tms_used, started)
    if globals().get("PDF_REPORT", False):
        try:
            log(f"PDF report: {write_pdf_report(cfg, results, mols)}")
        except ImportError:
            log("  (no PDF report: pip install matplotlib)")
        except Exception as e:
            log(f"  (PDF report could not be written: {e})")
    log(f"\nDone. Results in {Path(cfg['workdir']) / '<name>' / 'results'}  and  candidates_*.png in "
        f"{cfg['workdir']}")
    return 1 if errors else 0


def action_status(cfg) -> int:
    names = list(cfg["molecules"]) + [ref_name(c, s) for c, s in _needed_refs(cfg)]
    for n in names:
        root = Path(cfg["workdir"]) / n
        log(f"== {n}")
        for stage, name in ((DIR_CONF + "/goat", "goat"), (DIR_OPT, "opt"), (DIR_NMR, "nmr"), (DIR_J, "j")):
            ins = sorted((root / stage).glob(f"**/{name}.inp"))
            if not ins:
                continue
            done = sum(terminated_normally(i.with_suffix(".out")) for i in ins)
            started = sum(i.with_suffix(".out").exists() for i in ins)
            log(f"  {name:5s} {done}/{len(ins)} finished, {started - done} started but not finished")
    return 0


def action_parse(path: str) -> int:
    out = Path(path)
    if not out.is_file():
        log(f"PARSE_FILE not found: {out!s}")
        return 1
    log(f"terminated normally: {terminated_normally(out)}")
    en = parse_energies(out)
    log(f"electronic: {en['electronic']}  gibbs: {en['gibbs']}  imaginary: {en['imaginary']}")
    n = 10000
    try:
        J = parse_couplings(out, n)
        for i, j in zip(*np.where(np.triu(~np.isnan(J), 1))):
            log(f"  J({i},{j}) = {J[i, j]:8.3f} Hz")
    except ValueError as e:
        log(f"couplings: {e}")
    try:
        sig = parse_shieldings(out, n)
        for i, s in enumerate(sig):
            if s == s:
                log(f"  atom {i:4d}  sigma {s:10.3f}")
    except ValueError as e:
        log(f"shieldings: {e}")
    return 0


def action_presets() -> int:
    for name, p in PRESETS.items():
        o, n = p["settings"]["opt"], p["settings"]["nmr"]
        log(f"{name:10s} {p['about']}")
        log(f"{'':10s}   opt: ! {o['method']} {o['basis']}".rstrip())
        log(f"{'':10s}   nmr: ! {n['method']} {n['basis']}".rstrip())
    return 0


# ================================================================================ DP4+ ranking + client report
# DP4+ statistics (Student-t: n = degrees of freedom, m = mean error, s = scale) for mPW1PW91/6-31+G(d,p), taken
# from the parameter bank of the DP4+App (Sarotti lab, MIT licence; Franco et al., J. Nat. Prod. 2023, 86, 2360),
# which reproduces Grimblat, Zanardi, Sarotti, J. Org. Chem. 2015, 80, 12526. "sca" = scaled shifts.
DP4PLUS_PARAMS = {
    "mpw1pw/6-31+g(d,p)/pcm": {"Csp2": (5.36432, -0.920103, 1.74836), "Csp3": (6.26933, 2.90851, 1.60002),
                               "Hsp2": (4.91104, 0.34745, 0.117602), "Hsp3": (3.65112, -0.017964, 0.111827),
                               "Csca": (6.22741, 0.0, 1.55688), "Hsca": (3.89349, 0.0, 0.104352)},
    "mpw1pw/6-31+g(d,p)/gas": {"Csp2": (6.55087, -2.18474, 2.1048), "Csp3": (6.03928, 2.43126, 1.605),
                               "Hsp2": (5.84044, 0.238698, 0.148632), "Hsp3": (3.68368, -0.074785, 0.111827),
                               "Csca": (6.11338, 0.0, 1.59781), "Hsca": (4.31843, 0.0, 0.121682)},
}
DIR_DP4 = "8_NMR_DP4plus"
SHARED_DIRS.add(DIR_DP4)
_REPORT_ONLY = threading.Event()      # ACTION = "report": never start ORCA
_DP4_MAX_Z = 35                       # Pople 6-31+G(d,p) and the DP4+ fit: organic molecules up to Br

REFERENCES = {
    "dp4plus": "Grimblat, N.; Zanardi, M. M.; Sarotti, A. M. J. Org. Chem. 2015, 80, 12526. doi:10.1021/acs.joc.5b02396",
    "dp4app": "DP4+App (Sarotti group): J. Nat. Prod. 2023, 86, 2360. doi:10.1021/acs.jnatprod.3c00566",
    "review": "Marcarino, M. O.; Cicetti, S.; Zanardi, M. M.; Sarotti, A. M. Nat. Prod. Rep. 2022. doi:10.1039/D1NP00030F",
    "dp4": "Smith, S. G.; Goodman, J. M. J. Am. Chem. Soc. 2010, 132, 12946. doi:10.1021/ja105035r",
    "goat": "GOAT conformer search: ORCA 6.0 manual, section 6.4 (FAccTs, 2024).",
    "r2scan3c": "Grimme, S.; Hansen, A.; Ehlert, S.; Mewes, J.-M. J. Chem. Phys. 2021, 154, 064103.",
    "pcsseg": "Jensen, F. J. Chem. Theory Comput. 2015, 11, 132.",
    "orca": "Neese, F. Software Update: The ORCA Program System - Version 6.0. WIREs Comput. Mol. Sci. 2025.",
    "cpcm": "Barone, V.; Cossi, M. J. Phys. Chem. A 1998, 102, 1995.",
    "tantillo": "Lodewyk, M. W.; Siebert, M. R.; Tantillo, D. J. Chem. Rev. 2012, 112, 1839.",
    "etkdg": "Riniker, S.; Landrum, G. A. J. Chem. Inf. Model. 2015, 55, 2562.",
    "mmff": "Halgren, T. A. J. Comput. Chem. 1996, 17, 490.",
    "gfn2": "Bannwarth, C.; Ehlert, S.; Grimme, S. J. Chem. Theory Comput. 2019, 15, 1652.",
    "giao": "Wolinski, K.; Hinton, J. F.; Pulay, P. J. Am. Chem. Soc. 1990, 112, 8251.",
    "hala": "Vicha, J.; Novotny, J.; Komorovsky, S.; Straka, M.; Kaupp, M.; Marek, R. Chem. Rev. 2020, 120, 7065.",
}


def dp4_level_cfg(cfg) -> dict:
    c = copy.deepcopy(cfg)
    meth, basis = split_level((cfg.get("dp4plus") or {}).get("nmr_level") or "mPW1PW / 6-31+G(d,p)")
    c["nmr"].update(method=meth, basis=basis, aux=level_aux(basis), element_basis={}, element_ecp={},
                    nuclei=["H", "C"], extra="")
    c["solvation"] = "cpcm"
    return c


def dp4_params(cfg, solvent: str):
    meth, basis = split_level((cfg.get("dp4plus") or {}).get("nmr_level") or "")
    key = f"{meth.lower().replace('mpw1pw91', 'mpw1pw')}/{basis.lower().replace(' ', '')}/" + \
          ("pcm" if solvent else "gas")
    return DP4PLUS_PARAMS.get(key), key


def _dp4_applies(m) -> bool:
    if not (m.cfg.get("dp4plus") or {}).get("enabled"):
        return False
    if m.single:
        return m.name.startswith("TMS-reference")
    return not _dp4_uncovered(m.cfg, m.syms)


def _dp4_uncovered(cfg, syms) -> list:
    """Elements the DP4+ NMR basis (Basis Set Exchange) or the DP4+ statistics (up to Br) do not cover."""
    _, basis = split_level((cfg.get("dp4plus") or {}).get("nmr_level") or "mPW1PW / 6-31+G(d,p)")
    bad = set(basis_covers(basis, set(syms))) | {s for s in syms if z(s) > _DP4_MAX_Z}
    return sorted(bad, key=z)


def _rank_nuclei(cfg) -> set:
    v = str((cfg.get("dp4plus") or {}).get("nuclei") or "H+C").upper().replace("1H", "H").replace("13C", "C")
    out = {n for n in ("H", "C") if n in v}
    return out or {"H", "C"}


def _beyond_dp4(mols) -> list:
    """Elements of any candidate outside the DP4+ level (its basis set, or the statistics beyond Br)."""
    return sorted({e for m in mols for e in _dp4_uncovered(m.cfg, m.syms)}, key=z)


def hala_row_keys(cfg, mols, rows) -> set:
    """Keys of sheet rows next to a heavy atom (HALA flag in heavy_atoms["exclude_from_stats"], default alpha)
    in any candidate. C rows: the carbon itself. H rows: the carbon that carries the H. These shifts miss the
    spin-orbit (SO-HALA) term in a scalar calculation, so they are left out of the DP4 sum for such molecules."""
    excl = set(cfg["heavy_atoms"].get("exclude_from_stats") or ["alpha"])
    ref = mols[0]
    out = set()
    for r in rows:
        if r["nucleus"] == "C":
            carbons = r["atoms"]
        else:
            carbons = [nb.GetIdx() for h in r["atoms"] for nb in ref.mol.GetAtomWithIdx(h).GetNeighbors()]
        if any(_rhala(m).get(c) in excl for m in mols for c in carbons):
            out.add(r["key"])
    return out


def _mol_dp4plus(self):
    """Stage 8: NMR at the DP4+ level on every kept conformer (same geometries, same weights)."""
    if not _dp4_applies(self):
        if (self.cfg.get("dp4plus") or {}).get("enabled") and not self.single:
            log(f"  {self.name}: DP4+ skipped ({', '.join(_dp4_uncovered(self.cfg, self.syms))} not covered by the "
                f"DP4+ level: 6-31+G(d,p) has H-Ar in the Basis Set Exchange, the statistics go up to Br)")
        return
    c = dp4_level_cfg(self.cfg)
    jobs = []
    for r in self._kept():
        j = self.d(DIR_DP4, r["conf"])
        inp = nmr_input(c, self.charge, self.mult, "geom.xyz", self.syms)
        self._reuse_check(j, "nmr", inp)
        if not terminated_normally(j / "nmr.out"):
            (j / "geom.xyz").write_text((self.sroot / DIR_OPT / r["conf"] / "opt.xyz").read_text())
            (j / "nmr.inp").write_text(inp)
        jobs.append(j)
    if not self._execute(jobs, "nmr"):
        raise RuntimeError(f"{self.name}: all DP4+ NMR jobs failed")


def _mol_sigma_dp4(self):
    rows, w = self._weights(DIR_DP4, "nmr")
    if not rows:
        return None
    sig = [parse_shieldings(self.sroot / DIR_DP4 / r["conf"] / "nmr.out", len(self.syms)) for r in rows]
    return average_groups(np.einsum("c,ca->a", w, np.array(sig)), self.groups)


Molecule.dp4plus = _mol_dp4plus
Molecule.sigma_dp4 = _mol_sigma_dp4
STAGES = STAGES + ("dp4plus",)
_STAGE_LABEL.setdefault("dp4plus", "DP4+ NMR")

_run_jobs_orig = run_jobs


def run_jobs(cfg, jobs, name, owner=None):     # noqa: F811  (ACTION = "report" must never start ORCA)
    if _REPORT_ONLY.is_set():
        todo = [j for j in jobs if not terminated_normally(j / f"{name}.out")]
        if todo:
            raise RuntimeError(f"{len(todo)} {name} job(s) not finished yet (e.g. {todo[0]}). "
                               f"Set ACTION = \"run\" and press Run first.")
        return list(jobs)
    return _run_jobs_orig(cfg, jobs, name, owner)


# ---------------------------------------------------------------- experimental sheet
def _sheet_title(solvent: str) -> str:
    return re.sub(r"[\[\]:*?/\\]", "_", f"Shifts_{solvent or 'gas'}")[:31]


def _map_one(ref, m):
    """refmap of m onto ref (None = same numbering already), or False when the bonding differs."""
    if m.syms == ref.syms and m.mol.GetNumBonds() == ref.mol.GetNumBonds() and all(
            m.mol.GetBondBetweenAtoms(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) is not None
            for b in ref.mol.GetBonds()):
        return None
    q, t = Chem.RemoveHs(ref.mol), Chem.RemoveHs(m.mol)
    if q.GetNumAtoms() != t.GetNumAtoms() or len(m.syms) != len(ref.syms):
        return False
    matches = t.GetSubstructMatches(q, useChirality=False, uniquify=False, maxMatches=10000)
    if not matches:
        return False
    heavy_ref = [a.GetIdx() for a in ref.mol.GetAtoms() if a.GetSymbol() != "H"]
    heavy_m = [a.GetIdx() for a in m.mol.GetAtoms() if a.GetSymbol() != "H"]
    best = max(matches, key=lambda mt: sum(heavy_ref[k] == heavy_m[v] for k, v in enumerate(mt)))
    amap = {heavy_ref[k]: heavy_m[v] for k, v in enumerate(best)}
    for hr, hm in list(amap.items()):                     # H atoms: paired per heavy atom, in index order
        hs_r = sorted(n.GetIdx() for n in ref.mol.GetAtomWithIdx(hr).GetNeighbors() if n.GetSymbol() == "H")
        hs_m = sorted(n.GetIdx() for n in m.mol.GetAtomWithIdx(hm).GetNeighbors() if n.GetSymbol() == "H")
        if len(hs_r) != len(hs_m):
            return False
        amap.update(zip(hs_r, hs_m))
    if len(amap) != len(ref.syms):
        return False
    return np.array([amap[i] for i in range(len(ref.syms))])


def skeleton_groups(mols: list) -> list:
    """Split the candidates of one solvent into sets with the same bonding (stereoisomers of one skeleton).
    Inside a set every candidate gets m.refmap onto the set's first candidate (its atom numbers are used in the
    experimental sheet). Constitutional isomers end up in different sets, each with its own block of rows."""
    sets = []
    for m in mols:
        for st in sets:
            rm = _map_one(st[0], m)
            if rm is not False:
                m.refmap = rm
                st.append(m)
                break
        else:
            m.refmap = None
            sets.append([m])
    return sets


def _block_prefix(sets, b) -> str:
    return "" if len(sets) == 1 else f"S{b + 1}|"


def _rv(m, arr):
    """Per-atom array of candidate m in the reference numbering."""
    rm = getattr(m, "refmap", None)
    return arr if rm is None or arr is None else np.asarray(arr)[rm]


def _rgroups(m) -> list:
    rm = getattr(m, "refmap", None)
    if rm is None:
        return m.groups
    inv = {int(v): k for k, v in enumerate(rm)}
    return [[inv[a] for a in g] for g in m.groups]


def _rhala(m) -> dict:
    rm = getattr(m, "refmap", None)
    if rm is None:
        return m.hala
    inv = {int(v): k for k, v in enumerate(rm)}
    return {inv[a]: f for a, f in m.hala.items()}


def exp_rows(mols: list) -> list:
    """Rows of the experimental sheet, common to all candidates of one group (same atom numbering).
    C: one row per carbon, equivalent carbons (in every candidate) merged. H: one row per carbon carrying H;
    two rows (a/b) where any candidate has diastereotopic H there. H on O/N/S (exchangeable) get no row."""
    ref = mols[0]
    n = len(ref.syms)

    def same_everywhere(i, j):
        return all(any(i in g and j in g for g in _rgroups(m)) for m in mols)

    rows = []
    done = set()
    heavy = [i for i in range(n) if ref.syms[i] != "H"]
    hs_of = lambda a: [x.GetIdx() for x in ref.mol.GetAtomWithIdx(a).GetNeighbors() if x.GetSymbol() == "H"]
    # The two methyls of a CMe2 / isopropyl group that are not equivalent: which atom number is which methyl
    # depends on the 3D build, so (like CH2 a/b) they get one a/b pair, matched in order of shift.
    me_pair = {}
    for c in heavy:
        mes = [x.GetIdx() for x in ref.mol.GetAtomWithIdx(c).GetNeighbors()
               if x.GetSymbol() == "C" and len(hs_of(x.GetIdx())) == 3 and x.GetDegree() == 4]
        if len(mes) == 2 and not same_everywhere(*mes):
            me_pair[mes[0]] = me_pair[mes[1]] = sorted(mes)

    def pair_rows(prefix, nuc, atoms, grp, what):
        for part in range(2):
            rows.append({"key": prefix + ",".join(map(str, grp)) + "ab"[part], "nucleus": nuc, "atoms": atoms,
                         "part": part, "nparts": 2,
                         "label": f"{what} " + ", ".join(map(str, grp)) + " (" + "ab"[part] + ")"})

    for i in heavy:
        if ref.syms[i] != "C" or i in done:
            continue
        if i in me_pair:
            grp = me_pair[i]
            done.update(grp)
            pair_rows("C", "C", grp, grp, "C")
            continue
        grp = [j for j in heavy if ref.syms[j] == "C" and j not in done and (j == i or same_everywhere(i, j))]
        done.update(grp)
        rows.append({"key": "C" + ",".join(map(str, grp)), "nucleus": "C", "atoms": grp, "part": 0, "nparts": 1,
                     "label": "C " + ", ".join(map(str, grp))})
    done = set()
    for i in heavy:
        if ref.syms[i] != "C" or i in done:
            continue
        if not hs_of(i):
            continue
        if i in me_pair:
            grp = me_pair[i]
            done.update(grp)
            pair_rows("H@C", "H", [h for j in grp for h in hs_of(j)], grp, "3H on C")
            continue
        grp = [j for j in heavy if ref.syms[j] == "C" and j not in done and hs_of(j) and
               (j == i or same_everywhere(i, j))]
        done.update(grp)
        hs = [h for j in grp for h in hs_of(j)]
        nparts = 1
        for m in mols:
            envs = {tuple(next((g for g in _rgroups(m) if h in g), [h])) for h in hs}
            nparts = max(nparts, min(2, len(envs)) if len(hs_of(i)) == 2 else 1)
        for part in range(nparts):
            tag = "" if nparts == 1 else " (" + "ab"[part] + ")"
            rows.append({"key": "H@C" + ",".join(map(str, grp)) + ("" if nparts == 1 else "ab"[part]),
                         "nucleus": "H", "atoms": hs, "part": part, "nparts": nparts,
                         "label": f"{len(hs) // nparts}H on C " + ", ".join(map(str, grp)) + tag})
    return rows


def row_value(row, values: np.ndarray, exp_pair=None):
    """Calculated value (sigma or delta) for one row. For an a/b pair the two H are sorted and matched to the
    two experimental values in the same order (interchangeable assignment, as recommended for DP4+)."""
    v = np.array([values[a] for a in row["atoms"]], float)
    if row["nparts"] == 1:
        return float(np.nanmean(v))
    v = np.sort(v)
    half = len(v) // 2
    lo, hi = float(np.nanmean(v[:half])), float(np.nanmean(v[half:]))
    return (lo, hi)


def write_exp_sheet(cfg, groups: dict, results: dict) -> Path:
    """groups: {solvent: [Molecule]} -> experimental_input.xlsx (values already typed in are kept)."""
    from openpyxl import Workbook, load_workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    path = exp_xlsx_path(cfg)
    old = read_exp_sheet(path) if path.exists() else {}
    wb = Workbook()
    ws = wb.active
    ws.title = "How to use"
    yellow = PatternFill("solid", fgColor="FFF2A8")
    head = PatternFill("solid", fgColor="4B2A7B")
    for k, line in enumerate([
            "Experimental shifts for the DP4+ ranking",
            "",
            "1. Each 'Shifts_<solvent>' sheet has one row per carbon and per proton position of your candidates.",
            "   Atom numbers are the ones in the picture (heavy atoms in SMILES order, starting at 0).",
            "2. Type your measured shift (ppm) in the yellow column. Leave a row empty if you do not know it.",
            "   'C 2, 6' = two carbons that are equivalent in every candidate: one value for both.",
            "   '(a)' and '(b)' = two different protons on the same CH2, or the two methyls of a CMe2 or isopropyl",
            "   group: enter both shifts in any order (they are matched in order of shift).",
            "   OH / NH protons have no row: DP4+ leaves exchangeable protons out.",
            "   Candidates with different bonding (constitutional isomers) get one block each: enter the measured",
            "   shifts in every block as you assign them to that structure. An empty block is filled automatically",
            "   from the first filled block by matching the shifts in sorted order (per nucleus).",
            "3. The grey columns show what each candidate predicts, as a help for assigning. They are not used.",
            "4. Save and close Excel, set ACTION = \"report\" in the script (or press 'Generate report' in the",
            "   window) and run it. You get the ranking and client_report.pdf in the same folder."]):
        ws.cell(row=k + 1, column=1, value=line).font = Font(bold=(k == 0), size=14 if k == 0 else 11)
    ws.column_dimensions["A"].width = 110
    for solv, mols in groups.items():
        sh = wb.create_sheet(_sheet_title(solv))
        sets = skeleton_groups(mols)
        ncalc = max(len(st) for st in sets)
        cols = ["Row key", "Nucleus", "Position", "Experimental shift (ppm)"] + \
               ([f"Calc. {m.fname} (ppm)" for m in mols] if len(sets) == 1 else
                [f"Calc. {k + 1} (ppm)" for k in range(ncalc)]) + ["Atoms"]
        for c, t in enumerate(cols, 1):
            cell = sh.cell(row=1, column=c, value=t)
            cell.font = Font(bold=True, color="FFFFFF")
            cell.fill = head
            cell.alignment = Alignment(wrap_text=True, vertical="center")
        r = 2
        wide = False
        for b, st in enumerate(sets):
            pre = _block_prefix(sets, b)
            rows = exp_rows(st)
            heavy = _beyond_dp4(st)
            skip = hala_row_keys(cfg, st, rows) if heavy else set()
            wide = wide or bool(skip)
            top = r
            if len(sets) > 1:
                names = ", ".join(m.fname for m in st)
                hc = sh.cell(row=r, column=2, value=f"Structure {b + 1}: {names}  (positions use the atom numbers "
                                                    f"of {st[0].fname}; enter the shifts as assigned to it)")
                hc.font = Font(bold=True, color=_BRAND.lstrip("#"))
                for k, m in enumerate(st):
                    sh.cell(row=r, column=5 + k, value=m.fname).font = Font(bold=True, color="777777")
                r += 1
            for row in rows:
                key = pre + row["key"]
                sh.cell(row=r, column=1, value=key).font = Font(color="999999")
                sh.cell(row=r, column=2, value="13C" if row["nucleus"] == "C" else "1H")
                sh.cell(row=r, column=3, value=row["label"] + (f"  [next to {'/'.join(heavy)}: not used in "
                                                               "ranking]" if row["key"] in skip else ""))
                val = old.get((sh.title, key))
                if val is None and b == 0:
                    val = old.get((sh.title, row["key"]))     # typed in before the sheet had blocks
                e = sh.cell(row=r, column=4, value=val)
                e.fill = yellow
                e.number_format = "0.00"
                for k, m in enumerate(st):
                    d = _rv(m, results[m.name]["delta"])
                    v = row_value(row, -d)          # sort on -delta = sort on sigma
                    v = -v if row["nparts"] == 1 else -(v[0] if row["part"] == 0 else v[1])
                    c = sh.cell(row=r, column=5 + k, value=None if np.isnan(v) else round(float(v), 2))
                    c.font = Font(color="777777")
                    c.number_format = "0.00"
                sh.cell(row=r, column=5 + ncalc, value=" ".join(map(str, row["atoms"]))).font = Font(color="999999")
                r += 1
            png = st[0].root / "results" / f"{st[0].fname}_atom_numbers.png"
            if png.is_file():
                try:
                    from openpyxl.drawing.image import Image as XLImage
                    img = XLImage(str(png))
                    scale = 380.0 / max(img.width, 1)
                    img.width, img.height = img.width * scale, img.height * scale
                    sh.add_image(img, chr(64 + len(cols) + 2) + str(top))
                except Exception:
                    pass
            r += 1 if len(sets) > 1 else 0
        for c, wdt in enumerate([14, 8, 44 if wide else 22, 16] + [16] * ncalc + [14], 1):
            sh.column_dimensions[chr(64 + c)].width = wdt
        sh.row_dimensions[1].height = 32
        sh.freeze_panes = "D2"
    tmp = path.with_suffix(".tmp.xlsx")
    wb.save(tmp)
    try:
        os.replace(tmp, path)
    except PermissionError:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"{path} is open in Excel: close it and run again")
    return path


def exp_xlsx_path(cfg) -> Path:
    x = (cfg.get("experimental_xlsx") or "").strip()
    return Path(x) if x else Path(cfg["workdir"]) / "experimental_input.xlsx"


def read_exp_sheet(path: Path) -> dict:
    """{(sheet, row key): value} for every filled-in experimental cell."""
    from openpyxl import load_workbook
    try:
        wb = load_workbook(path, data_only=True, read_only=True)
    except PermissionError:
        raise RuntimeError(f"{path} is open in Excel: save, close it and run again")
    out = {}
    for sh in wb.worksheets:
        if not sh.title.startswith("Shifts_"):
            continue
        for r in sh.iter_rows(min_row=2, values_only=True):
            if not r or r[0] is None or len(r) < 4 or r[3] in (None, ""):
                continue
            try:
                out[(sh.title, str(r[0]))] = float(str(r[3]).replace(",", "."))
            except ValueError:
                raise RuntimeError(f"{path}, sheet {sh.title}: '{r[3]}' in row {r[0]} is not a number")
    wb.close()
    return out


# ---------------------------------------------------------------- DP4+ maths
def _t_logsf(x, prm):
    import math
    n, mu, s = prm
    return math.log(max(1e-300, 1.0 - t_cdf(abs((x - mu) / s), n)))


def _sheet_data(st, exp, sheet, pre) -> tuple:
    """Rows of one skeleton block and the (row, measured value) pairs typed in for it."""
    rows = exp_rows(st)
    for r in rows:
        r["key"] = pre + r["key"]
    data, pairs = [], {}
    for r in rows:
        if r["nparts"] == 2:
            pairs.setdefault(r["key"][:-1], []).append(r)
    for r in rows:
        v = exp.get((sheet, r["key"]))
        if v is None:
            continue
        if r["nparts"] == 2:
            sib = [x for x in pairs[r["key"][:-1]] if x is not r][0]
            v2 = exp.get((sheet, sib["key"]))
            if v2 is None:                       # only one of a/b known: compare with the CH2 mean
                data.append((dict(r, nparts=1, part=0), v))
                continue
            if r["part"] == 1:
                continue
            lo_e, hi_e = sorted([v, v2])         # larger delta <-> smaller sigma
            data.append((dict(r, part=0), hi_e))
            data.append((dict(sib, part=1), lo_e))
            continue
        data.append((r, v))
    return rows, data


def _auto_assign(st, rows, src_data, use_nuc, d) -> tuple:
    """Empty block of a constitutional isomer: give its rows the measured values of another block, matched in
    sorted order per nucleus (largest measured shift to largest calculated shift, as in the original DP4).
    Rows are one value each here (a CH2 pair counts as two rows). Needs the same number of rows per nucleus."""
    out, notes = [], []
    for nuc in ("C", "H"):
        if nuc not in use_nuc:
            continue
        vals = sorted((e for r, e in src_data if r["nucleus"] == nuc), reverse=True)
        if not vals:
            continue
        mine = []
        for r in rows:
            if r["nucleus"] != nuc:
                continue
            mine.append(dict(r))
        if len(mine) != len(vals):
            notes.append(f"{nuc}: {len(vals)} measured values but {len(mine)} positions, so {nuc} is not used")
            continue
        calc = []
        for r in mine:
            v = row_value(r, -d)
            calc.append(-v if r["nparts"] == 1 else -(v[0] if r["part"] == 0 else v[1]))
        order = np.argsort(calc)[::-1]
        for rank, k in enumerate(order):
            out.append((mine[k], vals[rank]))
        notes.append(f"{nuc}: {len(vals)} shifts matched in sorted order")
    return out, "; ".join(notes) or "nothing to match"


def dp4plus_rank(cfg, mols: list, results: dict, tms_dp4: dict, exp: dict, sheet: str) -> dict:
    """DP4+ for one group of candidates. Returns probabilities (%), errors and the data for the plots."""
    solvent = mols[0].solvent
    prm, key = dp4_params(cfg, solvent)
    sets = skeleton_groups(mols)
    use_nuc = _rank_nuclei(cfg)
    per_set = []                                # (rows, data) per skeleton
    for b, st in enumerate(sets):
        rows, data = _sheet_data(st, exp, sheet, _block_prefix(sets, b))
        per_set.append((rows, [(r, e) for r, e in data if r["nucleus"] in use_nuc]))
    filled = next((k for k, (_, d) in enumerate(per_set) if d), None)
    out = {"key": key, "params": prm is not None, "cands": [], "method": "DP4+", "auto": []}
    if filled is not None and len(sets) > 1:
        for b, (rows, data) in enumerate(per_set):
            if data:
                continue
            data, msg = _auto_assign(sets[b], rows, per_set[filled][1], use_nuc,
                                     np.asarray(results[sets[b][0].name]["delta"]))
            per_set[b] = (rows, data)
            out["auto"].append(f"{', '.join(m.fname for m in sets[b])}: {msg}")
            log(f"  experimental block for {', '.join(m.fname for m in sets[b])} was empty: {msg}")
    sig_dp4 = {m.name: _rv(m, m.sigma_dp4()) if _dp4_applies(m) else None for m in mols}
    count = lambda d: {n: sum(1 for r, _ in d if r["nucleus"] == n) for n in ("H", "C")}
    nuc_n = count(per_set[filled][1]) if filled is not None else {"H": 0, "C": 0}
    use_dp4 = prm is not None and all(s_ is not None for s_ in sig_dp4.values()) and \
        all(tms_dp4.get(n) for n in ("H", "C") if nuc_n[n])
    if not use_dp4:
        out["method"] = "DP4 (fallback)"
        heavy = _beyond_dp4(mols)
        if heavy:
            dropped = []
            for b, (rows, data) in enumerate(per_set):
                skip = hala_row_keys(cfg, sets[b], rows)
                dropped += [r["label"] for r, _ in data if r["key"] in skip]
                per_set[b] = (rows, [(r, e) for r, e in data if r["key"] not in skip])
            out["method"] = "DP4"
            out["heavy"] = heavy
            out["excluded"] = sorted(set(dropped))
            log(f"  {'/'.join(heavy)} is outside DP4+: ranking with DP4 (Smith & Goodman) on the main NMR level, "
                f"leaving out {len(out['excluded'])} row(s) next to the heavy atom: " +
                (", ".join(out["excluded"]) or "none"))
    data_of, ref_of = {}, {}
    for b, st in enumerate(sets):
        for m in st:
            data_of[m.name], ref_of[m.name] = per_set[b][1], st[0]
    counts = {m.name: count(data_of[m.name]) for m in mols}
    nuc_n = counts[mols[0].name]
    out["n"] = nuc_n
    if len({tuple(sorted(c.items())) for c in counts.values()}) > 1:
        out["unequal"] = {m.fname: counts[m.name] for m in mols}
        log("  warning: the candidates are compared on different numbers of signals " +
            "; ".join(f"{m.fname} {counts[m.name]['C']} C / {counts[m.name]['H']} H" for m in mols) +
            ". DP4 is only fair when every candidate uses the same measured signals.")
    logp = {k: np.zeros(len(mols)) for k in ("H_uns", "H_sca", "C_uns", "C_sca")}
    for k, m in enumerate(mols):
        cand = {"name": m.fname, "points": {"H": [], "C": []}, "mae": {}, "cmae": {}, "signals": [],
                "nconf": len(results[m.name].get("confs") or [])}
        for nuc in ("H", "C"):
            sub = [(r, e) for r, e in data_of[m.name] if r["nucleus"] == nuc]
            if not sub:
                continue
            if use_dp4:
                sig = sig_dp4[m.name]
                calc = []
                for r, e in sub:
                    v = row_value(r, sig)
                    v = v if r["nparts"] == 1 else (v[0] if r["part"] == 0 else v[1])
                    calc.append(tms_dp4[nuc] - v)
            else:
                d = _rv(m, results[m.name]["delta"])
                calc = []
                for r, e in sub:
                    v = row_value(r, -d)
                    calc.append(-v if r["nparts"] == 1 else -(v[0] if r["part"] == 0 else v[1]))
            calc = np.array(calc)
            expv = np.array([e for _, e in sub])
            uns = calc - expv
            if len(sub) > 1 and np.ptp(expv) > 0:
                a, b = np.polyfit(expv, calc, 1)
                sca_vals = (calc - b) / a if abs(a) > 1e-10 else calc
            else:
                sca_vals = calc
            sca = sca_vals - expv
            cand["mae"][nuc] = float(np.mean(np.abs(uns)))
            cand["cmae"][nuc] = float(np.mean(np.abs(sca)))
            cand["points"][nuc] = list(zip(expv.tolist(), calc.tolist()))
            for (r, e), cv, eu, es in zip(sub, calc, uns, sca):
                if use_dp4:
                    hyb = "sp2" if hybrid_label(ref_of[m.name].mol, r["atoms"][0]) == "sp2" else "sp3"
                    lu, ls = _t_logsf(eu, prm[f"{nuc}{hyb}"]), _t_logsf(es, prm[f"{nuc}sca"])
                    logp[f"{nuc}_uns"][k] += lu
                else:
                    sd, nu = DP4[nuc]
                    lu, ls = 0.0, _t_logsf(es, (nu, 0.0, sd))
                logp[f"{nuc}_sca"][k] += ls
                cand["signals"].append({"label": r["label"] + ("" if r["nparts"] == 1 or "(" in r["label"]
                                                               else " (a)" if r["part"] == 0 else " (b)"),
                                        "nuc": nuc, "exp": float(e), "calc": float(cv), "err": float(eu),
                                        "serr": float(es), "lp": float(lu + ls)})
        out["cands"].append(cand)

    def norm(lp):
        p = np.exp(lp - lp.max())
        return (100 * p / p.sum()).tolist()

    probs = {}
    for nuc in ("H", "C"):
        if nuc_n[nuc]:
            if use_dp4:
                probs[f"{nuc} unscaled"] = norm(logp[f"{nuc}_uns"])
            probs[f"{nuc} scaled"] = norm(logp[f"{nuc}_sca"])
            probs[nuc] = norm(logp[f"{nuc}_uns"] + logp[f"{nuc}_sca"])
    tot = sum(logp.values())
    probs["all"] = norm(tot)
    out["probs"] = probs
    return out


def tms_dp4_sigma(refs, solvent, level="") -> dict:
    """delta = sigma0 - sigma at the DP4+ level: TMS sigma (same solvent) computed at that level."""
    r = refs.get(("TMS", solvent or "", level))
    if r is None or not _dp4_applies(r):
        return {}
    sig = r.sigma_dp4()
    if sig is None:
        return {}
    out = {}
    for el in ("H", "C"):
        v = [s for s, e in zip(sig, r.syms) if e == el]
        if v and not np.all(np.isnan(v)):
            out[el] = float(np.nanmean(v))
    return out


# ---------------------------------------------------------------- client report
_BRAND = "#4B2A7B"
_GOOD, _GREY = "#2E8B57", "#B8B8C8"


def _verdict(p: float):
    if p >= 95:
        return "Strong support", _GOOD
    if p >= 75:
        return "Moderate support", "#D08C00"
    return "Not conclusive", "#B03A2E"


def _mol_png(m, highlight=False, size=(520, 400)):
    from io import BytesIO
    from PIL import Image
    mol2d = Chem.RemoveHs(m.mol, updateExplicitCount=True)
    Chem.rdDepictor.Compute2DCoords(mol2d)
    d = rdMolDraw2D.MolDraw2DCairo(*size)
    o = d.drawOptions()
    o.bondLineWidth = 2
    o.clearBackground = True
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol2d)
    d.FinishDrawing()
    return Image.open(BytesIO(d.GetDrawingText()))


def _cite(refs: list, key: str) -> str:
    if key not in refs:
        refs.append(key)
    return f"[{refs.index(key) + 1}]"


def _flow_text(fig, blocks, y=0.885, x=0.06, width=100, size=9.0, gap=0.012):
    """blocks: list of (kind, text) with kind 'h' (heading) or 'p' (paragraph). Returns the y it ended at."""
    import textwrap
    line = size / 72 / 11.69 * 1.45
    for kind, text in blocks:
        if kind == "h":
            y -= gap
            fig.text(x, y, text, fontsize=11.5, weight="bold", color=_BRAND, va="top")
            y -= line * 1.5
        else:
            body = "\n".join(textwrap.fill(par, width) for par in text.split("\n"))
            fig.text(x, y, body, fontsize=size, va="top", color="#222222", linespacing=1.35)
            y -= line * (body.count("\n") + 1) + gap * 0.5
    return y


def _method_page(fig, rk, mols, header):
    """Plain-language page: each step of the protocol, why it is done, and its literature reference."""
    m0 = mols[0].cfg
    plus = rk["method"] == "DP4+"
    solv = rk["group"] or "the gas phase"
    refs = []
    intro_cite = _cite(refs, "tantillo") + _cite(refs, "review")
    c = m0["conformers"]
    nconf = ", ".join(f"{x['name']} {x['nconf']}" for x in rk["cands"] if x.get("nconf"))
    if c["method"] == "goat":
        how = (f"ORCA's GOAT global optimiser explored the shapes with the fast semi-empirical GFN2-xTB method "
               f"{_cite(refs, 'goat')}{_cite(refs, 'gfn2')}.")
    else:
        how = (f"RDKit generated many starting shapes with the ETKDG method {_cite(refs, 'etkdg')} and relaxed them "
               f"with the MMFF94 force field {_cite(refs, 'mmff')}.")
    o = m0["opt"]
    blocks = [
        ("p", "The ranking comes from four steps, all standard in computational NMR structure assignment "
              f"{intro_cite}. Numbers in brackets refer to the list at the bottom of the page."),
        ("h", "1.  Conformational search: which shapes can each candidate take?"),
        ("p", "Why: a flexible molecule exists as a mixture of conformers that interconvert quickly, and the "
              "measured spectrum is their population-weighted average. Missing an important "
              "conformer is one of the most common reasons a calculated spectrum disagrees with experiment "
              f"{_cite(refs, 'tantillo')}.\nHow: {how} The lowest {c['max_conformers']} shapes went on to the "
              "next step." + (f" Conformers kept for NMR: {nconf}." if nconf else "")),
        ("h", "2.  Geometry optimisation: refining each shape with quantum chemistry"),
        ("p", "Why: chemical shifts are very sensitive to bond lengths and angles, so each shape is refined "
              "with density functional theory (DFT). A frequency calculation confirms that every structure is a "
              "true energy minimum and gives its free energy (G), which sets how common the shape is. Duplicates "
              f"are removed, and shapes more than {o['window']} kcal/mol above the most stable one are dropped, "
              "because they contribute almost nothing at room temperature.\n"
              f"How: {o['method']} {o['basis'] or ''}".rstrip() +
              (f" {_cite(refs, 'r2scan3c')}" if "r2scan" in o["method"].lower() else "") +
              f" with frequencies, solvent {solv} modelled as a continuum {_cite(refs, 'cpcm')}, "
              f"in ORCA 6 {_cite(refs, 'orca')}."),
    ]
    n = m0["nmr"]
    nmr_how = (f"How: GIAO shielding calculations {_cite(refs, 'giao')} at {n['method']} / {n['basis']}"
               + (f" {_cite(refs, 'pcsseg')}" if "pcsseg" in (n["basis"] or "").lower() else "")
               + f" in {solv}. Shieldings are converted to shifts with TMS computed at the same level "
                 f"(delta = sigma(TMS) - sigma), then Boltzmann-averaged at {m0['temperature']:.0f} K over the "
                 "kept conformers. Methyl protons are averaged; the two protons of a CH2 group are kept separate "
                 "where they are not equivalent.")
    if plus:
        nmr_how += (f" For the ranking, the shifts were recomputed at the level DP4+ was calibrated for, "
                    f"PCM/mPW1PW91/6-31+G(d,p) {_cite(refs, 'dp4plus')}, so that its error statistics apply.")
    blocks += [
        ("h", "3.  NMR calculation: predicting the spectrum of each candidate"),
        ("p", "Why: the predicted spectrum of each candidate is what gets compared with the measured one. "
              "Calculating every conformer and averaging them reproduces what the spectrometer sees.\n" + nmr_how),
    ]
    if rk.get("excluded"):
        heavy = "/".join(rk.get("heavy") or [])
        blocks.append(("p", f"Atoms bonded to {heavy} were left out of the comparison: the heavy atom shifts its "
                            "neighbours through spin-orbit coupling, which this type of calculation does not "
                            f"include {_cite(refs, 'hala')}."))
    if plus:
        stat = (f"DP4+ {_cite(refs, 'dp4plus')} compares every signal twice: the raw error, and the error after "
                "a straight-line correction that removes systematic offsets. sp2 and sp3 atoms get their own error "
                "curves. The curves are Student t distributions fitted to the errors seen for many known "
                f"structures at the same level of theory {_cite(refs, 'dp4app')}.")
    else:
        stat = (f"DP4 {_cite(refs, 'dp4')} compares each signal after a straight-line correction that removes "
                "systematic offsets. It uses Student t error curves fitted to many known structures. "
                f"DP4+ {_cite(refs, 'dp4plus')} could not be used"
                + (f" because {'/'.join(rk['heavy'])} is outside its calibration." if rk.get("heavy") else "."))
    blocks += [
        ("h", f"4.  {rk['method'].split(' ')[0]} statistics: turning errors into a probability"),
        ("p", "Why: a smaller average error suggests a better fit, but it cannot say how confident to be. "
              "The probability method asks, for each candidate, how likely its errors would be if it were the "
              "correct structure, using error curves measured on structures that are known.\n"
              f"How: {stat} The likelihoods of all signals are multiplied for each candidate. Every candidate "
              "starts with an equal chance, and Bayes' theorem turns the products into probabilities that sum "
              "to 100 %. One badly predicted signal therefore costs a candidate much more than many small errors."),
    ]
    header(fig, "How the result was obtained: method and references")
    y = _flow_text(fig, blocks)
    import textwrap
    reflines = [textwrap.fill(f"[{k}] {REFERENCES[r]}", 118, subsequent_indent="     ") for k, r in enumerate(refs, 1)]
    fig.text(0.06, max(0.06, y - 0.02), "References\n" + "\n".join(reflines), fontsize=7.2, va="top",
             color="#444444", linespacing=1.3)


def _sig_name(sig) -> str:
    """'3H on C 4' -> 'H on C 4', 'C 3' -> 'C 3' (13C)."""
    if sig["label"].endswith(" ppm"):
        return ("13C " if sig["nuc"] == "C" else "1H ") + sig["label"]
    return re.sub(r"^\d+H on ", "H on ", sig["label"]) + (" (13C)" if sig["nuc"] == "C" else "")


def _why_page(fig, rk, names, best, p, header, col):
    """Why the statistics favour the winner: per-signal evidence against the runner-up."""
    import textwrap
    header(fig, f"Why the statistics favour {names[best]}")
    if len(names) < 2:
        return
    order = np.argsort(p)[::-1]
    run = int(order[1])
    cb, cr_ = rk["cands"][best], rk["cands"][run]
    errs = lambda c, nuc: c["mae"].get(nuc)
    parts = []
    for nuc, nm in (("C", "carbon"), ("H", "proton")):
        if nuc in cb["mae"]:
            parts.append(f"{nm} average error {cb['mae'][nuc]:.2f} ppm for {names[best]} against "
                         f"{cr_['mae'][nuc]:.2f} ppm for {names[run]} (after correction {cb['cmae'][nuc]:.2f} "
                         f"against {cr_['cmae'][nuc]:.2f})")
    n_sig = len(cb["signals"])
    intro = (f"{names[best]} receives {p[best]:.1f} % and {names[run]} {p[run]:.1f} %, from {n_sig} measured signals. "
             + (("; ".join(parts))[:1].upper() + ("; ".join(parts))[1:] + ". " if parts else "") +
             "Each signal multiplies the odds between two candidates by how much better one predicts it. Below, each "
             "bar is that factor for one signal and the two leading candidates. Most signals are predicted about "
             "equally well by both and hardly change the odds, so the result rests on a few of them.")
    fig.text(0.06, 0.885, textwrap.fill(intro, 100), fontsize=9.5, va="top", color="#222222", linespacing=1.35)
    sb, sr = cb["signals"], cr_["signals"]
    same = len(sb) == len(sr) and all(x["label"] == y["label"] for x, y in zip(sb, sr))
    if not same:      # different skeletons: pair the two candidates' signals by the measured shift they share
        key_ = lambda x: (x["nuc"], -x["exp"])
        sb, sr = sorted(sb, key=key_), sorted(sr, key=key_)
        n_ = min(len(sb), len(sr))
        sb, sr = sb[:n_], sr[:n_]
        sb = [dict(x, label=f"{x['exp']:.2f} ppm", nuc=x["nuc"]) for x in sb]
    diff = np.array([a["lp"] - b["lp"] for a, b in zip(sb, sr)]) / np.log(10)     # log10 odds per signal
    idx = list(np.argsort(-np.abs(diff))[:12])[::-1]
    ax = fig.add_axes([0.30, 0.40, 0.62, 0.34])
    vals = [diff[i] for i in idx]
    ax.barh(range(len(idx)), vals, color=[col[best] if v > 0 else col[run] for v in vals], height=0.65)
    ax.set_yticks(range(len(idx)))
    ax.set_yticklabels([_sig_name(sb[i]) for i in idx], fontsize=8)
    ax.axvline(0, color="#333333", lw=0.8)
    lim = max(1.0, max(abs(v) for v in vals) * 1.15) if vals else 1.0
    ax.set_xlim(-lim, lim)
    ticks = [t for t in (-3, -2, -1, 0, 1, 2, 3) if abs(t) <= lim]
    ax.set_xticks(ticks)
    ax.set_xticklabels([("1" if t == 0 else f"{10 ** abs(t):g}x") for t in ticks], fontsize=8)
    ax.set_xlabel(f"<- favours {names[run]}        odds factor        favours {names[best]} ->", fontsize=8.5)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.set_title("Signals that move the odds most", fontsize=10.5, color=_BRAND, loc="left", weight="bold")
    rows = [f"{'Signal':<26}{'measured':>9}{names[best][:12]:>14}{'error':>7}{names[run][:12]:>14}{'error':>7}"]
    for i in list(np.argsort(-np.abs(diff))[:8]):
        a, b = sb[i], sr[i]
        rows.append(f"{_sig_name(a)[:25]:<26}{a['exp']:9.2f}"
                    f"{a['calc']:14.2f}{a['err']:+7.2f}{b['calc']:14.2f}{b['err']:+7.2f}")
    fig.text(0.06, 0.345, "Largest differences (ppm)", fontsize=10.5, weight="bold", color=_BRAND, va="top")
    fig.text(0.06, 0.32, "\n".join(rows), family="monospace", fontsize=8, va="top", color="#222222")
    total = float(diff.sum())
    fig.text(0.06, 0.12, textwrap.fill(
        f"Taken together, the signals favour {names[best] if total >= 0 else names[run]} by a factor of about " +
        (f"{10 ** abs(total):,.0f}" if abs(total) < 3 else f"10^{abs(total):.0f}") +
        " over the other. Spread over all candidates, this factor gives the percentages on page 1. "
        "Errors are calculated minus measured; a 1H error under 0.2 ppm and a 13C error under 2 ppm are typical "
        "for a correct structure.", 100), fontsize=9, va="top", color="#333333", linespacing=1.35)


def write_client_report(cfg, ranks: list, mols_by_group: dict) -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.patches import FancyBboxPatch
    cr = cfg.get("client_report") or {}
    path = Path(cfg["workdir"]) / "client_report.pdf"
    today = f"{datetime.date.today():%d %B %Y}"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})

    def header(fig, subtitle):
        fig.patches.append(FancyBboxPatch((0, 0.915), 1, 0.085, boxstyle="square,pad=0", transform=fig.transFigure,
                                          facecolor=_BRAND, edgecolor="none"))
        fig.text(0.06, 0.962, cr.get("title") or "Structure confirmation report", color="white", fontsize=19,
                 weight="bold", va="center")
        fig.text(0.06, 0.931, subtitle, color="#E6DDF5", fontsize=10, va="center")
        fig.text(0.94, 0.962, today, color="white", fontsize=10, ha="right", va="center")
        who = "  |  ".join(x for x in (cr.get("client"), cr.get("prepared_by")) if x)
        if who:
            fig.text(0.94, 0.931, who, color="#E6DDF5", fontsize=9, ha="right", va="center")

    def footer(fig, page, rk=None):
        meth = (rk or {}).get("method", "DP4+")
        cite = "Grimblat, Zanardi & Sarotti, J. Org. Chem. 2015" if meth == "DP4+" else \
            "Smith & Goodman, J. Am. Chem. Soc. 2010"
        fig.text(0.06, 0.02, f"Computed with smiles2nmr + ORCA 6. Ranking method: {meth} ({cite}).",
                 fontsize=7, color="#777777")
        fig.text(0.94, 0.02, f"page {page}", fontsize=7, color="#777777", ha="right")

    page = 0
    with PdfPages(path) as pdf:
        for rk in ranks:
            mols = mols_by_group[rk["group"]]
            names = [c["name"] for c in rk["cands"]]
            p = rk["probs"]["all"]
            best = int(np.argmax(p))
            label, colour = _verdict(p[best])
            solv = rk["group"] or "gas phase"
            # ---------------- page 1: the answer
            page += 1
            fig = plt.figure(figsize=(8.27, 11.69))
            header(fig, (cr.get("sample") or "Sample") + f"  -  {len(names)} candidate structures, NMR in {solv}")
            fig.text(0.06, 0.875, "Result", fontsize=13, weight="bold", color=_BRAND)
            headline = (f"{names[best]} is the structure that best matches the measured NMR spectrum."
                        if p[best] >= 75 else
                        f"{names[best]} fits slightly better, but the data cannot clearly tell the candidates apart.")
            fig.text(0.06, 0.84, headline, fontsize=14, weight="bold", wrap=True)
            fig.patches.append(FancyBboxPatch((0.06, 0.785), 0.30, 0.035, boxstyle="round,pad=0.004",
                                              transform=fig.transFigure, facecolor=colour, edgecolor="none"))
            fig.text(0.21, 0.8025, f"{label}: {p[best]:.1f} %", color="white", fontsize=12, weight="bold",
                     ha="center", va="center")
            nh, nc = rk["n"]["H"], rk["n"]["C"]
            fig.text(0.39, 0.8025, f"based on {nc} carbon and {nh} proton signals", fontsize=10, color="#555555",
                     va="center")
            ax = fig.add_axes([0.22, 0.60, 0.70, 0.15])
            order = list(range(len(names)))[::-1]
            ax.barh([names[i] for i in order], [p[i] for i in order],
                    color=[_BRAND if i == best else _GREY for i in order], height=0.6)
            for y, i in enumerate(order):
                ax.text(min(p[i] + 1.5, 88), y, f"{p[i]:.1f} %", va="center", fontsize=11,
                        weight="bold" if i == best else "normal")
            ax.set_xlim(0, 100)
            ax.set_xlabel("Probability that this candidate is the correct structure (%)")
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            ax.tick_params(axis="y", labelsize=11)
            # structures
            n = len(mols)
            w = 0.88 / n
            for k, m in enumerate(mols):
                axm = fig.add_axes([0.06 + k * w, 0.30, w - 0.015, 0.24])
                axm.imshow(_mol_png(m))
                axm.set_xticks([])
                axm.set_yticks([])
                for s in axm.spines.values():
                    s.set_edgecolor(_BRAND if k == best else "#DDDDDD")
                    s.set_linewidth(3 if k == best else 1)
                axm.set_title(f"{names[k]}  ({p[k]:.1f} %)", fontsize=10, weight="bold" if k == best else "normal",
                              color=_BRAND if k == best else "#444444")
            fig.text(0.06, 0.25, "What this means", fontsize=13, weight="bold", color=_BRAND)
            if p[best] >= 95:
                msg = (f"The measured spectrum fits {names[best]} clearly better than the other candidates. "
                       "This is the level of agreement usually accepted in the literature as a reliable assignment.")
            elif p[best] >= 75:
                msg = (f"{names[best]} fits best, but another candidate cannot be ruled out. More signals "
                       "(e.g. a full 13C list, or 2D NMR) would make the answer firmer.")
            else:
                msg = ("The candidates fit the spectrum about equally well, so the data cannot tell them apart. "
                       "We recommend more experimental data or additional candidate structures.")
            fig.text(0.06, 0.225, msg, fontsize=10.5, va="top", wrap=True)
            fig.text(0.06, 0.13, "How the probability is obtained", fontsize=11, weight="bold", color=_BRAND)
            fig.text(0.06, 0.11, "For each candidate we predicted its NMR spectrum from first principles and compared "
                     "it, signal by signal,\nwith your measured spectrum. " + rk["method"].split(" ")[0] + " turns the size of the differences into "
                     "a probability for each candidate.", fontsize=9.5, va="top", color="#333333")
            footer(fig, page, rk)
            pdf.savefig(fig)
            plt.close(fig)
            # ---------------- page 2: the evidence
            page += 1
            fig = plt.figure(figsize=(8.27, 11.69))
            header(fig, "How well each candidate matches the measured spectrum")
            others = iter(["#9AA0B4", "#3B9AB2", "#E1AF00", "#C46C5A"])
            col = {k: (_BRAND if k == best else next(others)) for k in range(len(names))}
            for j, (nuc, title, unit_tol) in enumerate((("C", "Carbon-13 shifts", 3.0), ("H", "Proton shifts", 0.3))):
                ax = fig.add_axes([0.10, 0.56 - j * 0.40, 0.55, 0.30])
                allv = [v for c in rk["cands"] for pt in c["points"][nuc] for v in pt]
                if not allv:
                    ax.axis("off")
                    off = nuc not in _rank_nuclei(cfg)
                    ax.text(0.5, 0.5, f"{title} not used for this ranking" if off else f"no {title.lower()} entered",
                            ha="center", color="#777777")
                    continue
                lo, hi = min(allv), max(allv)
                pad = (hi - lo) * 0.05 + 0.1
                ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color="#CCCCCC", lw=1, zorder=0)
                ax.fill_between([lo - pad, hi + pad], [lo - pad - unit_tol, hi + pad - unit_tol],
                                [lo - pad + unit_tol, hi + pad + unit_tol], color="#EEF7EE", zorder=0)
                for k, c in enumerate(rk["cands"]):
                    pts = np.array(c["points"][nuc])
                    if len(pts):
                        ax.scatter(pts[:, 0], pts[:, 1], s=36 if k == best else 22, color=col[k],
                                   alpha=0.95 if k == best else 0.6, label=f"{c['name']}  (avg. error "
                                   f"{c['cmae'][nuc]:.2f} ppm)", zorder=3 if k == best else 2,
                                   edgecolor="white", linewidth=0.5)
                ax.set_xlabel("Measured shift (ppm)")
                ax.set_ylabel("Predicted shift (ppm)")
                ax.set_title(title, loc="left", weight="bold", color=_BRAND)
                ax.legend(fontsize=8, loc="upper left", frameon=False)
                for s in ("top", "right"):
                    ax.spines[s].set_visible(False)
                axb = fig.add_axes([0.73, 0.56 - j * 0.40, 0.21, 0.30])
                errs = [c["cmae"].get(nuc, np.nan) for c in rk["cands"]]
                axb.bar(range(len(errs)), errs, color=[col[k] for k in range(len(errs))])
                axb.set_xticks(range(len(errs)))
                axb.set_xticklabels([c["name"] for c in rk["cands"]], rotation=30, ha="right", fontsize=8)
                axb.set_title("average error (ppm)\nlower = better", fontsize=9)
                for s in ("top", "right"):
                    axb.spines[s].set_visible(False)
            fig.text(0.10, 0.115, "Each dot is one signal. Dots on the grey line mean prediction = measurement; the "
                     "green band is the typical\naccuracy of the method (about 3 ppm for carbon, 0.3 ppm for protons).",
                     fontsize=9, va="top", color="#333333")
            fig.text(0.10, 0.07, "How we did it:  (1) found all low-energy shapes of each candidate;  (2) computed each "
                     "shape's NMR spectrum\nwith quantum chemistry, in the same solvent as your sample;  (3) averaged "
                     "them by how common each shape is,\nand compared the result with your spectrum.",
                     fontsize=8.5, va="top", color="#555555")
            footer(fig, page, rk)
            pdf.savefig(fig)
            plt.close(fig)
            # ---------------- method pages: each step, why, and its reference
            if cr.get("method_pages", True):
                page += 1
                _method_page(fig := plt.figure(figsize=(8.27, 11.69)), rk, mols, header)
                footer(fig, page, rk)
                pdf.savefig(fig)
                plt.close(fig)
                page += 1
                fig = plt.figure(figsize=(8.27, 11.69))
                _why_page(fig, rk, names, best, p, header, col)
                footer(fig, page, rk)
                pdf.savefig(fig)
                plt.close(fig)
            # ---------------- page 3: technical appendix (optional)
            if not cr.get("technical_appendix", True):
                continue
            page += 1
            fig = plt.figure(figsize=(8.27, 11.69))
            header(fig, "Technical appendix (for specialists)")
            m0 = mols[0].cfg
            lv = (m0.get("dp4plus") or {}).get("nmr_level", "")
            plus = rk["method"] == "DP4+"
            heavy = "/".join(rk.get("heavy") or [])
            lines = [f"Ranking method: {rk['method']}" + ("" if plus else
                     f"  ({heavy} is outside the DP4+ parameterisation)" if heavy else
                     "  (DP4+ level not available - see log)"), ""]
            if _rank_nuclei(cfg) != {"H", "C"}:
                lines += ["Nuclei used: " + ("1H only (13C ignored by choice)" if _rank_nuclei(cfg) == {"H"} else
                                             "13C only (1H ignored by choice)"), ""]
            if rk.get("excluded"):
                lines += [f"Left out (next to {heavy}; scalar NMR misses the spin-orbit HALA shift):",
                          "  " + ", ".join(rk["excluded"]), ""]
            lines.append("Probabilities (%)")
            keys = [k for k in ("H unscaled", "H scaled", "H", "C unscaled", "C scaled", "C", "all") if k in rk["probs"]]
            lines.append(f"{'':<20s}" + "".join(f"{nm[:12]:>13s}" for nm in names))
            for k in keys:
                tag = "DP4+" if plus else "DP4"
                lines.append(f"{(tag + ' ' + k if k != 'all' else tag + ' all data'):<20s}" +
                             "".join(f"{v:13.1f}" for v in rk["probs"][k]))
            lines += ["", "Errors vs experiment (ppm): MAE = unscaled, CMAE = after linear scaling"]
            for c in rk["cands"]:
                lines.append(f"  {c['name']:<20s}" + "  ".join(f"{nuc} MAE {c['mae'][nuc]:.2f} CMAE {c['cmae'][nuc]:.2f}"
                                                         for nuc in ("C", "H") if nuc in c["mae"]))
            lines += ["", "Computational protocol",
                      f"  Conformers   : " + ("ORCA GOAT (GFN2-xTB)" if m0['conformers']['method'] == "goat" else
                                          "RDKit ETKDG + MMFF") + f" search, kept within "
                      f"{m0['opt']['window']} kcal/mol (Gibbs) after DFT",
                      f"  Geometries   : {m0['opt']['method']} {m0['opt']['basis']} + frequencies, "
                      f"{m0.get('solvation', 'cpcm').upper()}({solv})",
                      (f"  NMR (ranking): GIAO {lv}, CPCM({solv}); TMS computed at the same level" if plus else
                       f"  NMR (ranking): GIAO {m0['nmr']['method']} / {m0['nmr']['basis']} (main level)"),
                      f"  NMR (labels) : GIAO {m0['nmr']['method']} / {m0['nmr']['basis']}",
                      f"  Averaging    : Boltzmann at {m0['temperature']} K; diastereotopic CH2 protons assigned "
                      "interchangeably",
                      f"  Software     : ORCA 6, RDKit, smiles2nmr",
                      "", "Key decisions and references",
                      ("  DP4+ statistics and the mPW1PW91/6-31+G(d,p) level: [1]; parameters from DP4+App [2];"
                       if plus else "  DP4 statistics (scaled errors, Student t): [1]; DP4+ and its limits: [2];"),
                      "  good practice (exchangeable H excluded, interchangeable CH2 H): [3]",
                      "  Conformer search: [4]; geometry level r2SCAN-3c: [5]; ORCA: [6]; solvation CPCM: [7];",
                      "  shielding basis pcSseg-n: [8]; computational NMR review: [9]", ""]
            for k, ref in enumerate(("dp4plus" if plus else "dp4", "dp4app" if plus else "dp4plus", "review", "goat", "r2scan3c", "orca", "cpcm", "pcsseg",
                                     "tantillo"), 1):
                lines.append(f"  [{k}] {REFERENCES[ref]}")
            fig.text(0.06, 0.88, "\n".join(lines), family="monospace", fontsize=7.6, va="top")
            footer(fig, page, rk)
            pdf.savefig(fig)
            plt.close(fig)
        info = pdf.infodict()
        info["Title"] = cr.get("title") or "Structure confirmation report"
    return path


def dp4plus_and_report(cfg, results: dict, mols: dict, refs: dict) -> None:
    """After the shifts: write/refresh experimental_input.xlsx; if it has values, rank + client report."""
    if not (cfg.get("dp4plus") or {}).get("enabled") and not (cfg.get("client_report") or {}).get("enabled"):
        return
    if benchmark_mode(cfg):
        log("  (DP4+ ranking and client report are skipped in benchmark mode)")
        return
    groups = {}
    for n, m in mols.items():
        if n in results:
            groups.setdefault(m.solvent, []).append(m)
    try:
        path = write_exp_sheet(cfg, groups, results)
    except ImportError:
        log("  (no experimental_input.xlsx: pip install openpyxl)")
        return
    exp = read_exp_sheet(path)
    if not exp:
        log(f"\nExperimental sheet: {path}\n  Type your measured shifts into the yellow column, save, then set "
            f"ACTION = \"report\" and press Run.")
        return
    ranks = []
    lines = []
    for solv, ms in groups.items():
        sheet = _sheet_title(solv)
        if len(ms) < 2 or not any(k[0] == sheet for k in exp):
            continue
        rk = dp4plus_rank(cfg, ms, results, tms_dp4_sigma(refs, solv), exp, sheet)
        rk["group"] = solv
        ranks.append(rk)
        lines.append(f"{rk['method']} in {solv or 'gas phase'} ({rk['n']['C']} C, {rk['n']['H']} H):")
        for k, c in enumerate(rk["cands"]):
            lines.append(f"  {c['name']:<22s}" + "  ".join(f"{key} {rk['probs'][key][k]:5.1f} %"
                                                         for key in ("H", "C", "all") if key in rk["probs"]))
    if not ranks:
        log("  (no DP4+ ranking: it needs 2 or more candidates in the same solvent with values in the sheet)")
        return
    log("\n" + "\n".join(lines))
    wd = Path(cfg["workdir"])
    with open(wd / "dp4plus.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["solvent", "method", "candidate", "probability set", "probability %", "MAE C", "CMAE C",
                    "MAE H", "CMAE H"])
        for rk in ranks:
            for k, c in enumerate(rk["cands"]):
                for key, ps in rk["probs"].items():
                    w.writerow([rk["group"] or "gas", rk["method"], c["name"], key, round(ps[k], 2)] +
                               [round(c[t][n], 3) if n in c[t] else "" for n in ("C", "H") for t in ("mae", "cmae")])
    log(f"DP4+ table: {wd / 'dp4plus.csv'}")
    if (cfg.get("client_report") or {}).get("enabled"):
        try:
            log(f"Client report: {write_client_report(cfg, ranks, groups)}")
        except ImportError:
            log("  (no client report: pip install matplotlib)")



def main() -> int:
    act = ACTION.strip().lower()
    if act == "presets":
        return action_presets()
    if act == "parse":
        return action_parse(PARSE_FILE)
    try:
        if act == "selftest":
            return action_selftest()
        cfg = build_config()
        if act == "status":
            return action_status(cfg)
        if act == "run":
            return action_run(cfg)
        if act == "report":
            _REPORT_ONLY.set()
            return action_run(cfg)
        log(f"Unknown ACTION {ACTION!r}: use run, report, status, parse, presets or selftest")
        return 1
    except (ValueError, FileNotFoundError, RuntimeError) as e:
        log(f"\nERROR: {e}")
        return 1
    except KeyboardInterrupt:
        _ABORT.set()
        kill_all_running()
        log("\nStopped. Running ORCA jobs were ended; finished jobs are kept. Press Run again to resume.")
        return 1
    except Exception:
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    sys.exit(main())
