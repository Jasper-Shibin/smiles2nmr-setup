# smiles2nmr setup window

A window for setting up and running `smiles2nmr_vscode.py`. You can enter the SMILES, pick the method, basis set and solvent from dropdown lists, start the run, and watch its progress.

## Measured spectra from Bruker JCAMP-DX files (added 2026-12-09)

Tab 3 has two new boxes: **1H spectrum** and **13C spectrum**. Give each a JCAMP-DX file (.dx or .jdx).
In TopSpin, open the processed spectrum, type `tojdx` and save the processed spectrum (not the FID).
MestReNova, ACD and JEOL Delta can also export JCAMP-DX. The line under each box says what was read
(nucleus, MHz, solvent, ppm range, number of peaks), so you can check the file before you run.

What the run does with them (in the .py the setting is `MEASURED_SPECTRA`):
- reads every JCAMP-DX form (plain numbers and the compressed SQZ / DIF / DUP forms, XYDATA and Bruker
  NTUPLES, x axis in Hz or ppm, Bruker `$OFFSET`);
- picks the peaks; 1H lines closer than 20 Hz are grouped into multiplets and integrated;
- leaves out the residual solvent, water and TMS peaks (Fulmer 2010 values for the solvent in the file);
- matches each computed shift to a measured peak, keeping the order of the shifts (two computed shifts may
  share one measured peak; a peak or shift may stay unmatched);
- writes `<name>/results/spectrum_match.csv` (computed vs measured, error, scaled error, measured range and
  integral) and `WORKING_DIR/spectrum_match.csv` (MAE per candidate and a DP4 probability from this automatic
  assignment). Both are also in results_all.xlsx;
- draws your measured spectrum in black under the simulated ones, with the matched atom labels.

Tab 8 (Spectra) has a new tick box, "Measured spectrum", that draws the .dx file under the candidates.
Point at a measured peak to see which computed shift was matched to it.

The automatic assignment is a quick screen. Check spectrum_match.csv, and for the final ranking type the
assigned shifts on tab 3 (or in experimental_input.xlsx for DP4+). "Generate report" on tab 6 redoes the
comparison from finished jobs without starting ORCA, so you can add the .dx files after a run.

## Two ways to use it

**A. With your normal Python (quickest)**
1. Put `smiles2nmr_gui.py` in the same folder as `smiles2nmr_vscode.py`. This zip already contains both.
2. Double-click `Start smiles2nmr setup.bat`, or open `smiles2nmr_gui.py` in VS Code and press Run.
   It needs `pip install rdkit numpy pillow matplotlib openpyxl`. matplotlib draws the spectra and openpyxl writes the Excel file; without them, everything else still works.

**B. As a Windows program with an installer**
1. Double-click `build_windows_exe.bat`. The first time takes 5 to 15 minutes. It makes a private Python environment in `.buildenv` and doesn't change your own Python.
2. When it finishes, the program is in `dist\smiles2nmr_setup\smiles2nmr_setup.exe`.
3. If Inno Setup 6 is installed (`winget install JRSoftware.InnoSetup`, or from jrsoftware.org), the script also builds
   `installer_output\smiles2nmr_setup_installer.exe`. That is a normal Setup wizard with a Start-menu entry and an optional desktop icon. It needs no admin rights.

The program still runs ORCA from the path you give on tab 4. ORCA isn't bundled in the program.

## xtb (for ORCA's GOAT conformer search)

ORCA 6.1 runs GOAT through xtb. It expects xtb 6.7.1 or later in the ORCA folder, named `otool_xtb.exe`, together with `libiomp5md.dll`.

- `build_windows_exe.bat` downloads the official xtb 6.7.1 Windows release from the xtb GitHub page. It checks the file's SHA-256 and puts xtb inside the program, in `xtb\` next to the .exe, so the installer contains it.
- On tab 4, **Set up xtb for GOAT...** copies xtb into your ORCA folder, renamed to `otool_xtb.exe`. It also copies `libiomp5md.dll` if that file isn't there yet. If there is already an `otool_xtb.exe`, the button asks you first and keeps the old file as `otool_xtb.exe.old`.
- Without the .exe, the same button downloads xtb itself (38 MB) into `%LOCALAPPDATA%\smiles2nmr_gui\xtb`.
- If Windows doesn't allow the program to write into the ORCA folder (for example under `C:\Program Files`), the button opens both folders so you can copy the two files by hand.

xtb is free software under the LGPL-3.0. Its licence texts and the source link are in `xtb\README_xtb.txt`, `COPYING` and `COPYING.LESSER`. You may share the installer with labmates if those files stay with it. Please cite xtb when you publish GOAT results; the references are in `README_xtb.txt`.

## The six tabs

1. **Molecules**: add the candidates with a name (this becomes the folder name, e.g. `Isomer-A`), a SMILES, the solvent (CDCl3, DMSO-d6, ...) and the charge (auto from the SMILES). Each SMILES is checked with RDKit and drawn with the atom numbers that the results use. The tab warns you about:
   - stereocentres without @/@@ and C=C bonds without E/Z,
   - elements that the chosen basis sets don't cover,
   - iodine and other heavy atoms (HALA),
   - duplicate structures.
2. **Method & basis set**: a "Quick choice" fills in a published level of theory:
   - Recommended
   - Fast
   - DP4+
   - CHESHIRE
   - CENSO
   - Heavy atoms X2C
   - Heavy atoms ECP

   You can also pick each step yourself: conformer search (RDKit or GOAT), the geometry method, the NMR functional and basis set, and the J couplings on/off with their basis set. Each choice has a one-line explanation.
3. **Experiment (optional)**: type or paste the experimental shifts, one per line, e.g. `C5, 17.5` or `H@5, 3.80` (H@5 means the H atoms on atom 5). "Fill in a template" lists every atom for you. With these shifts, the run adds MAE, max. error and RMSD per candidate, a linear-scaling fit, **DP4 probabilities** for candidates in the same solvent, `dp4plus_input.csv` for the official DP4+ sheet, and the experimental lines under the simulated spectra.
4. **Computer & run**: set the ORCA path (the tab checks that orca.exe and otool_xtb are there), the working folder, the ORCA jobs at once (each on 1 core, no MPI), the memory per job (the tab checks it against your RAM), the temperature, the step report and an optional experimental CSV.
   - *Check settings and show the ORCA inputs* shows the exact `! ...` lines that ORCA will get.
   - *Save as a .py with these settings* writes a copy of `smiles2nmr_vscode.py` with your choices filled in, so you can run it from VS Code without the window.
5. **Progress & log**: this tab shows the overall progress bar with the time left, each molecule's step and how many of its jobs are done, and every ORCA job that is running now. For each running job it shows what the job is doing and when its output last changed. Below that is the full log. **Stop** ends the running ORCA jobs. Finished jobs are kept, and *Start run* continues from where the run stopped.

## New in this version

- **More nuclei.** On tab 2, step 4, you can tick 19F, 31P, 15N and 29Si as well as 1H and 13C. Each nucleus is referenced to its usual standard, calculated at the same level and in the same solvent:
  - TMS for 1H, 13C and 29Si,
  - CFCl3 for 19F,
  - nitromethane for 15N (add 380.5 ppm for the liquid-NH3 scale),
  - PH3 for 31P, put on the 85 % H3PO4 scale with delta(PH3) = -266.1 ppm.

  Each element gets its own labelled picture and list. Molecules without that element are not re-run.
- **Several solvents per molecule.** On tab 1, click "More solvents...". Each solvent becomes its own folder, e.g. `Isomer-A_chloroform` and `Isomer-A_dmso`. A molecule with only one solvent keeps its plain name, so earlier runs are re-used.
- **Solvent model.** Choose CPCM (the default, as before) or SMD on tab 2.
- **Multiplicity.** Set it per molecule, with a check that it fits the number of electrons. Radicals get a warning, because these shieldings are not paramagnetic NMR shifts.
- **Load structures.** "Load .mol / .sdf / .xyz..." adds the molecules in a file as candidates. An .sdf may hold several, and stereochemistry is taken from the 3D coordinates. To draw a molecule, draw it in ChemDraw, then use Edit > Copy As > SMILES and paste it, or save it as .mol and load it.

6. **Results**: shows the DP4 table, the errors and every candidate's shift and coupling lists, plus a viewer for all the pictures: labelled structures, simulated spectra and the candidate comparison. It opens by itself after a run. It can also load the results of a run started from VS Code.

## New: more properties, 3D viewer, run queue, PDF report and a setup test

- **Test setup** (bottom bar). Runs ethyl acetate in CDCl3 through every step with your ORCA at a fast level and shows PASS / FAIL for each step: ORCA, xtb/GOAT, optimisation and energies, IR, NMR shieldings, TMS, J couplings (pcJ-1), Raman, TD-DFT UV and ECD, orbitals and charges, ESP map (orca_plot), Excel and PDF. The 13C/1H shifts are compared with the published values (Fulmer et al., Organometallics 2010). It takes about 20 to 40 minutes and works in `<working folder>\_setup_test`, so your own candidates are not touched. **Run it once before your first real run.** From VS Code: `ACTION = "selftest"`.
- **Tab 2, Step 6: more properties of the same conformers.** Each is Boltzmann-weighted like the shifts:
  - IR: free, read from the frequency part of the optimisations.
  - Raman: one extra Freq job per conformer, in `6_Raman`.
  - UV-Vis and ECD by TD-DFT: one extra job per conformer, in `7_UV_ECD`. You choose the functional, basis set and number of states.
  - Orbitals and charges: free, from the NMR jobs. They give HOMO/LUMO energies and the gap, the dipole moment, and Mulliken and Loewdin charges.
  - ESP map: no extra ORCA job. ORCA's `orca_plot` (next to orca.exe) reads `4_NMR\<conformer>\nmr.gbw` of the most populated conformer and writes `nmr_density.cube` and `nmr_esp.cube` (the ESP part can take up to an hour on one core; `esp_grid` 50 to 60 is faster); the program draws the ESP on the 0.001 a.u. density surface (four views, red = electron-rich, blue = electron-poor, kcal/mol). A few minutes per candidate. Tick it and press Run again after a finished run: finished ORCA jobs are re-used. The cube files stay in the NMR folder for Multiwfn, VMD or ChimeraX.
  
  Results are `ir.csv`, `raman.csv`, `uv_ecd.csv`, `orbitals.csv`, `charges.csv` and `esp.csv`, with pictures, in each `results` folder. `IR_`, `UV_`, `ECD_`, `ORBITALS_` and `ESP_<solvent>.png` compare the candidates.
- **Multiwfn.** Set Multiwfn.exe on tab 4; it is free from http://sobereva.com/multiwfn/ but cannot be bundled. Then on tab 6, *Orbitals in Multiwfn...* converts a `.gbw` with ORCA's orca_2mkl and opens it.
- **Tab 7, 3D viewer.** Shows the conformer-search structures and the optimised conformers, with their relative energy and whether they were kept. Drag to rotate and use the mouse wheel to zoom. You can also switch the H atoms and the atom numbers on or off.
- **Run queue (tab 4).** *Add current settings* saves the whole set-up as one entry. *Start queue* then runs the entries one after another. The queue is kept when you close the window.
- **Tab 8, Spectra (interactive).** Pick one or more candidates and a spectrum: 1H, 13C, IR, Raman, UV-Vis or ECD.
  - Zoom and pan with the toolbar. Point at a peak to see its atom, shift and multiplet; click to pin the label, and right-click to remove the last pinned label.
  - Change the spectrometer frequency (MHz) and the line width, and the 1H multiplets are simulated again.
  - Candidates can be stacked or overlaid, and the experimental lines from tab 3 are drawn too.
  - *Export CSV* writes the zoomed range with the peak assignments. *Save picture* saves PNG, SVG or PDF at 300 dpi.
- **PDF report** (tab 4): `report.pdf` in the working folder, with the settings, DP4, errors, every candidate's shift lists and all pictures.

## Benchmarking: several methods, basis sets and solvents at once

On tab 2 the geometry method and the NMR level are tick boxes. On tab 1, "More solvents..." ticks several solvents. Every combination runs, and the box "What will run" shows how many ORCA jobs that makes before you start.

When you tick more than one level, the folders are nested so that nothing is computed twice:

```
WORKING_DIR\
  Isomer-A\
    chloroform\
      r2SCAN-3c\                      <- geometry level
        1_Setup, 2_Conformer_search, 3_Optimization, 5_J_coupling   (shared)
        NMR_PBE0_pcSseg-2\             <- NMR level
          4_NMR, results\
        NMR_mPW1PW_6-311+G2dp\
          4_NMR, results\
      B3LYP-D3BJ_def2-SVP\ ...
    dmso\ ...
  TMS-reference\<solvent>\<geometry>\NMR_<level>\   (same tree)
  benchmark.csv      <- every combination side by side (MAE/RMSD/DP4 if you gave experimental shifts)
```

The conformer search, the optimisations and the J couplings depend only on the geometry level, so they run once and every NMR level re-uses them. With a single level ticked, the old flat layout is used, so earlier runs are still re-used.

## Stage 2 outputs (in the working folder)

- `<name>\results\<name>_spectrum_1H.png` / `_13C.png`: simulated spectra. 1H uses first-order multiplets from the computed J values at the spectrometer frequency you choose on tab 4; 13C is proton-decoupled. If you entered experimental shifts, they are drawn as sticks pointing down.
- `spectra_<solvent>_1H.png` / `_13C.png`: all candidates stacked above the experimental sticks.
- `dp4.csv`: DP4 per candidate (1H, 13C, combined), using the original DP4 of Smith & Goodman 2010 on linearly scaled shifts. For **DP4+**, whose parameters depend on the level of theory, paste `dp4plus_input.csv` into the official DP4+ Excel sheet.
- `results_all.xlsx`: every table of the run in one workbook, with a summary sheet first.

## How the choices reach the pipeline

When you press *Start run*, the window passes your settings to `smiles2nmr_vscode.py` and runs it in the background. Every setting from the window replaces the matching USER SETTINGS value for that run. **The .py file itself is not changed**, so a run you started from VS Code keeps its own settings.

Each run saves its settings and its log in `<working folder>\gui_logs\`. Your last settings are remembered in `%APPDATA%\smiles2nmr_gui\`.

If you change the level of theory, the pipeline runs the affected jobs again and doesn't re-use the old ones. Jobs whose input is unchanged are re-used, as before.

Before a run starts, the window checks the working folder for ORCA output of these candidates that changed in the last 3 minutes. If it finds any, it warns you, because two runs writing the same folders would spoil each other.

## DP4+ ranking and client report (added 2026-12-09)

1. Leave "DP4+ ranking" ticked on tab 3 and start the run. After the shifts, each kept conformer gets one extra
   NMR job at the DP4+ level, PCM/mPW1PW91/6-31+G(d,p), on the same geometries. TMS also gets one at that level.
   The run then writes `experimental_input.xlsx` in the working folder.
2. On tab 6, click **Open experimental sheet (Excel)**. Type your measured shifts into the yellow column, then save
   and close the file. Two carbons that are equivalent in every candidate share one row. A CH2 with two different
   protons has rows (a) and (b): enter both shifts in either order, and they are matched to the calculated pair.
   OH and NH protons have no row.
3. Fill in Sample, Prepared by and For (client), then click **Generate report**. No ORCA job starts. You get
   `dp4plus.csv` and `client_report.pdf`. The PDF has the verdict, probability bars, structures, the calculated vs
   measured plots and, if ticked, a technical appendix with references.

The DP4+ statistics are the published ones for this level (Grimblat, Zanardi & Sarotti, J. Org. Chem. 2015),
taken from the DP4+App parameter bank (MIT licence).

- The client report now has two extra pages (`CLIENT_REPORT["method_pages"]`, on by default): each step
  (conformer search, optimisation, NMR, DP4/DP4+), why it is done and its literature reference; then why the
  statistics favour the winner, with the signals that move the odds most and a table of their errors.
- **Coupling pictures:** each candidate's results folder gets one picture per coupling type,
  `<name>_J_1H-1H_2J-3J.png`, `_J_1H-1H_4J.png` and, with `COUPLINGS["nuclei"] = ["H", "C"]` (tab 2 tick box),
  `_J_1H-13C_1J/2J/3J.png` and `_J_13C-13C_*.png`. Double-headed arrows join the coupled nuclei and the J value (Hz)
  sits at the middle of each arrow. `candidates_J_*.png` puts the candidates side by side.
- **1H only:** set "Rank with" on tab 6 to "1H only (ignore 13C)" (in the .py: `DP4PLUS["nuclei"] = "H"`).
  The 13C column is then ignored even if filled in. "13C only" works the same way.
- **Iodine and other elements heavier than Br:** DP4+ has no statistics for them, so the extra DP4+ NMR job is
  skipped. The ranking then uses DP4 (Smith & Goodman 2010) on the main NMR level, which needs a heavy-atom preset
  (`heavy-ecp` or `heavy-x2c`). Rows next to the heavy atom (the carbon bonded to it and that carbon's protons)
  are left out, because a scalar calculation misses their spin-orbit (HALA) shift. They are marked
  "not used in ranking" in the Excel sheet and listed in the appendix. `HEAVY_ATOMS["exclude_from_stats"]` sets
  which flags are left out (default alpha).

## Basis-set check from the Basis Set Exchange (added 2026-12-11)

Which elements each basis set covers now comes from the Basis Set Exchange (MolSSI, basis_set_exchange 0.12,
BSD-3 licence), stored in the script as `BSE_COVERAGE`; nothing extra to install. The window reads the SMILES of
all candidates and greys out every basis set (geometry, NMR, J, TD-DFT) that has no functions for one of their
elements, e.g. "pcSseg-2 (no I)". Per-element basis sets of a 'Heavy atoms' quick choice count as covering.
The script itself also refuses to start when a stage's basis misses an element, and names a basis that would work.
DP4+ uses 6-31+G(d,p), which covers H-Ar only, so molecules with Br or heavier are ranked with DP4.

## Stereoisomers

Each stereoisomer is its own candidate, and conformers are Boltzmann-averaged only within one stereoisomer (they do not interconvert during the conformer search; Cramer, *Essentials of Computational Chemistry*, 2nd ed., sections 2.7 and 3.6.5).

- **Unspecified stereo** (tab 2, Step 2; `STEREO["unspecified"]` in the .py). A SMILES with a stereocentre or C=C whose configuration is not written (`@`/`@@`, `/` `\`) is refused with *Stop and tell me*, because RDKit would otherwise mix all stereoisomers in one conformer set. *Calculate every stereoisomer* makes one candidate per stereoisomer, one of each mirror-image pair (NMR in an achiral solvent cannot tell enantiomers apart), named `<name>_<configuration>`: for example `Cpd_1R_3S` (relative configuration, R*) or `ClBr-cyclohexane_cis-1-4` / `_trans-1-4`. Atom numbers are positions in the SMILES, as everywhere else.
- **Configuration check.** GOAT, RDKit and optimised structures whose configuration no longer matches the SMILES are dropped and listed in the log and step report.
- **GOAT.** `FREEZECISTRANS TRUE` is added by default, so C=C outside rings keep their E/Z geometry (the ORCA manual notes they are not frozen otherwise). Tick *keep amide bonds as drawn* (`FREEZEAMIDES`) when amide rotamers show as separate signal sets, and give each rotamer as its own candidate.


## Licence

smiles2nmr is released under the MIT licence (`LICENSE`). Bundled and quoted third-party parts are listed in `THIRD_PARTY.md`.
