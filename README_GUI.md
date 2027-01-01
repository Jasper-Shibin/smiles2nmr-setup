# smiles2nmr setup window

This window sets up and runs `smiles2nmr_vscode.py`. You enter the SMILES, pick the method, basis set and solvent from lists, start the run and follow its progress.

## Installing

You can run the window with your own Python or install it as a Windows program.

With your own Python, keep `smiles2nmr_gui.py` in the same folder as `smiles2nmr_vscode.py` (the zip has both). Double-click `Start smiles2nmr setup.bat`, or open `smiles2nmr_gui.py` in VS Code and press Run. It needs `pip install rdkit numpy pillow matplotlib openpyxl`. Without matplotlib you get no spectra, and without openpyxl no Excel file.

To build the Windows program, double-click `build_windows_exe.bat`. The first build takes 5 to 15 minutes. It makes its own Python environment in `.buildenv` and leaves your Python alone. The program ends up in `dist\smiles2nmr_setup\smiles2nmr_setup.exe`. If Inno Setup 6 is installed (`winget install JRSoftware.InnoSetup`, or from jrsoftware.org), the script also builds `installer_output\smiles2nmr_setup_installer.exe`, an ordinary Setup wizard with a Start-menu entry and an optional desktop icon. It needs no admin rights.

ORCA is not part of the program. The window runs the ORCA you point it to on tab 4.

## xtb for ORCA's GOAT conformer search

You only need xtb if you choose GOAT on tab 2. The default conformer search is RDKit with the MMFF force field, which needs no extra software.

ORCA 6.1 runs GOAT through xtb. It looks for xtb 6.7.1 or later in the ORCA folder, named `otool_xtb.exe`, with `libiomp5md.dll` next to it.

`build_windows_exe.bat` downloads the official xtb 6.7.1 Windows release from the xtb GitHub page, checks its SHA-256 and puts it in `xtb\` next to the .exe, so the installer carries it. On tab 4, *Set up xtb for GOAT...* copies it into your ORCA folder as `otool_xtb.exe`, along with `libiomp5md.dll` if that is missing. An existing `otool_xtb.exe` is kept as `otool_xtb.exe.old` after the button asks you. When you run the .py instead of the .exe, the same button downloads xtb (38 MB) into `%LOCALAPPDATA%\smiles2nmr_gui\xtb`. If Windows won't let the program write to the ORCA folder (under `C:\Program Files`, for example), the button opens both folders so you can copy the two files yourself.

xtb is free software under the LGPL-3.0. The licence texts and the source link are in `xtb\README_xtb.txt`, `COPYING` and `COPYING.LESSER`. You may pass the installer on to labmates as long as those files stay with it. Please cite xtb when you publish GOAT results; `README_xtb.txt` lists the papers.

## Before your first real run: Test setup

*Test setup* in the bottom bar runs ethyl acetate in CDCl3 through every step with your ORCA at a fast level and reports PASS or FAIL for each: ORCA, xtb/GOAT, optimisation and energies, IR, NMR shieldings, TMS, J couplings (pcJ-1), Raman, TD-DFT UV and ECD, orbitals and charges, the ESP map (orca_plot), Excel and PDF. The 13C and 1H shifts are compared with the published values (Fulmer et al., Organometallics 2010). It takes 20 to 40 minutes and works in `<working folder>\_setup_test`, so your own candidates stay untouched. From VS Code, set `ACTION = "selftest"`.

## The tabs

### 1. Molecules

Each candidate gets a name, which becomes its folder (`Isomer-A`, say), a SMILES, a solvent (CDCl3, DMSO-d6, ...) and a charge (read from the SMILES). RDKit checks every SMILES and draws it with the atom numbers the results use. The tab warns about stereocentres without @/@@ and C=C bonds without E/Z, elements the chosen basis sets don't cover, iodine and other heavy atoms (HALA), and duplicate structures.

"More solvents..." adds solvents to a molecule. Each one gets its own folder, such as `Isomer-A_chloroform` and `Isomer-A_dmso`. A molecule with one solvent keeps its plain name, so earlier runs are reused. The multiplicity is set per molecule and checked against the electron count. Radicals get a warning, because these shieldings are not paramagnetic NMR shifts.

"Load .mol / .sdf / .xyz..." adds the molecules in a file. An .sdf can hold several, and the stereochemistry is read from the 3D coordinates. To use a drawing, copy it from ChemDraw with Edit > Copy As > SMILES and paste it, or save it as .mol and load that.

### 2. Method & basis set

"Quick choice" fills in a published level of theory: Recommended, Fast, DP4+, CHESHIRE, CENSO, Heavy atoms X2C or Heavy atoms ECP. You can also set each step yourself (conformer search with RDKit, the default, or GOAT, the geometry method, the NMR functional and basis set, J couplings on or off and their basis set), and each choice has a one-line explanation. CPCM is the default solvent model; SMD is the alternative.

In chloroform with CPCM, the Recommended and Fast levels convert 1H and 13C shieldings to shifts with a linear scaling line. The lines come from this program's own ORCA 6.1.1 results for the 50 molecules of DELTA50 (Cohen et al., Molecules 2023, 28, 2449):

| Level | 1H slope, intercept | 13C slope, intercept |
|---|---|---|
| r2SCAN-3c // PBE0/pcSseg-2 (Recommended) | -1.0775, 31.502 | -1.0913, 184.518 |
| r2SCAN-3c // PBE0/pcSseg-1 (Fast) | -1.0616, 31.542 | -1.0556, 184.666 |
| r2SCAN-3c // mPW1PW91/6-311+G(2d,p) | -1.0774, 31.849 | -1.0519, 186.567 |

The CHESHIRE quick choice has its own published chloroform line. The program checks level and solvent for each candidate. Other solvents, SMD with a DELTA50 line, and levels without a line use TMS, and TMS-referenced 13C shifts at the Recommended level were on average 9.5 ppm too high for DELTA50. `shifts.csv` always lists the TMS value next to the scaled one. In the .py, `REFERENCE["auto_scaling"] = False` turns the built-in lines off and `REFERENCE["scaling"]` takes your own. The DP4+ job keeps its own TMS reference.

Step 4 has tick boxes for 19F, 31P, 15N and 29Si next to 1H and 13C. Without a scaling line, each nucleus is referenced to its usual standard, calculated at the same level and in the same solvent: TMS for 1H, 13C and 29Si, CFCl3 for 19F, nitromethane for 15N (add 380.5 ppm for the liquid-NH3 scale) and PH3 for 31P, put on the 85 % H3PO4 scale with delta(PH3) = -266.1 ppm. Every element gets its own labelled picture and list, and molecules without that element are not run again.

Step 6 adds properties of the same conformers, each Boltzmann-weighted like the shifts:
- IR, read from the frequency part of the optimisations at no extra cost.
- Raman, one extra Freq job per conformer in `6_Raman`.
- UV-Vis and ECD by TD-DFT, one extra job per conformer in `7_UV_ECD`, with your choice of functional, basis set and number of states.
- Orbitals and charges from the NMR jobs: HOMO/LUMO energies and gap, dipole moment, Mulliken and Loewdin charges.
- An ESP map without a new ORCA job. ORCA's `orca_plot` (next to orca.exe) reads `4_NMR\<conformer>\nmr.gbw` of the most populated conformer and writes `nmr_density.cube` and `nmr_esp.cube`. The ESP part can take up to an hour on one core; an `esp_grid` of 50 to 60 is faster. The program then draws the ESP on the 0.001 a.u. density surface in four views (red electron-rich, blue electron-poor, kcal/mol), which takes a few minutes per candidate. You can tick it after a finished run and press Run again, since finished ORCA jobs are reused. The cube files stay in the NMR folder for Multiwfn, VMD or ChimeraX.

These results go into `ir.csv`, `raman.csv`, `uv_ecd.csv`, `orbitals.csv`, `charges.csv` and `esp.csv`, with pictures, in each `results` folder. `IR_`, `UV_`, `ECD_`, `ORBITALS_` and `ESP_<solvent>.png` put the candidates side by side.

### 3. Experiment (optional)

Type or paste the experimental shifts one per line, such as `C5, 17.5` or `H@5, 3.80` (H@5 means the H atoms on atom 5). "Fill in a template" lists every atom for you. With shifts given, the run adds MAE, maximum error and RMSD per candidate, a linear-scaling fit, DP4 probabilities for candidates in the same solvent, `dp4plus_input.csv` for the official DP4+ sheet, and the experimental lines under the simulated spectra. The "DP4+ ranking" box is explained below.

The 1H spectrum and 13C spectrum boxes take measured JCAMP-DX files (.dx or .jdx). In TopSpin, open the processed spectrum, type `tojdx` and save the processed data, not the FID. MestReNova, ACD and JEOL Delta export JCAMP-DX too. The line under each box shows what was read (nucleus, MHz, solvent, ppm range, number of peaks) so you can check the file before the run. In the .py the setting is `MEASURED_SPECTRA`. The run:
- reads every JCAMP-DX form (plain numbers, the compressed SQZ / DIF / DUP forms, XYDATA and Bruker NTUPLES, x axis in Hz or ppm, Bruker `$OFFSET`);
- picks the peaks, grouping 1H lines closer than 20 Hz into integrated multiplets;
- leaves out residual solvent, water and TMS (Fulmer 2010 values for the solvent in the file);
- matches each computed shift to a measured peak while keeping the order of the shifts (two computed shifts may share a peak, and a peak or shift may stay unmatched);
- writes `<name>/results/spectrum_match.csv` (computed vs measured, error, scaled error, measured range and integral) and `WORKING_DIR/spectrum_match.csv` (MAE per candidate and a DP4 probability from this automatic assignment), both also in results_all.xlsx;
- draws the measured spectrum in black under the simulated ones, with the matched atom labels.

This automatic assignment is a quick screen. Check spectrum_match.csv, and type the assigned shifts on tab 3 (or in experimental_input.xlsx for DP4+) for the final ranking. "Generate report" on tab 6 redoes the comparison from finished jobs without starting ORCA, so the .dx files can come after the run.

### 4. Computer & run

Here you set the ORCA path (the tab checks that orca.exe and otool_xtb are there), the working folder, how many ORCA jobs run at once (one core each, no MPI), the memory per job (checked against your RAM), the temperature, the step report and an optional experimental CSV. *Check settings and show the ORCA inputs* shows the exact `! ...` lines ORCA will get. *Save as a .py with these settings* writes a copy of `smiles2nmr_vscode.py` with your choices filled in, to run from VS Code without the window.

The run queue lives here as well. *Add current settings* saves the whole set-up as one entry, and *Start queue* runs the entries one after another. The queue survives closing the window. The PDF report option writes `report.pdf` in the working folder with the settings, DP4, errors, every candidate's shift lists and all pictures. Set Multiwfn.exe here if you have it; it is free from http://sobereva.com/multiwfn/ but can't be bundled.

### 5. Progress & log

The overall progress bar shows the time left. Below it you see each molecule's step and how many of its jobs are done, then every ORCA job running now, with what it is doing and when its output last changed, and then the full log. Stop ends the running ORCA jobs. Finished jobs are kept, and *Start run* carries on from where the run stopped.

### 6. Results

The DP4 table, the errors, every candidate's shift and coupling lists, and a viewer for the pictures (labelled structures, simulated spectra, the candidate comparison). The tab opens by itself after a run and can also load the results of a run started from VS Code. *Orbitals in Multiwfn...* converts a `.gbw` with ORCA's orca_2mkl and opens it in Multiwfn.

### 7. 3D viewer

Shows the conformer-search structures and the optimised conformers with their relative energies and whether each was kept. Drag to rotate, use the mouse wheel to zoom, and switch the H atoms and atom numbers on or off.

### 8. Spectra (interactive)

Pick one or more candidates and a spectrum: 1H, 13C, IR, Raman, UV-Vis or ECD. Zoom and pan with the toolbar. Pointing at a peak shows its atom, shift and multiplet; a click pins the label and a right-click removes the last pinned one. Changing the spectrometer frequency (MHz) or the line width simulates the 1H multiplets again. Candidates can be stacked or overlaid, with the experimental lines from tab 3 and, with "Measured spectrum" ticked, the .dx file underneath; pointing at a measured peak shows which computed shift was matched to it. *Export CSV* writes the zoomed range with the peak assignments, and *Save picture* saves PNG, SVG or PDF at 300 dpi.

## Output files in the working folder

- `<name>\results\<name>_spectrum_1H.png` / `_13C.png`: simulated spectra. 1H uses first-order multiplets from the computed J values at the spectrometer frequency set on tab 4; 13C is proton-decoupled. Experimental shifts, if given, are drawn as sticks pointing down.
- `spectra_<solvent>_1H.png` / `_13C.png`: all candidates stacked above the experimental sticks.
- `dp4.csv`: DP4 per candidate (1H, 13C, combined), the original DP4 of Smith & Goodman 2010 on linearly scaled shifts. DP4+ parameters depend on the level of theory, so for DP4+ either paste `dp4plus_input.csv` into the official DP4+ Excel sheet or use the built-in DP4+ ranking below.
- `results_all.xlsx`: every table of the run in one workbook, summary sheet first.

## Comparing methods, basis sets and solvents

On tab 2 the geometry method and the NMR level are tick boxes, and on tab 1 "More solvents..." ticks several solvents. Every combination runs, and the "What will run" box shows the number of ORCA jobs before you start.

With more than one level ticked, the folders are nested so nothing is computed twice:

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

The conformer search, optimisations and J couplings depend only on the geometry level, so they run once and every NMR level uses them. With a single level ticked the flat layout is used, and earlier runs are still reused.

## How the window passes settings to the script

*Start run* hands your settings to `smiles2nmr_vscode.py` and runs it in the background. Each setting from the window replaces the matching USER SETTINGS value for that run only. The .py file itself stays as it is, so a run started from VS Code keeps its own settings.

Each run saves its settings and log in `<working folder>\gui_logs\`, and your last settings are remembered in `%APPDATA%\smiles2nmr_gui\`. Changing the level of theory makes the pipeline run the affected jobs again; jobs whose input is unchanged are reused. Before a run starts, the window looks for ORCA output of these candidates that changed in the last 3 minutes and warns you if it finds any, since two runs writing to the same folders would spoil each other.

## DP4+ ranking and the client report

1. Leave "DP4+ ranking" ticked on tab 3 and start the run. After the shifts, each kept conformer gets one more NMR job at the DP4+ level, PCM/mPW1PW91/6-31+G(d,p), on the same geometry, and so does TMS. The run then writes `experimental_input.xlsx` in the working folder.
2. On tab 6, click *Open experimental sheet (Excel)*, type your measured shifts in the yellow column, save and close. Two carbons that are equivalent in every candidate share a row. A CH2 with two different protons, and the two methyls of a CMe2 or isopropyl group, get rows (a) and (b): enter both shifts in either order and they are matched to the calculated pair by size. OH and NH protons have no row.
3. Fill in Sample, Prepared by and For (client) and click *Generate report*. No ORCA job starts. You get `dp4plus.csv` and `client_report.pdf`: the verdict, probability bars, structures, calculated vs measured plots and, if ticked, a technical appendix with references.

The DP4+ statistics are the published ones for this level (Grimblat, Zanardi & Sarotti, J. Org. Chem. 2015), taken from the DP4+App parameter bank (MIT licence).

The client report has two method pages, on by default (`CLIENT_REPORT["method_pages"]`). The first goes through each step (conformer search, optimisation, NMR, DP4/DP4+), why it is done and its reference. The second explains why the statistics favour the winner, naming the signals that move the odds most with a table of their errors.

To rank on 1H alone, set "Rank with" on tab 6 to "1H only (ignore 13C)" (`DP4PLUS["nuclei"] = "H"` in the .py). The 13C column is then ignored even when filled in, and "13C only" works the same way.

DP4+ has no statistics for iodine or other elements heavier than Br, so for those molecules the extra DP4+ NMR job is skipped and the ranking uses DP4 (Smith & Goodman 2010) on the main NMR level, which needs a heavy-atom preset (`heavy-ecp` or `heavy-x2c`). Rows next to the heavy atom (the carbon bonded to it and that carbon's protons) are left out, because a scalar calculation misses their spin-orbit (HALA) shift. The Excel sheet marks them "not used in ranking" and the appendix lists them. `HEAVY_ATOMS["exclude_from_stats"]` sets which flags are left out (default alpha).

Each candidate's results folder also gets one picture per coupling type: `<name>_J_1H-1H_2J-3J.png`, `_J_1H-1H_4J.png` and, with `COUPLINGS["nuclei"] = ["H", "C"]` (tab 2 tick box), `_J_1H-13C_1J/2J/3J.png` and `_J_13C-13C_*.png`. Double-headed arrows join the coupled nuclei with the J value (Hz) at the middle of each arrow, and `candidates_J_*.png` shows the candidates side by side.

## Basis-set coverage

The elements each basis set covers come from the Basis Set Exchange (MolSSI, basis_set_exchange 0.12, BSD-3 licence), stored in the script as `BSE_COVERAGE`, so there is nothing extra to install. The window reads the SMILES of all candidates and greys out any basis set (geometry, NMR, J, TD-DFT) with no functions for one of their elements, for example "pcSseg-2 (no I)". The per-element basis sets of a 'Heavy atoms' quick choice count as covering. The script also refuses to start when a stage's basis misses an element and names one that would work. DP4+ uses 6-31+G(d,p), which covers H-Ar only, so molecules with Br or heavier are ranked with DP4.

## Stereoisomers

Each stereoisomer is its own candidate, and conformers are Boltzmann-averaged only within one stereoisomer (they do not interconvert during the conformer search; Cramer, *Essentials of Computational Chemistry*, 2nd ed., sections 2.7 and 3.6.5).

Unspecified stereo is set on tab 2, Step 2 (`STEREO["unspecified"]` in the .py). A SMILES with a stereocentre or C=C whose configuration is not written (`@`/`@@`, `/` `\`) is refused with *Stop and tell me*, because RDKit would otherwise mix all stereoisomers in one conformer set. *Calculate every stereoisomer* makes one candidate per stereoisomer, one of each mirror-image pair (NMR in an achiral solvent cannot tell enantiomers apart), named `<name>_<configuration>`: for example `Cpd_1R_3S` (relative configuration, R*) or `ClBr-cyclohexane_cis-1-4` / `_trans-1-4`. Atom numbers are positions in the SMILES, as everywhere else.

GOAT, RDKit and optimised structures whose configuration no longer matches the SMILES are dropped and listed in the log and step report.

For GOAT, `FREEZECISTRANS TRUE` is added by default, so C=C outside rings keep their E/Z geometry (the ORCA manual notes they are not frozen otherwise). Tick *keep amide bonds as drawn* (`FREEZEAMIDES`) when amide rotamers show as separate signal sets, and give each rotamer as its own candidate.

## Licence

smiles2nmr is released under the MIT licence (`LICENSE`). Bundled and quoted third-party parts are listed in `THIRD_PARTY.md`.
