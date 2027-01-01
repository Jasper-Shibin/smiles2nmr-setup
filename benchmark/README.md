# Benchmark of smiles2nmr

`run_benchmark.py` runs smiles2nmr on two sets of compounds and compares the results with measured shifts. All shifts are CDCl3 data from open-access papers.

## Running it

1. Keep this folder next to `smiles2nmr_vscode.py`. ORCA, the Python packages and xtb are set up as for smiles2nmr itself.
2. Open `run_benchmark.py` in VS Code. Check `ORCA_PATH`, `WORKING_DIR` and `MAX_PARALLEL_JOBS` at the top.
3. Leave `SET = "pilot"` and press Run. This does acetone, THF, toluene, borneol and isoborneol, and prints the average time per job at the end.
4. Set `SET = "all"` and press Run. Finished pilot jobs are used again. You can stop with Ctrl+C or restart the PC, then press Run to continue.

The tables are packed into `benchmark_results.zip` in the working folder. `ACTION = "report"` rebuilds them without starting ORCA.

## Set 1: shift accuracy (DELTA50)

The set has 50 small molecules with 114 proton and 143 carbon signals (equivalent positions counted once). Source: Cohen et al., *Molecules* 2023, 28, 2449, https://doi.org/10.3390/molecules28062449, CC BY 4.0.

Conformers come from RDKit, geometries from r2SCAN-3c, and shieldings from PBE0/pcSseg-2, PBE0/pcSseg-1 and mPW1PW91/6-311+G(2d,p), all with CPCM chloroform. Errors are given for TMS referencing and for linear scaling. The scaling line for each molecule is fitted to the other 49, so no molecule is scaled with its own data.

- `shifts_table.csv`: MAE, RMSD and largest error per level, plus the line fitted to all molecules and the errors it leaves
- `shifts_signals.csv`: every signal
- `shifts_per_molecule.csv`: errors per molecule

The assignments were checked against the spreadsheet in the paper's supporting information. For the CH3 carbon of acetonitrile the paper gives 1.91 ppm in one table and 1.89 ppm in the spreadsheet; 1.89 is used.

smiles2nmr averages the two N-CH3 groups of an amide. With perfect shieldings this alone would leave carbon errors of 2.5 ppm for N,N-dimethylformamide and 1.4 ppm for N,N-dimethylacetamide (0.035 ppm for the protons of both).

## DELTA50 with the settings of the paper

`SET = "paper"` repeats set 1 with the settings of Cohen et al., so the errors can be compared with their published values. Run `SET = "paper-pilot"` first. It does acetone, THF and toluene and shows whether ORCA accepts the inputs.

| | Cohen et al. (Gaussian 16) | This run (ORCA 6.1) |
|---|---|---|
| Geometry | B3LYP/6-31G(d), gas phase | B3LYP/G 6-31G(d), gas phase |
| Shieldings | PBE0/cc-pVTZ | PBE0/cc-pVTZ |
| | mPW1PW91/cc-pVTZ | mPW1PW/cc-pVTZ |
| | ωB97X-D/def2-SVP | wB97X-D3/def2-SVP |
| Solvent, shieldings only | PCM chloroform | CPCM chloroform |
| Integration grid | ultrafine | DEFGRID3 |
| Conformers | dominant conformer | conformer of lowest free energy |

`B3LYP/G` is ORCA's name for the B3LYP of Gaussian. ORCA has no ωB97X-D keyword, and ωB97X-D3 is a later refit of it. ORCA also uses the RIJCOSX approximation, and its CPCM differs a little from Gaussian's PCM. TMS gets the same treatment as the molecules.

The jobs go to a `paper` folder inside `WORKING_DIR` and the tables to `benchmark_results_paper.zip`, so finished jobs of the other sets are left alone. `paper_comparison.csv` lists the RMSD values next to the published ones, which come from the paper's supporting spreadsheet. Both use one line fitted to all 50 molecules. The spreadsheet has no proton data for ωB97X-D/def2-SVP.

## Set 2: stereochemistry (DP4 and DP4+)

Each of 13 compounds of known configuration is ranked against its stereoisomers, once with the program's own DP4+ code and once with DP4 on the PBE0/pcSseg-2 shifts. RDKit finds the conformers; `CONFORMERS_STEREO = "goat"` in `run_benchmark.py` switches to GOAT.

| Compounds | Candidates | Source of the shifts |
|---|---|---|
| borneol, isoborneol, their acetates and benzoates (6) | 2 each | Lyu et al., *Molecules* 2025, 30, 597, https://doi.org/10.3390/molecules30030597 |
| cis- and trans-whisky lactone (2) | 2 each | Hernik et al., *Front. Microbiol.* 2023, 14, 1117835, https://doi.org/10.3389/fmicb.2023.1117835 |
| β-thujone oxime and lactam (2) | 2 each | Wróblewska-Kurdyk et al., *Molecules* 2019, 24, 1847, https://doi.org/10.3390/molecules24101847 |
| trans,cis-nepetalactone (1) | 4 | Lazarević et al., *Plants* 2026, 15, 3406, https://doi.org/10.3390/plants15213406 |
| parthenolide, artemisinin (2) | 4 each | tabulated in Cohen et al. (Set 1), from Tiuman et al. 2005 and Zhongshan et al. 1985 |

All stereoisomers were considered for the first four rows, except trans-fused cyclopropanes. For parthenolide the *E* alkene and the *trans* epoxide are kept and C6 and C7 are varied. For artemisinin the two methyl-bearing carbons, C10 and C11, are varied.

Shifts that a paper gives only as a range are left out. The ipso and ortho carbons of isobornyl benzoate are also left out, because the paper lists them in the opposite order to bornyl benzoate.

- `stereo_table.csv`: probability of the true structure, and whether it came first
- `stereo_candidates.csv`: probabilities and errors of every candidate
- `stereo_signals.csv`: every signal
