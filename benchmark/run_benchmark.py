"""
run_benchmark.py  -  accuracy and stereochemistry benchmark of smiles2nmr
========================================================================

Edit the settings below and press Run in VS Code. Needs the same Python packages and the same ORCA as
smiles2nmr_vscode.py, which must be in the folder above this one.

  SET = "pilot"    3 small DELTA50 molecules + borneol / isoborneol. Do this first: it shows that everything
                   works on this PC and how long the jobs take. The finished jobs are used again later.
  SET = "shifts"   all 50 DELTA50 molecules: one geometry level, three NMR levels
  SET = "stereo"   13 compounds of known configuration, each against its possible stereoisomers (DP4 and DP4+)
  SET = "all"      shifts, then stereo
  SET = "paper"    all 50 DELTA50 molecules with the settings of the DELTA50 paper, for a direct comparison with its
                   published errors. It has its own folder and its own results file, and it is not part of "all".
  SET = "paper-pilot"   the same settings on 3 small molecules, to check that ORCA accepts them

You can stop with Ctrl+C or restart the PC at any time. Press Run again and the finished ORCA jobs are kept.
When a run ends, WORKING_DIR contains benchmark_results.zip (tables only, a few hundred kB), or
benchmark_results_paper.zip after the "paper" sets.
"""

# ================================================================================ settings
SET = "pilot"                # pilot | shifts | stereo | all | paper-pilot | paper
ACTION = "run"               # run | report (only rebuild the tables from finished jobs, never starts ORCA)

ORCA_PATH = r"C:\ORCA_6.1.1\orca.exe"
WORKING_DIR = r"F:\ORCA\smiles2nmr_benchmark"
MAX_PARALLEL_JOBS = 4        # serial ORCA jobs side by side; MAX_PARALLEL_JOBS x MAXCORE below ~75 % of the RAM
MAXCORE = 3000               # MB per job

# Conformer search. DELTA50 molecules are small and nearly all rigid, so RDKit is enough. "goat" is the other
# choice; it needs xtb in the ORCA folder (otool_xtb.exe) and takes much longer on the stereochemistry set.
CONFORMERS_SHIFTS = "rdkit"
CONFORMERS_STEREO = "rdkit"

GEOMETRY_LEVEL = "r2SCAN-3c"
NMR_LEVELS = ["PBE0 / pcSseg-2", "PBE0 / pcSseg-1", "mPW1PW / 6-311+G(2d,p)"]   # shifts set
# The stereochemistry set uses the first NMR level for DP4 and mPW1PW / 6-31+G(d,p) for DP4+.

# Settings of the DELTA50 paper (Gaussian 16): B3LYP/6-31G(d) geometry in the gas phase, one conformer, shieldings
# with PCM chloroform. B3LYP/G is Gaussian's B3LYP. ORCA's keyword is wB97X-D3; the paper used wB97X-D.
PAPER_GEOMETRY_LEVEL = "B3LYP/G / 6-31G(d)"
PAPER_NMR_LEVELS = ["PBE0 / cc-pVTZ", "mPW1PW / cc-pVTZ", "wB97X-D3 / def2-SVP"]
# ================================================================================ end of settings

import csv
import importlib.util
import json
import sys
import time
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROGRAM = HERE.parent / "smiles2nmr_vscode.py"
PILOT_SHIFTS = ("07-acetone", "16-tetrahydrofuran", "46-toluene")
PILOT_STEREO = ("bornanol",)
NUCLEI = ("H", "C")

# RMSD in ppm from the spreadsheet in the paper's supporting information (one line fitted to all signals;
# unscaled = intercept of that line minus sigma)
PUBLISHED = {
    "PBE0 / cc-pVTZ": {"level": "PBE0/cc-pVTZ", "H": (0.337, 0.109), "C": (4.559, 1.741)},
    "mPW1PW / cc-pVTZ": {"level": "mPW1PW91/cc-pVTZ", "H": (0.326, 0.107), "C": (4.504, 1.721)},
    "wB97X-D3 / def2-SVP": {"level": "wB97X-D/def2-SVP", "C": (1.730, 1.499)},
}


def load_program():
    """A fresh copy of smiles2nmr_vscode.py, so the settings of one set cannot leak into the next."""
    if not PROGRAM.exists():
        raise SystemExit(f"{PROGRAM} not found: keep the benchmark folder next to smiles2nmr_vscode.py")
    spec = importlib.util.spec_from_file_location("smiles2nmr_benchmark_copy", PROGRAM)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def write_csv(path: Path, header: list, rows: list) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


# ================================================================================ shift accuracy
def signal_values(m, values, row, nucleus) -> list:
    """Calculated values for one experimental row: one number, or two in the order of the measured shifts
    (largest shift first). `values` must increase with the chemical shift (delta, or minus sigma)."""
    per_atom = []
    for i in row["atoms"]:
        if nucleus == "C":
            per_atom.append(float(values[i]))
        else:
            per_atom.append([float(values[n.GetIdx()]) for n in m.mol.GetAtomWithIdx(i).GetNeighbors()
                             if n.GetSymbol() == "H"])
    if len(row["shift"]) == 1:
        return [float(np.mean(np.concatenate([np.atleast_1d(v) for v in per_atom])))]
    parts = per_atom if len(per_atom) == 2 else per_atom[0]        # two atoms, or the two H of one =CH2
    if len(parts) != 2:
        raise ValueError(f"{m.name}: two shifts need two positions, found {len(parts)}")
    return sorted((float(np.mean(p)) for p in parts), reverse=True)


def stats(err) -> tuple:
    e = np.asarray(err, float)
    return float(np.mean(np.abs(e))), float(np.sqrt(np.mean(e ** 2))), float(np.max(np.abs(e)))


def leave_one_molecule_out(x, exp, molecule) -> np.ndarray:
    """Scaled shifts: exp = a + b * x fitted on all other molecules, applied to the molecule left out."""
    x, exp, molecule = np.asarray(x, float), np.asarray(exp, float), np.asarray(molecule)
    out = np.full(len(x), np.nan)
    for name in np.unique(molecule):
        test = molecule == name
        if (~test).sum() >= 3 and np.ptp(x[~test]) > 0:
            b, a = np.polyfit(x[~test], exp[~test], 1)
            out[test] = a + b * x[test]
    return out


def evaluate_shifts(prog, data, results, mols, out: Path, paper: bool = False) -> None:
    by_name = {d["name"]: d for d in data}
    signals = {}                                       # level -> nucleus -> rows
    for name, r in results.items():
        m = mols[name]
        d = by_name[name.split("/")[0]]
        rows = signals.setdefault(m.level, {n: [] for n in NUCLEI})
        for nuc in NUCLEI:
            for row in d[nuc]:
                delta = signal_values(m, r["delta"], row, nuc)
                sigma = [-v for v in signal_values(m, -np.asarray(r["sigma"]), row, nuc)]
                for e, dl, sg in zip(row["shift"], delta, sigma):
                    rows[nuc].append([d["name"], " ".join(map(str, row["atoms"])), e, sg, dl])
    table, sig_rows, per_mol, one_fit = [], [], [], {}
    for level, by_nuc in signals.items():
        for nuc, rows in by_nuc.items():
            if not rows:
                continue
            mol = [r[0] for r in rows]
            exp = np.array([r[2] for r in rows])
            sigma = np.array([r[3] for r in rows])
            tms = np.array([r[4] for r in rows])
            loo = leave_one_molecule_out(sigma, exp, mol)
            n_mol = len(set(mol))
            for kind, calc in (("TMS", tms), ("scaled, leave one molecule out", loo)):
                if np.isnan(calc).any():
                    continue
                table.append([level, kind, nuc, n_mol, len(rows)] + [round(v, 3) for v in stats(calc - exp)])
            if len(rows) >= 3 and np.ptp(exp) > 0:      # the usual form: sigma = intercept + slope * delta(exp)
                slope, icpt = np.polyfit(exp, sigma, 1)
                r2 = np.corrcoef(exp, sigma)[0, 1] ** 2
                table.append([level, f"fit on all: slope {slope:.4f}, intercept {icpt:.3f}, R2 {r2:.5f}", nuc,
                              n_mol, len(rows), "", "", ""])
                for kind, calc in (("unscaled, intercept as reference", icpt - sigma),
                                   ("scaled, one fit to all", (sigma - icpt) / slope)):
                    st = stats(calc - exp)
                    table.append([level, kind, nuc, n_mol, len(rows)] + [round(v, 3) for v in st])
                    one_fit.setdefault((level, nuc), [n_mol, len(rows)]).append(st[1])
            for r, l in zip(rows, loo):
                sig_rows.append([level, nuc] + r[:3] + [round(r[3], 3), round(r[4], 3), round(r[4] - r[2], 3),
                                                        "" if np.isnan(l) else round(l, 3),
                                                        "" if np.isnan(l) else round(l - r[2], 3)])
            for name in sorted(set(mol)):
                k = np.array([x == name for x in mol])
                per_mol.append([level, nuc, name, int(k.sum())] + [round(v, 3) for v in stats(tms[k] - exp[k])] +
                               (["", "", ""] if np.isnan(loo[k]).any() else
                                [round(v, 3) for v in stats(loo[k] - exp[k])]))
    write_csv(out / "shifts_table.csv", ["level", "shifts", "nucleus", "molecules", "signals", "MAE", "RMSD", "max"],
              table)
    write_csv(out / "shifts_signals.csv", ["level", "nucleus", "molecule", "atoms", "exp", "sigma", "calc_TMS",
                                           "err_TMS", "calc_scaled", "err_scaled"], sig_rows)
    write_csv(out / "shifts_per_molecule.csv", ["level", "nucleus", "molecule", "signals", "MAE_TMS", "RMSD_TMS",
                                                "max_TMS", "MAE_scaled", "RMSD_scaled", "max_scaled"], per_mol)
    prog.log(f"\nDELTA50: {len({n.split('/')[0] for n in results})} of {len(data)} molecules finished\n"
             f"{'level':<44}{'shifts':<34}{'nuc':<5}{'n':>4}{'MAE':>9}{'RMSD':>9}{'max':>9}")
    for t in table:
        if t[5] != "":
            prog.log(f"{t[0]:<44}{t[1]:<34}{t[2]:<5}{t[4]:>4}{t[5]:>9.3f}{t[6]:>9.3f}{t[7]:>9.3f}")
    if paper:
        compare_with_paper(prog, one_fit, out)


def compare_with_paper(prog, one_fit, out: Path) -> None:
    """Our RMSDs next to the published ones, both from one line fitted to all signals."""
    published = {prog.level_slug(k): v for k, v in PUBLISHED.items()}
    rows = []
    for (level, nuc), (n_mol, n_sig, unscaled, scaled) in one_fit.items():
        ref = published.get(level.split(" // ")[-1])
        if ref and nuc in ref:
            rows.append([level, ref["level"], nuc, n_mol, n_sig, round(unscaled, 3), ref[nuc][0], round(scaled, 3),
                         ref[nuc][1]])
    write_csv(out / "paper_comparison.csv", ["level", "level_in_paper", "nucleus", "molecules", "signals",
                                             "RMSD_unscaled", "RMSD_unscaled_paper", "RMSD_scaled",
                                             "RMSD_scaled_paper"], rows)
    if any(r[3] < 50 for r in rows):
        prog.log("\nThe published values are for all 50 molecules, so compare them only when all 50 are finished.")
    prog.log(f"\n{'level in the paper':<22}{'nuc':<5}{'n':>4}{'unscaled RMSD':>15}{'paper':>8}"
             f"{'scaled RMSD':>13}{'paper':>8}")
    for r in rows:
        prog.log(f"{r[1]:<22}{r[2]:<5}{r[4]:>4}{r[5]:>15.3f}{r[6]:>8.3f}{r[7]:>13.3f}{r[8]:>8.3f}")


# ================================================================================ stereochemistry
def experimental_sheet(prog, cands, compound) -> dict:
    """The measured shifts under the row names that smiles2nmr uses in experimental_input.xlsx."""
    sets = prog.skeleton_groups(cands)
    if len(sets) != 1:
        raise ValueError("the candidates of one case must have the same bonding and atom order")
    out = {}
    for row in prog.exp_rows(sets[0]):
        carbons = row["atoms"] if row["nucleus"] == "C" else \
            sorted({n.GetIdx() for h in row["atoms"] for n in sets[0][0].mol.GetAtomWithIdx(h).GetNeighbors()})
        vals = [compound["exp"][row["nucleus"]].get(str(i)) for i in carbons]
        vals = [v if isinstance(v, list) else [v] for v in vals if v is not None]
        if not vals:
            continue
        flat = [x for v in vals for x in v]
        if row["nparts"] == 1:
            value = float(np.mean(flat))
        elif row["nucleus"] == "C" or len(row["atoms"]) == 3 * len(carbons):     # two CH3 on one carbon: a/b
            if len(flat) != 2:
                raise ValueError(f"{compound['compound']}: {row['label']} needs two shifts")
            value = sorted(flat)[row["part"]]
        elif all(len(v) == 2 for v in vals):                                    # the two H of a CH2: a/b
            value = float(np.mean([sorted(v)[row["part"]] for v in vals]))
        elif row["part"] == 0:                       # one shift for a CH2: compared with the CH2 mean
            value = float(np.mean(flat))
        else:
            continue
        out[("exp", row["key"])] = value
    return out


def rank_compound(prog, cfg, cands, results, tms_dp4, compound) -> dict:
    """DP4+ (extra NMR level) and DP4 (main NMR level) from the ranking code of smiles2nmr itself."""
    sheet = experimental_sheet(prog, cands, compound)
    ranked = {"DP4+": prog.dp4plus_rank(cfg, cands, results, tms_dp4, sheet, "exp")}
    before = [m.cfg["dp4plus"] for m in cands]
    try:
        for m in cands:                              # without its DP4+ level the program ranks with DP4
            m.cfg["dp4plus"] = dict(m.cfg["dp4plus"], enabled=False)
        ranked["DP4"] = prog.dp4plus_rank(cfg, cands, results, tms_dp4, sheet, "exp")
    finally:
        for m, dp in zip(cands, before):
            m.cfg["dp4plus"] = dp
    if ranked["DP4+"]["method"] != "DP4+":
        raise ValueError("no DP4+ values (reference or NMR jobs missing)")
    return ranked


def evaluate_stereo(prog, cfg, cases, results, mols, refs, out: Path) -> None:
    summary, detail, signals = [], [], []
    for case in cases:
        names = list(case["candidates"])
        missing = [n for n in names if n not in results]
        if missing:
            prog.log(f"  {case['case']}: not ranked yet, waiting for {', '.join(missing)}")
            continue
        cands = [mols[n] for n in names]
        tms = prog.tms_dp4_sigma(refs, cands[0].solvent)
        for comp in case["compounds"]:
            ranked = rank_compound(prog, cfg, cands, results, tms, comp)
            for method, rk in ranked.items():
                true = names.index(comp["true"])
                line = [case["case"], comp["compound"], len(names), rk["n"]["C"], rk["n"]["H"], method]
                for key in ("H", "C", "all"):
                    p = rk["probs"].get(key)
                    line += ["", ""] if p is None else [round(p[true], 2), int(np.argmax(p) == true)]
                line.append(names[int(np.argmax(rk["probs"]["all"]))])
                summary.append(line)
                for k, c in enumerate(rk["cands"]):
                    detail.append([case["case"], comp["compound"], method, c["name"], int(k == true)] +
                                  [round(rk["probs"][q][k], 4) if q in rk["probs"] else "" for q in ("H", "C", "all")]
                                  + [round(c[t][n], 3) if n in c[t] else "" for n in NUCLEI for t in ("mae", "cmae")])
                    signals += [[comp["compound"], method, c["name"], s["label"], s["nuc"], round(s["exp"], 3),
                                 round(s["calc"], 3), round(s["err"], 3), round(s["serr"], 3)] for s in c["signals"]]
    write_csv(out / "stereo_table.csv", ["case", "compound", "candidates", "n_C", "n_H", "method", "P_true_H",
                                         "correct_H", "P_true_C", "correct_C", "P_true_all", "correct_all",
                                         "first_choice"], summary)
    write_csv(out / "stereo_candidates.csv", ["case", "compound", "method", "candidate", "is_true", "P_H", "P_C",
                                              "P_all", "MAE_H", "CMAE_H", "MAE_C", "CMAE_C"], detail)
    write_csv(out / "stereo_signals.csv", ["compound", "method", "candidate", "signal", "nucleus", "exp", "calc",
                                           "err", "err_scaled"], signals)
    if not summary:
        return
    prog.log(f"\n{'compound':<42}{'cand.':>6}  {'method':<7}{'P(true) H':>10}{'C':>8}{'H+C':>8}  first choice")
    for s in summary:
        f = lambda v: f"{v:.1f}" if v != "" else "-"
        prog.log(f"{s[1]:<42}{s[2]:>6}  {s[5]:<7}{f(s[6]):>10}{f(s[8]):>8}{f(s[10]):>8}  {s[12]}"
                 + ("" if s[11] else "   (wrong)"))
    for method in ("DP4", "DP4+"):
        rows = [s for s in summary if s[5] == method]
        guess = sum(1 / s[2] for s in rows)
        prog.log(f"{method}: {sum(s[11] for s in rows)} of {len(rows)} compounds correct with H+C "
                 f"(guessing: {guess:.1f} on average)")


# ================================================================================ running
def job_times(prog, wd: Path) -> list:
    rows = []
    for out in sorted(wd.rglob("*.out")):
        if out.name in ("goat.out", "opt.out", "nmr.out") and prog.terminated_normally(out):
            t = prog._orca_minutes(out)
            if t is not None:
                rows.append([out.relative_to(wd).parent.as_posix(), out.stem, round(t, 2)])
    return rows


def use_paper_settings(prog) -> None:
    """Geometry in the gas phase and shieldings in chloroform, for the molecules and for TMS alike."""
    opt_input = prog.opt_input
    prog.opt_input = lambda cfg, *a, **k: opt_input(dict(cfg, solvent=None), *a, **k)

    def split_level(text: str):                          # "B3LYP/G / 6-31G(d)": the method has a slash of its own
        method, _, basis = text.partition(" / ")
        return method.strip(), basis.strip()

    prog.split_level = split_level
    prog.OPT = dict(prog.OPT, window=0.0)                # only the conformer of lowest free energy
    prog.NMR = dict(prog.NMR, keywords=prog.NMR["keywords"] + " DEFGRID3")      # the paper used an ultrafine grid


def run_set(kind: str, pilot: bool) -> int:
    prog = load_program()
    paper = kind == "paper"
    if paper:
        use_paper_settings(prog)
    geometry_level = PAPER_GEOMETRY_LEVEL if paper else GEOMETRY_LEVEL
    nmr_levels = PAPER_NMR_LEVELS if paper else NMR_LEVELS
    wd = Path(WORKING_DIR) / kind
    prog.ACTION = ACTION
    prog.PRESET = None
    prog.ORCA_PATH, prog.WORKING_DIR = ORCA_PATH, str(wd)
    prog.MAX_PARALLEL_JOBS, prog.MAXCORE = MAX_PARALLEL_JOBS, MAXCORE
    prog.SOLVENT, prog.SOLVATION, prog.SOLVENT_XTB = "chloroform", "cpcm", None
    prog.EXPERIMENTAL_CSV = None
    prog.REFERENCE = dict(prog.REFERENCE, scaling={}, auto_scaling=False)     # the tables start from TMS shifts
    prog.EXCEL_EXPORT = prog.PDF_REPORT = False
    prog.SPECTRA = {"enabled": False}
    prog.MEASURED_SPECTRA = {}
    prog.PROPERTIES = dict(prog.PROPERTIES, ir=False, raman=False, uv_ecd=False, orbitals=False, esp_map=False)
    prog.CLIENT_REPORT = {"enabled": False}
    prog.COUPLINGS = dict(prog.COUPLINGS, enabled=False)
    prog.CONFORMERS = dict(prog.CONFORMERS, method=CONFORMERS_STEREO if kind == "stereo" else CONFORMERS_SHIFTS)
    method, basis = prog.split_level(geometry_level)
    prog.OPT = dict(prog.OPT, method=method, basis=basis, aux=prog.level_aux(basis))
    method, basis = prog.split_level(nmr_levels[0])
    prog.NMR = dict(prog.NMR, method=method, basis=basis, aux=prog.level_aux(basis), nuclei=["H", "C"])
    data = json.loads((HERE / "data" / ("stereo.json" if kind == "stereo" else "delta50.json"))
                      .read_text(encoding="utf-8"))
    if kind != "stereo":
        todo = [d for d in data["molecules"] if not pilot or d["name"] in PILOT_SHIFTS]
        prog.MOLECULES = {d["name"]: {"smiles": d["smiles"], "solvent": "chloroform"} for d in todo}
        prog.LEVELS = {"opt": [geometry_level], "nmr": list(nmr_levels), "force": True}
        prog.DP4PLUS = dict(prog.DP4PLUS, enabled=False)
    else:
        todo = [c for c in data["cases"] if not pilot or c["case"] in PILOT_STEREO]
        prog.MOLECULES = {n: {"smiles": s, "solvent": "chloroform"} for c in todo for n, s in c["candidates"].items()}
        prog.LEVELS = {"opt": [], "nmr": []}
        prog.DP4PLUS = dict(prog.DP4PLUS, enabled=True, nmr_level="mPW1PW / 6-31+G(d,p)", nuclei="H+C")

    # smiles2nmr would compare all molecules of a run with each other; here each case is compared on its own
    prog.write_combined = lambda *a, **k: None

    def evaluate(cfg, results, mols, refs):
        if kind != "stereo":
            evaluate_shifts(prog, todo, results, mols, wd, paper)
        else:
            evaluate_stereo(prog, cfg, todo, results, mols, refs, wd)

    prog.dp4plus_and_report = evaluate

    # The three NMR levels share one list of conformers (selected.csv). Read it again if another level is just
    # rewriting it, otherwise that level would see an empty list and stop.
    read_kept = prog.Molecule._kept

    def kept(self):
        for _ in range(20):
            rows = read_kept(self)
            if rows:
                return rows
            time.sleep(0.2)
        return rows

    prog.Molecule._kept = kept
    code = prog.main()
    if wd.exists():
        times = job_times(prog, wd)
        write_csv(wd / "job_times.csv", ["job", "type", "minutes"], times)
        for t in ("goat", "opt", "nmr"):
            v = [r[2] for r in times if r[1] == t]
            if v:
                print(f"{t:<5} {len(v):>4} finished jobs, {np.mean(v):.1f} min each on average, {sum(v) / 60:.1f} h "
                      f"in total")
    return code


def pack(paper: bool) -> None:
    wd = Path(WORKING_DIR)
    target = wd / ("benchmark_results_paper.zip" if paper else "benchmark_results.zip")
    files = [f for kind in (("paper",) if paper else ("shifts", "stereo")) for f in
             list((wd / kind).glob("*.csv")) + list((wd / kind).glob("run_report.md")) +
             sorted((wd / kind).rglob("results/shifts.csv")) + sorted((wd / kind).rglob("results/conformers.csv"))]
    if not files:
        return
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as z:
        for f in files:
            z.write(f, f.relative_to(wd).as_posix())
        z.write(Path(__file__), "run_benchmark_used.py")
    print(f"\nResults packed: {target}")


def main() -> int:
    plan = {"pilot": ["shifts", "stereo"], "all": ["shifts", "stereo"], "shifts": ["shifts"], "stereo": ["stereo"],
            "paper": ["paper"], "paper-pilot": ["paper"]}
    if SET not in plan:
        print(f"SET must be one of {', '.join(plan)}, not {SET!r}")
        return 1
    code = 0
    for kind in plan[SET]:
        print(f"\n######## {kind} ########")
        code = run_set(kind, SET in ("pilot", "paper-pilot")) or code
    pack(SET in ("paper", "paper-pilot"))
    return code


if __name__ == "__main__":
    sys.exit(main())
