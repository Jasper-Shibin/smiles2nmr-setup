"""CI only: writes the settings file for a frozen-exe setup test against the stand-in ORCA (tests/fake_orca)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import smiles2nmr_gui as g  # noqa: E402

out, workdir, orca, pipeline = sys.argv[1:5]
mod = g.load_pipeline(Path(pipeline))
s = g.default_settings(mod)
s.update(working_dir=workdir, orca_path=orca, parallel_jobs="2", maxcore="500", _action="selftest",
         _pipeline=pipeline)
Path(out).write_text(json.dumps(s, indent=1), encoding="utf-8")
print("settings written to", out)
