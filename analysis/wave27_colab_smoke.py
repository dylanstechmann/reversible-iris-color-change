#!/usr/bin/env python3
"""Bounded Wave27 Colab CPU smoke: pinned install, one conversion, one finite mol check.

Run with `colab --auth adc run analysis/wave27_colab_smoke.py`. The VM auto-releases.
It does not download docking inputs, does not dock, does not read credentials, and
does not write anywhere except the ephemeral VM.
"""
from __future__ import annotations

import argparse
import base64
import json
import os
import subprocess
import sys
import tempfile
import textwrap
from pathlib import Path

REFERENCE_PDBQT_B64 = "UkVNQVJLIFNNSUxFUyBDTjFDKE4pPU5bQ0BdKEMpKGMyY2MoTkMoPU8pYzNjY2MoRiljbjMpY2NjMkYpQ1MxKD1PKT1PClJFTUFSSyBTTUlMRVMgSURYIDggMSA5IDIgMTAgMyAyMSA0IDIyIDUgMjMgNiAyNCA3IDYgOCAyNSA5IDUgMTAgMjYgMTEgMyAxMgpSRU1BUksgU01JTEVTIElEWCAyNyAxMyAyIDE0IDI4IDE1IDQgMTYgNyAxNyAxIDE4IDExIDIxIDEyIDIyIDEzIDIzIDE0IDI1ClJFTUFSSyBTTUlMRVMgSURYIDIwIDI2IDE1IDI3IDE5IDI4IDE2IDI5IDE3IDMwIDE4IDMxClJFTUFSSyBIIFBBUkVOVCA0IDE5IDQgMjAgMTEgMjQKUkVNQVJLIElOREVYIE1BUCAxIDEgMTMgMiAxNCAzIDE1IDQgMTYgNSAxNyA2IDE4IDcgMiA4IDQgOSA4IDEwIDUgMTEgNyAxMgpSRU1BUksgSU5ERVggTUFQIDExIDEzIDYgMTQgMTIgMTUgOSAxNiAzIDE3IDEwIDE4IDM0IDE5IDM1IDIwIDE5IDIxIDI2IDIyClJFTUFSSyBJTkRFWCBNQVAgMjcgMjMgNDIgMjQgMjQgMjUgMjMgMjYgMjUgMjcgMjIgMjggMjAgMjkgMjEgMzAgMjggMzEKUk9PVApBVE9NICAgICAgMSAgQyAgIFVOTCAgICAgMSAgICAgIDE4LjYwMyAgMzkuMTMyICAtOC4zMDAgIDEuMDAgIDAuMDAgICAgKzAuMDE4IEEgCkFUT00gICAgICAyICBDICAgVU5MICAgICAxICAgICAgMTguODQ4ICAzOS43OTEgIC03LjA5OCAgMS4wMCAgMC4wMCAgICArMC4wMzUgQSAKQVRPTSAgICAgIDMgIEMgICBVTkwgICAgIDEgICAgICAyMC4xMzggIDQwLjE5MyAgLTYuNzI5ICAxLjAwICAwLjAwICAgICswLjA0MiBBIApBVE9NICAgICAgNCAgQyAgIFVOTCAgICAgMSAgICAgIDIxLjIzNSAgMzkuOTMyICAtNy41NjYgIDEuMDAgIDAuMDAgICAgKzAuMDI5IEEgCkFUT00gICAgICA1ICBDICAgVU5MICAgICAxICAgICAgMjEuMDU3ICAzOS4yNzIgIC04Ljc4MCAgMS4wMCAgMC4wMCAgICArMC4wNDIgQSAKQVRPTSAgICAgIDYgIEMgICBVTkwgICAgIDEgICAgICAxOS43ODQgIDM4Ljg2NSAgLTkuMTc4ICAxLjAwICAwLjAwICAgICswLjEyOSBBIApBVE9NICAgICAgNyAgRiAgIFVOTCAgICAgMSAgICAgIDE5LjU5NSAgMzguMjMzIC0xMC4zNTYgIDEuMDAgIDAuMDAgICAgLTAuMjA3IEYgCkVORFJPT1QKQlJBTkNIICAgMSAgIDgKQVRPTSAgICAgIDggIEMgICBVTkwgICAgIDEgICAgICAxNy4yMDcgIDM4LjY5NSAgLTguNzMwICAxLjAwICAwLjAwICAgICswLjEwNSBDIApBVE9NICAgICAgOSAgQyAgIFVOTCAgICAgMSAgICAgIDE2Ljg3MCAgMzkuMzc4IC0xMC4wNTAgIDEuMDAgIDAuMDAgICAgKzAuMTk1IEMgCkFUT00gICAgIDEwICBOICAgVU5MICAgICAxICAgICAgMTYuMTgxICAzOS4wMDcgIC03LjczNSAgMS4wMCAgMC4wMCAgICAtMC4yNDAgTkEKQVRPTSAgICAgMTEgIFMgICBVTkwgICAgIDEgICAgICAxNi41NTUgIDQwLjk5MiAgLTkuNzkwICAxLjAwICAwLjAwICAgICswLjIzOSBTIApBVE9NICAgICAxMiAgQyAgIFVOTCAgICAgMSAgICAgIDE1LjcxMyAgNDAuMTY5ICAtNy41MTMgIDEuMDAgIDAuMDAgICAgKzAuMjA1IEMgCkFUT00gICAgIDEzICBPICAgVU5MICAgICAxICAgICAgMTUuNjk5ICA0MS40ODQgLTEwLjg0OSAgMS4wMCAgMC4wMCAgICAtMC4yMDYgT0EKQVRPTSAgICAgMTQgIE4gICBVTkwgICAgIDEgICAgICAxNS44NTAgIDQxLjE4OSAgLTguNDA1ICAxLjAwICAwLjAwICAgIC0wLjI0MyBOIApBVE9NICAgICAxNSAgTyAgIFVOTCAgICAgMSAgICAgIDE3Ljc4NCAgNDEuNzI1ICAtOS44MTUgIDEuMDAgIDAuMDAgICAgLTAuMjA2IE9BCkFUT00gICAgIDE2ICBOICAgVU5MICAgICAxICAgICAgMTUuMDY5ICA0MC4zNTQgIC02LjMzOSAgMS4wMCAgMC4wMCAgICAtMC4zNjkgTiAKQVRPTSAgICAgMTcgIEMgICBVTkwgICAgIDEgICAgICAxNy4yNDAgIDM3LjE5OCAgLTguOTY0ICAxLjAwICAwLjAwICAgICswLjA0NCBDIApBVE9NICAgICAxOCAgQyAgIFVOTCAgICAgMSAgICAgIDE1LjM3OSAgNDIuNTQ0ICAtOC4xMjggIDEuMDAgIDAuMDAgICAgKzAuMTY3IEMgCkFUT00gICAgIDE5ICBIICAgVU5MICAgICAxICAgICAgMTQuOTc0ICAzOS41NzIgIC01LjY3NSAgMS4wMCAgMC4wMCAgICArMC4xNTkgSEQKQVRPTSAgICAgMjAgIEggICBVTkwgICAgIDEgICAgICAxNC42NzMgIDQxLjI3NyAgLTYuMTA4ICAxLjAwICAwLjAwICAgICswLjE1OSBIRApFTkRCUkFOQ0ggICAxICAgOApCUkFOQ0ggICAzICAyMQpBVE9NICAgICAyMSAgTiAgIFVOTCAgICAgMSAgICAgIDIwLjI1NSAgNDAuODMzICAtNS41MzQgIDEuMDAgIDAuMDAgICAgLTAuMzIxIE4gCkFUT00gICAgIDIyICBDICAgVU5MICAgICAxICAgICAgMjEuMzU4ICA0MS4zNjcgIC00Ljk4NiAgMS4wMCAgMC4wMCAgICArMC4yNzQgQyAKQVRPTSAgICAgMjMgIE8gICBVTkwgICAgIDEgICAgICAyMi40OTEgIDQxLjIzMCAgLTUuNDQ0ICAxLjAwICAwLjAwICAgIC0wLjI2NyBPQQpBVE9NICAgICAyNCAgSCAgIFVOTCAgICAgMSAgICAgIDE5LjM5MCAgNDAuOTE4ICAtNC45ODEgIDEuMDAgIDAuMDAgICAgKzAuMTcwIEhECkJSQU5DSCAgMjIgIDI1CkFUT00gICAgIDI1ICBDICAgVU5MICAgICAxICAgICAgMjEuMTY4ICA0Mi4xNTIgIC0zLjcxNiAgMS4wMCAgMC4wMCAgICArMC4xMjggQSAKQVRPTSAgICAgMjYgIE4gICBVTkwgICAgIDEgICAgICAyMC4wNjQgIDQxLjk0MSAgLTIuOTU2ICAxLjAwICAwLjAwICAgIC0wLjI0OCBOQQpBVE9NICAgICAyNyAgQyAgIFVOTCAgICAgMSAgICAgIDIyLjEwOCAgNDMuMDk2ICAtMy4zMTMgIDEuMDAgIDAuMDAgICAgKzAuMDM3IEEgCkFUT00gICAgIDI4ICBDICAgVU5MICAgICAxICAgICAgMTkuODMwICA0Mi42MTEgIC0xLjgxMSAgMS4wMCAgMC4wMCAgICArMC4xNTEgQSAKQVRPTSAgICAgMjkgIEMgICBVTkwgICAgIDEgICAgICAyMS44OTYgIDQzLjc5NSAgLTIuMTIyICAxLjAwICAwLjAwICAgICswLjA0MyBBIApBVE9NICAgICAzMCAgQyAgIFVOTCAgICAgMSAgICAgIDIwLjc0MyAgNDMuNTU4ICAtMS4zNjAgIDEuMDAgIDAuMDAgICAgKzAuMTQxIEEgCkFUT00gICAgIDMxICBGICAgVU5MICAgICAxICAgICAgMjAuNTI0ICA0NC4yMjUgIC0wLjIwMiAgMS4wMCAgMC4wMCAgICAtMC4yMDUgRiAKRU5EQlJBTkNIICAyMiAgMjUKRU5EQlJBTkNIICAgMyAgMjEKVE9SU0RPRiAzCg=="

REQUIREMENTS = """\
# Wave27 Colab CPU requirements. Install with:
#   python -m pip install --no-deps --require-hashes -r analysis/wave27-colab-requirements.txt
# PoseBusters is installed no-deps after the pinned RDKit stack.
numpy==2.5.4 --hash=sha256:fbde6962867ee75b48b0ee29b2b9372ec5d617799dbaf38e82dc0596f2f7738a
pandas==3.1.2 --hash=sha256:fd9db4e343bdea7949c1daa8c532839ebf3ab00176b435b51cd8528af1e3d045
scipy==1.18.1 --hash=sha256:f55fa87b6c612ecd6b058f167c53231b1d14e412efe361d3d6e38b3631c73218
rdkit==2026.9.3 --hash=sha256:1c983ae349d85e1947df9dd66a4406177f9a8515bf0f0752f94b39857e910020
PyYAML==6.0.3 --hash=sha256:ba1cc08a7ccde2d2ec775841541641e4548226580ab850948cbfda66a1befcdc
gemmi==0.7.5 --hash=sha256:217bb9ac9da7c90704026dacfc0a0652a38f4df1e318225d8f35c75f1f8c7ebf
meeko==0.8.0 --hash=sha256:38e73da7f0b11f7f8f0bfb2c481ccd148b8dfb9957522655b5cb0c4f6d68d1d6
posebusters==0.6.5 --hash=sha256:3e0cbca6481079d5ab7d1989a8a8f184dbba27366613c4b515658ea52fb95ea3
vina==1.2.7 --hash=sha256:a6e46560e50e693fb29883b82be8d9a4d74207b4464cfedf2bd5235192f4eb3d
python-dateutil==2.9.0.post0 --hash=sha256:a8b2bc7bffae282281c8140a97d3aa9c14da0b136dfe83f850eea9a5f7470427
six==1.17.0 --hash=sha256:4721f391ed90541fddacab5acf947aa0d3dc7d27b2e1e8eda2be8970586c3274
Pillow==12.1.0 --hash=sha256:a6dfc2af5b082b635af6e08e0d1f9f1c4e04d17d4e2ca0ef96131e85eda6eb17
"""


def ensure_python312_venv() -> Path:
    base = Path(os.environ.get("WAVE27_SMOKE_VENV_DIR") or tempfile.mkdtemp(prefix="wave27-smoke-venv-"))
    base.mkdir(parents=True, exist_ok=True)
    os.chmod(base, 0o700)
    venv = base / "venv"
    py = venv / "bin" / "python"
    if py.is_file():
        return py
    apt_env = {**os.environ, "DEBIAN_FRONTEND": "noninteractive"}
    apt = subprocess.run(["apt-get", "install", "-y", "python3.12-venv"], env=apt_env, capture_output=True, text=True, check=False, timeout=300)
    if apt.returncode != 0:
        subprocess.run(["apt-get", "update", "-qq"], env=apt_env, capture_output=True, text=True, check=False, timeout=180)
        subprocess.run(["apt-get", "install", "-y", "python3.12-venv"], env=apt_env, capture_output=True, text=True, check=False, timeout=300)
    proc = subprocess.run(["/usr/bin/python3.12", "-m", "venv", str(venv)], capture_output=True, text=True, check=False, timeout=300)
    if proc.returncode != 0 or not py.is_file():
        raise SystemExit(f"python3.12 venv creation failed: {proc.stderr[-2000:]}")
    return py


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args(argv)
    if os.environ.get("WAVE27_SMOKE_VENV") != "1":
        py = ensure_python312_venv()
        script = Path(__file__).resolve()
        proc = subprocess.run([str(py), str(script)], env={**os.environ, "WAVE27_SMOKE_VENV": "1"}, check=False, timeout=840)
        return int(proc.returncode)
    smoke_tmp = Path(tempfile.mkdtemp(prefix="wave27-smoke-work-"))
    os.chmod(smoke_tmp, 0o700)
    req = smoke_tmp / "wave27-smoke-requirements.txt"
    req.write_text(REQUIREMENTS, encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, "-m", "pip", "install", "--no-deps", "--require-hashes", "-r", str(req)],
        capture_output=True,
        text=True,
        check=False,
        timeout=600,
    )
    if proc.returncode != 0:
        print(json.dumps({"ok": False, "stage": "install", "stderr": proc.stderr[-3000:]}))
        return 1
    from meeko import PDBQTMolecule, RDKitMolCreate
    from posebusters import PoseBusters
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    pdbqt = smoke_tmp / "wave27-smoke-7D2V_66F.pdbqt"
    pdbqt.write_bytes(base64.b64decode(REFERENCE_PDBQT_B64.encode("ascii")))
    pm = PDBQTMolecule.from_file(str(pdbqt))
    mols = RDKitMolCreate.from_pdbqt_mol(pm)
    if len(mols) != 1:
        raise SystemExit(f"conversion returned {len(mols)} molecules")
    mol = Chem.Mol(mols[0])
    conf = Chem.Conformer(mols[0].GetConformer(0))
    mol.RemoveAllConformers()
    mol.AddConformer(conf, assignId=True)
    df = PoseBusters(config="mol", max_workers=0).bust(mol, full_report=True)
    row = df.iloc[0]
    checks = {
        "bond_lengths": bool(row["bond_lengths"]),
        "bond_angles": bool(row["bond_angles"]),
        "no_internal_clash": bool(row["internal_steric_clash"]),
        "energy_ratio": bool(row["internal_energy"]),
        "energy_ratio_numeric": float(row["energy_ratio"]),
    }
    import math

    finite = math.isfinite(checks["energy_ratio_numeric"])
    result = {
        "ok": bool(all(checks[name] for name in ("bond_lengths", "bond_angles", "no_internal_clash", "energy_ratio")) and finite),
        "stage": "smoke",
        "converted_atoms": int(mol.GetNumAtoms()),
        "converted_heavy_atoms": int(mol.GetNumHeavyAtoms()),
        "checks": checks,
        "finite": finite,
        "versions": {"rdkit": __import__("rdkit").__version__, "posebusters": __import__("posebusters").__version__, "meeko": __import__("meeko").__version__},
    }
    print("WAVE27_SMOKE " + json.dumps(result, sort_keys=True))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
