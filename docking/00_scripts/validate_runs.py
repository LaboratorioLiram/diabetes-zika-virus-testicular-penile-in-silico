import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from targets import (TARGETS, TARGET_ORDER, PANEL, SEEDS,
                     NUM_MODES, ENERGY_RANGE)

import importlib.util
_spec = importlib.util.spec_from_file_location(
    "analyze", os.path.join(HERE, "04_analyze.py"))
AN = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(AN)

ROOT = os.path.dirname(HERE)
DOCK = os.path.join(ROOT, "04_docking")
BOX = json.load(open(os.path.join(ROOT, "02_receptors", "box.json")))


def expected_runs():
    for key in TARGET_ORDER:
        code = TARGETS[key]["ref_ligand"][0]
        for seed in SEEDS:
            yield key, f"REF_{code}", seed
    for key in TARGET_ORDER:
        for disp, _q, _r in PANEL:
            for seed in SEEDS:
                yield key, disp, seed


def check(key, ligand, seed):
    stem = os.path.join(DOCK, key, f"{ligand}_s{seed}")
    pdbqt, log = stem + ".pdbqt", stem + ".log"
    if not (os.path.exists(pdbqt) and os.path.exists(log)):
        return "missing", None
    modes = AN.parse_log_modes(log)
    if not modes:
        return "bad-log", (pdbqt, log)
    try:
        mol, affs = AN.poses_from_pdbqt(pdbqt)
    except Exception as exc:
        return f"unparsable ({type(exc).__name__})", (pdbqt, log)
    if mol is None or mol.GetNumConformers() == 0:
        return "no-poses", (pdbqt, log)
    kept = [m for m in modes if m - modes[0] <= ENERGY_RANGE + 1e-6]
    if mol.GetNumConformers() != len(kept):
        return (f"pose/log mismatch ({mol.GetNumConformers()} vs "
                f"{len(kept)} within {ENERGY_RANGE} kcal/mol)"), (pdbqt, log)
    if len(affs) != len(kept) or any(
            abs(a - m) > 0.02 for a, m in zip(affs, kept)):
        return "affinity mismatch", (pdbqt, log)
    centre = np.array(BOX[key]["center"])
    half = np.array(BOX[key]["size"]) / 2.0 + 2.0
    for i in range(mol.GetNumConformers()):
        pos = mol.GetConformer(i).GetPositions()
        if np.any(np.abs(pos - centre) > half):
            return "pose outside box", (pdbqt, log)
    return "ok", None


def main():
    delete = "--delete" in sys.argv
    counts = {}
    bad = []
    for key, ligand, seed in expected_runs():
        status, paths = check(key, ligand, seed)
        counts[status] = counts.get(status, 0) + 1
        if status not in ("ok", "missing"):
            bad.append((key, ligand, seed, status, paths))
    for status, n in sorted(counts.items(), key=lambda kv: -kv[1]):
        print(f"  {status:28s} {n}")
    for key, ligand, seed, status, paths in bad:
        print(f"  BAD {key}/{ligand}/s{seed}: {status}")
        if delete and paths:
            for p in paths:
                if os.path.exists(p):
                    os.remove(p)
    if bad:
        print(f"\n{len(bad)} corrupt run(s)"
              + (" deleted; rerun 03_run_docking.py" if delete
                 else "; rerun with --delete to clear them"))
    else:
        print("\nall present runs are intact")


if __name__ == "__main__":
    main()
