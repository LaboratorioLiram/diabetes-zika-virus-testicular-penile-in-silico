import argparse
import csv
import json
import os
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import (TARGETS, TARGET_ORDER, PANEL, REFERENCE_LIGANDS,
                     EXHAUSTIVENESS, NUM_MODES, SEEDS)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VINA = os.path.join(ROOT, "bin", "vina.exe")
REC = os.path.join(ROOT, "02_receptors")
LIG = os.path.join(ROOT, "03_ligands", "pdbqt")
DOCK = os.path.join(ROOT, "04_docking_vinardo")
RES = os.path.join(ROOT, "05_results_vinardo")
os.makedirs(RES, exist_ok=True)

MODE_RE = re.compile(r"^\s*(\d+)\s+(-?\d+\.?\d*)\s+(\d+\.?\d*)\s+(\d+\.?\d*)\s*$")


def jobs():
    out = []
    for key in TARGET_ORDER:
        code = TARGETS[key]["ref_ligand"][0]
        for seed in SEEDS:
            out.append((key, f"REF_{code}", seed, True))
    for key in TARGET_ORDER:
        for disp, _query, _role in PANEL:
            for seed in SEEDS:
                out.append((key, disp, seed, False))
    return out


def run_one(target, ligand, seed, cpu=None):
    box = BOXES[target]
    outdir = os.path.join(DOCK, target)
    os.makedirs(outdir, exist_ok=True)
    out_pdbqt = os.path.join(outdir, f"{ligand}_s{seed}.pdbqt")
    out_log = os.path.join(outdir, f"{ligand}_s{seed}.log")
    if os.path.exists(out_pdbqt) and os.path.getsize(out_pdbqt) > 0 \
            and os.path.exists(out_log):
        with open(out_log) as fh:
            if "mode |" in fh.read():
                return "cached", None
    cmd = [VINA,
           "--receptor", os.path.join(REC, f"{target}_rigid.pdbqt"),
           "--ligand", os.path.join(LIG, f"{ligand}.pdbqt"),
           "--center_x", str(box["center"][0]),
           "--center_y", str(box["center"][1]),
           "--center_z", str(box["center"][2]),
           "--size_x", str(box["size"][0]),
           "--size_y", str(box["size"][1]),
           "--size_z", str(box["size"][2]),
           "--scoring", "vinardo",
           "--exhaustiveness", str(EXHAUSTIVENESS),
           "--num_modes", str(NUM_MODES),
           "--seed", str(seed),
           "--out", out_pdbqt]
    if cpu:
        cmd += ["--cpu", str(cpu)]
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    with open(out_log, "w") as fh:
        fh.write(proc.stdout)
        if proc.stderr:
            fh.write("\n--- stderr ---\n" + proc.stderr)
    if proc.returncode != 0 or not os.path.exists(out_pdbqt):
        return "fail", proc.stderr[-300:]
    return "ok", time.time() - t0


def parse_log(path):
    modes = []
    started = False
    for line in open(path):
        if line.strip().startswith("-----+"):
            started = True
            continue
        if started:
            m = MODE_RE.match(line)
            if m:
                modes.append((int(m.group(1)), float(m.group(2)),
                              float(m.group(3)), float(m.group(4))))
            elif modes:
                break
    return modes


def main(only_targets=None, cpu=None):
    all_jobs = jobs()
    queue = [j for j in all_jobs if not only_targets or j[0] in only_targets]
    print(f"{len(queue)} of {len(all_jobs)} docking runs in this process "
          f"(exhaustiveness {EXHAUSTIVENESS}, seeds {SEEDS})")
    done = fails = cached = 0
    t_start = time.time()
    for i, (target, ligand, seed, is_redock) in enumerate(queue, 1):
        status, info = run_one(target, ligand, seed, cpu)
        if status == "cached":
            cached += 1
        elif status == "ok":
            done += 1
        else:
            fails += 1
            print(f"  FAIL {target}/{ligand}/s{seed}: {info}")
        if i % 20 == 0 or i == len(queue):
            el = time.time() - t_start
            rate = (done or 1) / max(el, 1e-9)
            left = (len(queue) - i) / rate / 60 if done else 0
            print(f"  [{i}/{len(queue)}] new {done} cached {cached} "
                  f"fail {fails}  elapsed {el/60:.1f} min  eta {left:.0f} min",
                  flush=True)

    rows = []
    for target, ligand, seed, is_redock in all_jobs:
        log = os.path.join(DOCK, target, f"{ligand}_s{seed}.log")
        if not os.path.exists(log):
            continue
        for mode, aff, lb, ub in parse_log(log):
            rows.append(dict(target=target, pdb=TARGETS[target]["pdb"],
                             axis=TARGETS[target]["axis"], ligand=ligand,
                             seed=seed, experiment="redock" if is_redock
                             else "panel", mode=mode, affinity=aff,
                             rmsd_lb=lb, rmsd_ub=ub))
    out_csv = os.path.join(RES, "raw_scores.csv")
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\n{len(rows)} poses written to {out_csv}")
    print(f"runs: {done} new, {cached} cached, {fails} failed, "
          f"{(time.time()-t_start)/60:.1f} min")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", nargs="+", default=None, choices=TARGET_ORDER)
    ap.add_argument("--cpu", type=int, default=None)
    a = ap.parse_args()
    BOXES = json.load(open(os.path.join(REC, "box.json")))
    main(a.targets, a.cpu)
