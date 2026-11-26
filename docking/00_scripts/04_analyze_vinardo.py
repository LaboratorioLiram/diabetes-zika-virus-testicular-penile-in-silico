import csv
import json
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from statistics import mean, stdev

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, TARGET_ORDER, PANEL, SEEDS

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REC = os.path.join(ROOT, "02_receptors")
LIGD = os.path.join(ROOT, "03_ligands")
DOCK = os.path.join(ROOT, "04_docking_vinardo")
RES = os.path.join(ROOT, "05_results_vinardo")

SMILES = json.load(open(os.path.join(LIGD, "smiles.json")))


def generic_graph(mol):
    rw = Chem.RWMol(Chem.RemoveHs(mol, sanitize=False))
    for atom in rw.GetAtoms():
        atom.SetFormalCharge(0)
        atom.SetIsAromatic(False)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for bond in rw.GetBonds():
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)
        bond.SetStereo(Chem.BondStereo.STEREONONE)
    m = rw.GetMol()
    m.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(m)
    return m


def poses_from_pdbqt(path):
    from meeko import PDBQTMolecule, RDKitMolCreate
    pm = PDBQTMolecule.from_file(path, skip_typing=True)
    mols = [m for m in RDKitMolCreate.from_pdbqt_mol(pm) if m is not None]
    if not mols:
        return None, []
    return mols[0], list(pm._pose_data["free_energies"])


def pose_at(mol, idx):
    out = Chem.Mol(mol)
    out.RemoveAllConformers()
    out.AddConformer(mol.GetConformer(idx), assignId=True)
    return out


def crystal_ligand(key):
    cfg = TARGETS[key]
    code = cfg["ref_ligand"][0]
    pdb = os.path.join(REC, f"{key}_refligand.pdb")
    raw = Chem.MolFromPDBFile(pdb, removeHs=True, sanitize=False)
    if raw is None:
        raise RuntimeError(f"cannot read {pdb}")
    template = Chem.MolFromSmiles(SMILES[f"REF_{code}"]["smiles_input"])
    try:
        fixed = AllChem.AssignBondOrdersFromTemplate(template, raw)
    except Exception:
        Chem.SanitizeMol(raw, Chem.SanitizeFlags.SANITIZE_ALL ^
                         Chem.SanitizeFlags.SANITIZE_PROPERTIES)
        fixed = raw
    return fixed


def best_rmsd(probe, ref):
    p, r = generic_graph(probe), generic_graph(ref)
    if p.GetNumAtoms() != r.GetNumAtoms():
        return None
    try:
        return rdMolAlign.CalcRMS(p, r)
    except Exception:
        return None


def parse_log_modes(path):
    modes, started = [], False
    for line in open(path):
        if line.strip().startswith("-----+"):
            started = True
            continue
        if started:
            parts = line.split()
            if len(parts) == 4 and parts[0].isdigit():
                modes.append(float(parts[1]))
            elif modes:
                break
    return modes


def redock_validation():
    rows = []
    for key in TARGET_ORDER:
        cfg = TARGETS[key]
        code = cfg["ref_ligand"][0]
        try:
            ref = crystal_ligand(key)
        except Exception as exc:
            print(f"  {key}: crystal ligand unreadable ({exc})")
            continue
        for seed in SEEDS:
            stem = os.path.join(DOCK, key, f"REF_{code}_s{seed}")
            if not os.path.exists(stem + ".pdbqt"):
                continue
            mol, affs = poses_from_pdbqt(stem + ".pdbqt")
            if mol is None:
                continue
            rmsds = [best_rmsd(pose_at(mol, i), ref)
                     for i in range(mol.GetNumConformers())]
            valid = [(i, r) for i, r in enumerate(rmsds) if r is not None]
            if not valid:
                print(f"  {key} s{seed}: RMSD could not be computed")
                continue
            top_rmsd = rmsds[0]
            bi, br = min(valid, key=lambda t: t[1])
            rows.append(dict(
                target=key, pdb=cfg["pdb"], ligand=f"REF_{code}",
                ligand_name=cfg["ref_ligand_name"], seed=seed,
                top_affinity=affs[0] if affs else None,
                top_rmsd=round(top_rmsd, 3) if top_rmsd is not None else None,
                best_mode=bi + 1, best_rmsd=round(br, 3),
                best_mode_affinity=affs[bi] if bi < len(affs) else None,
                n_modes=mol.GetNumConformers()))
    return rows


def panel_summary():
    roles = {d: r for d, _q, r in PANEL}
    rows = []
    for key in TARGET_ORDER:
        cfg = TARGETS[key]
        for disp, _q, role in PANEL:
            best, tops = [], []
            for seed in SEEDS:
                log = os.path.join(DOCK, key, f"{disp}_s{seed}.log")
                if not os.path.exists(log):
                    continue
                modes = parse_log_modes(log)
                if modes:
                    best.append(min(modes))
                    tops.append(modes[0])
            if not best:
                continue
            lig = SMILES.get(disp, {})
            ha = lig.get("heavy_atoms") or 1
            rows.append(dict(
                target=key, pdb=cfg["pdb"], axis=cfg["axis"], ligand=disp,
                role=role, n_seeds=len(best),
                affinity_mean=round(mean(best), 3),
                affinity_sd=round(stdev(best), 3) if len(best) > 1 else 0.0,
                affinity_min=round(min(best), 3),
                affinity_max=round(max(best), 3),
                heavy_atoms=ha,
                ligand_efficiency=round(-mean(best) / ha, 4),
                mw=lig.get("mw"), logp=lig.get("logp"),
                torsions=lig.get("torsions"), charge=lig.get("charge")))
    for key in TARGET_ORDER:
        sub = sorted([r for r in rows if r["target"] == key],
                     key=lambda r: r["affinity_mean"])
        for i, r in enumerate(sub, 1):
            r["rank_in_target"] = i
    return rows


def patch_openbabel_inchi():
    from openbabel import pybel
    if getattr(pybel.Molecule.write, "_inchi_patched", False):
        return
    original = pybel.Molecule.write

    def write(self, format="smi", filename=None, overwrite=False, opt=None):
        if format in ("inchi", "inchikey") and format not in pybel.outformats:
            return ""
        return original(self, format, filename, overwrite, opt)

    write._inchi_patched = True
    pybel.Molecule.write = write


def write_complex(key, pose_mol, out_pdb):
    mol = Chem.AddHs(pose_mol, addCoords=True)
    counts = defaultdict(int)
    for atom in mol.GetAtoms():
        sym = atom.GetSymbol()
        counts[sym] += 1
        label = f"{sym}{counts[sym]}"
        name = (f" {label}" if len(sym) == 1 else label)[:4].ljust(4)
        info = Chem.AtomPDBResidueInfo()
        info.SetName(name)
        info.SetResidueName("LIG")
        info.SetResidueNumber(901)
        info.SetChainId("X")
        info.SetIsHeteroAtom(True)
        info.SetOccupancy(1.0)
        info.SetTempFactor(0.0)
        atom.SetMonomerInfo(info)
    lig_block = Chem.MolToPDBBlock(mol, flavor=4)

    with open(out_pdb, "w") as fh:
        for line in open(os.path.join(REC, f"{key}_clean.pdb")):
            if line.startswith(("ATOM", "HETATM")):
                fh.write(line if line.endswith("\n") else line + "\n")
        for line in lig_block.splitlines():
            if line.startswith(("ATOM", "HETATM", "CONECT")):
                fh.write(line + "\n")
        fh.write("END\n")


def interaction_profile():
    try:
        patch_openbabel_inchi()
        from plip.structure.preparation import PDBComplex
    except Exception as exc:
        print(f"  PLIP unavailable ({exc}); skipping interaction profiling")
        return []
    rows = []
    tmpdir = tempfile.mkdtemp(prefix="plip_")
    pairs = [(k, d) for k in TARGET_ORDER for d, _q, _r in PANEL]
    pairs += [(k, f"REF_{TARGETS[k]['ref_ligand'][0]}") for k in TARGET_ORDER]
    for key, lig in pairs:
        src = os.path.join(DOCK, key, f"{lig}_s{SEEDS[0]}.pdbqt")
        if not os.path.exists(src):
            continue
        try:
            mol, _affs = poses_from_pdbqt(src)
            if mol is None:
                continue
            cpx_pdb = os.path.join(tmpdir, f"{key}_{lig}.pdb")
            write_complex(key, pose_at(mol, 0), cpx_pdb)
            cpx = PDBComplex()
            cpx.load_pdb(cpx_pdb)
            cpx.analyze()
            for sid, site in cpx.interaction_sets.items():
                if "LIG" not in sid:
                    continue
                kinds = defaultdict(list)
                for hb in site.hbonds_pdon + site.hbonds_ldon:
                    kinds["hbond"].append(f"{hb.restype}{hb.resnr}")
                for hc in site.hydrophobic_contacts:
                    kinds["hydrophobic"].append(f"{hc.restype}{hc.resnr}")
                for ps in site.pistacking:
                    kinds["pi_stacking"].append(f"{ps.restype}{ps.resnr}")
                for pc in site.pication_laro + site.pication_paro:
                    kinds["pi_cation"].append(f"{pc.restype}{pc.resnr}")
                for sb in site.saltbridge_lneg + site.saltbridge_pneg:
                    kinds["salt_bridge"].append(f"{sb.restype}{sb.resnr}")
                for hal in site.halogen_bonds:
                    kinds["halogen"].append(f"{hal.restype}{hal.resnr}")
                for mc in site.metal_complexes:
                    kinds["metal"].append(f"{mc.restype}{mc.resnr}")
                rows.append(dict(
                    target=key, ligand=lig,
                    n_hbond=len(kinds["hbond"]),
                    n_hydrophobic=len(kinds["hydrophobic"]),
                    n_pi_stacking=len(kinds["pi_stacking"]),
                    n_pi_cation=len(kinds["pi_cation"]),
                    n_salt_bridge=len(kinds["salt_bridge"]),
                    n_halogen=len(kinds["halogen"]),
                    n_metal=len(kinds["metal"]),
                    total=sum(len(v) for v in kinds.values()),
                    hbond_residues=";".join(sorted(set(kinds["hbond"]))),
                    hydrophobic_residues=";".join(sorted(set(kinds["hydrophobic"]))),
                    other_residues=";".join(sorted(set(
                        kinds["pi_stacking"] + kinds["pi_cation"] +
                        kinds["salt_bridge"] + kinds["metal"])))))
        except Exception as exc:
            print(f"  PLIP {key}/{lig}: {exc}")
    return rows


def dump(rows, name):
    if not rows:
        print(f"  (no rows for {name})")
        return
    path = os.path.join(RES, name)
    keys = list(rows[0].keys())
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"  wrote {name} ({len(rows)} rows)")


def main():
    print("redocking validation ...")
    rd = redock_validation()
    dump(rd, "redock_validation.csv")
    for key in TARGET_ORDER:
        sub = [r for r in rd if r["target"] == key]
        if sub:
            print(f"  {key:14s} top-pose RMSD "
                  f"{mean([r['top_rmsd'] for r in sub if r['top_rmsd'] is not None]):.2f} A "
                  f"| best-of-9 {mean([r['best_rmsd'] for r in sub]):.2f} A "
                  f"| affinity {mean([r['top_affinity'] for r in sub]):.2f} kcal/mol")

    print("panel summary ...")
    ps = panel_summary()
    dump(ps, "panel_summary.csv")

    print("interaction profiling ...")
    it = interaction_profile()
    dump(it, "interactions.csv")

    summary = dict(
        n_targets=len(TARGET_ORDER), n_panel=len(PANEL), seeds=SEEDS,
        redock_mean_top_rmsd=round(mean([r["top_rmsd"] for r in rd
                                         if r["top_rmsd"] is not None]), 3) if rd else None,
        redock_pct_under_2A=round(100 * sum(
            1 for r in rd if r["top_rmsd"] is not None and r["top_rmsd"] <= 2.0)
            / max(1, len([r for r in rd if r["top_rmsd"] is not None])), 1) if rd else None,
        max_seed_sd=round(max([r["affinity_sd"] for r in ps]), 3) if ps else None,
        mean_seed_sd=round(mean([r["affinity_sd"] for r in ps]), 3) if ps else None,
    )
    with open(os.path.join(RES, "analysis_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
