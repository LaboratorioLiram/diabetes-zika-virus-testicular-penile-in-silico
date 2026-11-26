import json
import os
import subprocess
import sys

import gemmi

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, BOX_PADDING, BOX_MIN_EDGE

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "01_raw_pdb")
OUT = os.path.join(ROOT, "02_receptors")
os.makedirs(OUT, exist_ok=True)

JUNK = {"HOH", "GOL", "EDO", "PO4", "SO4", "CL", "NA", "K", "ACT", "MES",
        "TRS", "DMS", "PEG", "MPD", "IMD", "FMT", "NO3", "BME", "CAC"}


def extract_reference_ligand(st, spec):
    resname, chain_id, seqid = spec
    out = gemmi.Structure()
    out.spacegroup_hm = st.spacegroup_hm
    out.cell = st.cell
    model = gemmi.Model("1")
    chain = gemmi.Chain(chain_id)
    found = None
    for res in st[0][chain_id]:
        if res.name == resname and res.seqid.num == seqid:
            found = res
            break
    if found is None:
        raise RuntimeError(f"reference ligand {spec} not found")
    chain.add_residue(found)
    model.add_chain(chain)
    out.add_model(model)
    return out, found


def box_from_residue(res, padding=BOX_PADDING, min_edge=BOX_MIN_EDGE):
    xs = [a.pos.x for a in res]
    ys = [a.pos.y for a in res]
    zs = [a.pos.z for a in res]
    centre = [round((min(v) + max(v)) / 2.0, 3) for v in (xs, ys, zs)]
    size = [round(max(max(v) - min(v) + 2 * padding, min_edge), 3)
            for v in (xs, ys, zs)]
    return centre, size


def main():
    boxes = {}
    for key, cfg in TARGETS.items():
        src = os.path.join(RAW, f"{cfg['pdb']}.pdb")
        st = gemmi.read_structure(src)
        st.setup_entities()
        st.remove_alternative_conformations()
        st.remove_hydrogens()

        ref_struct, ref_res = extract_reference_ligand(st, cfg["ref_ligand"])
        ref_path = os.path.join(OUT, f"{key}_refligand.pdb")
        ref_struct.write_pdb(ref_path)
        centre, size = box_from_residue(ref_res)
        boxes[key] = dict(center=centre, size=size,
                          ref_ligand=cfg["ref_ligand"],
                          ref_ligand_name=cfg["ref_ligand_name"])

        keep_cof = {(c[0], c[1], c[2]) for c in cfg["cofactors"]}
        model = st[0]
        for chain_name in [ch.name for ch in model]:
            if chain_name not in cfg["chains"]:
                model.remove_chain(chain_name)
        for chain in model:
            drop = []
            for i, res in enumerate(chain):
                info = gemmi.find_tabulated_residue(res.name)
                is_aa = info is not None and info.is_amino_acid()
                if is_aa:
                    continue
                if (res.name, chain.name, res.seqid.num) in keep_cof:
                    continue
                drop.append(i)
            for i in reversed(drop):
                del chain[i]
        st.setup_entities()

        raw_clean = os.path.join(OUT, f"{key}_raw.pdb")
        st.write_pdb(raw_clean)

        clean = os.path.join(OUT, f"{key}_clean.pdb")
        fix_receptor(raw_clean, clean, [c[0] for c in cfg["cofactors"]])

        pdbqt = os.path.join(OUT, f"{key}_rigid.pdbqt")
        write_receptor_pdbqt(clean, pdbqt)
        n_atoms = sum(1 for l in open(pdbqt) if l.startswith(("ATOM", "HETATM")))
        print(f"{key:14s} {cfg['pdb']}  box centre {centre}  size {size}  "
              f"{n_atoms} receptor atoms")

    with open(os.path.join(OUT, "box.json"), "w") as fh:
        json.dump(boxes, fh, indent=2)


def fix_receptor(src, dst, cofactor_names):
    from pdbfixer import PDBFixer
    from openmm.app import PDBFile

    cof_lines = [l for l in open(src)
                 if l.startswith("HETATM") and l[17:20].strip() in cofactor_names]
    prot_only = src.replace("_raw.pdb", "_protonly.pdb")
    with open(prot_only, "w") as fh:
        for l in open(src):
            if l.startswith("HETATM") and l[17:20].strip() in cofactor_names:
                continue
            fh.write(l)

    fixer = PDBFixer(filename=prot_only)
    fixer.findMissingResidues()
    keys = sorted(fixer.missingResidues.keys())
    chains = list(fixer.topology.chains())
    for key in keys:
        chain = chains[key[0]]
        if key[1] == 0 or key[1] == len(list(chain.residues())):
            del fixer.missingResidues[key]
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(pH=7.4)

    tmp = dst + ".tmp"
    with open(tmp, "w") as fh:
        PDBFile.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)

    with open(dst, "w") as fh:
        for l in open(tmp):
            if l.startswith("END") or l.startswith("CONECT"):
                continue
            fh.write(l)
        for l in cof_lines:
            fh.write(l)
        fh.write("END\n")
    os.remove(tmp)


def write_receptor_pdbqt(pdb_path, pdbqt_path):
    cmd = ["mk_prepare_receptor.exe", "-i", pdb_path, "-o",
           pdbqt_path[:-6], "-p", "--allow_bad_res", "--default_altloc", "A"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if os.path.exists(pdbqt_path) and os.path.getsize(pdbqt_path) > 0:
        return "meeko"
    proc2 = subprocess.run(
        ["obabel", pdb_path, "-opdbqt", "-O", pdbqt_path, "-xr", "-p", "7.4"],
        capture_output=True, text=True)
    if not (os.path.exists(pdbqt_path) and os.path.getsize(pdbqt_path) > 0):
        raise RuntimeError(f"receptor PDBQT failed for {pdb_path}\n"
                           f"meeko: {proc.stderr[-800:]}\nobabel: {proc2.stderr[-800:]}")
    return "obabel"


if __name__ == "__main__":
    main()
