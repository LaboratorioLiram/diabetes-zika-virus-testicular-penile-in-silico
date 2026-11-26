import argparse
import json
import os
import subprocess
import sys
import urllib.parse
import urllib.request

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, Crippen

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import PANEL, REFERENCE_LIGANDS

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "03_ligands")

UA = {"User-Agent": "docking-pipeline/1.0"}

PUBCHEM_ALIASES = {
    "cyclic GMP": ["3',5'-cyclic GMP", "guanosine 3',5'-cyclic monophosphate"],
    "L-NAME": ["N(G)-nitro-L-arginine methyl ester", "nitroarginine methyl ester"],
    "N-omega-hydroxy-L-arginine": ["N-hydroxy-L-arginine", "NOHA"],
    "S-adenosylmethionine": ["S-adenosyl-L-methionine"],
    "20-hydroxyecdysone": ["ecdysterone"],
}


def fetch(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode()


def smiles_from_rcsb(code):
    data = json.loads(fetch(
        f"https://data.rcsb.org/rest/v1/core/chemcomp/{code}"))
    for d in data["pdbx_chem_comp_descriptor"]:
        if d["type"] == "SMILES_CANONICAL" and d["program"] == "OpenEye OEToolkits":
            return d["descriptor"], data["chem_comp"]["name"]
    for d in data["pdbx_chem_comp_descriptor"]:
        if d["type"] in ("SMILES_CANONICAL", "SMILES"):
            return d["descriptor"], data["chem_comp"]["name"]
    raise RuntimeError(f"no SMILES for {code}")


def smiles_from_pubchem(name):
    base = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name"
    errors = []
    for alias in [name] + PUBCHEM_ALIASES.get(name, []):
        q = urllib.parse.quote(alias)
        for prop in ("SMILES", "ConnectivitySMILES"):
            try:
                data = json.loads(fetch(f"{base}/{q}/property/{prop}/JSON"))
                rec = data["PropertyTable"]["Properties"][0]
                smi = rec.get("SMILES") or rec.get("ConnectivitySMILES")
                if smi and Chem.MolFromSmiles(smi) is not None:
                    return smi, f"PubChem CID {rec['CID']} ({alias})"
            except Exception as exc:
                errors.append(f"{alias}/{prop}: {exc}")
    raise RuntimeError(f"PubChem lookup failed for {name}: {errors[:2]}")


def protonate(smiles, ph=7.4):
    proc = subprocess.run(
        ["obabel", f"-:{smiles}", "-osmi", "-p", str(ph)],
        capture_output=True, text=True)
    out = proc.stdout.strip().split()
    if out and Chem.MolFromSmiles(out[0]) is not None:
        return out[0]
    return smiles


DEPROTONATE = {
    "L-NAME": ["[NX3+;H1;$(N=C(N)N[N+](=O)[O-])]"],
    "Sildenafil": ["[NX4+;H1;R;$(N1CCN(S(=O)(=O))CC1)]"],
    "REF_VIA": ["[NX4+;H1;R;$(N1CCN(S(=O)(=O))CC1)]"],
}

EXPECTED_CHARGE = {
    "REF_VIA": 0,
    "REF_HAR": +1,
    "REF_CLR": 0,
    "REF_AER": 0,
    "REF_7HS": +2,
    "REF_SAM": +1,
    "Sildenafil": 0,
    "Tadalafil": 0,
    "cGMP": -1,
    "L-Arginine": +1,
    "NOHA": +1,
    "L-NAME": +1,
    "Cholesterol": 0,
    "Pregnenolone": 0,
    "Progesterone": 0,
    "Testosterone": 0,
    "Abiraterone": 0,
    "SAM": +1,
    "Sinefungin": +1,
    "20-Hydroxyecdysone": 0,
    "Quercetin": 0,
    "Methylglyoxal": 0,
}


def fix_protonation(name, smiles):
    patterns = DEPROTONATE.get(name)
    if not patterns:
        return smiles
    mol = Chem.MolFromSmiles(smiles)
    for sma in patterns:
        patt = Chem.MolFromSmarts(sma)
        hits = mol.GetSubstructMatches(patt)
        if len(hits) != 1:
            raise RuntimeError(f"{name}: expected 1 match for {sma} in "
                               f"{smiles}, found {len(hits)}")
        rw = Chem.RWMol(mol)
        atom = rw.GetAtomWithIdx(hits[0][0])
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(atom.GetTotalNumHs() - 1)
        atom.SetNoImplicit(True)
        mol = rw.GetMol()
        Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(mol)


def embed3d(smiles, name):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise RuntimeError(f"unparsable SMILES for {name}: {smiles}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 260805
    params.useSmallRingTorsions = True
    cids = AllChem.EmbedMultipleConfs(mol, numConfs=20, params=params)
    if len(cids) == 0:
        params.useRandomCoords = True
        cids = AllChem.EmbedMultipleConfs(mol, numConfs=20, params=params)
    if len(cids) == 0:
        raise RuntimeError(f"embedding failed for {name}")
    res = AllChem.MMFFOptimizeMoleculeConfs(mol, mmffVariant="MMFF94s",
                                            maxIters=2000)
    best = min(range(len(res)), key=lambda i: res[i][1])
    conf_energy = res[best][1]
    out = Chem.Mol(mol, confId=int(cids[best]))
    out.RemoveAllConformers()
    out.AddConformer(mol.GetConformer(int(cids[best])), assignId=True)
    out.SetProp("_Name", name)
    return out, conf_energy


def descriptors(mol):
    m = Chem.RemoveHs(Chem.Mol(mol))
    return dict(
        formula=Chem.rdMolDescriptors.CalcMolFormula(m),
        mw=round(Descriptors.MolWt(m), 2),
        logp=round(Crippen.MolLogP(m), 2),
        hbd=Descriptors.NumHDonors(m),
        hba=Descriptors.NumHAcceptors(m),
        tpsa=round(Descriptors.TPSA(m), 1),
        rotb=Descriptors.NumRotatableBonds(m),
        heavy_atoms=m.GetNumHeavyAtoms(),
        charge=Chem.GetFormalCharge(m),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="+", metavar="NAME",
                    help="prepare only these ligands; the other entries of "
                         "smiles.json and their pdbqt files are left untouched")
    ap.add_argument("--offline", action="store_true",
                    help="take smiles_input/provenance from the existing "
                         "smiles.json instead of querying RCSB/PubChem")
    ap.add_argument("--out", default=OUT,
                    help="output directory (default: 03_ligands)")
    args = ap.parse_args()
    out_dir = args.out
    for sub in ("sdf", "pdbqt"):
        os.makedirs(os.path.join(out_dir, sub), exist_ok=True)

    prev_path = os.path.join(OUT, "smiles.json")
    previous = json.load(open(prev_path)) if os.path.exists(prev_path) else {}
    out_json = os.path.join(out_dir, "smiles.json")
    if args.only:
        records = dict(json.load(open(out_json))) if os.path.exists(out_json) \
            else dict(previous)
    else:
        records = {}

    jobs = []
    for code, disp in REFERENCE_LIGANDS.items():
        jobs.append((f"REF_{code}", disp, "rcsb", code, "reference"))
    for disp, query, role in PANEL:
        jobs.append((disp, disp, "pubchem", query, role))
    if args.only:
        unknown = set(args.only) - {j[0] for j in jobs}
        if unknown:
            raise SystemExit(f"unknown ligand(s): {sorted(unknown)}")
        jobs = [j for j in jobs if j[0] in args.only]

    for name, disp, source, query, role in jobs:
        try:
            if args.offline:
                old = previous[name]
                smi, prov = old["smiles_input"], old["provenance"]
                chem_name = old.get("chem_name", disp)
            elif source == "rcsb":
                smi, chem_name = smiles_from_rcsb(query)
                prov = f"RCSB chem comp {query}"
            else:
                smi, prov = smiles_from_pubchem(query)
                chem_name = disp
            smi_ob = protonate(smi)
            smi_ph = fix_protonation(name, smi_ob)
            mol, energy = embed3d(smi_ph, name)
            charge = Chem.GetFormalCharge(mol)
            if charge != EXPECTED_CHARGE[name]:
                raise RuntimeError(
                    f"net charge {charge:+d} != expected "
                    f"{EXPECTED_CHARGE[name]:+d} ({smi_ph})")
            sdf = os.path.join(out_dir, "sdf", f"{name}.sdf")
            w = Chem.SDWriter(sdf)
            w.write(mol)
            w.close()
            pdbqt = os.path.join(out_dir, "pdbqt", f"{name}.pdbqt")
            proc = subprocess.run(
                ["mk_prepare_ligand.exe", "-i", sdf, "-o", pdbqt],
                capture_output=True, text=True)
            if not (os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0):
                raise RuntimeError(f"meeko failed: {proc.stderr[-400:]}")
            n_tors = sum(1 for l in open(pdbqt) if l.startswith("BRANCH"))
            rec = dict(display=disp, chem_name=chem_name, role=role,
                       smiles_input=smi, smiles_ph74=smi_ph,
                       provenance=prov, mmff_energy=round(energy, 2),
                       torsions=n_tors, **descriptors(mol))
            if smi_ob != smi_ph:
                rec["protonation_note"] = (
                    f"Open Babel gave {smi_ob}; protonation fixed by hand "
                    f"(see DEPROTONATE)")
            records[name] = rec
            print(f"OK  {name:22s} {rec['formula']:18s} MW {rec['mw']:7.2f} "
                  f"q {rec['charge']:+d}  tors {n_tors:2d}  {prov}")
        except Exception as exc:
            print(f"FAIL {name:22s} {exc}")
            records[name] = dict(display=disp, role=role, error=str(exc))

    with open(out_json, "w") as fh:
        json.dump(records, fh, indent=2)
    ok = sum(1 for r in records.values() if "error" not in r)
    print(f"\n{ok}/{len(records)} ligands prepared")


if __name__ == "__main__":
    main()
