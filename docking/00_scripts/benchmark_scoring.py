import importlib.util, json, os, subprocess, sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from targets import TARGETS, TARGET_ORDER, EXHAUSTIVENESS, NUM_MODES, SEEDS
spec=importlib.util.spec_from_file_location("an",os.path.join(HERE,"04_analyze.py"))
AN=importlib.util.module_from_spec(spec); spec.loader.exec_module(AN)
ROOT=os.path.dirname(HERE); BOX=json.load(open(os.path.join(ROOT,"02_receptors","box.json")))
VINA=os.path.join(ROOT,"bin","vina.exe"); TMP=os.path.join(ROOT,"05_results","scoring_benchmark")
os.makedirs(TMP,exist_ok=True)
out={}
for sf in ("vina","vinardo"):
    for key in TARGET_ORDER:
        code=TARGETS[key]["ref_ligand"][0]; b=BOX[key]
        rows=[]
        for seed in SEEDS:
            o=os.path.join(TMP,f"{sf}_{key}_s{seed}.pdbqt")
            if not os.path.exists(o):
                subprocess.run([VINA,"--receptor",os.path.join(ROOT,"02_receptors",f"{key}_rigid.pdbqt"),
                  "--ligand",os.path.join(ROOT,"03_ligands","pdbqt",f"REF_{code}.pdbqt"),
                  "--scoring",sf,
                  "--center_x",str(b["center"][0]),"--center_y",str(b["center"][1]),"--center_z",str(b["center"][2]),
                  "--size_x",str(b["size"][0]),"--size_y",str(b["size"][1]),"--size_z",str(b["size"][2]),
                  "--exhaustiveness",str(EXHAUSTIVENESS),"--num_modes",str(NUM_MODES),"--seed",str(seed),
                  "--out",o],capture_output=True,text=True)
            ref=AN.crystal_ligand(key); mol,affs=AN.poses_from_pdbqt(o)
            r=[AN.best_rmsd(AN.pose_at(mol,i),ref) for i in range(mol.GetNumConformers())]
            r=[x for x in r if x is not None]
            rows.append((r[0],min(r),affs[0]))
        top=sum(x[0] for x in rows)/len(rows); best=sum(x[1] for x in rows)/len(rows)
        aff=sum(x[2] for x in rows)/len(rows)
        out[(sf,key)]=(top,best,aff)
        print(f"{sf:8s} {key:14s} top {top:5.2f}  best9 {best:5.2f}  aff {aff:7.2f}",flush=True)
for sf in ("vina","vinardo"):
    tops=[out[(sf,k)][0] for k in TARGET_ORDER]; bests=[out[(sf,k)][1] for k in TARGET_ORDER]
    print(f"== {sf}: mean top {sum(tops)/6:.2f} A, top<=2A {sum(1 for t in tops if t<=2)}/6, "
          f"mean best9 {sum(bests)/6:.2f} A, best9<=2A {sum(1 for t in bests if t<=2)}/6")

summary = {}
for sf in ("vina", "vinardo"):
    tops = [out[(sf, k)][0] for k in TARGET_ORDER]; bests = [out[(sf, k)][1] for k in TARGET_ORDER]
    summary[sf] = dict(n=6, mean_top=round(sum(tops) / 6, 3), top_under2=sum(1 for t in tops if t <= 2),
                       mean_best9=round(sum(bests) / 6, 3), best9_under2=sum(1 for t in bests if t <= 2),
                       per_target={k: [round(v, 3) for v in out[(sf, k)]] for k in TARGET_ORDER})
json.dump(summary, open(os.path.join(ROOT, "05_results", "scoring_benchmark.json"), "w"), indent=2)
