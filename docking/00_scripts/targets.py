TARGETS = {
    "PDE5A1": dict(
        pdb="1UDT",
        label="PDE5A1",
        long_name="Phosphodiesterase type 5A1, catalytic domain",
        axis="NO-cGMP-PDE5",
        organism="Homo sapiens",
        resolution=2.30,
        chains=["A"],
        ref_ligand=("VIA", "A", 1000),
        ref_ligand_name="Sildenafil",
        ref_ligand_short="Sildenafil",
        cofactors=[("ZN", "A", 1001), ("MG", "A", 1002)],
    ),
    "eNOS": dict(
        pdb="3NOS",
        label="eNOS",
        long_name="Endothelial nitric oxide synthase, oxygenase domain",
        axis="NO-cGMP-PDE5",
        organism="Homo sapiens",
        resolution=2.40,
        chains=["A"],
        ref_ligand=("HAR", "A", 512),
        ref_ligand_name="N-omega-hydroxy-L-arginine",
        ref_ligand_short="NOHA",
        cofactors=[("HEM", "A", 510), ("H4B", "A", 511)],
    ),
    "CYP11A1": dict(
        pdb="3N9Y",
        label="CYP11A1",
        long_name="Cholesterol side-chain cleavage enzyme (P450scc)",
        axis="Steroidogenesis",
        organism="Homo sapiens",
        resolution=2.10,
        chains=["A"],
        ref_ligand=("CLR", "A", 602),
        ref_ligand_name="Cholesterol",
        ref_ligand_short="Cholesterol",
        cofactors=[("HEM", "A", 601)],
    ),
    "CYP17A1": dict(
        pdb="3RUK",
        label="CYP17A1",
        long_name="Steroid 17-alpha-hydroxylase/17,20-lyase",
        axis="Steroidogenesis",
        organism="Homo sapiens",
        resolution=2.60,
        chains=["A"],
        ref_ligand=("AER", "A", 601),
        ref_ligand_name="Abiraterone",
        ref_ligand_short="Abiraterone",
        cofactors=[("HEM", "A", 600)],
    ),
    "NS2B-NS3pro": dict(
        pdb="5H6V",
        label="NS2B-NS3pro",
        long_name="Zika virus NS2B-NS3 protease",
        axis="ZIKV replication",
        organism="Zika virus",
        resolution=2.42,
        chains=["A", "B"],
        ref_ligand=("7HS", "B", 201),
        ref_ligand_name="Dipeptide inhibitor (compound 7HS)",
        ref_ligand_short="Compound 7HS",
        cofactors=[],
    ),
    "NS5-MTase": dict(
        pdb="5KQR",
        label="NS5-MTase",
        long_name="Zika virus NS5 methyltransferase domain",
        axis="ZIKV replication",
        organism="Zika virus",
        resolution=1.33,
        chains=["A"],
        ref_ligand=("SAM", "A", 301),
        ref_ligand_name="S-adenosyl-L-methionine",
        ref_ligand_short="SAM",
        cofactors=[],
    ),
}

AXIS_ORDER = ["NO-cGMP-PDE5", "Steroidogenesis", "ZIKV replication"]
TARGET_ORDER = ["PDE5A1", "eNOS", "CYP11A1", "CYP17A1", "NS2B-NS3pro", "NS5-MTase"]

REFERENCE_LIGANDS = {
    "VIA": "Sildenafil",
    "HAR": "NOHA",
    "CLR": "Cholesterol",
    "AER": "Abiraterone",
    "7HS": "Cpd-7HS",
    "SAM": "SAM",
}

PANEL = [
    ("Sildenafil", "sildenafil", "PDE5 inhibitor"),
    ("Tadalafil", "tadalafil", "PDE5 inhibitor"),
    ("cGMP", "cyclic GMP", "Endogenous nucleotide"),
    ("L-Arginine", "L-arginine", "NOS substrate"),
    ("NOHA", "N-omega-hydroxy-L-arginine", "NOS intermediate"),
    ("L-NAME", "L-NAME", "NOS inhibitor"),
    ("Cholesterol", "cholesterol", "Steroidogenic substrate"),
    ("Pregnenolone", "pregnenolone", "Steroidogenic intermediate"),
    ("Progesterone", "progesterone", "Steroidogenic intermediate"),
    ("Testosterone", "testosterone", "Steroid hormone"),
    ("Abiraterone", "abiraterone", "CYP17A1 inhibitor"),
    ("SAM", "S-adenosylmethionine", "MTase cofactor"),
    ("Sinefungin", "sinefungin", "MTase inhibitor"),
    ("20-Hydroxyecdysone", "20-hydroxyecdysone", "Phytoecdysteroid"),
    ("Quercetin", "quercetin", "Polyphenol"),
    ("Methylglyoxal", "methylglyoxal", "Glycation metabolite"),
]

ROLE_AXIS = {
    "PDE5 inhibitor": "NO-cGMP-PDE5",
    "Endogenous nucleotide": "NO-cGMP-PDE5",
    "NOS substrate": "NO-cGMP-PDE5",
    "NOS intermediate": "NO-cGMP-PDE5",
    "NOS inhibitor": "NO-cGMP-PDE5",
    "Steroidogenic substrate": "Steroidogenesis",
    "Steroidogenic intermediate": "Steroidogenesis",
    "Steroid hormone": "Steroidogenesis",
    "CYP17A1 inhibitor": "Steroidogenesis",
    "MTase cofactor": "ZIKV replication",
    "MTase inhibitor": "ZIKV replication",
    "Phytoecdysteroid": None,
    "Polyphenol": None,
    "Glycation metabolite": None,
}

ROLE_ORDER = [
    "PDE5 inhibitor",
    "Endogenous nucleotide",
    "NOS substrate",
    "NOS intermediate",
    "NOS inhibitor",
    "Steroidogenic substrate",
    "Steroidogenic intermediate",
    "Steroid hormone",
    "CYP17A1 inhibitor",
    "MTase cofactor",
    "MTase inhibitor",
    "Phytoecdysteroid",
    "Polyphenol",
    "Glycation metabolite",
]

BOX_PADDING = 6.0
BOX_MIN_EDGE = 22.5
EXHAUSTIVENESS = 16
NUM_MODES = 9
ENERGY_RANGE = 3.0
N_REPLICATES = 3
SEEDS = [260805, 191002, 420042]
