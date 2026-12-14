import pandas as pd

modules = pd.read_csv("modules_decompresse.tsv", sep="\t")

kegg_ref = pd.read_csv("kegg_modules_list.tsv", sep="\t", header=None, names=["mod_id", "nom"])

def parse_module_names(path):
    names = {}
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith(("cpd", "ref", "K", "C", "T", "N", "b", "f", "p", "///")):
                parts = line.strip().split("\t", 1)
                if len(parts) == 2 and (parts[0].startswith("MF") or parts[0].startswith("MGB")):
                    names[parts[0]] = parts[1]
    return names

gmm_names = parse_module_names("41564_2016_BFnmicrobiol201688_MOESM448_ESM.txt")
gbm_names = parse_module_names("41564_2018_337_MOESM3_ESM.txt")

all_names = {**dict(zip(kegg_ref.mod_id, kegg_ref.nom)), **gmm_names, **gbm_names}
modules["nom"] = modules["mod_id"].map(all_names)

modules = modules.sort_values("value", ascending=False)
modules.to_csv("modules_avec_noms_complet.tsv", sep="\t", index=False)
print(modules.head(20))

