import pandas as pd

modules = pd.read_csv("modules_decompresse.tsv", sep="\t")
kegg_ref = pd.read_csv("kegg_modules_list.tsv", sep="\t", header=None, names=["mod_id", "nom"])

def parse_module_full(path):
    """Extrait id, nom ET référence bibliographique pour chaque module."""
    result = {}
    current_id, current_name, current_ref = None, None, None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(("MF", "MGB")):
                parts = line.split("\t", 1)
                current_id = parts[0]
                current_name = parts[1] if len(parts) > 1 else ""
                current_ref = ""
            elif line.startswith("ref"):
                current_ref = line.split("\t", 1)[1] if "\t" in line else ""
                if current_id:
                    result[current_id] = (current_name, current_ref)
    return result

gmm_full = parse_module_full("41564_2016_BFnmicrobiol201688_MOESM448_ESM.txt")
gbm_full = parse_module_full("41564_2018_337_MOESM3_ESM.txt")

# KEGG : nom seulement (pas de champ "ref" dédié dans la liste rest.kegg.jp/list/module)
kegg_dict = {row.mod_id: (row.nom, "KEGG MODULE database (rest.kegg.jp)") for row in kegg_ref.itertuples()}

all_info = {**kegg_dict, **gmm_full, **gbm_full}

modules["nom"] = modules["mod_id"].map(lambda x: all_info.get(x, (None, None))[0])
modules["reference"] = modules["mod_id"].map(lambda x: all_info.get(x, (None, None))[1])

modules = modules.sort_values("value", ascending=False).reset_index(drop=True)
modules.to_csv("modules_complet_avec_references.tsv", sep="\t", index=False)
print(f"{len(modules)} modules exportés dans modules_complet_avec_references.tsv")
print(modules.head(10))
