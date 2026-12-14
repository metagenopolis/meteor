import pandas as pd

# 1. Abondance des gènes dans l'échantillon
genes_abund = pd.read_csv("genes_decompresse.tsv", sep="\t")
# Garder seulement les gènes réellement détectés
genes_abund = genes_abund[genes_abund["value"] > 0]

# 2. Gène -> KO
kegg = pd.read_feather("/home/ubuntu/data/cloud4sams/homo_sapiens_gut_catalogue/hs_10_4_gut/database/hs_10_4_gut_kegg_116.feather")

# 3. Gène -> MSP
msp_genes = pd.read_feather("/home/ubuntu/data/cloud4sams/homo_sapiens_gut_catalogue/hs_10_4_gut/database/hs_10_4_gut_1990MSPs.feather")

# Jointure : gènes détectés + leur KO + leur MSP
merged = genes_abund.merge(kegg[["gene_id", "annotation"]], on="gene_id", how="inner")
merged = merged.merge(msp_genes[["gene_id", "msp_name"]], on="gene_id", how="inner")

# Redondance fonctionnelle : nb d'espèces (MSP) distinctes par KO
redondance = merged.groupby("annotation")["msp_name"].nunique().sort_values(ascending=False)
redondance = redondance.reset_index()
redondance.columns = ["ko", "nb_especes_distinctes"]

redondance.to_csv("redondance_fonctionnelle.tsv", sep="\t", index=False)
print(f"{len(redondance)} KO analysés")
print(redondance.head(20))
