# Test de l'outil Meteor — Profilage métagénomique quantitatif

Ce dépôt documente le test du pipeline [Meteor](https://github.com/metagenopolis/meteor) (Metagenopolis) pour le profilage métagénomique quantitatif (taxonomique et fonctionnel) de données de microbiome humain, mené dans le cadre du projet Cloud4SAMS.

## Référence scientifique

**Ghozlane A, Thirion F, Plaza Oñate F, Gauthier F, Le Chatelier E, Annamalé A, Almeida M, Ehrlich SD, Pons N.** *Accurate profiling of microbial communities for shotgun metagenomic sequencing with Meteor2.* Microbiome. 2025;13:227. [doi.org/10.1186/s40168-025-02249-w](https://doi.org/10.1186/s40168-025-02249-w) — Institut Pasteur & INRAE (Metagenopolis, MGP).

**Points clés de la publication, utiles pour situer l'outil :**
- Meteor2 (la version testée dans ce dépôt) couvre actuellement **10 catalogues écosystèmes** : humain (oral, intestinal, peau), poulet (cæcal), et intestinal pour chien, chat, lapin, souris, porc, rat ; au total 63,5 millions de gènes regroupés en 11 653 MSP. Le catalogue `hs_10_4_gut` utilisé dans ce test (10,4 M gènes, 1990 MSP) en est un sous-ensemble spécifique au gut humain.
- **Benchmark taxonomique** : sur des jeux de données simulées, Meteor2 surpasse MetaPhlAn4, mOTUs, sylph, SingleM, Kraken2+Bracken, KMCP et ganon2 avec un net avantage sur la détection des espèces à faible abondance.
- **Benchmark fonctionnel** : Meteor2 surpasse HUMAnN3 (l'outil de référence) en sensibilité/spécificité de détection fonctionnelle, et récupère l'information fonctionnelle sur >99,9 % des paires espèce/échantillon contre 62,5 % pour HUMAnN3.
- **Benchmark souches** : Meteor2 détecte davantage de paires de souches que StrainPhlAn4 (+9,8 % sur données humaines, +19,4 % sur données souris) et qu'inStrain.
- **Performance/ressources** : en mode rapide (« fast mode », catalogue allégé aux gènes signatures ; équivalent à notre catalogue *light*), Meteor2 ne nécessite que 2,3 min pour le profilage taxonomique et 10 min pour le strain profiling sur 10 M paires de reads, avec une empreinte mémoire de seulement 5 Go ; bien en-deçà des ~32 Go nécessaires au catalogue complet observés dans ce test (voir [Points d'attention](#points-dattention--retour-dexpérience)).
- **Seuils de strain profiling confirmés par la publication** (cohérents avec ce qu'on a documenté empiriquement) : le seuil de 97 % d'ANI (*Average Nucleotide Identity*), standard pour définir une sous-espèce, correspond à un taux de mutation de **0,015** ; exactement le seuil `same_subspecies` utilisé par `meteor tree`. Le seuil optimal pour des souches identiques est **1e-04**, avec une sensibilité de 99 % et une spécificité de 98 % sur données humaines.
- **Détails méthodologiques du strain profiling** : `meteor strain` appelle les variants avec **freebayes** en mode haploïde, sans indels (couverture minimale 3, fréquence minimale de l'allèle non-référence 0,1) ; la reconstruction d'une MSP par échantillon nécessite qu'au moins 80 des 100 gènes signatures aient une couverture d'au moins 50 % ; la distance génétique entre deux échantillons n'est calculée que si l'espèce est présente dans au moins 2 échantillons, avec un minimum de 10 sites informatifs.

## Vue d'ensemble du pipeline

![Pipeline Meteor](pipeline_meteor.svg)

Les étapes 1-2 préparent les données ; les étapes 3-8 forment le traitement métagénomique proprement dit. Chaque étape est détaillée avec ses commandes dans la section "Pipeline" plus bas dans ce document.

## Contenu

- `run_pipeline_final.sh` : script d'automatisation du pipeline sans pré-traitement (téléchargement → indexation → mapping → profiling) pour un lot d'échantillons.
- `run_pipeline_filtered.sh` : variante incluant le pré-traitement complet (fastp → KneadData → indexation → mapping → profiling), pour retraiter les échantillons de façon homogène avant le merge.
- `run_pipeline_oral.sh` : traite les mêmes échantillons sur le catalogue oral (`hs_8_4_oral`), en réutilisant les fastq déjà pré-traités pour le gut — voir [Perspective : fusion des catalogues gut et oral](#perspective--fusion-des-catalogues-gut-et-oral).
- `run_merge_and_strain.sh` : enchaîne les étapes finales du pipeline sur l'ensemble du lot : `meteor merge`, puis `meteor strain` en boucle par échantillon, puis `meteor tree` ; voir [Automatisation : merge + strain profiling](#automatisation--merge--strain-profiling-run_merge_and_strainsh).
- `join_modules.py` / `join_modules_complet.py` : jointure des tables de modules métaboliques (KEGG, GMM, GBM) avec leurs noms biologiques et références.
- `join_msp.py` : jointure de la table d'abondance des espèces (MSP) avec leur taxonomie (GTDB).
- `redondance_fonctionnelle.py` / `redondance_avec_noms.py` : calcul de la redondance fonctionnelle (nombre d'espèces distinctes portant chaque fonction KEGG).
- `generate_summary_table.py` : compile un tableau récapitulatif multi-échantillons (mapping + profilage taxonomique) à partir des sorties Meteor ; voir [Tableau récapitulatif multi-échantillons](#tableau-récapitulatif-multi-échantillons).
- `Bilan_Meteor_structure.docx` : bilan détaillé du test (résultats, interprétations, incidents rencontrés).

## Jeu de données

- Projet ENA : [PRJEB6337](https://www.ebi.ac.uk/ena/browser/view/ERP005860)
- 10 échantillons testés : ERR527007, 008, 011, 014, 021, 023, 025, 027, 031, 033
- Catalogue de référence : `hs_10_4_gut` (Homo sapiens, gut, version complète ; nécessaire pour disposer du profilage fonctionnel en plus du taxonomique)

## Prérequis

- Environnement conda avec Meteor installé :
  ```bash
  conda create --name meteor -c conda-forge -c bioconda meteor
  ```
  **Important** : le nom réel de l'environnement dépend de la VM/installation (par exemple `meteor-2.0.21` sur certaines appliances IFB, plutôt que `meteor`). Vérifiez toujours le nom exact avant d'activer :
  ```bash
  conda info --envs
  conda activate meteor-2.0.21   # remplacez par le nom réel affiché ci-dessus
  ```
  Une commande `meteor` qui renvoie `command not found` signifie presque toujours que le mauvais nom d'environnement a été utilisé (ou qu'aucun n'est activé), pas que Meteor est absent.
- Outils de pré-traitement, avec leurs dépendances système : `fastp`, `kneaddata` (avec la base hôte `Homo_sapiens hg39 T2T`), `trimmomatic`, `trf` (voir installation détaillée ci-dessous)
- **RAM recommandée : 64 Go minimum** pour le catalogue complet (voir [Points d'attention](#points-dattention--retour-dexpérience))
- Espace disque : prévoir ~50 Go (catalogue + fastq + sorties intermédiaires)

### Installation des dépendances de pré-traitement

`kneaddata` a plusieurs dépendances externes qui ne sont pas toujours installées avec lui ; à vérifier une par une :

**Définitions**
- **fastp** : outil de contrôle qualité des reads de séquençage. Il élimine les reads de mauvaise qualité, trop courts, ou contenant trop de bases indéterminées (N), et retire les séquences d'adaptateurs de séquençage résiduelles. Génère aussi un rapport (HTML/JSON) synthétisant l'effet du filtrage.
- **KneadData** : outil de déplétion de l'hôte. À partir de reads déjà nettoyés, il retire spécifiquement ceux qui correspondent au génome d'un organisme hôte (ici l'humain), pour ne garder que le signal microbien. En interne, il combine plusieurs sous-outils (Trimmomatic, TRF, Bowtie2) qu'il orchestre automatiquement, d'où ses dépendances externes.
- **Trimmomatic** : outil de découpage (*trimming*) des reads, utilisé en interne par KneadData avant la déplétion elle-même. Il coupe les extrémités de mauvaise qualité et retire les adaptateurs, un peu à la manière de fastp mais avec sa propre logique ; les deux outils se recoupent partiellement dans leur rôle.
- **TRF** (*Tandem Repeats Finder*) : outil de détection des répétitions en tandem (courtes séquences d'ADN répétées consécutivement). KneadData l'utilise pour filtrer ces régions répétitives avant l'alignement contre le génome humain, car elles peuvent fausser la déplétion (alignements ambigus).
- **bowtie2** : outil d'alignement de séquences (*sequence aligner*), utilisé en interne par `meteor mapping` pour comparer chaque read aux gènes du catalogue de référence, et par KneadData pour aligner les reads contre le génome humain (déplétion). C'est lui qui produit concrètement le CRAM et calcule le taux d'alignement ; Meteor ne fait qu'orchestrer son exécution avec les bons paramètres (identité minimale, nombre d'alignements multiples autorisés, etc.).
- **CRAM** : format de fichier compressé utilisé pour stocker le résultat d'un alignement (équivalent compressé du format BAM/SAM, plus ancien) ; c'est-à-dire, pour chaque read, où il s'aligne sur la référence et avec quelle précision. Plutôt que d'enregistrer chaque read en entier, CRAM ne garde que ses **différences** avec la séquence de référence, ce qui le rend nettement plus léger à taille de données égale. C'est le fichier produit par bowtie2 et conservé (optionnellement) par `meteor mapping` via l'option `--ka` ; voir l'étape 4 du pipeline pour son usage concret.
- **MD5 (Message Digest 5)** : algorithme de hachage qui calcule une empreinte unique de 128 bits (affichée sous forme de 32 caractères hexadécimaux) à partir du contenu d'un fichier. Si un seul bit du fichier change, l'empreinte change complètement, ça permet de vérifier qu'un fichier téléchargé est identique bit pour bit à l'original, sans avoir à comparer le fichier entier ni à le réouvrir manuellement. Dans ce pipeline, l'option `-c` de `meteor download` déclenche cette vérification automatiquement après le téléchargement du catalogue, le MD5 calculé localement est comparé à une valeur de référence connue de Meteor, pour détecter toute corruption survenue pendant le transfert réseau.

```bash
# fastp (via apt, ou conda -c bioconda fastp)
sudo apt install fastp -y

# kneaddata (via pip si l'environnement conda est en lecture seule / non modifiable)
pip install kneaddata --user
export PATH="$HOME/.local/bin:$PATH"
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc

# Trimmomatic (dépendance de kneaddata) — le paquet apt n'installe pas d'exécutable nommé
# "trimmomatic" directement exploitable par kneaddata ; il faut indiquer le dossier du .jar
sudo apt install trimmomatic -y
# .jar situé dans /usr/share/java/ — à passer via --trimmomatic /usr/share/java

# trf (Tandem Repeats Finder, autre dépendance de kneaddata)
# La version apt (4.09) peut échouer silencieusement avec kneaddata (aucune sortie produite,
# "Subprocess reported error" sans fichier .dat créé) ; préférer la version bioconda :
conda create -n trf_env -c bioconda trf -y
find /var/lib/miniforge/envs/trf_env -iname "trf*" -type f   # localiser le binaire
# --trf attend un DOSSIER (pas le chemin direct du binaire) :
# --trf /var/lib/miniforge/envs/trf_env/bin
```

Commande kneaddata complète, avec les deux dépendances explicitement indiquées :
```bash
kneaddata --input1 <ech>_1.clean.fastq --input2 <ech>_2.clean.fastq \
  --reference-db <human_genome_index> \
  --trimmomatic /usr/share/java \
  --trf /var/lib/miniforge/envs/trf_env/bin \
  --output <outputdir>
```

## Chemins réels utilisés (VM cloud4sams IFB)

Le TP se déroule sur l'appliance IFB **cloud4sams**, partagée par tout le groupe — pour éviter les erreurs de nommage entre participants, voici la correspondance exacte entre les `<placeholders>` génériques du pipeline et les noms de dossiers réellement utilisés lors de ce test. Tous les chemins sont relatifs à `~/data/cloud4sams` (dossier de travail racine).

| Placeholder générique | Nom réel utilisé | Contenu |
|---|---|---|
| Dossier de travail racine | `~/data/cloud4sams` | Tout le reste en découle |
| `<refdir>` (catalogue gut) | `homo_sapiens_gut_catalogue/hs_10_4_gut` | Catalogue complet, 10,4 M gènes, 1990 MSP |
| `<refdir>` (catalogue oral) | `homo_sapiens_oral_catalogue/hs_8_4_oral` | Catalogue oral (voir [Perspective gut/oral](#perspective--fusion-des-catalogues-gut-et-oral)) |
| Fastq bruts téléchargés | `fastq_batch10` | Un `<ech>_1.fastq.gz`/`_2.fastq.gz` par échantillon, après `gunzip` |
| Fastq et fichiers intermédiaires du pré-traitement | `fastq_batch10_filtered` | Sorties fastp (`*_clean.fastq`), sorties KneadData (`*_hostfree/`), fastq pairés finaux (`*_paired/`) |
| `<human_genome_index>` | `human_genome_index` | Base hôte KneadData (`Homo_sapiens hg39 T2T`, ~3,56 Go) |
| Dossier d'indexation `meteor fastq` (gut, filtré) | `fastq_samples_output_filtered_all` | Un sous-dossier par échantillon, contenant les `*_census_stage_0.json` |
| `<mappingdir>` (gut, filtré) | `mapping_output_filtered_all` | Sorties `meteor mapping --ka --kf` |
| `<profiledir>` (gut, filtré) | `profile_output_filtered_all` | Sorties `meteor profile` |
| `<mergingdir>` | `merging_output_filtered` | Sorties `meteor merge` : `output_msp.tsv`, `output_report.tsv`, etc. |
| `<straindir>` | `strain_output_filtered` | Sorties `meteor strain` : un trio de fichiers par MSP et par échantillon |
| `<treedir>` | `tree_output_filtered` | Sorties `meteor tree` : un trio `.fasta`/`.tsv`/`.tree` par MSP partagée |
| Logs du batch filtré | `logs_filtered` | Un `.log` par échantillon, généré par `run_pipeline_filtered.sh` |
| Environnement conda Meteor | `meteor-2.0.21` | Nom réel sur cette VM (voir [Prérequis](#prérequis) : vérifier avec `conda info --envs`, peut différer ailleurs) |
| Dépendance `trf` (bioconda) | environnement conda `trf_env` | `/var/lib/miniforge/envs/trf_env/bin` |

**Échantillons utilisés dans ce test** (projet ENA [PRJEB6337](https://www.ebi.ac.uk/ena/browser/view/ERP005860)) : `ERR527007, 008, 011, 014, 021, 023, 025, 027, 031, 033`.

**Scripts du dépôt déjà configurés avec ces chemins** : `run_pipeline_final.sh`, `run_pipeline_filtered.sh` et `run_pipeline_oral.sh` utilisent tous directement ces noms réels (variables `BASE`, `FASTQ_DIR`, `MAPPING_DIR`, etc. en tête de script), pas besoin de les adapter pour reproduire ce test sur la même VM.

## Pipeline

Chaque commande ci-dessous utilise des `<placeholders>` : des noms entre chevrons que vous remplacez par un chemin réel, choisi par vous. Un placeholder n'est jamais à deviner : c'est vous qui décidez du dossier/fichier, généralement en le créant (ou en le prévoyant) juste avant de vous en servir. Une fois choisi, le même chemin est réutilisé tel quel dans les commandes suivantes.

### 1. Récupération du catalogue

```bash
mkdir <refdir>
meteor download -i hs_10_4_gut -c -o <refdir>
```
- **`<refdir>`** (*reference directory*) : le dossier où le catalogue téléchargé sera stocké. Comme il n'existe pas encore avant cette étape, on le crée nous-mêmes avec `mkdir` — c'est cette création qui fixe le chemin, pas l'inverse. Exemple utilisé dans ce test : `homo_sapiens_gut_catalogue`. Une fois choisi, **ce même `<refdir>` sera réutilisé tel quel** dans toutes les commandes suivantes qui ont besoin du catalogue (`meteor mapping -r`, `meteor profile -r`, `meteor merge -r`).

### 2. Import des fastq

```bash
meteor fastq -i <fastqdir> -p -o <outputdir>
```
- **`<fastqdir>`** : le dossier qui contient déjà vos fichiers fastq bruts (`_1.fastq`/`_2.fastq`), téléchargés au préalable (par exemple depuis l'ENA). Ce dossier existe donc avant la commande, vous ne le créez pas ici, vous indiquez où vous avez déjà mis vos fichiers.
  - **Comment le retrouver si vous ne vous en souvenez plus** : c'est le dossier où vous avez lancé le téléchargement (`wget ...fastq.gz`), généralement celui où vous étiez placée (`pwd`) au moment de la commande `wget`, ou celui indiqué par un script de téléchargement ENA (`ena-file-download-*.sh`) que vous auriez exécuté. Pour le retrouver par la recherche plutôt que par la mémoire :
    ```bash
    find ~ -iname "*_1.fastq*" 2>/dev/null
    ```
    Le chemin affiché (moins le nom du fichier) est votre `<fastqdir>`. Si plusieurs résultats apparaissent, `ls -la <dossier_trouvé>` permet de vérifier qu'il contient bien la paire `_1`/`_2` de l'échantillon voulu.
- **`<outputdir>`** : le dossier où Meteor va écrire le résultat de l'indexation (les fichiers `*_census_stage_0.json`). Comme pour `<refdir>`, c'est vous qui choisissez ce chemin ; créez-le avant si besoin (`mkdir <outputdir>`). Ce même `<outputdir>` devient ensuite le `-i` (dossier d'entrée) de l'étape mapping.

### 3. (Recommandé) Pré-traitement des reads

Contrôle qualité (fastp) puis déplétion humaine (KneadData), améliore significativement le taux de comptage final (cf. résultats ci-dessous).

```bash
fastp -i <ech>_1.fastq -I <ech>_2.fastq -o <ech>_1.clean.fastq -O <ech>_2.clean.fastq -l 60
kneaddata --input1 <ech>_1.clean.fastq --input2 <ech>_2.clean.fastq \
  --reference-db <human_genome_index> \
  --trimmomatic /usr/share/java --trf /var/lib/miniforge/envs/trf_env/bin \
  --output <outputdir>
```
- **`<ech>`** : le nom de votre échantillon (par exemple `ERR527008`), utilisé comme préfixe pour ses deux fichiers fastq pairés. Ce n'est pas un chemin à créer, juste l'identifiant de l'échantillon que vous traitez.
- **`<ech>_1.clean.fastq` / `<ech>_2.clean.fastq`** : noms de sortie de fastp, que vous choisissez, ce sont ces mêmes fichiers qui deviennent ensuite `--input1`/`--input2` de kneaddata.
- **`<human_genome_index>`** : le dossier contenant l'index bowtie2 du génome humain de référence, téléchargé une seule fois via `kneaddata_database --download human_genome bowtie2 <human_genome_index>` ; donc là aussi, un dossier que vous choisissez et créez lors de ce téléchargement, puis réutilisez à chaque échantillon.
- **`<outputdir>`** (ici, différent de celui de l'étape 2) : dossier de sortie de KneadData ; vous y retrouverez les fichiers pairés nettoyés (`..._paired_1.fastq`/`_2.fastq`) à utiliser ensuite pour `meteor fastq`.

(voir [Installation des dépendances de pré-traitement](#installation-des-dépendances-de-pré-traitement) si `trimmomatic`/`trf` ne sont pas déjà en place)

### 4. Mapping

```bash
meteor mapping -i <fastqdir/sampledir> -r <refdir> -o <mappingdir> --ka --kf -t <threads>
```
- **`<fastqdir/sampledir>`** : **pas** les fastq bruts, c'est le sous-dossier généré par `meteor fastq` à l'étape 2 (celui qui contient les `*_census_stage_0.json`), donc concrètement votre `<outputdir>` de l'étape 2 (ou son sous-dossier par échantillon).
- **`<refdir>`** : exactement le même dossier de catalogue choisi et créé à l'étape 1, on ne le recrée pas, on pointe vers lui.
- **`<mappingdir>`** : le dossier où seront écrits le mapping et les comptages bruts, un nouveau chemin que vous choisissez (créé automatiquement par Meteor s'il n'existe pas).
- **`<threads>`** : un nombre entier (pas un chemin), le nombre de threads CPU à utiliser, à choisir selon les cœurs disponibles sur votre machine (`nproc` pour le vérifier) et la RAM disponible (voir [Points d'attention](#points-dattention--retour-dexpérience) : augmenter les threads n'évite pas un pic mémoire lié à la taille de l'index).
- **`--ka`** (*keep alignments*) : conserve le CRAM brut (voir définition dans le glossaire ci-dessus), le fichier contenant tous les alignements produits par bowtie2, y compris les reads multi-mappés. Sans `--ka`, ce fichier n'est pas conservé après le mapping, utile de le garder pour pouvoir **recompter les gènes avec une autre stratégie** (`-c total`/`-c unique` au lieu de `smart_shared` par défaut) sans refaire tout le mapping depuis zéro (une étape longue, ~1-2h par échantillon avec le catalogue complet).
- **`--kf`** (*keep filtered*) : conserve les **alignements filtrés sur les gènes marqueurs** ; un sous-ensemble du CRAM limité aux gènes signatures utilisés pour identifier chaque espèce (MSP). C'est ce fichier, plus spécifiquement, qui est **indispensable pour l'étape de strain profiling** (`meteor strain`) réalisée plus loin dans le pipeline, sans `--kf` au moment du mapping, il faudrait le refaire pour pouvoir lancer le strain profiling.

**En résumé** : les deux options servent à éviter de refaire le mapping plus tard, `--ka` pour recompter les gènes différemment, `--kf` spécifiquement pour le strain profiling. Elles augmentent l'espace disque utilisé (le CRAM d'un échantillon peut peser plus d'1 Go), mais c'est un compromis raisonnable vu le temps que prend un mapping complet.

### 5. Profilage taxonomique et fonctionnel

```bash
meteor profile -i <mappingdir/sampledir> -o <profiledir> -r <refdir> -n coverage
```
- **`<mappingdir/sampledir>`** : le `<mappingdir>` de l'étape 4 (ou son sous-dossier par échantillon), qui contient désormais les résultats du mapping.
- **`<refdir>`** : toujours le même dossier de catalogue depuis l'étape 1.
- **`<profiledir>`** : nouveau dossier de sortie que vous choisissez, qui contiendra les tables d'abondance (MSP, ARD, DBCAN, modules). **Pas besoin de le créer avec `mkdir` au préalable** ; Meteor le crée automatiquement s'il n'existe pas encore (contrairement à `<refdir>` à l'étape 1, où c'est `mkdir` qui devait précéder `meteor download`). Même chose pour `<mappingdir>` à l'étape 4.

Génère : table d'espèces (MSP), table ARD (résistance antibiotique, MUSTARD), table DBCAN (enzymes glucidiques), table de modules (GMM + GBM + KEGG combinés).

#### Consulter les résultats du profiling (par échantillon)

Les fichiers produits sont compressés en `.xz` ; `xzcat` permet de les lire sans les décompresser sur disque :
```bash
ls <profiledir>/<echantillon>/                                          # lister les tables produites
xzcat <profiledir>/<echantillon>/<echantillon>_msp.tsv.xz | head -20     # abondance des espèces
xzcat <profiledir>/<echantillon>/<echantillon>_modules.tsv.xz | head -20 # modules KEGG+GMM+GBM (identifiants bruts)
xzcat <profiledir>/<echantillon>/<echantillon>_mustard_as_msp_sum.tsv.xz | head -20  # ARD (résistance antibiotique)
xzcat <profiledir>/<echantillon>/<echantillon>_dbcan_as_msp_sum.tsv.xz | head -20    # DBCAN (enzymes glucidiques)
```
Nombre total d'espèces/modules détectés (utile pour une vérification rapide de cohérence) :
```bash
xzcat <profiledir>/<echantillon>/<echantillon>_msp.tsv.xz | wc -l
```

**Point important à ce stade** : à la différence de `output_modules_definition.tsv` généré par `meteor merge` (étape 6), la table `<echantillon>_modules.tsv.xz` produite ici ne contient que des **identifiants bruts** (`M00001`, `MF0028`, `MGB029`...), sans les noms biologiques associés, cette table combine en réalité 3 nomenclatures : `M0000X` (modules KEGG standards), `MF00XX` (GMM, Gut Metabolic Modules), `MGB0XX` (GBM, Gut-Brain Modules). Si vous voulez les noms **avant** tout merge (sur un seul échantillon), procédez à une jointure manuelle avec des sources externes :

**1. Liste complète des modules KEGG** (identifiants `M0000X`) :
```bash
wget -O kegg_modules_list.tsv https://rest.kegg.jp/list/module
```

**2. Fichiers de définition GMM et GBM**, depuis le matériel supplémentaire des publications d'origine, à télécharger sur la page de l'article puis transférer sur la VM (`scp` depuis votre ordinateur, ou `cat > fichier << 'EOF'` en collant le contenu) :
- **GMM** (identifiants `MF00XX`) : Vieira-Silva et al. 2016, *Nature Microbiology* ; supplément `MOESM448`.
- **GBM** (identifiants `MGB0XX`) : Valles-Colomer et al. 2019, *Nature Microbiology* ; supplément `MOESM3`.

**3. Décompresser la table de l'échantillon** :
```bash
xzcat <profiledir>/<echantillon>/<echantillon>_modules.tsv.xz > modules_decompresse.tsv
```

**4. Script de jointure des 3 sources** :
```bash
cat > join_modules.py << 'EOF'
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
modules.to_csv("modules_avec_noms.tsv", sep="\t", index=False)
print(modules.head(20))
EOF
python3 join_modules.py
```

**Limite connue de cette méthode manuelle** : environ 4% des identifiants GMM (`MF0104-MF0133`) restent non résolus, ces sources externes ne les couvrant pas ; **cette limite disparaît après le merge**, `output_modules_definition.tsv` (natif, étape 6) couvrant 100% des identifiants sans source externe. Voir [Consulter les résultats du merge](#consulter-les-résultats-du-merge) pour cette méthode, à privilégier dès que plusieurs échantillons sont disponibles.

### 6. Merging (multi-échantillons)

```bash
meteor merge -i <profiledir> -r <refdir> -o <mergingdir>
```
Avec les chemins réels utilisés sur cette VM (cf. [Chemins réels utilisés](#chemins-réels-utilisés-vm-cloud4sams-ifb)) :
```bash
meteor merge -i profile_output_filtered_all -r homo_sapiens_gut_catalogue/hs_10_4_gut -o merging_output_filtered
```
- **`<profiledir>`** : cette fois le dossier **parent** contenant tous les sous-dossiers d'échantillons déjà profilés à l'étape 5 (pas un seul échantillon, Meteor détecte automatiquement tous ceux présents dedans).
- **`<refdir>`** : toujours le même catalogue.
- **`<mergingdir>`** : nouveau dossier de sortie pour les tables fusionnées (une matrice par type de donnée, un échantillon par colonne).

**Sorties produites** : `output_msp.tsv` (abondance des espèces, colonnes = échantillons), `output_msp_taxonomy.tsv` (taxonomie déjà jointe), `output_modules.tsv` + `output_modules_definition.tsv`, `output_kegg_*`, `output_dbcan_*`, `output_mustard_*`, `output_resfinder_*`/`output_resfinderfg_*`, et surtout **`output_report.tsv`** : un rapport consolidé avec, pour chaque échantillon, l'ensemble des métriques de mapping et de profiling (reads, taux d'alignement, taux de comptage, nombre d'espèces détectées `msp_count`, signal et nombre de gènes par catégorie fonctionnelle). C'est la source à privilégier pour un tableau récapitulatif final, `generate_summary_table.py` reste utile en amont du merge ou pour des colonnes personnalisées non présentes dans ce rapport (ex. l'espèce dominante).

**Point notable** : contrairement au fichier `modules.tsv` produit par `meteor profile` sur un seul échantillon (qui ne contenait que les identifiants bruts, nécessitant une jointure manuelle avec des sources externes : KEGG, GMM, GBM), `output_modules_definition.tsv` fourni par `meteor merge` contient déjà les noms et le type de chaque module. Aucune jointure externe n'est nécessaire à ce stade.

#### Consulter les résultats du merge

Aperçu rapide d'une table (ces fichiers ne sont pas compressés, contrairement aux sorties de `meteor profile`) :
```bash
head -5 <mergingdir>/output_msp.tsv
head -5 <mergingdir>/output_modules.tsv
head -5 <mergingdir>/output_modules_definition.tsv
cat <mergingdir>/output_report.tsv          # rapport complet, une ligne par échantillon
```

Joindre la table de modules fusionnée avec ses noms, et trier par abondance moyenne sur l'ensemble des échantillons :
```bash
python3 -c "
import pandas as pd

modules = pd.read_csv('<mergingdir>/output_modules.tsv', sep='\t')
definitions = pd.read_csv('<mergingdir>/output_modules_definition.tsv', sep='\t')

result = modules.merge(definitions, left_on='mod_id', right_on='id', how='left').drop(columns=['id'])

sample_cols = [c for c in modules.columns if c != 'mod_id']
result['moyenne'] = result[sample_cols].mean(axis=1)
result = result.sort_values('moyenne', ascending=False)

result.to_csv('modules_merged_avec_noms.tsv', sep='\t', index=False)
print('NaN dans name:', result['name'].isna().sum())
print(result[['mod_id', 'name', 'type', 'moyenne']].head(15).to_string(index=False))
"
```
- **`<mergingdir>`** : à remplacer par le dossier choisi à l'étape 6 (ex. `merging_output_filtered`).
- Le script vérifie au passage qu'aucun identifiant n'est resté sans nom (`NaN dans name`), si des NaN apparaissent malgré tout (catalogue différent, version de Meteor plus ancienne), retomber sur la méthode manuelle de jointure décrite plus haut (fichiers KEGG/GMM/GBM).

De la même façon, `output_msp.tsv` (abondance des espèces) peut être directement joint à `output_msp_taxonomy.tsv` (déjà fournie par le merge, pas besoin des fichiers `.feather` du catalogue utilisés lors du test sur un seul échantillon) pour obtenir la composition taxonomique multi-échantillons nommée.

### 7. Strain profiling

```bash
meteor strain -i <mappingdir/sampledir> -o <straindir> -r <refdir>
meteor tree -i <straindir> -o <treedir>
```
- **`<mappingdir/sampledir>`** : contrairement à `meteor merge`, `meteor strain` s'utilise **comme `meteor mapping`**, un échantillon à la fois, pas le dossier parent. Pointer `-i` vers le dossier parent renvoie `No census_stage_1.json file found`.
- **`<straindir>`** : dossier de sortie, réutilisé pour **tous** les échantillons (chacun y crée son propre sous-dossier) ; c'est ce même dossier accumulé qui sert ensuite d'entrée à `meteor tree`.
- **`<refdir>`** : toujours le même catalogue.
- **Dépendance** : `meteor strain` nécessite **freebayes** (outil d'appel de variants), à vérifier/installer séparément si absent.

À partir des alignements filtrés sur gènes marqueurs (`--kf`, conservés à l'étape 4).

#### Qu'est-ce qu'une MSP ?

**MSP** = *Metagenomic Species Pangenome*. C'est l'unité qui représente une « espèce » dans le catalogue Meteor, pas une espèce au sens taxonomique classique établi en laboratoire, mais un groupe de gènes du catalogue qui co-varient ensemble en abondance à travers de nombreux échantillons (ils montent et descendent ensemble), ce qui suggère qu'ils appartiennent au génome d'un même organisme. Cette approche permet de définir des « espèces » directement à partir des données métagénomiques, sans culture en laboratoire ni génome de référence isolé.

Le strain profiling ne peut être calculé que sur les MSP suffisamment couvertes dans l'échantillon (assez de reads sur leurs gènes marqueurs pour distinguer fiablement les vraies mutations des erreurs de séquençage), généralement un sous-ensemble restreint des espèces détectées en profilage (ex. 4 MSP avec fichier de souche sur 119 espèces détectées pour un échantillon donné).

#### Fichiers produits par échantillon dans `<straindir>`

| Fichier | Rôle |
|---|---|
| `msp_XXXX.fasta.xz` (un par MSP couverte) | Séquence consensus de souche reconstruite pour cette espèce dans cet échantillon, comparée ensuite entre échantillons par `meteor tree`. |
| `<echantillon>.vcf.gz` | Variants (mutations) détectés par freebayes, au format standard VCF, matière première de l'analyse de souche. |
| `<echantillon>.vcf.gz.tbi` | Index Tabix du VCF, pour un accès rapide à une région sans le relire en entier. |
| `<echantillon>_census_stage_3.json` | Métadonnées Meteor de cette étape (paramètres, statistiques), sur le même principe que `census_stage_1`/`_2`. |
| `<echantillon>.pickle` | Objet Python sérialisé interne à Meteor, réutilisé par `meteor tree` sans tout recalculer. |

## Automatisation : merge + strain profiling (`run_merge_and_strain.sh`)

**Pourquoi un script séparé** : contrairement au mapping et au profiling (qui se font un échantillon à la fois, adaptés à une boucle), `meteor merge` et `meteor tree` prennent en entrée le **dossier parent** avec tous les échantillons déjà traités, ils n'ont de sens qu'une fois le batch entier terminé. Ce script enchaîne donc les trois étapes finales, dans l'ordre : merging (une commande) → strain profiling (boucle, un échantillon à la fois) → tree (une commande sur l'ensemble accumulé). Mêmes protections que les autres scripts (saut des échantillons déjà traités, log dédié par étape, activation conda automatique).

```bash
tmux attach -t meteor_session   # ou tmux new -s meteor_session si aucune session n'existe
cd <dossier_de_travail>   # ex. ~/data/cloud4sams sur la VM cloud4sams IFB
./run_merge_and_strain.sh                                          # valeurs par defaut
./run_merge_and_strain.sh -s ERR527099,ERR527100                   # echantillons uniquement
./run_merge_and_strain.sh -b ~/data/autre_projet -s ERR527099,ERR527100
./run_merge_and_strain.sh -h                                       # aide
```

**Options disponibles** : `-b BASE` (dossier de travail racine), `-s ECH1,ECH2,...` (liste d'échantillons pour le strain profiling, séparés par des virgules ; le merging, lui, traite automatiquement tous les échantillons déjà profilés présents dans `<profiledir>`, indépendamment de cette liste).

**Contenu du script :**
```bash
#!/bin/bash
set -uo pipefail

source /var/lib/miniforge/etc/profile.d/conda.sh
conda activate meteor-2.0.21

# Valeurs par defaut (identiques aux chemins deja utilises dans ce test)
BASE=/home/ubuntu/data/cloud4sams
SAMPLES=(ERR527007 ERR527008 ERR527011 ERR527014 ERR527021 ERR527023 ERR527025 ERR527027 ERR527031 ERR527033)

usage() {
  echo "Usage: $0 [-b BASE] [-s ECH1,ECH2,...]"
  echo "  -b BASE      Dossier de travail racine (defaut : $BASE)"
  echo "  -s ECH1,...  Liste d'echantillons pour le strain profiling, separes par des virgules"
  echo "               (defaut : ${SAMPLES[*]})"
  echo "  -h           Affiche cette aide"
  exit 1
}

while getopts "b:s:h" opt; do
  case "$opt" in
    b) BASE="$OPTARG" ;;
    s) IFS=',' read -r -a SAMPLES <<< "$OPTARG" ;;
    h) usage ;;
    *) usage ;;
  esac
done

CATALOGUE="$BASE/homo_sapiens_gut_catalogue/hs_10_4_gut"
PROFILE_DIR="$BASE/profile_output_filtered_all"
MAPPING_DIR="$BASE/mapping_output_filtered_all"
MERGING_DIR="$BASE/merging_output_filtered"
STRAIN_DIR="$BASE/strain_output_filtered"
TREE_DIR="$BASE/tree_output_filtered"
LOG_DIR="$BASE/logs_merge_strain"

mkdir -p "$MERGING_DIR" "$STRAIN_DIR" "$TREE_DIR" "$LOG_DIR"

echo "=== Parametres : BASE=$BASE | SAMPLES=${SAMPLES[*]} ==="

# ----- 1. Merging (une seule commande, tous les echantillons deja profiles) -----
LOG_FILE="${LOG_DIR}/merge.log"
echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] Merging ===" | tee -a "$LOG_FILE"
meteor merge -i "$PROFILE_DIR" -r "$CATALOGUE" -o "$MERGING_DIR" >> "$LOG_FILE" 2>&1
if [ $? -ne 0 ]; then
  echo "ERREUR meteor merge — arret du script" | tee -a "$LOG_FILE"
  exit 1
fi
echo "=== Merging termine avec succes ===" | tee -a "$LOG_FILE"

# ----- 2. Strain profiling, un echantillon a la fois -----
for SAMPLE in "${SAMPLES[@]}"; do
  LOG_FILE="${LOG_DIR}/strain_${SAMPLE}.log"

  # Saute l'echantillon s'il a deja ete traite (fichier census_stage_3 present)
  if find "$STRAIN_DIR/$SAMPLE" -iname "*census_stage_3*" 2>/dev/null | grep -q .; then
    echo "=== $SAMPLE deja termine (strain), on passe ===" | tee -a "$LOG_FILE"
    continue
  fi

  echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] $SAMPLE : strain profiling ===" | tee -a "$LOG_FILE"
  meteor strain -i "$MAPPING_DIR/$SAMPLE" -o "$STRAIN_DIR" -r "$CATALOGUE" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then
    echo "ERREUR meteor strain pour $SAMPLE" | tee -a "$LOG_FILE"
    continue
  fi
  echo "=== $SAMPLE termine avec succes (strain) ===" | tee -a "$LOG_FILE"
done

# ----- 3. Tree : une seule commande, sur l'ensemble accumule -----
LOG_FILE="${LOG_DIR}/tree.log"
echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] meteor tree ===" | tee -a "$LOG_FILE"
meteor tree -i "$STRAIN_DIR" -o "$TREE_DIR" >> "$LOG_FILE" 2>&1
if [ $? -ne 0 ]; then
  echo "ERREUR meteor tree" | tee -a "$LOG_FILE"
  exit 1
fi
echo "=== Tree termine avec succes ===" | tee -a "$LOG_FILE"

echo "=== Merging + strain profiling + tree termines pour tous les echantillons ==="
```

## Automatisation (`run_pipeline_final.sh`)

Le script traite une liste d'échantillons (définie dans la variable `SAMPLES` en tête de script ; à adapter selon les échantillons à traiter) de façon séquentielle et robuste :
- Nettoie les résidus d'une tentative précédente avant de retraiter un échantillon.
- Vérifie la mémoire disponible avant chaque mapping (attend si < 15 Go).
- Passe automatiquement à l'échantillon suivant en cas d'erreur, sans bloquer la boucle.
- Reconnaît les échantillons déjà traités avec succès et les saute.

**Ne contient pas d'activation conda automatique**, pensez à activer l'environnement vous-même avant de lancer le script, sinon `meteor: command not found` (voir [Prérequis](#prérequis)) :
```bash
conda activate meteor-2.0.21   # remplacez par le nom réel de votre environnement
tmux new -s meteor_session   # pour survivre à une coupure de connexion
cd <dossier_de_travail>   # ex. ~/data/cloud4sams sur la VM cloud4sams IFB
./run_pipeline_final.sh                                          # valeurs par defaut
./run_pipeline_final.sh -t 6                                     # threads uniquement
./run_pipeline_final.sh -s ERR527099,ERR527100                   # echantillons uniquement
./run_pipeline_final.sh -b ~/data/autre_projet -t 4 -s ERR527099,ERR527100
./run_pipeline_final.sh -h                                       # aide
```

**Options disponibles** : `-b BASE` (dossier de travail racine), `-t THREADS` (nombre de threads pour `meteor mapping`), `-s ECH1,ECH2,...` (liste d'échantillons séparés par des virgules, remplace la liste par défaut). Aucune option n'est obligatoire ; sans argument, le script reprend exactement le comportement d'origine (10 échantillons, 3 threads, `~/data/cloud4sams`).

**Contenu du script :**
```bash
#!/bin/bash
set -uo pipefail

# Valeurs par defaut (identiques au comportement precedent du script)
BASE=/home/ubuntu/data/cloud4sams
THREADS=3
SAMPLES=(ERR527007 ERR527008 ERR527011 ERR527014 ERR527021 ERR527023 ERR527025 ERR527027 ERR527031 ERR527033)

usage() {
  echo "Usage: $0 [-b BASE] [-t THREADS] [-s ECH1,ECH2,...]"
  echo "  -b BASE      Dossier de travail racine (defaut : $BASE)"
  echo "  -t THREADS   Nombre de threads pour meteor mapping (defaut : $THREADS)"
  echo "  -s ECH1,...  Liste d'echantillons a traiter, separes par des virgules"
  echo "               (defaut : ${SAMPLES[*]})"
  echo "  -h           Affiche cette aide"
  exit 1
}

while getopts "b:t:s:h" opt; do
  case "$opt" in
    b) BASE="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    s) IFS=',' read -r -a SAMPLES <<< "$OPTARG" ;;
    h) usage ;;
    *) usage ;;
  esac
done

CATALOGUE="$BASE/homo_sapiens_gut_catalogue/hs_10_4_gut"
FASTQ_DIR="$BASE/fastq_batch10"
FASTQ_INDEX_DIR="$BASE/fastq_samples_output"
MAPPING_DIR="$BASE/mapping_output"
PROFILE_DIR="$BASE/profile_output"
LOG_DIR="$BASE/logs"

mkdir -p "$FASTQ_DIR" "$LOG_DIR"

echo "=== Parametres : BASE=$BASE | THREADS=$THREADS | SAMPLES=${SAMPLES[*]} ==="

for SAMPLE in "${SAMPLES[@]}"; do
  LOG_FILE="${LOG_DIR}/${SAMPLE}.log"

  # Si déjà réussi précédemment, on saute directement
  if find "$MAPPING_DIR/$SAMPLE" -iname "*census_stage_1*" 2>/dev/null | grep -q .; then
    echo "=== $SAMPLE deja termine, on passe ===" | tee -a "$LOG_FILE"
    continue
  fi

  # Nettoyage systematique des residus d'une tentative precedente
  rm -rf "${FASTQ_DIR}/${SAMPLE}_input"
  rm -rf "${FASTQ_INDEX_DIR:?}/${SAMPLE}"
  rm -rf "${MAPPING_DIR:?}/${SAMPLE}"

  echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] $SAMPLE : telechargement ===" | tee -a "$LOG_FILE"
  cd "$FASTQ_DIR" || exit 1
  wget -c -q "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR527/${SAMPLE}/${SAMPLE}_1.fastq.gz" >> "$LOG_FILE" 2>&1
  wget -c -q "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR527/${SAMPLE}/${SAMPLE}_2.fastq.gz" >> "$LOG_FILE" 2>&1

  gunzip -kf "${SAMPLE}_1.fastq.gz" "${SAMPLE}_2.fastq.gz" >> "$LOG_FILE" 2>&1
  mkdir -p "${FASTQ_DIR}/${SAMPLE}_input"
  mv "${SAMPLE}_1.fastq" "${SAMPLE}_2.fastq" "${FASTQ_DIR}/${SAMPLE}_input/"

  echo "=== $SAMPLE : meteor fastq ===" | tee -a "$LOG_FILE"
  meteor fastq -i "${FASTQ_DIR}/${SAMPLE}_input" -p -o "$FASTQ_INDEX_DIR" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR meteor fastq pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  # On attend que la memoire soit disponible avant de lancer le mapping (marge >= 15G)
  while true; do
    AVAIL=$(free -g | awk '/^Mem:/{print $7}')
    if [ "$AVAIL" -ge 15 ]; then break; fi
    echo "Memoire insuffisante ($AVAIL G), attente 60s..." | tee -a "$LOG_FILE"
    sleep 60
  done

  echo "=== $SAMPLE : mapping ===" | tee -a "$LOG_FILE"
  meteor mapping -i "${FASTQ_INDEX_DIR}/${SAMPLE}" -r "$CATALOGUE" -o "$MAPPING_DIR" --ka --kf -t "$THREADS" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR mapping pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  echo "=== $SAMPLE : profiling ===" | tee -a "$LOG_FILE"
  meteor profile -i "${MAPPING_DIR}/${SAMPLE}" -o "$PROFILE_DIR" -r "$CATALOGUE" -n coverage >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR profiling pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] $SAMPLE termine avec succes ===" | tee -a "$LOG_FILE"
done

echo "=== Pipeline termine pour tous les echantillons ==="
```

### Automatisation avec pré-traitement (`run_pipeline_filtered.sh`)

Variante enchaînant, pour chaque échantillon : téléchargement → décompression → fastp → KneadData → isolement des fichiers pairés → `meteor fastq` → attente mémoire disponible → mapping → renommage du dossier de sortie → profiling. Reprend les mêmes protections que `run_pipeline_final.sh` (nettoyage des résidus, saut des échantillons déjà traités, activation conda automatique).

**En résumé, la différence entre les deux scripts** : `run_pipeline_final.sh` = téléchargement → mapping → profiling brut. `run_pipeline_filtered.sh` = téléchargement → **fastp** → **KneadData** → mapping → profiling, avec l'étape de renommage en plus.

```bash
tmux attach -t meteor_session   # ou tmux new -s meteor_session si aucune session n'existe
cd <dossier_de_travail>   # ex. ~/data/cloud4sams sur la VM cloud4sams IFB
./run_pipeline_filtered.sh                                          # valeurs par défaut
./run_pipeline_filtered.sh -t 6                                     # threads uniquement
./run_pipeline_filtered.sh -s ERR527099,ERR527100                   # échantillons uniquement
./run_pipeline_filtered.sh -b ~/data/autre_projet -t 4 -s ERR527099,ERR527100
./run_pipeline_filtered.sh -h                                       # aide
```

**Options disponibles** : `-b BASE` (dossier de travail racine), `-t THREADS` (nombre de threads pour `meteor mapping`), `-s ECH1,ECH2,...` (liste d'échantillons séparés par des virgules, remplace la liste par défaut). Aucune option n'est obligatoire ; sans argument, le script reprend exactement le comportement d'origine (10 échantillons, 3 threads, `~/data/cloud4sams`).

**Contenu du script :**
```bash
#!/bin/bash
set -uo pipefail

source /var/lib/miniforge/etc/profile.d/conda.sh
conda activate meteor-2.0.21
export PATH="$HOME/.local/bin:$PATH"

# Valeurs par defaut (identiques au comportement precedent du script)
BASE=/home/ubuntu/data/cloud4sams
THREADS=3
SAMPLES=(ERR527007 ERR527008 ERR527011 ERR527014 ERR527021 ERR527023 ERR527025 ERR527027 ERR527031 ERR527033)

usage() {
  echo "Usage: $0 [-b BASE] [-t THREADS] [-s ECH1,ECH2,...]"
  echo "  -b BASE      Dossier de travail racine (defaut : $BASE)"
  echo "  -t THREADS   Nombre de threads pour meteor mapping (defaut : $THREADS)"
  echo "  -s ECH1,...  Liste d'echantillons a traiter, separes par des virgules"
  echo "               (defaut : ${SAMPLES[*]})"
  echo "  -h           Affiche cette aide"
  exit 1
}

while getopts "b:t:s:h" opt; do
  case "$opt" in
    b) BASE="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    s) IFS=',' read -r -a SAMPLES <<< "$OPTARG" ;;
    h) usage ;;
    *) usage ;;
  esac
done

CATALOGUE="$BASE/homo_sapiens_gut_catalogue/hs_10_4_gut"
FASTQ_DIR="$BASE/fastq_batch10"
FASTQ_FILTERED_DIR="$BASE/fastq_batch10_filtered"
HUMAN_DB="$BASE/human_genome_index"
FASTQ_INDEX_DIR="$BASE/fastq_samples_output_filtered_all"
MAPPING_DIR="$BASE/mapping_output_filtered_all"
PROFILE_DIR="$BASE/profile_output_filtered_all"
LOG_DIR="$BASE/logs_filtered"

mkdir -p "$FASTQ_FILTERED_DIR" "$FASTQ_INDEX_DIR" "$MAPPING_DIR" "$PROFILE_DIR" "$LOG_DIR"

echo "=== Parametres : BASE=$BASE | THREADS=$THREADS | SAMPLES=${SAMPLES[*]} ==="

for SAMPLE in "${SAMPLES[@]}"; do
  LOG_FILE="${LOG_DIR}/${SAMPLE}.log"

  # Saute l'echantillon s'il a deja un mapping complet
  if find "$MAPPING_DIR/$SAMPLE" -iname "*census_stage_1*" 2>/dev/null | grep -q .; then
    echo "=== $SAMPLE deja termine (filtre), on passe ===" | tee -a "$LOG_FILE"
    continue
  fi

  RAW_1="${FASTQ_DIR}/${SAMPLE}_1.fastq"
  RAW_2="${FASTQ_DIR}/${SAMPLE}_2.fastq"

  # Decompresse si le .gz existe deja mais pas le fastq brut
  if [ ! -f "$RAW_1" ] && [ -f "${FASTQ_DIR}/${SAMPLE}_1.fastq.gz" ]; then
    echo "=== $SAMPLE : decompression ===" | tee -a "$LOG_FILE"
    gunzip -kf "${FASTQ_DIR}/${SAMPLE}_1.fastq.gz" "${FASTQ_DIR}/${SAMPLE}_2.fastq.gz" >> "$LOG_FILE" 2>&1
  fi

  # Telecharge si rien n'est encore present
  if [ ! -f "$RAW_1" ]; then
    echo "=== $SAMPLE : telechargement ===" | tee -a "$LOG_FILE"
    cd "$FASTQ_DIR" || exit 1
    wget -c -q "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR527/${SAMPLE}/${SAMPLE}_1.fastq.gz" >> "$LOG_FILE" 2>&1
    wget -c -q "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR527/${SAMPLE}/${SAMPLE}_2.fastq.gz" >> "$LOG_FILE" 2>&1
    gunzip -kf "${SAMPLE}_1.fastq.gz" "${SAMPLE}_2.fastq.gz" >> "$LOG_FILE" 2>&1
    cd "$BASE" || exit 1
  fi

  echo "=== $SAMPLE : fastp (controle qualite) ===" | tee -a "$LOG_FILE"
  fastp -i "$RAW_1" -I "$RAW_2" \
    -o "${FASTQ_FILTERED_DIR}/${SAMPLE}_1.clean.fastq" -O "${FASTQ_FILTERED_DIR}/${SAMPLE}_2.clean.fastq" \
    -l 60 \
    --json "${FASTQ_FILTERED_DIR}/${SAMPLE}_fastp.json" --html "${FASTQ_FILTERED_DIR}/${SAMPLE}_fastp.html" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR fastp pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  echo "=== $SAMPLE : kneaddata (depletion humaine) ===" | tee -a "$LOG_FILE"
  kneaddata --input1 "${FASTQ_FILTERED_DIR}/${SAMPLE}_1.clean.fastq" --input2 "${FASTQ_FILTERED_DIR}/${SAMPLE}_2.clean.fastq" \
    --reference-db "$HUMAN_DB" --trimmomatic /usr/share/java --trf /var/lib/miniforge/envs/trf_env/bin \
    --output "${FASTQ_FILTERED_DIR}/${SAMPLE}_hostfree" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR kneaddata pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  echo "=== $SAMPLE : verification des fichiers kneaddata ===" | tee -a "$LOG_FILE"
  ls -la "${FASTQ_FILTERED_DIR}/${SAMPLE}_hostfree/" >> "$LOG_FILE" 2>&1

  # Isole les fichiers pairs propres dans un dossier dedie
  PAIRED_DIR="${FASTQ_FILTERED_DIR}/${SAMPLE}_paired"
  mkdir -p "$PAIRED_DIR"
  P1=$(find "${FASTQ_FILTERED_DIR}/${SAMPLE}_hostfree" -iname "*paired_1.fastq" | head -1)
  P2=$(find "${FASTQ_FILTERED_DIR}/${SAMPLE}_hostfree" -iname "*paired_2.fastq" | head -1)
  cp "$P1" "$PAIRED_DIR/${SAMPLE}_1.fastq"
  cp "$P2" "$PAIRED_DIR/${SAMPLE}_2.fastq"

  echo "=== $SAMPLE : meteor fastq ===" | tee -a "$LOG_FILE"
  meteor fastq -i "$PAIRED_DIR" -p -o "$FASTQ_INDEX_DIR" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR meteor fastq pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  INDEX_SUBDIR=$(find "$FASTQ_INDEX_DIR" -maxdepth 1 -iname "*${SAMPLE}*" -type d | head -1)

  # Attend que la memoire disponible soit suffisante avant de lancer le mapping
  while true; do
    AVAIL=$(free -g | awk '/^Mem:/{print $7}')
    if [ "$AVAIL" -ge 15 ]; then break; fi
    echo "Memoire insuffisante ($AVAIL G), attente 60s..." | tee -a "$LOG_FILE"
    sleep 60
  done

  echo "=== $SAMPLE : mapping ===" | tee -a "$LOG_FILE"
  meteor mapping -i "$INDEX_SUBDIR" -r "$CATALOGUE" -o "$MAPPING_DIR" --ka --kf -t "$THREADS" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR mapping pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  # Renomme le dossier de sortie mapping avec le nom simple de l'echantillon
  MAP_SUBDIR=$(find "$MAPPING_DIR" -maxdepth 1 -iname "*${SAMPLE}*" -type d | head -1)
  if [ "$MAP_SUBDIR" != "$MAPPING_DIR/$SAMPLE" ]; then
    mv "$MAP_SUBDIR" "$MAPPING_DIR/$SAMPLE"
  fi

  echo "=== $SAMPLE : profiling ===" | tee -a "$LOG_FILE"
  meteor profile -i "$MAPPING_DIR/$SAMPLE" -o "$PROFILE_DIR" -r "$CATALOGUE" -n coverage >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR profiling pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] $SAMPLE termine avec succes (filtre) ===" | tee -a "$LOG_FILE"
done

echo "=== Pipeline filtre termine pour tous les echantillons ==="
```

## Diagnostic et dépannage — commandes utiles

Cette section rassemble les commandes qui ont permis d'identifier et résoudre les incidents rencontrés pendant ce test.

### Vérifier l'état global d'un batch après exécution
```bash
grep -l "termine avec succes" logs/*.log            # échantillons réussis (run_pipeline_final.sh)
grep -l "termine avec succes (filtre)" logs_filtered/*.log   # échantillons réussis (run_pipeline_filtered.sh)
grep -l "ERREUR" logs/*.log logs_filtered/*.log     # échantillons en échec, à investiguer
ls profile_output/ profile_output_filtered_all/     # confirme la présence de chaque dossier attendu
ls logs_filtered/                                   # liste les échantillons pour lesquels un log existe déjà (démarrés)
ps aux | grep -E "meteor|bowtie2|fastp|kneaddata"   # confirme si le script tourne encore, et sur quel échantillon
```

### Vérifier l'état d'un échantillon en cours de traitement
```bash
tail -f logs/<echantillon>.log          # suivre un log en continu (Ctrl+C pour arrêter le suivi, sans risque)
tail -20 logs/<echantillon>.log         # aperçu ponctuel des dernières lignes
ps aux | grep -E "meteor|bowtie2|fastp|kneaddata"   # processus actifs
free -h                                 # mémoire disponible
du -sh mapping_output/<echantillon>     # confirme qu'un mapping en cours écrit bien des données
```

### Détecter un crash mémoire (OOM)
```bash
sudo dmesg -T | grep -i "killed process" | tail -20
```
Si un process `meteor` apparaît avec un timestamp proche d'un blocage constaté, c'est la cause. Le buffer `dmesg` a une taille limitée : les événements anciens peuvent disparaître.

### Vérifier l'intégrité d'un téléchargement fastq
```bash
gzip -t <echantillon>_1.fastq.gz && echo "OK"
```
Un fichier tronqué (`unexpected end of file`) doit être re-téléchargé, de préférence avec `wget -c` (reprise) plutôt que `wget -nc` (qui ne retélécharge jamais un fichier déjà présent, même incomplet).

### Point d'attention
Contrairement au catalogue (vérifié automatiquement par MD5 via meteor download -c), les fastq bruts ne sont vérifiés ici que par gzip -t (teste que l'archive n'est pas tronquée), pas par comparaison à un vrai MD5 de référence, l'ENA fournit pourtant des sommes de contrôle officielles pour chaque fichier. gzip -t détecte une troncature franche, mais pas une corruption plus subtile laissant le fichier lisible avec un contenu légèrement altéré. 
Vérification manuelle possible :

```bash
md5sum <fichier>
# comparer la sortie à la valeur officielle (ex. fournie par l'ENA pour les fastq, ou par Meteor pour le catalogue)
```

### Retrouver une session tmux perdue / une commande oubliée
```bash
tmux ls                                 # sessions actives
history | grep "meteor mapping"         # historique de la session bash courante
grep "meteor mapping" ~/.bash_history   # historique complet, plus fiable
```
Si `tmux ls` répond `no server running`, la session (et tout ce qu'elle contenait) a été perdue ; généralement suite à un OOM sévère qui a aussi tué le serveur tmux.

### Nettoyer un échantillon avant de le retraiter
En cas d'échec partiel, toujours nettoyer l'ensemble des dossiers liés à l'échantillon avant de relancer (sinon `FileExistsError` sur les symlinks, ou fichiers fantômes NFS `.nfsXXXXXXXX` si le nettoyage est fait alors qu'un process a encore le fichier ouvert) :
```bash
rm -rf <fastq_dir>/<echantillon>_input
rm -rf <fastq_index_dir>/<echantillon>
rm -rf <mapping_dir>/<echantillon>
rm -rf <profile_dir>/<echantillon>
```
Si `rm -rf` échoue avec `Directory not empty` sur un fichier `.nfsXXXXXXXX`, un processus a encore le fichier ouvert :
```bash
fuser <chemin_du_fichier_nfs>
ps -p <PID> -o pid,ppid,cmd,etime      # identifier le processus avant de le tuer
```
Ne jamais tuer un processus sans avoir vérifié sa commande complète (`cat /proc/<PID>/cmdline | tr '\0' ' '`) ; il peut s'agir d'un mapping légitimement en cours plutôt qu'un résidu bloqué.

### Vérifier qu'un script contient bien les modifications attendues
Après une correction de variable ou l'ajout d'une étape, toujours vérifier avant de relancer plutôt que de supposer que ça a pris :
```bash
grep -n "^MAPPING_DIR=\|^PROFILE_DIR=\|^FASTQ_INDEX_DIR=\|^LOG_DIR=" run_pipeline_filtered.sh
grep -n "fastp\|kneaddata" run_pipeline_filtered.sh
bash -n run_pipeline_filtered.sh        # vérifie la syntaxe sans exécuter
```

## Tableau récapitulatif multi-échantillons

Une fois un lot d'échantillons traité (mapping + profiling), `generate_summary_table.py` compile automatiquement, pour chaque échantillon, les indicateurs clés dans un seul tableau :
- **Mapping** (depuis `census_stage_1.json`) : nombre de reads total, reads mappés, taux d'alignement global, reads comptés, taux de comptage final.
- **Profilage taxonomique** (depuis `*_msp.tsv.xz`) : nombre d'espèces détectées (abondance > 0), identifiant et abondance de l'espèce dominante.

```bash
python3 generate_summary_table.py \
  --mapping-dir <mappingdir> \
  --profile-dir <profiledir> \
  --output resultats_resume.tsv
```
- **`<mappingdir>`** / **`<profiledir>`** : les mêmes dossiers utilisés aux étapes 4 et 5 du pipeline (par exemple `mapping_output_filtered_all` / `profile_output_filtered_all`).
- Sans l'option `--samples`, le script détecte automatiquement tous les sous-dossiers présents dans `<mappingdir>` ; pour ne traiter qu'une sélection, ajoutez `--samples ERR527007 ERR527008 ...`.

Le résultat est à la fois affiché dans le terminal et écrit dans le fichier `.tsv` indiqué par `--output`, réutilisable pour le bilan ou une analyse ultérieure (R, pandas, tableur).

**Évolutions prévues** : le script est conçu pour être étendu avec de nouvelles fonctions de lecture au fur et à mesure des étapes suivantes du pipeline ; une fonction `read_merge_stats` une fois le merging réalisé, une fonction `read_strain_stats` une fois le strain profiling réalisé.

## Résultats clés (échantillon ERR527007)

| Indicateur | Sans pré-traitement | Avec pré-traitement (fastp + KneadData) |
|---|---|---|
| Reads en entrée | 18 710 430 | 10 990 698 |
| Taux d'alignement global | 84.49% | 86.78% |
| Taux de comptage final | 45.72% | **82.02%** |

Le pré-traitement quasi double le taux de comptage final exploitable.

**Espèces dominantes détectées** : *Lachnospira eligens_A*, *Bacteroides uniformis*, *Phocaeicola vulgatus*, *Faecalibacterium prausnitzii* — profil cohérent avec un microbiote intestinal en bonne santé.

**Redondance fonctionnelle** : les fonctions les plus redondantes (portées par 230-313 espèces distinctes) sont des gènes de ménage cellulaire universels (traduction, transcription, réparation ADN).

Détails complets, méthodologie et interprétations : voir `Bilan_Meteor_structure.docx`.

## Résultats du lot complet (10 échantillons, pré-traitement appliqué à tous)

Une fois les 10 échantillons (ERR527007, 008, 011, 014, 021, 023, 025, 027, 031, 033) retraités de façon homogène avec le pré-traitement (fastp + KneadData), mapping et profiling (`run_pipeline_filtered.sh`), le tableau récapitulatif (`generate_summary_table.py`) donne :

| Échantillon | Total reads | Taux d'alignement | Taux de comptage final | Espèces détectées | Espèce dominante (abondance) |
|---|---|---|---|---|---|
| ERR527007 | 10 990 700 | 86.78% | 82.02% | 248 | msp_0029 (25.41) |
| ERR527008 | 2 119 220 | 86.33% | 80.93% | 119 | msp_0339 (20.33) |
| ERR527011 | 1 193 704 | 88.38% | 83.43% | 102 | msp_0016 (6.14) |
| ERR527014 | 12 303 358 | 87.98% | 83.26% | 189 | msp_0029 (124.87) |
| ERR527021 | 991 342 | 88.89% | 84.69% | 68 | msp_0069 (3.06) |
| ERR527023 | 9 125 508 | 86.96% | 82.97% | 83 | msp_0043 (44.94) |
| ERR527025 | 8 709 644 | 84.83% | 79.94% | 240 | msp_0224 (55.84) |
| ERR527027 | 9 884 394 | 87.97% | 83.89% | 170 | msp_0069 (52.82) |
| ERR527031 | 11 114 526 | 85.19% | 80.22% | 375 | msp_0512 (86.18) |
| ERR527033 | 4 238 436 | 82.10% | 76.69% | 189 | msp_0046 (4.83) |

**Observations :**
- Taux d'alignement et de comptage final homogènes et solides sur l'ensemble du lot (82-89% / 77-85%), cohérent avec le gain observé sur ERR527007 seul.
- Diversité taxonomique très variable d'un échantillon à l'autre (68 à 375 espèces détectées, facteur 5) ; à recouper avec la profondeur de séquençage (`ERR527021`, le plus faible en diversité, a aussi le plus petit nombre de reads du lot).
- `msp_0029` domine chez deux échantillons (007, 014) et `msp_0069` chez deux autres (021, 027) : signal de similarité potentielle entre certains échantillons, à approfondir avec le merging.
- Ces chiffres ont été validés par recoupement avec `output_report.tsv`, le rapport natif généré par `meteor merge` (colonne `msp_count` identique à `nb_especes_detectees`).

### Merging

`meteor merge` sur les 10 échantillons produit une matrice d'abondance des espèces avec une colonne par échantillon (`output_msp.tsv`), la taxonomie déjà jointe (`output_msp_taxonomy.tsv`), les tables fonctionnelles fusionnées, et un rapport consolidé (`output_report.tsv`) ; voir la section [Merging (multi-échantillons)](#6-merging-multi-échantillons) pour le détail des sorties.

**Table de modules fusionnée, nommée nativement** : contrairement au test sur ERR527007 seul (où les noms de modules KEGG/GMM/GBM avaient dû être récupérés manuellement via l'API KEGG et les publications d'origine), le merge produit directement `output_modules_definition.tsv` : une table de correspondance identifiant ↔ nom ↔ type, **couvrant 100% des identifiants** (0 NaN après jointure, y compris les MF0104-MF0133 non documentés dans les sources externes utilisées précédemment). Top modules par abondance moyenne sur les 10 échantillons : ClpB (chaperonne de stress), synthèse de SAM, dégradation de l'acétate, PRPP biosynthesis, oxydation du pyruvate : cohérent avec le profil observé sur ERR527007 seul. La voie de synthèse de l'acide quinolinique (gut-brain, MGB032) reste présente dans le top 15 à l'échelle du lot, confirmant que ce signal n'est pas isolé à un seul échantillon.

### Strain profiling

Terminé sur les 10 échantillons (`meteor strain` échantillon par échantillon, puis `meteor tree -i strain_output_filtered -o tree_output_filtered` sur l'ensemble accumulé). Sortie : un trio `msp_XXXX.fasta` / `msp_XXXX.tsv` / `msp_XXXX.tree` pour chaque espèce présente dans au moins 2 échantillons (45 espèces sur ce lot, confirmé par `ls tree_output_filtered/*.tsv | wc -l`).

**Exemple concret (`msp_0029`, espèce dominante chez ERR527007 et ERR527014)** : toutes les distances par paire sont comprises entre 0,0044 et 0,0084 : sous le seuil `same_subspecies` (0,015) mais au-dessus du seuil `same_strain` (0,0001). Autrement dit, des souches **apparentées mais non identiques** circulent dans les 10 échantillons pour cette espèce. Fait notable : ERR527007 et ERR527014, bien que tous deux dominés par cette espèce en abondance, ne sont pas la paire génétiquement la plus proche (0,0084, comparable à leur distance avec les autres échantillons), la paire la plus proche est ERR527008/ERR527027 (0,0044). **Abondance partagée ne veut pas dire souche partagée** : ce sont deux informations indépendantes, exactement ce que le strain profiling permet de découpler.

## Guide d'analyse des résultats, étape par étape

Avec le mapping, le profilage taxonomique/fonctionnel, le merging et le strain profiling tous terminés, voici l'ordre recommandé pour explorer les résultats sans se perdre, chaque étape répond à une question différente.

### Étape 1 — La qualité du mapping est-elle bonne ?
```bash
cat merging_output_filtered/output_report.tsv | column -t -s$'\t' | less -S
# ou, pour un sous-ensemble de colonnes :
python3 -c "
import pandas as pd
df = pd.read_csv('merging_output_filtered/output_report.tsv', sep='\t')
print(df[['sample','total_read_count','overall_alignment_rate','final_mapping_rate','msp_count']])
"
```
**Ce qu'on cherche** : `overall_alignment_rate` ≥ 70-80 % pour chaque échantillon (sinon le catalogue est peut-être mal adapté à l'échantillon). Si tout est bon, on passe à l'étape suivante ; sinon, il faut d'abord comprendre pourquoi avant d'interpréter le reste.

### Étape 2 — Quelles espèces sont présentes, et lesquelles dominent ?

**Table MSP d'un seul échantillon**
```bash
xzcat profile_output_filtered_all/<échantillon>/<échantillon>_msp.tsv.xz | head -20
```
Affiche les 20 premières lignes brutes (`msp_name`, `value`), sans tri.

Pour voir directement l'espèce dominante de cet échantillon (triée par abondance décroissante) :
```bash
xzcat profile_output_filtered_all/ERR527007/ERR527007_msp.tsv.xz | sort -t$'\t' -k2 -rn | head -5
```

**Table MSP fusionnée (les 10 échantillons ensemble)**

Celle qu'on utilise le plus souvent une fois le merge fait, avec un échantillon par colonne :
```bash
cat merging_output_filtered/output_msp.tsv | column -t -s$'\t' | head -20
```

Avec les noms d'espèces plutôt que les identifiants `msp_XXXX` bruts, en la joignant à la taxonomie native (aperçu des 20 premières MSP, toutes colonnes/échantillons) :
```bash
python3 -c "
import pandas as pd
msp = pd.read_csv('merging_output_filtered/output_msp.tsv', sep='\t')
taxo = pd.read_csv('merging_output_filtered/output_msp_taxonomy.tsv', sep='\t')
merged = msp.merge(taxo, on='msp_name', how='left')
print(merged[['msp_name', 'species'] + [c for c in msp.columns if c != 'msp_name']].head(20))
"
```
Cette commande donne d'un coup d'œil, pour les 20 premières MSP, leur nom d'espèce et leur abondance dans chacun des 10 échantillons, pratique pour retrouver visuellement pourquoi une espèce comme `msp_0029` ressortait comme dominante chez certains échantillons.

**Pour obtenir directement l'espèce dominante de chaque échantillon** (plutôt qu'un aperçu ligne par ligne), la variante suivante trie par colonne et n'affiche que le maximum :
```bash
python3 -c "
import pandas as pd
msp = pd.read_csv('merging_output_filtered/output_msp.tsv', sep='\t')
taxo = pd.read_csv('merging_output_filtered/output_msp_taxonomy.tsv', sep='\t')
merged = msp.merge(taxo, on='msp_name', how='left')
for col in msp.columns[1:]:
    top = merged.sort_values(col, ascending=False).iloc[0]
    print(f'{col}: {top[\"species\"]} ({top[col]:.2f})')
"
```

**Pour retrouver une ou plusieurs MSP précises par leur identifiant** (par exemple pour vérifier une valeur citée ailleurs dans un rapport), plutôt que de parcourir tout l'aperçu, avec affichage forcé de toutes les colonnes, sans troncature :
```bash
python3 -c "
import pandas as pd
pd.set_option('display.max_columns', None)
pd.set_option('display.width', None)
msp = pd.read_csv('merging_output_filtered/output_msp.tsv', sep='\t')
taxo = pd.read_csv('merging_output_filtered/output_msp_taxonomy.tsv', sep='\t')
merged = msp.merge(taxo, on='msp_name', how='left')
print(merged[merged['msp_name'].isin(['msp_0029', 'msp_0069'])][['msp_name', 'species'] + [c for c in msp.columns if c != 'msp_name']])
"
```
Remplacez la liste `['msp_0029', 'msp_0069']` par les identifiants recherchés. Sans les deux `pd.set_option`, pandas tronque l'affichage au-delà d'un certain nombre de colonnes (utile à savoir si un aperçu semble incomplet, coupé par des `...`).

**Ce qu'on cherche** : l'espèce dominante par échantillon (déjà vu dans `resultats_resume.tsv` pour la version non fusionnée), et plus largement la diversité globale (`msp_count` de l'étape 1). Une espèce qui revient dominante sur plusieurs échantillons est un signal à creuser à l'étape 4.

### Étape 3 — Quelles fonctions biologiques sont actives ?
```bash
python3 -c "
import pandas as pd
modules = pd.read_csv('merging_output_filtered/output_modules.tsv', sep='\t')
definitions = pd.read_csv('merging_output_filtered/output_modules_definition.tsv', sep='\t')
result = modules.merge(definitions, left_on='mod_id', right_on='id', how='left').drop(columns=['id'])
sample_cols = [c for c in modules.columns if c != 'mod_id']
result['moyenne'] = result[sample_cols].mean(axis=1)
print(result.sort_values('moyenne', ascending=False)[['mod_id','name','type','moyenne']].head(20))
"
```
**Ce qu'on cherche** : les modules les plus actifs en moyenne sur le lot (fonctions de ménage cellulaire attendues en tête), et tout module thématiquement intéressant pour l'étude en cours (ex. modules gut-brain `MGB0XX` si le sujet est l'axe intestin-cerveau).

### Étape 4 — Pour une espèce donnée, les souches se ressemblent-elles entre échantillons ?
Ne concerne que les espèces présentes dans au moins 2 échantillons (vérifiable : `ls tree_output_filtered/ | grep <msp_id>`).
```bash
cat tree_output_filtered/msp_XXXX.tsv | column -t -s$'\t'
```
**Ce qu'on cherche** : les valeurs de distance par paire, à comparer aux seuils :

| Distance | Catégorie | Interprétation |
|---|---|---|
| ≤ 0,0001 | `same_strain` | même souche/clone |
| ≤ 0,015 | `same_subspecies` | souches apparentées |
| > 0,015 | `divergent` | lignées différentes |

Croiser ce résultat avec l'abondance de l'étape 2 : deux échantillons dominés par la même espèce ne sont pas nécessairement `same_strain`, c'est souvent le résultat le plus intéressant à souligner.

**Important : identifier précisément quels échantillons figurent dans la matrice avant de citer un résultat.** La matrice `msp_XXXX.tsv` ne contient pas forcément les 10 échantillons du lot : seuls ceux où l'espèce est suffisamment reconstruite y apparaissent (au moins 80 des 100 gènes signatures avec une couverture ≥ 50 %, cf. méthodologie Ghozlane et al. 2025). Vérifier la liste exacte avant toute interprétation :
```bash
grep ">" tree_output_filtered/msp_XXXX.fasta
```
Chaque en-tête correspond à un échantillon retenu pour cette espèce. Comparez avec la liste complète des 10 échantillons pour identifier ceux qui manquent, leur absence signifie une couverture insuffisante sur cette MSP précise, pas une erreur du calcul.

*Exemple sur msp_0029 : 7 des 10 échantillons y figurent (ERR527007, 008, 011, 014, 025, 027, 031) ; ERR527021, 023 et 033 en sont absents faute de couverture suffisante sur cette espèce, à mentionner explicitement si vous citez cette matrice dans un rapport.*

### Étape 5 — Visualiser les distances entre souches (arbre ou heatmap)
```bash
cat tree_output_filtered/msp_XXXX.tree
```
Fichier au format Newick, à ouvrir avec un outil de visualisation d'arbres phylogénétiques (ex. [iTOL](https://itol.embl.de/), ou le package R `ape`/`ggtree`) pour une représentation graphique plutôt que la matrice de distances brute.

**Option 1 — Heatmap de la matrice de distances** : la visualisation la plus directe, sans reconstruction hiérarchique, chaque case colorée représente la distance entre deux échantillons, avec les valeurs annotées. Utile pour repérer d'un coup d'œil les paires les plus proches/éloignées sans interpréter un arbre.

**Créer et lancer `graphiques/heatmap_distance_msp.py`** :
```bash
mkdir -p graphiques
cat > graphiques/heatmap_distance_msp.py << 'EOF'
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sys

MSP_ID = sys.argv[1] if len(sys.argv) > 1 else "msp_0029"

mat = pd.read_csv(f"tree_output_filtered/{MSP_ID}.tsv", sep="\t", index_col=0)
labels = mat.index.tolist()
data = mat.values

fig, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(data, cmap="YlGnBu", vmin=0, vmax=data.max())

ax.set_xticks(range(len(labels)))
ax.set_yticks(range(len(labels)))
ax.set_xticklabels(labels, rotation=45, ha="right")
ax.set_yticklabels(labels)

for i in range(len(labels)):
    for j in range(len(labels)):
        val = data[i, j]
        color = "white" if val > data.max() * 0.6 else "black"
        ax.text(j, i, f"{val:.4f}" if val > 0 else "0", ha="center", va="center", color=color, fontsize=8)

cbar = fig.colorbar(im, ax=ax, shrink=0.8)
cbar.set_label("Distance génétique (taux de mutation)")
ax.set_title(f"{MSP_ID} — matrice de distance génétique par paire d'échantillons")
plt.tight_layout()
plt.savefig(f"graphiques/heatmap_distance_{MSP_ID}.png", dpi=180, bbox_inches="tight")
EOF
python3 graphiques/heatmap_distance_msp.py msp_0029
```
Remplacez `msp_0029` par l'identifiant de la MSP voulue (vérifiable via `ls tree_output_filtered/*.tsv`).

**Option 2 — Dendrogramme (arbre natif, à partir du fichier `.tree`)** : lit directement le fichier Newick produit par `meteor tree` et le dessine tel quel, fidèle à ce que Meteor a réellement calculé, contrairement à une reconstruction approximative à partir de la matrice de distances.

**Créer et lancer `graphiques/tree_natif_msp.py`** (nécessite `biopython`, installable via `pip install biopython --break-system-packages`) :
```bash
mkdir -p graphiques
cat > graphiques/tree_natif_msp.py << 'EOF'
from io import StringIO
from Bio import Phylo
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys

MSP_ID = sys.argv[1] if len(sys.argv) > 1 else "msp_0029"

with open(f"tree_output_filtered/{MSP_ID}.tree") as f:
    newick = f.read()

tree = Phylo.read(StringIO(newick), "newick")

fig, ax = plt.subplots(figsize=(8, 5))
Phylo.draw(tree, axes=ax, do_show=False)
ax.set_title(f"{MSP_ID} — arbre natif (fichier .tree, meteor tree)")
plt.tight_layout()
plt.savefig(f"graphiques/tree_natif_{MSP_ID}.png", dpi=180)
EOF
python3 graphiques/tree_natif_msp.py msp_0029
```
Remplacez `msp_0029` par l'identifiant de la MSP voulue.

**Ce que fait ce script :** `Bio.Phylo` (module de Biopython) parse le fichier Newick (parenthésage imbriqué avec longueurs de branches après chaque `:`) en une structure d'arbre, puis `Phylo.draw` le dessine avec les vraies longueurs de branches en abscisse, l'axe X reflète directement les distances calculées par `meteor tree`, sans approximation intermédiaire.

## Visualisations complémentaires

En plus des tableaux du guide d'analyse, quelques graphiques et matrices aident à repérer visuellement des tendances sur l'ensemble du lot. Scripts et images à placer dans un dossier `graphiques/` à côté du README.

### Qualité du mapping par échantillon (graphique en barres)

Compare visuellement `overall_alignment_rate` et `final_mapping_rate` pour les 10 échantillons, permet de repérer d'un coup d'œil un échantillon qui sortirait du lot.

**Créer et lancer `graphiques/graphiques_mapping.py`** :
```bash
mkdir -p graphiques
cat > graphiques/graphiques_mapping.py << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Lecture
df = pd.read_csv("merging_output_filtered/output_report.tsv", sep="\t")

# Colonnes
samples = df["sample"]
align = df["overall_alignment_rate"]
mapping = df["final_mapping_rate"]

x = np.arange(len(samples))
width = 0.38

plt.figure(figsize=(10,5))

plt.bar(x - width/2, align, width,
        label="Overall alignment",
        edgecolor="black")

plt.bar(x + width/2, mapping, width,
        label="Final mapping",
        edgecolor="black")

plt.xticks(x, samples, rotation=45)
plt.ylabel("Pourcentage (%)")
plt.xlabel("Échantillon")
plt.title("Qualité du mapping par échantillon")
plt.legend()

plt.tight_layout()
plt.savefig("graphiques/mapping_plot.png", dpi=300, bbox_inches="tight")
EOF
python3 graphiques/graphiques_mapping.py
```

![Qualité du mapping par échantillon](graphiques/mapping_plot.png)

**Ce qu'on cherche** : les deux barres de chaque échantillon doivent rester dans des fourchettes homogènes sur tout le lot (ici 82-89 % pour l'alignement global, 77-85 % pour le comptage final, cf. tableau de la section « Résultats du lot complet »), un échantillon avec une barre nettement plus basse que les autres mérite d'être investigué (catalogue mal adapté, qualité de séquençage, contamination...).

### Nuage de points : reads vs diversité détectée

Vérifie si la diversité d'espèces détectées (`msp_count`) dépend simplement de la profondeur de séquençage (`total_read_count`), ou si elle reflète une vraie différence biologique entre échantillons.

**Créer et lancer `graphiques/graphique_reads_vs_diversite.py`** :
```bash
mkdir -p graphiques
cat > graphiques/graphique_reads_vs_diversite.py << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("merging_output_filtered/output_report.tsv", sep="\t")

plt.figure(figsize=(8, 6))
plt.scatter(df["total_read_count"], df["msp_count"], s=80, edgecolor="black")

for _, row in df.iterrows():
    plt.annotate(row["sample"], (row["total_read_count"], row["msp_count"]),
                 textcoords="offset points", xytext=(5, 5), fontsize=8)

plt.xlabel("Nombre total de reads")
plt.ylabel("Nombre d'espèces détectées (msp_count)")
plt.title("Diversité détectée en fonction de la profondeur de séquençage")
plt.tight_layout()
plt.savefig("graphiques/reads_vs_diversite.png", dpi=300, bbox_inches="tight")
EOF
python3 graphiques/graphique_reads_vs_diversite.py
```

**Ce qu'on cherche** : une tendance croissante nette (plus de reads → plus d'espèces détectées) suggérerait que la diversité observée est en partie un artefact de profondeur de séquençage, pas uniquement biologique, auquel cas comparer la diversité brute entre échantillons de profondeurs très différentes serait trompeur. À l'inverse, des points dispersés sans tendance claire indiquerait que la diversité observée reflète surtout de vraies différences entre échantillons.

### Composition taxonomique : heatmap espèces × échantillons

Vue d'ensemble comparant visuellement la composition des 10 échantillons, les espèces les plus abondantes en lignes, les échantillons en colonnes, la couleur représentant l'abondance.

**Créer et lancer `graphiques/heatmap_especes.py`** :
```bash
mkdir -p graphiques
cat > graphiques/heatmap_especes.py << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

msp = pd.read_csv("merging_output_filtered/output_msp.tsv", sep="\t")
taxo = pd.read_csv("merging_output_filtered/output_msp_taxonomy.tsv", sep="\t")
merged = msp.merge(taxo, on="msp_name", how="left")

sample_cols = [c for c in msp.columns if c != "msp_name"]
N = 20  # nombre d'especes affichees

# Top N especes par abondance moyenne sur le lot
merged["moyenne"] = merged[sample_cols].mean(axis=1)
top = merged.sort_values("moyenne", ascending=False).head(N)

data = top[sample_cols].values
labels = top["species"].fillna(top["msp_name"]).values

fig, ax = plt.subplots(figsize=(9, 8))
im = ax.imshow(data, cmap="YlOrRd", aspect="auto")

ax.set_xticks(range(len(sample_cols)))
ax.set_xticklabels(sample_cols, rotation=45, ha="right")
ax.set_yticks(range(len(labels)))
ax.set_yticklabels(labels, fontsize=8)

cbar = fig.colorbar(im, ax=ax, shrink=0.8)
cbar.set_label("Abondance")

ax.set_title(f"Top {N} espèces par échantillon")
plt.tight_layout()
plt.savefig("graphiques/heatmap_especes.png", dpi=300, bbox_inches="tight")
EOF
python3 graphiques/heatmap_especes.py
```

![Heatmap des 20 espèces les plus abondantes par échantillon](graphiques/heatmap_especes.png)

**Ce qu'on observe sur ce lot** : la composition est très hétérogène d'un échantillon à l'autre, peu de cases colorées sont partagées entre plusieurs colonnes. *Lachnospira eligens_A* domine très nettement ERR527014 (abondance >120, seul point quasi noir de la carte), et *Prevotella copri_B* est également très abondante dans ce même échantillon, deux espèces dominantes concentrées sur une seule colonne. *Bacilli RF39 UBA660 CAG-302 sp001916775* domine isolément ERR527031. Aucune espèce ne ressort comme uniformément abondante sur l'ensemble du lot.

**Ce qu'on cherche en général** : des blocs de couleur homogènes par colonne indiquent des échantillons dominés par peu d'espèces ; des motifs de couleur similaires entre plusieurs colonnes révèlent des échantillons de composition proche.

### Composition taxonomique : diagramme en barres empilées

Complémentaire à la heatmap : visualise la **proportion relative** de chaque échantillon (chaque colonne somme à 100 %) plutôt que l'abondance brute, utile pour comparer la structure de composition indépendamment des écarts de profondeur de séquençage entre échantillons.

**Créer et lancer `graphiques/barres_empilees.py`** :
```bash
mkdir -p graphiques
cat > graphiques/barres_empilees.py << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

msp = pd.read_csv("merging_output_filtered/output_msp.tsv", sep="\t")
taxo = pd.read_csv("merging_output_filtered/output_msp_taxonomy.tsv", sep="\t")
merged = msp.merge(taxo, on="msp_name", how="left")

sample_cols = [c for c in msp.columns if c != "msp_name"]
N = 10  # especes principales affichees individuellement

merged["moyenne"] = merged[sample_cols].mean(axis=1)
top = merged.sort_values("moyenne", ascending=False).head(N)
top_labels = top["species"].fillna(top["msp_name"]).tolist()

# Proportions relatives par echantillon (chaque colonne somme a 100%)
props = merged[sample_cols].div(merged[sample_cols].sum(axis=0), axis=1) * 100
top_props = props.loc[top.index]
autres = 100 - top_props.sum(axis=0)

fig, ax = plt.subplots(figsize=(10, 6))
bottom = np.zeros(len(sample_cols))
colors = plt.cm.tab20(np.linspace(0, 1, N + 1))

for i, label in enumerate(top_labels):
    ax.bar(sample_cols, top_props.iloc[i], bottom=bottom, label=label, color=colors[i])
    bottom += top_props.iloc[i].values

ax.bar(sample_cols, autres, bottom=bottom, label="Autres", color=colors[-1])

ax.set_ylabel("Proportion (%)")
ax.set_xlabel("Échantillon")
ax.set_title(f"Composition relative ({N} espèces principales + autres)")
plt.xticks(rotation=45, ha="right")
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
plt.tight_layout()
plt.savefig("graphiques/barres_empilees.png", dpi=300, bbox_inches="tight")
EOF
python3 graphiques/barres_empilees.py
```

**Ce qu'on cherche** : la part occupée par les espèces principales vs « Autres », un échantillon avec une grosse part « Autres » a une composition plus diffuse (beaucoup d'espèces peu abondantes), un échantillon dominé par une ou deux couleurs a une composition plus concentrée. Comparer ce résultat à la heatmap ci-dessus permet de distinguer une vraie dominance (grosse part de couleur) d'un simple effet d'abondance brute plus élevée sans dominance relative.

**Note sur la catégorie « Autres »** : elle regroupe toutes les espèces hors du top 10 **global** (moyenne sur l'ensemble du lot), pas hors du top 10 de chaque échantillon individuellement. Une espèce peut donc être dominante dans un échantillon précis tout en finissant dans « Autres » si elle n'entre pas dans le top 10 moyen sur les 10 échantillons ; une grosse part « Autres » ne signifie donc pas une absence de signal, juste que ce signal n'est pas capté par les 10 espèces choisies comme référence commune.

#### Détailler les espèces contenues dans « Autres » pour un échantillon donné

```bash
cat > graphiques/especes_dans_autres.py << 'EOF'
import pandas as pd
import sys

ECHANTILLON = sys.argv[1] if len(sys.argv) > 1 else "ERR527033"

msp = pd.read_csv("merging_output_filtered/output_msp.tsv", sep="\t")
taxo = pd.read_csv("merging_output_filtered/output_msp_taxonomy.tsv", sep="\t")
merged = msp.merge(taxo, on="msp_name", how="left")

sample_cols = [c for c in msp.columns if c != "msp_name"]
N = 10  # meme top N que dans barres_empilees.py

# Les memes 10 especes "principales" (moyenne sur tout le lot) que dans le graphique
merged["moyenne"] = merged[sample_cols].mean(axis=1)
top_global = merged.sort_values("moyenne", ascending=False).head(N)["msp_name"]

# Tout ce qui n'est PAS dans le top global = "Autres"
autres = merged[~merged["msp_name"].isin(top_global)].copy()

# Trie par abondance dans l'echantillon demande, garde les non-nulles
autres = autres[autres[ECHANTILLON] > 0].sort_values(ECHANTILLON, ascending=False)

print(f"Espèces dans 'Autres' pour {ECHANTILLON} ({len(autres)} espèces, total {autres[ECHANTILLON].sum():.2f}) :\n")
print(autres[["msp_name", "species", ECHANTILLON]].head(20).to_string(index=False))
EOF
python3 graphiques/especes_dans_autres.py ERR527033
```

Remplacez `ERR527033` par l'échantillon voulu (ou par le nom d'un autre échantillon en argument) ; c'est ici celui avec la plus grosse part « Autres » du lot (84,9 %, vérifiable via un script similaire sommant les proportions hors top 10). **Ce qu'on obtient** : la liste des espèces composant la part « Autres » de cet échantillon précis, triées par abondance décroissante, utile pour identifier ce qui se cache derrière un fort pourcentage « Autres » repéré sur le diagramme en barres empilées.

### Composition taxonomique : indice de diversité alpha (Shannon)

Contrairement à `nb_especes_detectees` (qui ne compte que la présence/absence), l'indice de Shannon tient aussi compte de l'**équitabilité**, un échantillon avec beaucoup d'espèces mais une seule ultra-dominante aura un Shannon plus bas qu'un échantillon avec une répartition plus équilibrée.

**Créer et lancer `graphiques/shannon.py`** :
```bash
mkdir -p graphiques
cat > graphiques/shannon.py << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

msp = pd.read_csv("merging_output_filtered/output_msp.tsv", sep="\t")
sample_cols = [c for c in msp.columns if c != "msp_name"]

def shannon(col):
    p = col[col > 0]
    p = p / p.sum()
    return -(p * np.log(p)).sum()

shannon_values = {s: shannon(msp[s]) for s in sample_cols}
shannon_df = pd.Series(shannon_values).sort_values(ascending=False)

fig, ax = plt.subplots(figsize=(9, 5))
ax.bar(shannon_df.index, shannon_df.values, color="#4C72B0", edgecolor="black")
ax.set_ylabel("Indice de Shannon")
ax.set_xlabel("Échantillon")
ax.set_title("Diversité alpha (Shannon) par échantillon")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
plt.savefig("graphiques/shannon.png", dpi=300, bbox_inches="tight")
EOF
python3 graphiques/shannon.py
```

![Diversité alpha (Shannon) par échantillon](graphiques/shannon.png)

**Ce qu'on observe sur ce lot** : le classement par Shannon ne correspond pas exactement au classement par `nb_especes_detectees` (richesse brute, tableau 8.4). Notamment, `ERR527031` ; le plus riche en espèces détectées (375) se classe seulement 3ᵉ en Shannon, derrière `ERR527007` et `ERR527033`. Cohérent avec ce qu'on avait observé sur le diagramme en barres empilées : `ERR527031` porte un bloc notable de *Bacilli RF39 UBA660 CAG-302 sp001916775* (~27 %), ce qui réduit son équitabilité malgré sa richesse élevée. À l'inverse, `ERR527014` (189 espèces détectées, dominé à plus de 60 % par deux espèces) est sans surprise le Shannon le plus bas du lot, la richesse n'y est clairement pas répartie équitablement.

**Ce qu'on cherche en général** : un Shannon élevé signale une communauté à la fois riche (beaucoup d'espèces) et équilibrée (pas de dominance excessive) ; un Shannon bas peut venir soit d'une faible richesse, soit d'une forte dominance de quelques espèces malgré une richesse correcte, d'où l'intérêt de toujours croiser cet indice avec `nb_especes_detectees` pour distinguer les deux cas.

### Vue d'ensemble multi-échantillons : PCoA (ordination Bray-Curtis)

Les visualisations précédentes comparent les échantillons deux à deux ou espèce par espèce. La PCoA (*Principal Coordinates Analysis*) fait la synthèse inverse : elle projette les **10 échantillons simultanément** dans un plan 2D, positionnés selon leur similarité globale de composition ; deux échantillons proches sur le graphique ont une composition taxonomique proche sur l'ensemble des espèces, pas seulement sur une ou deux espèces dominantes.

**Principe** : à partir de la matrice d'abondance complète (`output_msp.tsv`), on calcule une distance de **Bray-Curtis** entre chaque paire d'échantillons (une mesure de dissemblance de composition standard en écologie, entre 0 = identique et 1 = aucune espèce en commun), puis on réduit ces distances à 2 dimensions par une PCoA classique (décomposition en valeurs propres), pour pouvoir les visualiser.

**Créer et lancer `graphiques/pcoa_bray_curtis.py`** :
```bash
mkdir -p graphiques
cat > graphiques/pcoa_bray_curtis.py << 'EOF'
import pandas as pd
import numpy as np
from scipy.spatial.distance import pdist, squareform
import matplotlib.pyplot as plt

msp = pd.read_csv("merging_output_filtered/output_msp.tsv", sep="\t")
sample_cols = [c for c in msp.columns if c != "msp_name"]

# Matrice echantillons x especes (Bray-Curtis se calcule entre lignes)
X = msp[sample_cols].T.values

# Distance de Bray-Curtis par paire d'echantillons
dist_condensed = pdist(X, metric="braycurtis")
D = squareform(dist_condensed)

# PCoA classique : double centrage de la matrice des distances au carre, puis decomposition spectrale
n = D.shape[0]
D2 = D ** 2
J = np.eye(n) - np.ones((n, n)) / n
B = -0.5 * J @ D2 @ J

eigvals, eigvecs = np.linalg.eigh(B)
order = np.argsort(eigvals)[::-1]
eigvals, eigvecs = eigvals[order], eigvecs[:, order]

# 2 premiers axes, mis a l'echelle par la racine des valeurs propres
coords = eigvecs[:, :2] * np.sqrt(np.abs(eigvals[:2]))
var_explained = eigvals[:2] / eigvals[eigvals > 0].sum() * 100

fig, ax = plt.subplots(figsize=(8, 7))
ax.scatter(coords[:, 0], coords[:, 1], s=100, edgecolor="black", color="#4C72B0")
for i, sample in enumerate(sample_cols):
    ax.annotate(sample, (coords[i, 0], coords[i, 1]), textcoords="offset points", xytext=(6, 6), fontsize=9)

ax.axhline(0, color="gray", linewidth=0.5)
ax.axvline(0, color="gray", linewidth=0.5)
ax.set_xlabel(f"Axe 1 ({var_explained[0]:.1f}% de variance expliquée)")
ax.set_ylabel(f"Axe 2 ({var_explained[1]:.1f}% de variance expliquée)")
ax.set_title("PCoA (Bray-Curtis) — similarité globale de composition")
plt.tight_layout()
plt.savefig("graphiques/pcoa_bray_curtis.png", dpi=300, bbox_inches="tight")
EOF
python3 graphiques/pcoa_bray_curtis.py
```

**Ce qu'on cherche** : des échantillons qui se regroupent visuellement (proches sur le graphique) partagent une composition taxonomique globale similaire ; des échantillons isolés ont une composition atypique par rapport au reste du lot. Le pourcentage de variance expliquée par chaque axe indique la part de la variabilité totale entre échantillons captée par cette représentation 2D, plus ce total est élevé (au-delà de ~50-60 % cumulé), plus la position sur le graphique reflète fidèlement les vraies distances entre échantillons.

### Vue d'ensemble du strain profiling (toutes les MSP partagées)

Le Bilan ne détaille qu'un seul exemple (`msp_0029`), alors que le strain profiling couvre en réalité 45 MSP sur ce lot. Ce script parcourt **toutes** les matrices `tree_output_filtered/msp_*.tsv` et résume, sur l'ensemble des comparaisons par paire d'échantillons (toutes MSP confondues), combien tombent dans chaque catégorie (`same_strain` / `same_subspecies` / `divergent`), pour donner une vraie vue d'ensemble plutôt qu'un focus isolé.

**Créer et lancer `graphiques/synthese_strain.py`** :
```bash
mkdir -p graphiques
cat > graphiques/synthese_strain.py << 'EOF'
import pandas as pd
import glob
import matplotlib.pyplot as plt

SEUIL_STRAIN = 0.0001
SEUIL_SUBSPECIES = 0.015

def categorie(d):
    if d <= SEUIL_STRAIN:
        return "same_strain"
    elif d <= SEUIL_SUBSPECIES:
        return "same_subspecies"
    else:
        return "divergent"

rows = []
for f in sorted(glob.glob("tree_output_filtered/msp_*.tsv")):
    msp_id = f.split("/")[-1].replace(".tsv", "")
    mat = pd.read_csv(f, sep="\t", index_col=0)
    samples = mat.index.tolist()
    for i in range(len(samples)):
        for j in range(i + 1, len(samples)):
            d = mat.iloc[i, j]
            rows.append({"msp_id": msp_id, "sample_1": samples[i], "sample_2": samples[j],
                         "distance": d, "categorie": categorie(d)})

df = pd.DataFrame(rows)
df.to_csv("graphiques/synthese_strain_toutes_paires.tsv", sep="\t", index=False)

counts = df["categorie"].value_counts().reindex(["same_strain", "same_subspecies", "divergent"], fill_value=0)
print(f"Total comparaisons par paire, toutes MSP confondues : {len(df)} (sur {df['msp_id'].nunique()} MSP)\n")
print(counts)

# Paires en same_strain, si il y en a (signal fort a mettre en avant)
strain_pairs = df[df["categorie"] == "same_strain"]
if len(strain_pairs) > 0:
    print("\nPaires classees same_strain (memes souche/clone) :")
    print(strain_pairs[["msp_id", "sample_1", "sample_2", "distance"]].to_string(index=False))

fig, ax = plt.subplots(figsize=(7, 5))
colors = {"same_strain": "#2E7D32", "same_subspecies": "#0F6E56", "divergent": "#854F0B"}
ax.bar(counts.index, counts.values, color=[colors[c] for c in counts.index], edgecolor="black")
ax.set_ylabel("Nombre de paires d'échantillons")
ax.set_title(f"Répartition des {len(df)} comparaisons de souches, toutes MSP confondues ({df['msp_id'].nunique()} MSP)")
for i, v in enumerate(counts.values):
    ax.text(i, v + max(counts.values) * 0.01, str(v), ha="center", fontsize=10)
plt.tight_layout()
plt.savefig("graphiques/synthese_strain.png", dpi=300, bbox_inches="tight")
EOF
python3 graphiques/synthese_strain.py
```

**Ce qu'on obtient** :
- `graphiques/synthese_strain_toutes_paires.tsv` : le détail de chaque comparaison (MSP, paire d'échantillons, distance, catégorie).
- `graphiques/synthese_strain.png` : un graphique en barres du nombre total de paires par catégorie.
- La liste imprimée des paires classées `same_strain`, si il y en a ; le signal le plus fort possible en strain profiling (une souche identique circulant entre deux échantillons), à souligner en priorité si présent.

**Ce qu'on cherche** : si `same_subspecies` domine très largement (comme observé sur `msp_0029` seule), c'est cohérent avec un lot d'échantillons individuels sans lien de transmission directe connu. À l'inverse, la présence de paires `same_strain` mérite d'être investiguée précisément (contamination croisée lors du séquençage ? réel partage de souche entre individus ?).

**Résultat obtenu sur ce lot** : 184 comparaisons de souches au total, sur les 45 MSP partagées entre au moins 2 échantillons : **100 % classées `same_subspecies`**, 0 `same_strain`, 0 `divergent`. Deux enseignements :
- **Aucune paire `same_strain`** : cohérent avec des échantillons indépendants (projet PRJEB6337), sans lien de transmission attendu entre eux.
- **0 % `divergent`** : partout où une espèce est partagée entre deux échantillons, les souches restent apparentées (distance ≤ 0,015), jamais complètement différentes, un résultat qui n'allait pas de soi a priori, et qui suggère une diversité de souches relativement homogène pour les espèces partagées de ce catalogue/cette population.

## Performance : temps et cœurs nécessaires (pipeline filtré, 10 échantillons)

Deux approches complémentaires : une **rétrospective** (exploite les logs déjà produits par `run_pipeline_filtered.sh`, sans rien relancer) pour le temps déjà consommé, et un **test de montée en charge** (relance ciblée d'un seul échantillon à plusieurs valeurs de `THREADS`) pour savoir combien de cœurs sont réellement utiles au-delà desquels le gain devient marginal.

### Analyse rétrospective des logs existants

Chaque log d'échantillon contient les horodatages internes que Meteor journalise pour chaque étape (`Completed <étape> in <N> seconds`). Ce script les extrait sans avoir besoin de relancer quoi que ce soit.

### Point d'attention (rencontré en pratique) :

les horodatages bash de début (`telechargement/decompression`) ne sont écrits que si le fastq brut n'existait pas encore au lancement, sur un lot déjà partiellement téléchargé lors d'une tentative précédente, rendant une mesure « du tout début à la fin » peu fiable. Le script se base donc uniquement sur les étapes internes journalisées par Meteor (mapping + comptage), une mesure robuste mais qui exclut le pré-traitement (fastp/KneadData, qui ne journalisent pas selon ce même format). Autre point : Meteor écrit chaque événement en double (une ligne `[timestamp] Completed`... et une ligne quasi identique `timestamp :: INFO :: Completed...`), le script dédoublonne pour ne pas fausser le `n` (nombre de valeurs utilisées pour calculer chaque moyenne).

**Créer et lancer `graphiques/analyse_temps_pipeline.py`** :

```bash
mkdir -p graphiques
cat > graphiques/analyse_temps_pipeline.py << 'EOF'
import re
import glob

STEP_RE = re.compile(r"Completed (.+?) in ([\d.]+) seconds")

resultats = []
for log_path in sorted(glob.glob("logs_filtered/*.log")):
    sample = log_path.split("/")[-1].replace(".log", "")
    lines = open(log_path, encoding="utf-8", errors="ignore").readlines()

    # Dedoublonnage : Meteor ecrit chaque evenement 2 fois (format "[ts] ..." et "ts :: INFO :: ...")
    steps = {}
    seen = set()
    for l in lines:
        m = STEP_RE.search(l)
        if m:
            key = (m.group(1), m.group(2))  # (etape, duree) identique sur les 2 lignes dupliquees
            if key in seen:
                continue
            seen.add(key)
            steps.setdefault(m.group(1), []).append(float(m.group(2)))

    total_mapping_comptage = sum(v for values in steps.values() for v in values)
    resultats.append({"sample": sample, "steps": steps, "total_s": total_mapping_comptage})

print(f"{'Échantillon':<12} {'Mapping+comptage':>18}")
print("-" * 32)
totaux = []
for r in resultats:
    if r["total_s"] > 0:
        totaux.append(r["total_s"])
        print(f"{r['sample']:<12} {r['total_s']/60:>16.1f} min")
    else:
        print(f"{r['sample']:<12} {'(aucune étape trouvée)':>18}")

if totaux:
    print("-" * 32)
    print(f"Somme (séquentiel)    : {sum(totaux)/60:.1f} min ({sum(totaux)/3600:.2f} h)")
    print(f"Moyenne / échantillon : {sum(totaux)/len(totaux)/60:.1f} min")
    print(f"Min / Max             : {min(totaux)/60:.1f} / {max(totaux)/60:.1f} min")
    print("(exclut fastp/KneadData, non journalisés dans ce format — temps réel total supérieur)")

# Detail par etape, dedoublonne, moyenne sur les echantillons qui la reportent
print("\nDétail par étape (moyenne, n = nombre d'échantillons distincts) :")
all_steps = {}
for r in resultats:
    for step, values in r["steps"].items():
        all_steps.setdefault(step, []).extend(values)
for step, values in sorted(all_steps.items(), key=lambda x: -sum(x[1])/len(x[1])):
    print(f"  {step:<40} moyenne {sum(values)/len(values):>8.1f}s  (n={len(values)})")
EOF
python3 graphiques/analyse_temps_pipeline.py

**Ce qu on obtient** : le temps mapping+comptage par échantillon (la partie la plus lourde en CPU/RAM du pipeline, hors pré-traitement fastp/KneadData qui ne journalise pas au même format), la somme séquentielle (temps total si le batch tourne échantillon par échantillon comme dans le script actuel), et le détail moyen par étape interne.

**Résultat obtenu sur ce lot** : mapping ≈ 1171 s + comptage ≈ 983 s ≈ 36 min par échantillon en moyenne pour ces deux étapes seules, soit environ 6h pour les 10 échantillons traités séquentiellement, sans compter le pré-traitement fastp/KneadData en amont (non journalisé dans ce format, donc non inclus dans ce chiffre, le temps réel total du pipeline filtré est supérieur).

### Test de montée en charge (cœurs nécessaires)

Pour savoir si augmenter `THREADS` au-delà de la valeur actuelle (3) apporte un vrai gain, on relance **le mapping d'un seul échantillon déjà pré-traité** à plusieurs valeurs de `-t`, et on mesure le temps réel à chaque fois.

```bash
mkdir -p graphiques
cat > graphiques/benchmark_threads.sh << 'EOF'
#!/bin/bash
set -uo pipefail

source /var/lib/miniforge/etc/profile.d/conda.sh
conda activate meteor-2.0.21

BASE=/home/ubuntu/data/cloud4sams
SAMPLE=ERR527007
CATALOGUE="$BASE/homo_sapiens_gut_catalogue/hs_10_4_gut"
FASTQ_INDEX_DIR="$BASE/fastq_samples_output_filtered_all"
OUT_BASE="$BASE/benchmark_threads_output"
RESULT_FILE="graphiques/benchmark_threads_resultats.tsv"

# Resolution robuste du dossier d'entree (meme principe que run_pipeline_filtered.sh :
# le nom exact du sous-dossier cree par meteor fastq n'est pas garanti etre $SAMPLE tel quel)
INPUT_DIR=$(find "$FASTQ_INDEX_DIR" -maxdepth 1 -iname "*${SAMPLE}*" -type d | head -1)
if [ -z "$INPUT_DIR" ]; then
  echo "ERREUR : aucun dossier d'index trouve pour $SAMPLE dans $FASTQ_INDEX_DIR"
  exit 1
fi
echo "Dossier d'entree resolu : $INPUT_DIR"

mkdir -p "$OUT_BASE"
echo -e "threads\ttemps_secondes\tcoeurs_disponibles" > "$RESULT_FILE"
echo "Cœurs disponibles sur cette machine : $(nproc)"

for T in 1 2 4 6 8; do
  OUT_DIR="$OUT_BASE/t${T}"
  rm -rf "$OUT_DIR"
  LOG_FILE="graphiques/benchmark_t${T}.log"
  echo "=== Test avec THREADS=$T ==="
  START=$(date +%s)
  meteor mapping -i "$INPUT_DIR" -r "$CATALOGUE" -o "$OUT_DIR" --ka --kf -t "$T" > "$LOG_FILE" 2>&1
  STATUS=$?
  END=$(date +%s)
  DUREE=$((END - START))
  if [ $STATUS -ne 0 ]; then
    echo "  -> ERREUR (voir $LOG_FILE) :"
    tail -5 "$LOG_FILE" | sed 's/^/     /'
    continue
  fi
  echo -e "${T}\t${DUREE}\t$(nproc)" >> "$RESULT_FILE"
  echo "  -> ${DUREE}s"
done

cat "$RESULT_FILE"
EOF
chmod +x graphiques/benchmark_threads.sh
./graphiques/benchmark_threads.sh
```

Remplacez `ERR527007` par un échantillon déjà présent dans `fastq_samples_output_filtered_all`, et ajustez la liste `1 2 4 6 8` selon le nombre de cœurs réellement disponibles sur votre VM (`nproc`). **Attention au temps total** : ce test relance le mapping 5 fois de suite sur un échantillon complet, comptez large (potentiellement plusieurs dizaines de minutes selon la taille de l'échantillon choisi et le nombre de valeurs testées).


**Suivre l'évolution** :

ps aux | grep -E "bowtie2|meteor"

cat graphiques/benchmark_threads_resultats.tsv

**Visualiser le résultat** :
```bash
cat > graphiques/plot_benchmark_threads.py << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("graphiques/benchmark_threads_resultats.tsv", sep="\t")

fig, ax = plt.subplots(figsize=(7, 5))
ax.plot(df["threads"], df["temps_secondes"] / 60, marker="o", color="#0F6E56")
ax.set_xlabel("Nombre de threads (-t)")
ax.set_ylabel("Temps de mapping (minutes)")
ax.set_title(f"Temps de mapping vs threads — {df['coeurs_disponibles'].iloc[0]} cœurs disponibles")
ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("graphiques/benchmark_threads.png", dpi=180)
EOF
python3 graphiques/plot_benchmark_threads.py
```

**Ce qu'on cherche** : une courbe qui décroît nettement puis s'aplatit, le point où elle s'aplatit indique le nombre de cœurs au-delà duquel ajouter des threads n'accélère plus (ou très peu) le mapping, généralement parce que d'autres facteurs deviennent limitants. C'est ce point, pas le nombre de cœurs total de la VM, qui répond à « combien de cœurs sont réellement nécessaires ».

**Résultat obtenu sur ce lot** (mapping de `ERR527007`, VM à 16 cœurs disponibles) :

| Threads (`-t`) | Temps | Gain vs 1 thread |
|---|---|---|
| 1 | 81,7 min (4899 s) | — (référence) |
| 2 | 56,5 min (3387 s) | ×1,45 (efficacité ~72 %) |
| 4 | 52,3 min (3138 s) | ×1,56 (efficacité ~39 %) |
| 6 | 53,9 min (3233 s) | ×1,52 (efficacité ~25 %) |
| 8 | 51,9 min (3115 s) | ×1,57 (efficacité ~20 %) |

**Conclusion** : le gain se fait presque entièrement entre 1 et 4 threads (81,7 → 52,3 min, soit -36 %), au-delà, `-t 4`, `-t 6` et `-t 8` sont statistiquement indiscernables entre eux (écart maximal de 3,8 %, à mettre en regard du fait que chaque valeur ne provient que d'une seule exécution, sans répétition). **`-t 4` est donc le point d'équilibre le plus raisonnable** sur cette VM/ce catalogue : aucun bénéfice fiable à monter plus haut, pour une consommation de ressources moindre.

## Points d'attention / retour d'expérience


- **RAM** : le mapping avec le catalogue complet charge un index d'environ 15 Go, mais la consommation réelle du processus peut atteindre ~32 Go. Une VM à 32 Go s'est révélée insuffisante (4 crashs OOM constatés) ; une VM à 62 Go a résolu le problème. Réduire le nombre de threads (`-t`) ne réduit pas ce pic, l'index étant partagé entre threads.
- **Téléchargement du catalogue** : `meteor download` peut échouer sur une connexion instable (`ContentTooShortError`) ; `wget -c` (reprise de téléchargement) est plus robuste.
- **Téléchargement des fastq (ENA)** : vérifier l'intégrité après téléchargement (`gzip -t fichier.gz`), un fichier tronqué ne sera pas toujours détecté avant l'étape `meteor fastq`.
- **Persistance des sessions** : utiliser `tmux` systématiquement pour les traitements longs (mapping ~1-2h par échantillon avec le catalogue complet), afin de survivre à une coupure SSH.
- **Compatibilité de version** : un avertissement peut apparaître si la version du catalogue ne correspond pas exactement à celle de Meteor installée ; non bloquant mais à surveiller.
- **Modules GMM (MF01xx)** : ~4% des identifiants (MF0104-MF0133) n'étaient pas documentés dans les sources publiques consultées manuellement sur un échantillon isolé (ni la publication d'origine, ni la version GMMs v1.07 sur GitHub) — **limite résolue** : `meteor merge` génère nativement `output_modules_definition.tsv`, qui couvre 100% des identifiants sans avoir besoin de sources externes.
- **Dépendances de KneadData** : `trimmomatic` et `trf` ne sont pas installés automatiquement. Le paquet apt `trimmomatic` fournit des scripts `TrimmomaticPE`/`TrimmomaticSE` (pas un exécutable `trimmomatic` simple) — indiquer le dossier du `.jar` (`/usr/share/java`) via `--trimmomatic`. Le paquet apt `trf` (4.09) s'est révélé incompatible avec kneaddata (aucune sortie produite, échec silencieux) ; la version bioconda (4.10) fonctionne ; l'option `--trf` attend un **dossier**, pas le chemin direct du binaire.
- **Environnement conda en lecture seule** : sur certaines VM, l'environnement Meteor partagé n'est pas modifiable par l'utilisateur (`EnvironmentNotWritableError`), installer les outils complémentaires (fastp, kneaddata) via `apt`/`pip --user`, ou créer un environnement conda personnel plutôt que de tenter d'écrire dans l'environnement système.
- **Persistance tmux et NFS** : sur un OOM sévère, le serveur tmux lui-même peut être tué (`tmux ls` renvoie alors `no server running`), pas seulement le process visé. Sur un stockage réseau (NFS), interrompre un processus qui a un fichier ouvert peut laisser un fichier fantôme `.nfsXXXXXXXX` bloquant la suppression du dossier tant que le processus n'est pas terminé.
- **Toujours vérifier après une correction de script** (variable de chemin, ajout d'étape) plutôt que de supposer qu'elle a pris, plusieurs incidents de cette session venaient d'une correction partielle (une variable modifiée, une autre oubliée) ou d'une recréation de fichier incomplète.

## Prochaines étapes

- Étendre potentiellement à ~20 échantillons.

### Perspective : fusion des catalogues gut et oral

Une piste évoquée dès le début de ce travail (avec l'équipe MGP, qui utilise à la fois le catalogue gut et le catalogue oral) : traiter les mêmes échantillons sur le catalogue `hs_8_4_oral` en plus du catalogue gut déjà exploité, puis rapprocher les deux profils. Script prêt à l'emploi : `run_pipeline_oral.sh` (réutilise les fastq déjà pré-traités pour le gut, ne refait que le mapping/profiling sur le catalogue oral).

**Point d'attention pour cette fusion** : les identifiants MSP ne sont **pas comparables d'un catalogue à l'autre** (`msp_0029` du catalogue gut et `msp_0029` du catalogue oral ne désignent pas la même espèce), le rapprochement doit se faire sur le **nom d'espèce** (colonne `species` de la table de taxonomie), pas sur l'identifiant MSP. Trois catégories en résultent pour chaque échantillon : espèces **gut strict**, **oral strict**, et **partagées** (détectées dans les deux catalogues, à traiter avec une règle explicite : somme, comparaison, ou conservation du catalogue le plus adapté).

**Objectif de cette fusion** :
- Mieux couvrir les échantillons dont l'origine anatomique est ambiguë ou mixte (ex. jéjunum), en croisant les deux catalogues pour voir lequel est le plus représentatif.
- Étudier la **translocation oral-intestinale** : la présence d'espèces typiquement orales dans un échantillon gut est un marqueur reconnu de dysbiose intestinale, un signal biologique à part entière, pas seulement un problème technique à corriger.

**Contenu du script :**
```bash
#!/bin/bash
set -uo pipefail

source /var/lib/miniforge/etc/profile.d/conda.sh
conda activate meteor-2.0.21
export PATH="$HOME/.local/bin:$PATH"

BASE=/home/ubuntu/data/cloud4sams
CATALOGUE="$BASE/homo_sapiens_oral_catalogue/hs_8_4_oral"
FASTQ_DIR="$BASE/fastq_batch10"
FASTQ_FILTERED_DIR="$BASE/fastq_batch10_filtered"
HUMAN_DB="$BASE/human_genome_index"
FASTQ_INDEX_DIR="$BASE/fastq_samples_output_oral"
MAPPING_DIR="$BASE/mapping_output_oral"
PROFILE_DIR="$BASE/profile_output_oral"
LOG_DIR="$BASE/logs_oral"
THREADS=4

mkdir -p "$FASTQ_FILTERED_DIR" "$FASTQ_INDEX_DIR" "$MAPPING_DIR" "$PROFILE_DIR" "$LOG_DIR"

# Telecharger le catalogue oral si absent
if [ ! -f "$CATALOGUE/hs_8_4_oral_reference.json" ]; then
  mkdir -p "$BASE/homo_sapiens_oral_catalogue"
  meteor download -i hs_8_4_oral -c -o "$BASE/homo_sapiens_oral_catalogue"
fi

SAMPLES=(ERR527007 ERR527008 ERR527011 ERR527014 ERR527021 ERR527023 ERR527025 ERR527027 ERR527031 ERR527033)

for SAMPLE in "${SAMPLES[@]}"; do
  LOG_FILE="${LOG_DIR}/${SAMPLE}.log"

  if find "$MAPPING_DIR/$SAMPLE" -iname "*census_stage_1*" 2>/dev/null | grep -q .; then
    echo "=== $SAMPLE deja termine (oral), on passe ===" | tee -a "$LOG_FILE"
    continue
  fi

  # Reutiliser les fastq deja filtres (fastp+KneadData) faits pour le gut, si presents
  PAIRED_DIR="${FASTQ_FILTERED_DIR}/${SAMPLE}_paired"
  if [ ! -f "${PAIRED_DIR}/${SAMPLE}_1.fastq" ]; then
    echo "ERREUR : fastq filtres introuvables pour $SAMPLE (${PAIRED_DIR}). Lancer d'abord run_pipeline_filtered.sh sur le gut." | tee -a "$LOG_FILE"
    continue
  fi

  echo "=== $SAMPLE : meteor fastq (oral) ===" | tee -a "$LOG_FILE"
  meteor fastq -i "$PAIRED_DIR" -p -o "$FASTQ_INDEX_DIR" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR meteor fastq pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  INDEX_SUBDIR=$(find "$FASTQ_INDEX_DIR" -maxdepth 1 -iname "*${SAMPLE}*" -type d | head -1)

  while true; do
    AVAIL=$(free -g | awk '/^Mem:/{print $7}')
    if [ "$AVAIL" -ge 15 ]; then break; fi
    echo "Memoire insuffisante ($AVAIL G), attente 60s..." | tee -a "$LOG_FILE"
    sleep 60
  done

  echo "=== $SAMPLE : mapping (oral) ===" | tee -a "$LOG_FILE"
  meteor mapping -i "$INDEX_SUBDIR" -r "$CATALOGUE" -o "$MAPPING_DIR" --ka --kf -t "$THREADS" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR mapping pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  MAP_SUBDIR=$(find "$MAPPING_DIR" -maxdepth 1 -iname "*${SAMPLE}*" -type d | head -1)
  if [ "$MAP_SUBDIR" != "$MAPPING_DIR/$SAMPLE" ]; then
    mv "$MAP_SUBDIR" "$MAPPING_DIR/$SAMPLE"
  fi

  echo "=== $SAMPLE : profiling (oral) ===" | tee -a "$LOG_FILE"
  meteor profile -i "$MAPPING_DIR/$SAMPLE" -o "$PROFILE_DIR" -r "$CATALOGUE" -n coverage >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR profiling pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] $SAMPLE termine avec succes (oral) ===" | tee -a "$LOG_FILE"
done

echo "=== Pipeline oral termine pour tous les echantillons ==="
```
