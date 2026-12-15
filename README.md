# Meteor

[![install with conda](https://img.shields.io/conda/vn/bioconda/meteor?color=green&label=bioconda%2Fmeteor&logo=anaconda)](https://anaconda.org/bioconda/meteor)
![Anaconda downloads](https://anaconda.org/bioconda/meteor/badges/downloads.svg)
[![PyPI](https://img.shields.io/pypi/v/METEOR?label=pypi%20package)](https://pypi.org/project/meteor/)
[![PyPI Downloads](https://static.pepy.tech/personalized-badge/meteor?period=total&units=INTERNATIONAL_SYSTEM&left_color=GRAY&right_color=BLUE&left_text=meteor%20on%20PyPi)](https://pepy.tech/projects/meteor)
[![dockerhub](https://img.shields.io/docker/v/aghozlane/meteor?label=aghozlane/meteor&logo=docker)](https://hub.docker.com/r/aghozlane/meteor/)
![Github Actions](https://github.com/metagenopolis/meteor/actions/workflows/main.yml/badge.svg)
[![codecov](https://codecov.io/gh/metagenopolis/meteor/graph/badge.svg?token=AXAEIUY7DX)](https://codecov.io/gh/metagenopolis/meteor)

Meteor profiles shotgun metagenomes against reference gene catalogues. It gives the abundance of species (bacteria, archaea and eukaryotes) and of gene functions in each sample, the strains each species carries, and the variants of the antibiotic resistance genes.

## Installation

The conda package comes with every dependency (bowtie2, freebayes, Nextflow):

```
conda create --name meteor -c conda-forge -c bioconda meteor
```

With pip (Python 3.11 to 3.13), install [bowtie2](https://github.com/BenLangmead/bowtie2) 2.3.5+ and [freebayes](https://github.com/freebayes/freebayes) 1.3.6+ yourself, and [Nextflow](https://www.nextflow.io) if you want `meteor workflow`:

```
pip install meteor
```

`meteor test` checks the installation.

## The whole analysis in one command

`meteor workflow` runs every step with Nextflow, the samples in parallel: catalogue download, fastq import, mapping, profiles, merging, strains and trees, and the resistance variants if you ask for them.

```bash
meteor workflow -i <fastq_dir> --download hs_10_4_gut -o <output_dir> -t 8
meteor workflow -i <fastq_dir> -r <catalogue_dir> -o <output_dir> --tmp <work_dir> --config slurm.config --resume
```

Each sample needs two files in the fastq directory, `<sample>_R1.fastq.gz` and `<sample>_R2.fastq.gz` (`.fastq`, `.fq` and `.fq.gz` work too). The output directory gets `merged/` (meteor merge), `tree/` (meteor tree) and, with `--resistance`, `resistance_summary/`. The files of each sample stay in the Nextflow work directory (`--tmp`, `work` by default). `--resume` restarts a run that stopped.

`--config` takes a Nextflow configuration file, for instance to send the jobs to Slurm:

```
process.executor = 'slurm'
process.queue = '<partition>'
```

With pip, install Nextflow separately (`conda install -c conda-forge -c bioconda nextflow`). The workflow file ships in the package (`meteor/nf/nf-meteor.nf`) and also runs with `nextflow run`, meteor in the PATH, with its own parameters: `--in`, `--out`, `--catalogue_name` or `--catalogue`, `--cpus`, `--fast`, `--check_catalogue`, `--resistance`, `--resistance_trees`.

The sections below run the steps one at a time.

## 1. Download a catalogue

Each catalogue comes in two versions. The full one holds every gene and its annotations. The light one (`--fast`) only holds the marker genes of the species: it is enough for species profiles, not for functions.

|  Catalogue | Name | Genes (M) | MSPs | Full (GB) | Light (GB) | Description |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| *Canis lupus familiaris* | clf_1_0_gut | 0.95 | 234 | 1.4 | 0.1 | [link](https://zenodo.org/records/24530390) |
| *Felis catus* | fc_1_3_gut | 1.3 | 344 | 2.0 | 0.2 | [link](https://zenodo.org/records/24531353) |
| *Gallus gallus domesticus* | gg_13_6_caecal | 13.6 | 2420 | 19.4 | 1.4 | [link](https://zenodo.org/records/24549862) |
| *Homo sapiens* gut | hs_10_4_gut | 10.4 | 1989 | 12.7 | 0.9 | [link](https://zenodo.org/records/24545260) |
| *Homo sapiens* oral | hs_8_4_oral | 8.4 | 852 | 13.9 | 0.7 | [link](https://zenodo.org/records/24547051) |
| *Homo sapiens* skin | hs_2_9_skin | 2.9 | 392 | 3.9 | 0.3 | [link](https://zenodo.org/records/24532158) |
| *Mus musculus* | mm_5_0_gut | 5.0 | 1252 | 7.5 | 0.7 | [link](https://zenodo.org/records/24534690) |
| *Oryctolagus cuniculus* | oc_5_7_gut | 5.7 | 1053 | 8.1 | 0.5 | [link](https://zenodo.org/records/24537477) |
| *Rattus norvegicus* | rn_5_9_gut | 5.9 | 1627 | 7.1 | 0.7 | [link](https://zenodo.org/records/24541289) |
| *Sus domesticus* | ssc_9_3_gut | 9.3 | 1523 | 11.4 | 0.8 | [link](https://zenodo.org/records/24543579) |

```
meteor download -i <name> -c -o <refdir>
meteor download -i <name> -c --fast -o <refdir>
```

`-c` checks the md5 of the download.

## 2. Import the fastq files

```
meteor fastq -i <fastqdir> -p -o <outputdir>
```

`-p` is for paired files. When a sample was sequenced several times, `-m` takes a regular expression that finds the sample name in the file names, and the runs of a sample are grouped. With these files:

```
Illumina_lib1-SAMPLE_01.fastq
Illumina_lib1-SAMPLE_02.fastq
Illumina_lib2-SAMPLE_01.fastq
Illumina_lib2-SAMPLE_02.fastq
```

`meteor fastq -i ./ -m 'SAMPLE_\d+' -o <outputdir>` makes two samples, SAMPLE_01 and SAMPLE_02.

## 3. Map the reads

```
meteor mapping -i <fastqdir/sampledir> -r <refdir> -o <mappingdir>
```

Remove the low quality reads, the reads shorter than 60 nt and the host reads before. Keep the alignments the next steps need: `--kf` for the strains, `--kr` for the resistance variants.

## 4. Profile species and functions

```
meteor profile -i <mappingdir/sampledir> -o <profiledir> -r <refdir> -n coverage
```

`-n coverage` normalises the gene counts by gene length; `-n raw` leaves them as they are.

The species are Metagenomic Species Pan-genomes (MSPs), groups of genes whose abundances vary together across samples ([MSPminer](https://academic.oup.com/bioinformatics/article/35/9/1544/5106712)). With a full catalogue, meteor also sums the genes of each annotation: KEGG orthologs, dbCAN (carbohydrate-active enzymes), [MUSTARD](https://www.nature.com/articles/s41564-018-0292-6), ResFinder and ResFinderFG (antibiotic resistance genes) and, in the catalogues that have it, `metal`: the metal and biocide resistance genes found by [AMRFinderPlus](https://github.com/ncbi/amr). Each annotation gets two tables, the sum of its genes (`_as_genes_sum`) and the sum of the species that carry it (`_as_msp_sum`). In the metal table of the catalogue, `method` tells how AMRFinderPlus found each gene: `HMM` is a match to the family profile only, with no close reference protein.

Meteor then looks for modules in each species: gut metabolic modules ([GMM](https://www.nature.com/articles/nmicrobiol201688)), gut-brain modules ([GBM](https://www.nature.com/articles/s41564-018-0337-x)), KEGG modules (release 120) and [MetaCyc](https://metacyc.org) pathways. A module is present in a species when `--completeness` (0.9) of one of its alternatives is found, and its abundance is the sum of these species. MetaCyc pathways are written with KOs; a reaction without KO becomes a `KO_unknown_N` step that is never found, so these pathways can't reach 100 %.

## 5. Merge the samples

```
meteor merge -i <profiledir> -r <refdir> -o <mergingdir>
```

Every table is merged except the gene counts (add `-g` for them). `-t` merges only the tables you give, for example the species to look for cross-sample contamination with CroCoDeEL:

```
meteor merge -i <profiledir> -r <refdir> -o <mergingdir> -t msp
```

The tables are `msp`, `genes`, `modules_completeness`, `modules`, `mustard`, `resfinder`, `resfinderfg`, `dbcan`, `kegg` and `metal`. A feature missing from a sample is written as 0. The `metal` tables are merged only when every sample has them: meteor merge names the samples profiled before the catalogue had this annotation, and stops if you asked for `-t metal`. `-l <samples.txt>` merges only the samples of a list, in its order (one name per line, first column of a tab-separated file, `#` for comments).

The gene tables of a whole cohort are huge (one row per catalogue gene). To get only some genes, give a selection: meteor merge then reads only these genes from each sample.

```
meteor merge -i <profiledir> -r <refdir> -o <mergingdir> -t genes --genes my_genes.txt
meteor merge -i <profiledir> -r <refdir> -o <mergingdir> -t genes --msp msp_0001
meteor merge -i <profiledir> -r <refdir> -o <mergingdir> -t genes --annotation resfinderfg
meteor merge -i <profiledir> -r <refdir> -o <mergingdir> -t genes --annotation kegg K00001 K00002
```

`--genes` takes a file of gene_id or gene names, `--msp` the genes of one or more species (their pangenome), `--annotation` the genes of a catalogue annotation, or only those with the values given after its name. The options combine: `--msp msp_0001 --annotation resfinder` keeps the resistance genes of this species. A selection implies `-g`. `<prefix>_genes_description.tsv` lists the selected genes: their name, the MSPs and their category in the MSP, and their annotation. A selected gene with no read in any sample is not in the merged tables, like every other gene: its occurrence is 0 and the default filter keeps the genes found in at least one sample.

Next to the tables, meteor merge writes the taxonomy of the merged MSPs (`<prefix>_msp_taxonomy.tsv`), the type, name and ontology of the merged modules (`<prefix>_modules_definition.tsv`), short descriptions of the KEGG orthologs, MUSTARD and metal genes, and a report of the samples:
- `<prefix>_qc.tsv`: per sample, its reads (`total_read_count`), the reads counted on the catalogue (`mapped_reads`, `mapped_read_rate` in %), the number of MSPs found (`msp_richness`) and the share of the gene signal in MSPs (`msp_signal_rate`);
- `<prefix>_phylum.tsv`: the phylum composition (%) of each sample, before the `-a` and `-n` filters;
- `<prefix>_*_mqc.json`: the same for [MultiQC](https://seqera.io/multiqc/).

MultiQC is not installed with meteor (`pip install multiqc` or `conda install -c bioconda multiqc`):

```
multiqc <mergingdir> -o <reportdir>
```

The report gets a Meteor section and meteor columns in its General Statistics. Give `<mergingdir>/*_mqc.json` instead of the directory to skip the large tables, and add other directories (fastp, bowtie2 logs...) to see them in the same report.

`-m` also writes the species table as a merged MetaPhlAn profile (`<prefix>_msp_mpa.tsv`) for the tools that read them. Each row is a clade from `k__` down to the MSP (`t__`), in % of the MSPs kept by `-a`, `-n` and `-s`, so each rank sums to 100; missing ranks are `unclassified`, and the first line gives the meteor version, the catalogue and its GTDB release. `--tax_lev` keeps a single rank. `-b` writes the species table in BIOM format.

## 6. Strains

Map with `--kf`, then:

```
meteor strain -i <mappingdir/sampledir> -o <straindir> -r <refdir>
meteor tree -i <straindir> -o <treedir> -r <refdir>
```

meteor strain calls the variants of the marker genes of each species in a sample and writes their consensus. meteor tree compares the samples species by species: distances (TN93, or GTR with `--gtr`), a UPGMA tree, and strain sharing. `-l <samples.txt>` builds the trees with only the samples of a list; a tree already in the output directory but made from other samples is recomputed.

For each MSP, meteor tree writes the alignment of the samples (`<msp>.fasta`), the tree (`<msp>.tree`), its tip-to-tip distances (`<msp>.tsv`), the distances of the model before UPGMA (`<msp>_raw_distances.tsv`) and a comparison of every pair of samples (`<msp>_comparison.tsv`):

| Column | Description |
|--------|-------------|
| `sample1`, `sample2` | The two samples |
| `total_length` | Length of the alignment (bases) |
| `overlap_noN_info_count`, `overlap_noN_info_pc` | Positions informative in both samples: A, C, G, T or an IUPAC code, not N, gap or `?` (count, % of the alignment) |
| `overlap_noIUPAC_info_count`, `overlap_noIUPAC_info_pc` | Positions with A, C, G or T in both samples |
| `noN_info_pc_sample1`, `noN_info_pc_sample2` | % of informative positions in each sample |
| `noIUPAC_info_pc_sample1`, `noIUPAC_info_pc_sample2` | % of A, C, G, T positions in each sample |
| `distance` | Distance between the two samples (0 = identical) |
| `distance_category` | `same_strain` (distance at most the same-strain threshold of the MSP, 0.0005948 by default, ≈ 99.94 % identity), `same_subspecies` (≤ 0.015, ≈ 97 %) or `divergent` |

With `-r`, the MSPs listed in the `strain_thresholds` annotation of the catalogue use their own same-strain threshold; the others, and every MSP without `-r`, use 0.000594809910301849. The thresholds of hs_10_4_gut come from TN93 distances between the consensus sequences of meteor strain (default allele frequency 0.1), and hold whatever the allele frequency you use. For each MSP found in at least 100 samples, pairs of samples of the same person were the positives and pairs of different people the negatives; the threshold maximises Youden's J (sensitivity + specificity − 1), capped at the 5th percentile of the negatives as in Valles-Colomer et al. (Nature 2023), and these MSPs have `exact` = True. The other MSPs get the median of these thresholds, which is also the default. `meteor tree -r --gtr` warns that the thresholds were set on TN93 distances.

`--treeshrink` flags the samples on abnormally long branches, which inflate their distances to every other sample, with the per-gene test of [TreeShrink](https://github.com/uym2/TreeShrink) (Mai & Mirarab, BMC Genomics 2018). It writes `<msp>_qcflags.tsv` (diameter ratio of each candidate sample, threshold of the MSP, flag) and, when samples are flagged, `<msp>_shrink.tsv`, the distance matrix without them.

### Strain sharing

meteor tree gathers the comparisons of all MSPs into three tables:
- `strain_sharing_events.tsv`: one row per pair of samples sharing the strain of an MSP (`msp_name`, `sample1`, `sample2`, `relation`, `distance`, `overlap_noN_info_pc`, `threshold`);
- `strain_sharing_samples.tsv`: one row per pair of samples, with the share of the MSPs compared between them whose strain they share (`sharing_rate`, `n_msp`, `n_msp_shared`);
- `strain_sharing_msp.tsv`: one row per MSP, with its `transmissibility`, the share of the pairs of different individuals that share its strain (`n_sample_pairs`, `n_shared_pairs`), and the same for pairs of one individual (`n_same_individual_pairs`, `n_same_individual_shared`).

Each rate comes with the counts it is computed from. Filter on the counts, not only on the rate: a rate over three pairs means little.

Two samples are compared on an MSP when the positions informative in both cover at least `--min_overlap` % of its alignment (10 by default). `--ind <individuals.tsv>` (columns sample, individual) marks the pairs of samples of one individual, its time points: they are listed with `relation` = `same_individual` but left out of the transmissibility, since sharing a strain with yourself is not a transmission. Without `--ind`, every sample is a different individual.

Run again in an old tree directory, meteor tree recomputes what changed: the comparison tables of GTR runs from meteor 2.0.22 or earlier, which had wrong distances (issue #133), and every tree computed with the other model (GTR was the default until 2.0.22).

## 7. Antibiotic resistance variants

meteor merge already gives the abundance of the resistance genes (`mustard`, `resfinder` and `resfinderfg` tables). meteor resistance looks at their sequence in each sample: how much the gene differs from the catalogue gene (major variants), whether the sample carries several alleles (minor variants), whether the variants change the protein, and how all this compares with the marker genes of the same species. The catalogue gene is a cluster representative, not a susceptible reference, so a variant is a difference, not a resistance mutation. Known resistance positions are read apart, when the catalogue has them.

The genes are the acquired genes of the ResFinder, ResFinderFG and MUSTARD annotations, and the targets of resistance mutations, found through their KEGG ortholog:

| Antibiotics | Target genes |
|---|---|
| Quinolones | gyrA (K02469), gyrB (K02470), parC (K02621), parE (K02622) |
| Rifampicin | rpoB (K03043) |
| Streptomycin | rpsL (K02950) |
| Sulfonamides | folP (K00796) |
| Trimethoprim | folA (K00287) |
| Fosfomycin | murA (K00790), glpT (K02445), uhpT (K07784) |
| Nitrofurans | nfsA (K10678), nfsB (K10679) |
| Colistin | basR (K07771), basS (K07643), phoP (K07660), phoQ (K07637), adeS (K18143, the CrrB sensor of *Klebsiella*) |

Targets without a KEGG ortholog, such as mgrB of *Klebsiella pneumoniae*, come from the `resistance_targets` annotation of the catalogue (`gene_id`, `family`), found by alignment on a reference protein.

```
meteor mapping -i <fastqdir/sampledir> -o <mappingdir> -r <refdir> --kr
meteor resistance -i <mappingdir/sampledir> -o <resistancedir> -r <refdir>
```

`--kr` keeps the alignments on these genes in `<sample>_resistance.cram` and implies `--kf`, whose marker genes are the controls. A gene missing from `<sample>_resistance.cram` (the sample was mapped before the gene became a target) is read from `<sample>.cram` if it is a marker gene; otherwise it has no reads (`genes_read_from_markers` in the census).

Meteor counts the bases of base quality ≥ `-q` (20) of every alignment kept by the mapping (a multi-mapped read counts on each of its genes). A site is covered by at least `-p` reads (10). A major variant is a site whose most frequent base is not the catalogue base, with at least `-a` reads (3); a tie goes to the catalogue base. A minor variant is a site whose second base has at least `-a` reads and a frequency of at least `-f` (0.1). A variant is synonymous or not according to the codon of the catalogue gene, and the synonymous and non-synonymous sites are counted on the fully covered codons (Nei & Gojobori).

`<resistancedir>/<sample>/<sample>_resistance.tsv` has one row per resistance gene with reads:

| Column | Description |
|--------|-------------|
| `gene_id`, `msp_name` | Catalogue gene and its MSPs (empty when it is in no MSP) |
| `resfinder`, `resfinderfg`, `mustard`, `mustard_prediction`, `target` | Annotations of the gene (`target`: the target gene, e.g. gyrA) |
| `gene_length`, `alignments`, `multimapped_fraction` | Alignments on the gene, and the share with a MAPQ ≤ 1 (mostly reads equally good on other genes) |
| `mean_depth`, `covered_bp`, `covered_fraction`, `interpretable` | Coverage; the gene is interpretable when `covered_fraction` ≥ `-c` (0.8) |
| `major_snv`, `major_syn`, `major_nonsyn`, `minor_snv`, `minor_syn`, `minor_nonsyn` | Variants |
| `syn_sites`, `nonsyn_sites` | Synonymous and non-synonymous sites of the covered codons |
| `major_per_kb`, `minor_per_kb` | Variants per covered kb |
| `major_dnds`, `minor_pnps` | (non-synonymous variants / sites) / (synonymous variants / sites), against the catalogue (major) and within the sample (minor). A plain ratio of counts, not a model-based dN/dS; `NA` without synonymous variant |
| `control_genes`, `control_covered_bp`, `control_major_per_kb`, `control_minor_per_kb` | The same rates on the interpretable marker genes (`--core_size`) of the MSPs of the gene, the gene itself excluded. The controls of a target gene include the other targets of its MSP; a gene in no MSP (often a mobile gene) has none |
| `reads_resistant`, `reads_wt`, `reads_other`, `reads_linked` | Reads at the known resistance positions of the gene (`NA` without them): with a resistance residue at one position at least, reading a position with no resistance residue, reading no position, with resistance residues at two positions at least (e.g. gyrA S83L + D87N) |

Close homologues share their reads (`multimapped_fraction`), and reads more distant from a gene than the mapping identity threshold are not aligned on it. `<sample>_resistance_consensus.fasta.xz` holds the consensus of each interpretable gene (`>gene_id`): the major base of each covered site and `N` elsewhere, on the coordinates of the catalogue gene.

### Known resistance positions

The `resistance_positions` annotation of a catalogue is built outside meteor (for instance PointFinder and AMRFinderPlus substitutions moved onto the catalogue genes). One row per gene and position:

| Column | Description |
|--------|-------------|
| `gene_id` | Catalogue gene |
| `family` | Target gene (gyrA, gyrB, parC, ...) |
| `codon_pos`, `ref_residue` | Position in the numbering of the reference (e.g. gyrA 83 of *E. coli*) and its residue there |
| `resistance_residues` | Known resistance residues, comma-separated |
| `gene_aa_pos`, `gene_nt_pos`, `gene_residue` | The codon in the catalogue gene (amino acid, first base, both 1-based) and its residue |
| `window_identity` | Identity of the gene with the reference around the position |
| `source`, `residue_sources`, `residue_classes` | Optional: origin of the position and of each residue, antibiotic class of each residue (`L:QUINOLONE;W:QUINOLONE/AMINOCOUMARIN`), carried as they are to the outputs |

`<sample>_resistance_positions.tsv` then gives the residues read at each position covered by one read at least. A read counts when the 3 bases of the codon are aligned without indel, with base quality ≥ `-q`:

| Column | Description |
|--------|-------------|
| `gene_id`, `msp_name`, `family`, `codon_pos`, `ref_residue`, `resistance_residues`, `gene_aa_pos`, `gene_nt_pos`, `gene_residue`, `window_identity`, `residue_classes` | The position, from the annotation |
| `depth`, `readable` | Reads covering the codon; the position is readable from `-p` reads |
| `major_residue`, `major_frequency`, `major_is_resistance` | Residue of most reads, its frequency, and whether it is a resistance residue |
| `resistance_reads`, `resistance_frequency` | Reads with a resistance residue, and their share |
| `known_resistance` | The position is readable, and at least `-a` reads and `-f` of the reads carry a resistance residue (a resistant minor population counts) |
| `residue_counts` | Reads per residue (`S:16,L:4`) |

The positions come from *E. coli* and *K. pneumoniae*. In another species the wild type can be a "resistance" residue, which is why meteor resistance_summary compares each sample with the cohort.

### Merge the samples

```
meteor resistance_summary -i <resistancedir> -o <mergedir> [--trees]
```

All the samples must come from the same catalogue and parameters. `-l <samples.txt>` merges only the samples of a list, in its order. In `<mergedir>`:
- `<prefix>_resistance.tsv`: the tables of all samples, one row per sample and gene (`sample` first);
- `<prefix>_resistance_major_per_kb.tsv`, `<prefix>_resistance_minor_per_kb.tsv`: gene x sample matrices of the variants per kb, `NA` where the gene is not interpretable, and `<prefix>_resistance_interpretable.tsv` (1 where it is);
- `<prefix>_resistance_genes.tsv`: one row per gene with its annotations and MSPs, the samples where it has reads and where it is interpretable (`samples_with_reads`, `samples_interpretable`, `interpretable_fraction`), the medians of its rates and of those of its controls over these samples (`median_major_per_kb`, `median_minor_per_kb`, `median_control_major_per_kb`, `median_control_minor_per_kb`), the samples with controls (`samples_with_controls`) and the share of them where the gene has more variants than its controls (`major_above_controls_fraction`, `minor_above_controls_fraction`);
- `<prefix>_resistance_census.json`: the catalogue, the parameters and the counts of samples, genes and trees.

With known resistance positions, two more tables. `<prefix>_resistance_positions.tsv` gathers the position tables of the samples with the residue of the cohort. The residue of a sample at a position is that of its reads over the genes of the same family in the same MSP, weighted by depth, since several catalogue genes can be alleles of one gene of a species. `cohort_residue` is the residue of most individuals reading the position, `cohort_samples` the number of these individuals, `cohort_share` the share carrying the cohort residue (low on an even split between two lineages), and `differs_from_cohort` flags the samples away from it.

`<prefix>_resistance_positions_samples.tsv` has one row per sample and target family:

| Column | Description |
|--------|-------------|
| `genes_readable` | Genes read at one known position at least |
| `genes_resistance`, `fraction_resistance` | Among them, genes with a resistance residue (`known_resistance`, minor populations included) |
| `genes_major_resistance`, `fraction_major_resistance` | Genes whose major residue is a resistance residue |
| `genes_acquired`, `fraction_acquired` | Genes whose major residue is a resistance residue different from the cohort residue: candidate acquired mutations. Use this one for cohort figures, as it drops the species whose wild type is a "resistance" residue |
| `reads_resistant`, `reads_wt`, `reads_other`, `reads_linked`, `resistant_reads_fraction` | The reads at the known positions, summed over the genes of the family, and the share of resistant reads among the reads of a position |
| `genes_<class>_readable`, `genes_<class>_major_resistance`, `genes_<class>_acquired`, `fraction_<class>_major_resistance`, `fraction_<class>_acquired` | The same per antibiotic class when the annotation has `residue_classes`, so that a family with positions of two classes (gyrB: quinolones and aminocoumarins) is not mixed |

The fractions are divided by `genes_readable`.

With `--trees`, each gene interpretable in at least `-m` samples (4) gets a tree of these samples, built from their consensus sequences like the tree of an MSP (`-g`, `-s`, TN93 or `--gtr`, UPGMA). The sequences share the coordinates of the catalogue gene, so no alignment is needed, and there is one tree per catalogue gene, not per family. The tree shows which samples carry the same allele; when it disagrees with the tree of the MSP carrying the gene (meteor tree), the gene may have moved between strains. In `<mergedir>/<prefix>_resistance_trees/`, each gene gets `gene_<gene_id>.fasta` and, as in meteor tree, `.tree`, `.tsv`, `_raw_distances.tsv` and `_comparison.tsv` files. `<prefix>_resistance_trees.tsv` lists them: `gene_id`, `family` (the first annotation among ResFinder, ResFinderFG, MUSTARD and the target), `samples`, `msp_name`, the annotations, and `tree` (`NA` with fewer sites than `-s`). A tree is recomputed only when the sequences of its gene change.

## Options of each command

`meteor <command> -h` lists them too.

### meteor download

| Option | Description | Default |
|---|---|---|
| `-i USER_CHOICE` | Catalogue to download. Choices: `fc_1_3_gut`, `gg_13_6_caecal`, `clf_1_0_gut`, `hs_10_4_gut`, `hs_8_4_oral`, `hs_2_9_skin`, `mm_5_0_gut`, `oc_5_7_gut`, `rn_5_9_gut`, `ssc_9_3_gut`. | required |
| `--fast` | Light version of the catalogue (species profiles only). | off |
| `-o REF_DIR` | Directory where the catalogue is saved. | required |
| `-c` | Check the md5sum of the catalogue after download. | off |

### meteor fastq

| Option | Description | Default |
|---|---|---|
| `-i INPUT_FASTQ_DIR` | Directory of the fastq files (.fastq or .fq, compressed with gzip, bzip2 or xz or not). Paired files are named file_R1/file_R2 or file_1/file_2. | required |
| `-p` | The fastq files are paired. | off |
| `-m MASK_SAMPLE_NAME` | Regular expression (between quotes) that extracts the sample name. | none |
| `-o FASTQ_DIR` | Directory where the fastq repository is created. | required |

### meteor mapping

| Option | Description | Default |
|---|---|---|
| `-i FASTQ_DIR` | Directory of the sample (contains a file ending with _census_stage_0.json). | required |
| `-r REF_DIR` | Catalogue directory (contains a file ending with _reference.json). | required |
| `-o MAPPING_DIR` | Directory where the alignments and raw gene counts of the sample are saved. | required |
| `-p MAPPING_TYPE` | Mapping strategy. Choices: `end-to-end`, `local`. | `end-to-end` |
| `--trim TRIM` | Trim reads longer than TRIM bases before mapping (0: no trim). | `80` |
| `--align ALIGNMENT_NUMBER` | Maximum number of alignments reported per read. | `100` |
| `-c COUNTING_TYPE` | How raw gene counts are computed. Choices: `total`, `smart_shared`, `strict_shared`, `unique`. `smart_shared` splits a multi-mapped read between its genes in proportion to their unique reads (evenly when none has any); `strict_shared` does the same but drops the multi-mapped reads that only reach genes without unique reads. | `smart_shared` |
| `--core_size CORE_SIZE` | Number of marker genes per species (MSP) used to estimate its abundance. | `100` |
| `--id IDENTITY_THRESHOLD` | Keep only the alignments with a nucleotide identity ≥ IDENTITY_THRESHOLD (0: no filter). | `0.95` (full catalogue), `0.98` (light catalogue) |
| `--ka` | Keep the raw bowtie2 output (cram), needed to count genes again with another strategy. | off |
| `--kf` | Keep the filtered alignments on the marker genes, needed for strains. | off |
| `--kr` | Keep the filtered alignments on the antibiotic resistance genes (ResFinder, ResFinderFG and MUSTARD annotations, the target genes of the KEGG annotation and the genes of the resistance_targets annotation) in `<sample>_resistance.cram`; implies `--kf`. Needed for meteor resistance. | off |
| `--tmp TMP_PATH` | Directory for temporary files (e.g. cram). | none |
| `-t THREADS` | Number of alignment threads. | `1` |

With pysam built on HTSlib ≥ 1.25, the CRAM files of `--ka`, `--kf` and `--kr` have no UR tag (path of the catalogue FASTA) in their `@SQ` lines, which keeps the header of large catalogues under the CRAM size limit. To read them outside meteor, give the FASTA: `samtools view -T <ref_dir>/fasta/<catalogue>.fasta.gz <sample>.cram`.

### meteor profile

| Option | Description | Default |
|---|---|---|
| `-i MAPPED_SAMPLE_DIR` | Directory of the raw gene counts of the sample (contains a file ending with _census_stage_1.json). | required |
| `-r REF_DIR` | Catalogue used for the mapping (contains a file ending with _reference.json). | required |
| `-o PROFILED_SAMPLE_DIR` | Directory where the species and function tables of the sample are saved. | required |
| `-l RAREFACTION_LEVEL` | Rarefaction level (≤ 0: no rarefaction). | `0` |
| `--seed SEED` | Seed of the random number generator of the rarefaction. | `1234` |
| `-n NORMALIZATION` | Normalization of the raw gene counts. Choices: `coverage`, `fpkm`, `raw`. | `coverage` |
| `-c COVERAGE_FACTOR` | Multiplication factor of the coverage normalization. | `100.0` |
| `--core_size CORE_SIZE` | Number of marker genes per species (MSP) used to estimate its abundance. | `100` |
| `--msp_filter MSP_FILTER` | Minimal share of the marker genes found in a sample for a species (MSP) to be present. | `0.1` (full catalogue), `0.2` (light catalogue) |
| `--completeness COMPLETENESS` | Completeness from which a module is present in a species, between 0.0 and 1.0. | `0.9` |

### meteor merge

| Option | Description | Default |
|---|---|---|
| `-i PROFILE_DIR` | Directory with one subdirectory per sample (each with a file ending with _census_stage_2.json). | required |
| `-r REF_DIR` | Catalogue used for the profiles (contains a file ending with _reference.json). | required |
| `-a MIN_MSP_ABUNDANCE` | Minimum abundance of a species (MSP). | `0.0` |
| `-n MIN_MSP_OCCURRENCE` | Keep only the species (MSPs) found in at least n samples. | `1` |
| `-s` | Remove the samples without any species (MSP). | off |
| `-m` | Also save the species table in the style of MetaPhlAn: relative abundances (%) of the clades from superkingdom (k__) to MSP (t__). | off |
| `-b` | Also save the species table in BIOM format. | off |
| `--tax_lev MPA_TAXONOMIC_LEVEL` | Rank of the MetaPhlAn-style table (`-m`): `a` all ranks, `k` kingdoms, `p` phyla, `c` classes, `o` orders, `f` families, `g` genera, `s` species, `t` MSPs. | `a` |
| `-o MERGING_DIR` | Directory where the merged tables are saved. | required |
| `-p PREFIX` | Prefix of the output files. | `output` |
| `-g` | Merge the gene tables. | off |
| `-t TABLE [TABLE ...]` | Merge only these tables: `msp`, `genes` (same as `-g`), `modules_completeness`, `modules`, `mustard`, `resfinder`, `resfinderfg`, `dbcan`, `kegg`, `metal`. The functional tables need a full catalogue, `metal` a catalogue with this annotation. | all but `genes` |
| `-l SAMPLE_FILE` | Merge only the samples of this file, in its order: one name per line (first column if tab-separated; empty lines and lines starting with # ignored). | none |
| `--genes GENE_FILE` | Merge the gene tables for the genes of this file only: one gene_id or gene name per line (first column if tab-separated; empty lines and lines starting with # ignored). | all genes |
| `--msp MSP [MSP ...]` | Merge the gene tables for the genes of these MSPs only. | all genes |
| `--annotation ANNOTATION [VALUE ...]` | Merge the gene tables for the genes of this catalogue annotation only, or those with the values given. | all genes |

### meteor strain

| Option | Description | Default |
|---|---|---|
| `-i MAPPED_SAMPLE_DIR` | Mapped sample directory. | required |
| `-r REF_DIR` | Catalogue directory (contains a file ending with _reference.json). | required |
| `-d MAX_DEPTH` | Maximum read depth used at each position. | `100` |
| `-p MIN_DEPTH` | Minimum read depth of a site: sites with fewer reads are masked in the consensus. Between 1 and `-d`. | `3` |
| `-s MIN_SNP_DEPTH` | Minimum read depth to call a variant. Between 1 and `-d`, and ≥ `-p`. | `3` |
| `-f MIN_FREQUENCY` | Minimum allele frequency to call a variant. | `0.1` |
| `-l PLOIDY` | Ploidy given to the variant caller. | `1` |
| `-m MIN_MSP_COVERAGE` | Minimum percentage (1 to 100) of the marker genes of an MSP passing `-c` to build its strain. | `80` |
| `-c MIN_GENE_COVERAGE` | Minimum fraction of a marker gene covered by reads, from 0 to 1. | `0.5` |
| `--core_size CORE_SIZE` | Number of marker genes per species (MSP). | `100` |
| `-o STRAIN_DIR` | Output directory. | required |
| `--kc` | Keep the consensus of the marker genes, needed to run meteor strain again on the sample. | off |
| `--tmp TMP_PATH` | Directory for temporary files. | none |
| `-t THREADS` | Number of variant calling threads. | `1` |

### meteor resistance

| Option | Description | Default |
|---|---|---|
| `-i MAPPED_SAMPLE_DIR` | Mapped sample directory (meteor mapping --kr). | required |
| `-r REF_DIR` | Catalogue directory (contains a file ending with _reference.json). | required |
| `-o RESISTANCE_DIR` | Output directory. | required |
| `-p MIN_DEPTH` | Minimum read depth of a covered site. | `10` |
| `-a MIN_ALT_COUNT` | Minimum number of reads carrying a variant allele. | `3` |
| `-f MIN_FREQUENCY` | Minimum frequency of a minor allele. | `0.1` |
| `-c MIN_GENE_COVERAGE` | Minimum fraction of a gene covered at the minimum depth for the gene to be interpretable, from 0 to 1. | `0.8` |
| `-q BASE_QUALITY` | Minimum base quality of a counted base. | `20` |
| `--core_size CORE_SIZE` | Number of marker genes per species (MSP) used as controls, as at the mapping step. | `100` |
| `--tmp TMP_PATH` | Directory for temporary files. | none |
| `-t THREADS` | Number of threads. | `1` |

### meteor resistance_summary

| Option | Description | Default |
|---|---|---|
| `-i RESISTANCE_DIR` | Directory of the sample directories of meteor resistance. | required |
| `-o MERGING_DIR` | Directory where the merged tables (and the trees) are saved. | required |
| `-p PREFIX` | Prefix of the output files. | `output` |
| `-l SAMPLE_FILE` | Merge only the samples of this file, in its order: one name per line (first column if tab-separated; empty lines and lines starting with # ignored). | none |
| `--trees` | One tree per resistance gene, from the consensus sequences of the samples where it is interpretable. | off |
| `-m MIN_SAMPLES` | Minimum number of samples where a gene is interpretable to build its tree. | `4` |
| `-g MAX_GAP` | Remove the sites with a share of gaps ≥ this cutoff. | `1.0` |
| `-s MIN_INFO_SITES` | Minimum number of informative sites in the alignment. | `10` |
| `--gtr` | Distances with the GTR model (slower) instead of TN93. | TN93 |
| `--tmp TMP_PATH` | Directory for temporary files. | none |
| `-t THREADS` | Number of threads. | `1` |

### meteor tree

| Option | Description | Default |
|---|---|---|
| `-i STRAIN_DIR` | Strain directory. | required |
| `-g MAX_GAP` | Remove the sites with a share of gaps ≥ this cutoff. | `1.0` |
| `-s MIN_INFO_SITES` | Minimum number of informative sites in the alignment. | `10` |
| `-r REF_DIR` | Catalogue directory: the MSPs listed in its strain_thresholds annotation use their own same-strain threshold. | default threshold for every MSP |
| `--gtr` | Distances with the GTR model (slower) instead of TN93. | TN93 |
| `--treeshrink` | Flag the samples on abnormally long branches of each tree (TreeShrink per-gene test): writes <msp>_qcflags.tsv and <msp>_shrink.tsv. | off |
| `-l SAMPLE_FILE` | Build the trees with only the samples of this file: one name per line (first column if tab-separated; empty lines and lines starting with # ignored). | none |
| `--ind INDIVIDUALS_FILE` | Tab-separated file of the individual of each sample (sample, individual). Pairs of samples of one individual (time points) are left out of the transmissibility of the MSPs. | every sample is a different individual |
| `--min_overlap MIN_OVERLAP` | Minimum % of the MSP alignment informative (not N) in both samples for the pair to count in strain sharing. | `10.0` |
| `-f FORMAT` | Image format of the trees. Choices: `png`, `svg`, `pdf`, `txt`. | no image |
| `-w WIDTH` | Image width. | `500` |
| `-H HEIGHT` | Image height. | `500` |
| `-o TREE_DIR` | Output directory. | required |
| `--tmp TMP_PATH` | Directory for temporary files. | none |
| `-t THREADS` | Number of threads per tree. | `1` |

### meteor workflow

| Option | Description | Default |
|---|---|---|
| `-i INPUT_FASTQ_DIR` | Directory of the paired fastq files of every sample (`<sample>_R1` and `<sample>_R2`: fastq, fastq.gz, fq or fq.gz). | required |
| `-r REF_DIR` | Catalogue directory (contains a file ending with _reference.json). | `-r` or `--download` required |
| `--download CATALOGUE_NAME` | Catalogue to download instead of -r. Choices: `fc_1_3_gut`, `gg_13_6_caecal`, `clf_1_0_gut`, `hs_10_4_gut`, `hs_8_4_oral`, `hs_2_9_skin`, `mm_5_0_gut`, `oc_5_7_gut`, `rn_5_9_gut`, `ssc_9_3_gut`. | `-r` or `--download` required |
| `--fast` | With --download, the light version of the catalogue (species profiles only). | off |
| `-c` | With --download, check the md5sum of the catalogue after download. | off |
| `--resistance` | Variants of the antibiotic resistance genes (meteor mapping --kr, meteor resistance and meteor resistance_summary; full catalogue only). | off |
| `--trees` | With --resistance, one tree per resistance gene (meteor resistance_summary --trees). | off |
| `-o WORKFLOW_DIR` | Output directory: merged profiles, strain trees and resistance summary. | required |
| `-t THREADS` | Number of threads of mapping, tree and resistance. | `4` |
| `--tmp TMP_PATH` | Nextflow work directory, where the files of every sample are kept. | `work` in the current directory |
| `--config CONFIG` | Nextflow configuration file (executor, queue...). | none |
| `--resume` | Resume a previous run launched from the same directory with the same --tmp (Nextflow -resume). | off |

## Citing Meteor2

If you use Meteor2, please cite:
[Accurate profiling of microbial communities for shotgun metagenomic sequencing with Meteor2.](https://doi.org/10.1186/s40168-025-02249-w)
Amine Ghozlane, Florence Thirion, Florian Plaza Oñate, Franck Gauthier, Emmanuelle Le Chatelier, Anita Annamalé, Mathieu Almeida, Stanislav D. Ehrlich, Nicolas Pons.
