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
