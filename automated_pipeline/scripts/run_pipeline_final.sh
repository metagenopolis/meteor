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
