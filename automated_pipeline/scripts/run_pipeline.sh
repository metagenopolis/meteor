set -uo pipefail

BASE=/home/ubuntu/data/cloud4sams
CATALOGUE="$BASE/homo_sapiens_gut_catalogue/hs_10_4_gut"
FASTQ_DIR="$BASE/fastq_batch10"
FASTQ_INDEX_DIR="$BASE/fastq_samples_output"
MAPPING_DIR="$BASE/mapping_output"
PROFILE_DIR="$BASE/profile_output"
LOG_DIR="$BASE/logs"
THREADS=6   # à ajuster selon `nproc`

mkdir -p "$FASTQ_DIR" "$LOG_DIR"

# Échantillons à télécharger (ERR527007 ERR527008 ERR5270011 ERR5270014 exclu, déjà traité)
SAMPLES=(ERR527021 ERR527023 ERR527025 ERR527027 ERR527031 ERR527033)

for SAMPLE in "${SAMPLES[@]}"; do
  LOG_FILE="${LOG_DIR}/${SAMPLE}.log"
  echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] $SAMPLE : téléchargement ===" | tee -a "$LOG_FILE"

  cd "$FASTQ_DIR" || exit 1
  wget -nc -q "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR527/${SAMPLE}/${SAMPLE}_1.fastq.gz" >> "$LOG_FILE" 2>&1
  wget -nc -q "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR527/${SAMPLE}/${SAMPLE}_2.fastq.gz" >> "$LOG_FILE" 2>&1

  echo "=== $SAMPLE : décompression ===" | tee -a "$LOG_FILE"
  gunzip -kf "${SAMPLE}_1.fastq.gz" "${SAMPLE}_2.fastq.gz" >> "$LOG_FILE" 2>&1

  echo "=== $SAMPLE : meteor fastq ===" | tee -a "$LOG_FILE"
  mkdir -p "${FASTQ_DIR}/${SAMPLE}_input"
  mv "${SAMPLE}_1.fastq" "${SAMPLE}_2.fastq" "${FASTQ_DIR}/${SAMPLE}_input/"
  meteor fastq -i "${FASTQ_DIR}/${SAMPLE}_input" -p -o "$FASTQ_INDEX_DIR" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR meteor fastq pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  echo "=== $SAMPLE : mapping ===" | tee -a "$LOG_FILE"
  meteor mapping -i "${FASTQ_INDEX_DIR}/${SAMPLE}" -r "$CATALOGUE" -o "$MAPPING_DIR" --ka --kf -t "$THREADS" >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR mapping pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  echo "=== $SAMPLE : profiling ===" | tee -a "$LOG_FILE"
  meteor profile -i "${MAPPING_DIR}/${SAMPLE}" -o "$PROFILE_DIR" -r "$CATALOGUE" -n coverage >> "$LOG_FILE" 2>&1
  if [ $? -ne 0 ]; then echo "ERREUR profiling pour $SAMPLE" | tee -a "$LOG_FILE"; continue; fi

  echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] $SAMPLE terminé avec succès ===" | tee -a "$LOG_FILE"
done

echo "=== Pipeline terminé pour tous les échantillons ==="
