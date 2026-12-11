#!/usr/bin/env bash
# =============================================================================
# IV110 Group 3 – the whole data-preparation pipeline in one command.
# Run on a MetaCentrum frontend:
#     bash /storage/brno2/home/dusky_v/iv110-shared/scripts/run_pipeline.sh
#
#   variants branch    download.pbs ─▶ extract_samples.pbs ─▶ qc_and_plots.pbs
#                      (raw VCFs)      (selection + subset)   (stats + figures)
#   annotation branch  annotation.pbs
#                      (GENCODE, HGNC, PANTHER, GRCh38 → extended table)
#
# The two branches run in parallel. Anything already done is skipped, so the
# same command builds the project from scratch or only fills in what is
# missing. Settings: scripts/config.sh and scripts/config_annotation.sh.
#
# Options (environment variables):
#   FORCE_ANNOTATION=1  rebuild all annotation steps
#   FORCE_QC=1          redo QC + figures even if they exist
#   ALLOW_CONCURRENT=1  submit even if iv110 jobs are already queued/running
# =============================================================================
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/config_annotation.sh"

S="$PROJECT/scripts"
mkdir -p "$LOG_DIR"

command -v qsub >/dev/null || { echo "ERROR: qsub not found - run on a MetaCentrum frontend"; exit 1; }

# Do not start a second copy while one is in the queue
if [[ "${ALLOW_CONCURRENT:-0}" != 1 ]] && qstat -u "$USER" 2>/dev/null | grep -q ' iv110_'; then
    echo "ERROR: iv110 jobs are already queued or running:"
    qstat -u "$USER" | grep ' iv110_' || true
    echo "Wait for them (qstat -u \$USER) or set ALLOW_CONCURRENT=1."
    exit 1
fi

submit() {  # submit <name> <pbs> [qsub options...] -> prints job id
    local name="$1" pbs="$2"; shift 2
    qsub "$@" -o "$LOG_DIR/pbs_${name}.out" "$S/$pbs"
}

echo "=== IV110 pipeline: $N_SAMPLES samples, chromosomes $CHROMS ==="
echo

# --- Variants branch -----------------------------------------------------------
raw_missing=0
for c in $CHROMS; do
    [[ -s "$(raw_vcf "$c")" && -s "$(raw_vcf "$c").tbi" ]] || raw_missing=1
done

extract_needed=0
for c in $CHROMS; do
    [[ -s "$OUT/chr${c}_${SAMPLE_TAG}.vcf.gz" && -s "$OUT/chr${c}_${SAMPLE_TAG}.vcf.gz.tbi" ]] || extract_needed=1
done

qc_needed=$extract_needed
[[ -s "$QC_DIR/genome_qc_summary.tsv" && -s "$FIG_DIR/population_composition.png" ]] || qc_needed=1
[[ "${FORCE_QC:-0}" == 1 ]] && qc_needed=1

dep=()
if [[ "$raw_missing" == 1 ]]; then
    DL=$(submit download download.pbs)
    dep=(-W "depend=afterok:$DL")
    echo "[variants] raw VCF download:        $DL"
    extract_needed=1
else
    echo "[variants] raw VCFs present          (skipped)"
fi

if [[ "$extract_needed" == 1 ]]; then
    EXT=$(submit "extract_${SAMPLE_TAG}" extract_samples.pbs "${dep[@]}")
    dep=(-W "depend=afterok:$EXT")
    echo "[variants] selection + extraction:  $EXT"
else
    dep=()
    echo "[variants] extracted VCFs present    (skipped)"
fi

if [[ "$qc_needed" == 1 ]]; then
    QC=$(submit "qc_${SAMPLE_TAG}" qc_and_plots.pbs "${dep[@]}")
    echo "[variants] QC + figures:            $QC"
else
    echo "[variants] QC + figures present      (skipped; FORCE_QC=1 to redo)"
fi

# --- Annotation branch -------------------------------------------------------
if [[ "${FORCE_ANNOTATION:-0}" != 1 && -s "$ANNOT_EXTENDED" && -s "$FAMILY_TABLE" \
      && "$ANNOT_EXTENDED" -nt "$ANNOT_AUTOSOMES" ]]; then
    echo "[annotation] extended table present  (skipped; FORCE_ANNOTATION=1 to rebuild)"
else
    ANN=$(submit annotation annotation.pbs -v "FORCE_ANNOTATION=${FORCE_ANNOTATION:-0}")
    echo "[annotation] annotation chain:       $ANN"
fi

cat << EOF_INFO

Monitor:  qstat -u \$USER
Logs:     $LOG_DIR/{download,extract_${SAMPLE_TAG},qc_${SAMPLE_TAG},annotation}.log
Outputs:  $OUT/                  (VCFs, AF/MAF per super-population)
          $QC_DIR/, $FIG_DIR/    (QC tables, figures)
          $ANNOT_EXTENDED
          $FAMILY_TABLE
EOF_INFO
