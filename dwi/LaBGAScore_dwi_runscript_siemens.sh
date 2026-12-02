#!/bin/bash

HOME_DIR=/data/proj_SY-NAPS/proj_SY-NAPS_WP2   # project-specific home directory

#----------------------------------------------------------------------------------------#

CODE_DIR="$HOME_DIR/code/dwi"

subject_id=$1

if [[ -z "$subject_id" ]]; then
    echo "Usage: $0 <subject_id>"
    exit 1
fi

DWI_DIR="$HOME_DIR/sourcedata/$subject_id/dwi"

mkdir -p "$HOME_DIR/BIDS/$subject_id/dwi" "$HOME_DIR/derivatives/dwi_preproc/$subject_id" "$HOME_DIR/firstlevel/dwi_smi/$subject_id"

BIDS_DIR="$HOME_DIR/BIDS/$subject_id/dwi"
PREPROC_DIR="$HOME_DIR/derivatives/dwi_preproc/$subject_id"
SMI_DIR="$HOME_DIR/firstlevel/dwi_smi/$subject_id"

bash "$CODE_DIR/LaBGAScore_dwi_dicom2mif_siemens.sh" $DWI_DIR/ "$PREPROC_DIR/raw"

echo "Finished converting DICOM to MIF for subject $subject_id"

linear_files=($(ls "$PREPROC_DIR/raw" | grep -E 'linear_TE[1-4]_AP.mif$'))
spherical_files=($(ls "$PREPROC_DIR/raw" | grep -E 'spherical_TE[1-4]_AP.mif$'))
planar_files=($(ls "$PREPROC_DIR/raw" | grep -E 'planar_TE[1-4]_AP.mif$'))

bdeltas=()
# Get the bdelta values for each sequence type
for file in "${linear_files[@]}"; do
    bdeltas+=(1)
done
for file in "${spherical_files[@]}"; do
    bdeltas+=(0)
done
for file in "${planar_files[@]}"; do
    bdeltas+=(-0.5)
done

curr_dir=$(pwd)

cd "$PREPROC_DIR/raw"

echo "Running command with the following parameters:"
echo "DWI files: $(IFS=,; echo "${linear_files[*]},${spherical_files[*]},${planar_files[*]}")"
echo "bdelta values: $(IFS=,; echo "${bdeltas[*]}")"

bash "$CODE_DIR/LaBGAScore_dwi_preproc_siemens.sh" \
        --dwis $(IFS=,; echo "${linear_files[*]},${spherical_files[*]},${planar_files[*]}") \
        --bdelta $(IFS=,; echo "${bdeltas[*]}") --b0pair b0_pair.mif --output_dir $PREPROC_DIR --nthreads 20

echo "Finished preprocessing DWI data for subject $subject_id"

cd $SMI_DIR

LD_LIBRARY_PATH=/opt/MATLAB/2021a/bin/glnxa64:$LD_LIBRARY_PATH /opt/anaconda3/envs/dwi_smi/bin/python "$CODE_DIR/LaBGAScore_dwi_dwi2smi_siemens.py" \
    --dwi "$PREPROC_DIR/dwi.mif" --noise "$PREPROC_DIR/preprocessing/noiselevel.mif" \
    --grad "$PREPROC_DIR/tmp/gbtable.txt" --nthreads 20 --output "${subject_id}_desc-smi_dwi.mif"

echo "Finished SMI processing of DWI data for subject $subject_id"

cd $PREPROC_DIR
mv dwi.nii.gz "${subject_id}_desc-preproc_dwi.nii.gz"                                       # BIDS-convert preprocessed NIfTIs (EJ 2026-12-01)
mv bzero.nii.gz "${subject_id}_desc-preproc_bzero.nii.gz"                                   # BIDS-convert bzero NIfTIs (EJ 2026-12-01)
mv mask.mif "${subject_id}_desc-preproc_mask.mif"                                           # BIDS-convert mask (EJ 2026-12-01)
mv tmp/gbtable.txt "${subject_id}_desc-preproc_gbtable.txt"                                 # Move and BIDS-convert gradient table .txt file to main preprocessing folder (EJ 2026-12-01)                              
mv preprocessing/dwimotioncorrect-tmp*/motion.txt "${subject_id}_desc-preproc_motion.txt"   # Move and BIDS-convert motion .txt file to main preprocessing folder (EJ 2026-12-01)
mv preprocessing/dwi_raw.nii.gz "$BIDS_DIR/${subject_id}_dwi.nii.gz"                        # Move and BIDS-convert concatenated raw diffusion NIfTIs (EJ 2026-12-01)

# Remove redundant preprocessing output and subject log (EJ 2026-12-01)
rm dwi.mif
rm -r preprocessing
rm -r raw
rm -r tmp
cd ..
rm logs/sub-clbpci18_*.log 

cd $HOME_DIR
