#!/bin/bash -e

DICOM_FOLDER="$1"
OUTPUT_FOLDER="$2"

if [[ -z "$DICOM_FOLDER" || -z "$OUTPUT_FOLDER" ]]; then
    echo "Usage: $0 <DICOM_FOLDER> <OUTPUT_FOLDER>"
    exit 1
fi

mkdir -p "$OUTPUT_FOLDER"

# Files on the Cima.X are named {number}-{seq}
# We're interested in the following sequences:
# {number}-ep2d_diff_fwf_spherical_TE2
# {number}-ep2d_diff_fwf_spherical_TE2_RPE
# {number}-ep2d_diff_fwf_planar_TE2
# {number}-ep2d_diff_linear_TE1
# {number}-ep2d_diff_linear_TE2
# {number}-ep2d_diff_linear_TE3
# {number}-ep2d_diff_linear_TE4

files=($(ls "$DICOM_FOLDER" | grep -E 'ep2d_diff_(fwf_)?(spherical|planar|linear)_TE[1-4](_RPE)?$'))

echo "Found the following DICOM files in $DICOM_FOLDER:"
echo "${files[@]}"

seqs=()

# We convert the files to MRtrix format and rename them according to the sequence type and phase encoding direction
for file in "${files[@]}"; do
    seq=$(echo "$file" | grep -oE 'ep2d_diff_(fwf_)?(spherical|planar|linear)_TE[1-4]' | sed 's/ep2d_diff_//;s/fwf_//')
    if [[ "$file" =~ _RPE$ ]]; then
        phase="PA"
        mrconvert "$DICOM_FOLDER/$file" "$OUTPUT_FOLDER/${seq}_${phase}.mif" -set_property PhaseEncodingDirection j -set_property comments "" -force -quiet
    else
        phase="AP"
        mrconvert "$DICOM_FOLDER/$file" "$OUTPUT_FOLDER/${seq}_${phase}.mif" -set_property PhaseEncodingDirection j- -set_property comments "" -force -quiet
    fi
    seqs+=("${seq}_${phase}.mif")
done

# From the PA file and corresponding AP we create a b0 pair for topup
PA_file=$(ls "$OUTPUT_FOLDER" | grep -E '_PA.mif$')
# Match the corresponding AP file
AP_file=$(ls "$OUTPUT_FOLDER" | grep -E '_AP.mif$' | grep -E "${PA_file%_PA.mif}_AP.mif$")

echo "Creating b0 pair for topup from $PA_file and $AP_file"

dwiextract "$OUTPUT_FOLDER/$PA_file" -bzero - -quiet | mrmath - mean -axis 3 - -quiet | mrconvert - "$OUTPUT_FOLDER/b0_pa.mif" -set_property PhaseEncodingDirection j -set_property comments "" -force -quiet
dwiextract "$OUTPUT_FOLDER/$AP_file" -bzero - -quiet | mrmath - mean -axis 3 - -quiet | mrconvert - "$OUTPUT_FOLDER/b0_ap.mif" -set_property PhaseEncodingDirection j- -set_property comments "" -force -quiet

# Register the two b0 images to each other and create a pair for topup
mrconvert "$OUTPUT_FOLDER/b0_ap.mif" "$OUTPUT_FOLDER/b0_ap.nii.gz" -force -quiet
mrconvert "$OUTPUT_FOLDER/b0_pa.mif" "$OUTPUT_FOLDER/b0_pa.nii.gz" -force -quiet
antsRegistrationSyN.sh -d 3 -f "$OUTPUT_FOLDER/b0_ap.nii.gz" -m "$OUTPUT_FOLDER/b0_pa.nii.gz" -o "$OUTPUT_FOLDER/ants_" -t r > /dev/null
ConvertTransformFile 3 $OUTPUT_FOLDER/ants_0GenericAffine.mat $OUTPUT_FOLDER/ants_0GenericAffine.txt
transformconvert $OUTPUT_FOLDER/ants_0GenericAffine.txt itk_import $OUTPUT_FOLDER/DWI_to_T1w_mrtrix.txt -force -quiet
mrtransform "$OUTPUT_FOLDER/b0_pa.mif" "$OUTPUT_FOLDER/b0_pa.mif" -linear "$OUTPUT_FOLDER/DWI_to_T1w_mrtrix.txt" -force -quiet
mrcat "$OUTPUT_FOLDER/b0_ap.mif" "$OUTPUT_FOLDER/b0_pa.mif" "$OUTPUT_FOLDER/b0_pair.mif" -force -quiet

template_file="$OUTPUT_FOLDER/linear_TE1_AP.mif"

# Register all images to the linear_m image
for seq in "${seqs[@]}"; do
    seq_no_extension="${seq%.mif}"
    dwiextract "$OUTPUT_FOLDER/${seq_no_extension}.mif" -bzero - | mrmath - mean -axis 3 $OUTPUT_FOLDER/${seq_no_extension}_b0.nii.gz -force -quiet
    antsRegistrationSyN.sh -d 3 -f "$OUTPUT_FOLDER/b0_ap.nii.gz"  -m "$OUTPUT_FOLDER/${seq_no_extension}_b0.nii.gz" -o "$OUTPUT_FOLDER/ants_${seq_no_extension}_" -t r > /dev/null  
    ConvertTransformFile 3 $OUTPUT_FOLDER/ants_${seq_no_extension}_0GenericAffine.mat $OUTPUT_FOLDER/ants_${seq_no_extension}_0GenericAffine.txt
    transformconvert $OUTPUT_FOLDER/ants_${seq_no_extension}_0GenericAffine.txt itk_import $OUTPUT_FOLDER/${seq_no_extension}_to_linear_mrtrix.txt -force -quiet
    mrtransform "$OUTPUT_FOLDER/${seq_no_extension}.mif" "$OUTPUT_FOLDER/${seq_no_extension}.mif" -linear "$OUTPUT_FOLDER/${seq_no_extension}_to_linear_mrtrix.txt" -template "$template_file" -force -quiet
    # mrtransform "$OUTPUT_FOLDER/${seq}_p.mif" "$OUTPUT_FOLDER/${seq}_p.mif" -linear "$OUTPUT_FOLDER/${seq}_to_linear_mrtrix.txt" -template "$OUTPUT_FOLDER/linear_m.mif" -force
    echo "Registered $seq to $OUTPUT_FOLDER/b0_ap.nii.gz"
done