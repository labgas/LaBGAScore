#!/bin/bash -e

################################################################################
# Diffusion MRI Preprocessing Pipeline
################################################################################
# Multi-shell dMRI preprocessing with denoising, motion correction, and
# distortion correction. See README.md for full documentation.
################################################################################

if [ "$#" -lt 5 ]; then
    echo "Usage: $0 --dwis dwi1,dwi2,... --phases ph1,ph2,... --bdelta bdelta1,bdelta2,... --b0pair b0_pair --output_dir /path/to/output [--nthreads N] --T1 /path/to/T1"
    exit 1
fi

# ===== PARSE COMMAND LINE ARGUMENTS =====
dwis=()
phases=()
pes=()
bdeltas=()
section=""
b0_pair=""
nthreads=1          # Number of parallel threads
output_dir=""      # Output directory path
T1=""              # T1-weighted image path
while [[ $# -gt 0 ]]; do
    case "$1" in
        --dwis)
            shift
            IFS=',' read -ra dwis <<< "$1"
            for i in "${!dwis[@]}"; do
                dwis[$i]="$(realpath "${dwis[$i]}")"
            done
            shift
            ;;
        --phases)
            shift
            IFS=',' read -ra phases <<< "$1"
            for i in "${!phases[@]}"; do
                phases[$i]="$(realpath "${phases[$i]}")"
            done
            shift
            ;;
        --bdelta)
            shift
            IFS=',' read -ra bdeltas <<< "$1"
            shift
            ;;
        --b0pair)
            b0_pair="$(realpath "$2")"
            shift 2
            ;;
        --nthreads)
            nthreads="$2"
            shift 2
            ;;
        --output_dir)
            output_dir="$(realpath "$2")"
            shift 2
            ;;
        --T1)
            T1="$(realpath "$2")"
            shift 2
            ;;
        *)
            echo "Error: Unexpected argument '$1'";
            exit 1
            ;;
    esac
done

if [[ -z "$output_dir" ]]; then
    echo "Error: --output_dir must be specified."
    exit 2
fi

mkdir -p "$output_dir"/tmp
mkdir -p "$output_dir"/preprocessing

raw_dir="$output_dir/tmp"                    # Temporary files
preproc_dir="$output_dir/preprocessing"      # Preprocessing outputs

dwi_sizes=()  # Number of volumes per DWI
files=()      # DWI file paths
b0_files=()

# ===== PROCESS EACH DWI ACQUISITION =====
for i in "${!dwis[@]}"; do
    dwi="${dwis[$i]}"
    bdelta="${bdeltas[$i]}"
    outname="$raw_dir/$(basename "${dwi%/}")"

    # Extract image dimensions
    dwi_size=$(mrinfo "$dwi" -size | awk '{print $NF}')
    dwi_sizes+=("$dwi_size")

    # Extract echo time from header
    echo_time=$(mrinfo "$dwi" -property EchoTime | awk '{print $NF}')
    
    # Export gradient table and phase encoding
    mrinfo "$dwi" -export_grad_mrtrix "$raw_dir/gbtable_$i.txt" -force
    mrinfo "$dwi" -force -petable > "$raw_dir/petable_$i.txt"
    if [[ $(awk '{print NF}' "$raw_dir/petable_$i.txt" | sort -nu | tail -n 1) -eq 3 ]]; then
        readout_time=$(mrinfo "$dwi" -property EstimatedTotalReadoutTime | awk '{print $NF}')
        if [[ -z "$readout_time" || "$readout_time" == "unknown" ]]; then
            readout_time="0.06"
        fi
        awk -v readout_time="$readout_time" '{print $0, readout_time}' "$raw_dir/petable_$i.txt" > "$raw_dir/petable_${i}_tmp.txt" && mv "$raw_dir/petable_${i}_tmp.txt" "$raw_dir/petable_$i.txt"
    fi

    # Determine echo time units and standardize
    max_echo_time=$(awk '($0 !~ /^#/ && $0 !~ /Bdelta/ && $0 !~ /EchoTime/) {if($5>max) max=$5} END{print max+0}' "$raw_dir/gbtable_$i.txt")
    et="$echo_time"
    if (( $(echo "$max_echo_time < 10" | bc -l) )); then
        et=$(awk "BEGIN {printf \"%d\", $echo_time * 1000}")
    else
        et=$(awk "BEGIN {printf \"%d\", $echo_time}")
    fi
    awk -v bdelta="$bdelta" -v echo_time="$et" '($0 !~ /^#/ && $0 !~ /Bdelta/ && $0 !~ /EchoTime/) {print $0, bdelta, echo_time}' "$raw_dir/gbtable_$i.txt" > "$raw_dir/gbtable_${i}_tmp.txt" && mv "$raw_dir/gbtable_${i}_tmp.txt" "$raw_dir/gbtable_$i.txt"

    mrconvert "$dwi" "$outname" -set_property Bdelta $bdelta -import_pe_topup "$raw_dir/petable_$i.txt" -force
    dwiextract "$outname" -bzero - | mrmath - mean -axis 3 - | mrconvert - "${outname}_b0.mif" -force
    files+=("$outname")
    b0_files+=("${outname}_b0.mif")
done

# ===== MERGE GRADIENT TABLES AND CREATE FSL FORMAT =====
# Concatenate all individual gradient tables
> "$raw_dir/gbtable.txt"
for i in "${!dwis[@]}"; do
    awk '($0 !~ /^#/) {if ($4 == 0) $5 = 1; print}' "$raw_dir/gbtable_$i.txt" >> "$raw_dir/gbtable.txt"
done

# Convert to FSL format: bvec, bval, bdelta, TE
awk '{print $1, $2, $3}' "$raw_dir/gbtable.txt" | awk '
{
    a[NR]=$1; b[NR]=$2; c[NR]=$3
}
END {
    for(i=1;i<=NR;i++) printf "%s%s", a[i], (i==NR?ORS:OFS)
    for(i=1;i<=NR;i++) printf "%s%s", b[i], (i==NR?ORS:OFS)
    for(i=1;i<=NR;i++) printf "%s%s", c[i], (i==NR?ORS:OFS)
}
' OFS=' ' > "$raw_dir/dwi.bvec"
awk '{print $4}' "$raw_dir/gbtable.txt" > "$raw_dir/dwi.bval"
awk '{print $5}' "$raw_dir/gbtable.txt" > "$raw_dir/dwi.bdelta"
awk '{print $6}' "$raw_dir/gbtable.txt" > "$raw_dir/dwi.TE"

# ===== CONCATENATE AND MASK =====
# Merge DWI volumes along 4th dimension, scale by 100
mrcat -axis 3 ${files[@]} - | mrcalc - 100 -div "$preproc_dir/dwi_raw.mif" -force

# Merge phase images if they exist
if [ ${#phases[@]} -gt 0 ]; then
    mrcat -axis 3 ${phases[@]} "$preproc_dir/phase_raw.mif" -force
fi

# Generate and dilate brain mask
dwi2mask "$preproc_dir/dwi_raw.mif" "$preproc_dir/dwi_mask.mif" -force
maskfilter "$preproc_dir/dwi_mask.mif" dilate "$preproc_dir/dwi_mask.mif" -npass 2 -force

cd "$preproc_dir"

# If phase images exist, do complex denoising with phase correction, otherwise do standard denoising
if [ ${#phases[@]} -gt 0 ]; then
    echo "Phase images detected. Performing denoising with phase correction."
    # ===== DENOISING WITH PHASE CORRECTION =====
    # Convert to complex representation
    mrcalc dwi_raw.mif phase_raw.mif -polar complex.mif -force
    # First denoising pass
    dwidenoise complex.mif complex_denoised.mif -mask dwi_mask.mif -noise noiselevel.mif -force -nthreads $nthreads
    # Apply phase correction
    mrcalc complex.mif complex_denoised.mif complex_denoised.mif -abs 0.0000001 -add -div -conj -mult complex_pc.mif -force
    # Second denoising pass
    dwidenoise complex_pc.mif denoised_pc.mif -mask dwi_mask.mif -noise noiselevel_pc.mif -force -nthreads $nthreads
    # Extract magnitude
    mrcalc denoised_pc.mif -real denoise.mif -force
else
    echo "No phase images detected. Performing standard denoising."
    # ===== DENOISING WITHOUT PHASE CORRECTION =====
    dwidenoise dwi_raw.mif denoise.mif -mask dwi_mask.mif -noise noiselevel.mif -force -nthreads $nthreads
fi

# ===== GIBBS RINGING REMOVAL =====
mrcalc denoise.mif -abs -nthreads $nthreads - | mrdegibbs - degibbs.mif -nthreads $nthreads -force

cd ..

# ===== DISTORTION CORRECTION =====
if [[ -n "$b0_pair" ]]; then
    # TOPUP DISTORTION CORRECTION (with reverse phase encoding)
    mrconvert "$b0_pair" "$preproc_dir/b0pair.nii" -force
    cd "$preproc_dir"
    
    echo "0 1 0 0.06" > acqp.txt
    echo "0 -1 0 0.06" >> acqp.txt
    topup --imain=b0pair --datain=acqp.txt --config=b02b0 --out=topup --fout=fieldmap --iout=b0unwarp
else
    echo "Running SyN B0 DISCO distortion correction."
    cd "$preproc_dir"
    
    # Create input/output directories for synb0-disco
    synb0_scratch=$(mktemp -d)
    mkdir -p "$synb0_scratch/INPUTS" "$synb0_scratch/OUTPUTS"

    # Create a bzero_raw.nii.gz file from the lowest TE
    dwiextract dwi_raw.mif -bzero - | mrconvert - bzero_raw.nii.gz -coord 3 0 -force
    
    # Copy B0 image to input directory
    cp bzero_raw.nii.gz "$synb0_scratch/INPUTS/b0.nii.gz"
    mrconvert "$T1" "$synb0_scratch/INPUTS/T1.nii.gz"

    echo "0 1 0 0.06" > "$synb0_scratch/INPUTS/acqparams.txt"
    echo "0 1 0 0" >> "$synb0_scratch/INPUTS/acqparams.txt"
    
    # Run synb0-disco container with apptainer
    apptainer run -e \
        -B "$synb0_scratch/INPUTS/:/INPUTS/" \
        -B "$synb0_scratch/OUTPUTS:/OUTPUTS/" \
        -B "$FS_LICENSE:/extra/freesurfer/license.txt" \
        /LOCALDATA/sleyse4/synb0-disco_v3.1.sif
    
    # Copy fieldmap output
    cp "$synb0_scratch/OUTPUTS/topup_fieldcoef.nii.gz" fieldmap.nii.gz
    
    # Cleanup
    rm -rf "$synb0_scratch"
fi

cd "$preproc_dir"

# ===== BRAIN MASK EXTRACTION =====
dwiextract dwi_raw.mif -bzero - | mrconvert - bzero_raw.nii.gz -coord 3 0 -force
#mri_synthstrip -i bzero_raw.nii.gz -m reconmask.nii.gz -o reconmask.nii.gz
#mrconvert reconmask.nii.gz reconmask.mif -force
dwi2mask dwi_raw.mif reconmask.mif -force

# ===== PREPARE FOR MOTION CORRECTION =====
mrinfo -export_grad_mrtrix gbtable.txt dwi_raw.mif -force
mrinfo dwi_raw.mif -force -petable > petable_raw.txt
# Ensure 4 columns in petable
if [[ $(awk '{print NF}' petable_raw.txt | sort -nu | tail -n 1) -eq 3 ]]; then
    readout_time=$(mrinfo "$dwi" -property EstimatedTotalReadoutTime | awk '{print $NF}')
    if [[ -z "$readout_time" || "$readout_time" == "unknown" ]]; then
        readout_time="0.06"
    fi
    awk -v readout_time="$readout_time" '{print $0, readout_time}' petable_raw.txt > petable_raw_tmp.txt && mv petable_raw_tmp.txt petable_raw.txt
fi
echo "${dwi_sizes[@]}" > dwi_sizes.txt

mrconvert dwi_raw.mif dwi_raw.nii.gz -force

# ===== CALCULATE SHELL LMAX VALUES =====
# Determine optimal spherical harmonic order per shell and create modified gradient table for motion correction
# does not work with b-value, b-delta and TE, so we create a custom gradient table with unique b-values
python <<END
import numpy as np
e = np.loadtxt('gbtable.txt')[...,:4];
e[:, 3] = np.round(e[:, 3], -2);
bdelta = np.loadtxt('$raw_dir/dwi.bdelta');
sizes = np.loadtxt('dwi_sizes.txt').astype(int);
b0idx = e[:,3] < 50;
e[b0idx,:3] = [0,0,1];
curr_idx = 0;
shell_lmax = []
n = [(l+1)*(l+2)//2 for l in range(0,8+1,2)]
for i, size in enumerate(sizes):
    _, idx = np.unique(e[curr_idx:curr_idx+size, 3], axis=0, return_index=True)
    unique_bvals = e[curr_idx:curr_idx+size, 3][np.sort(idx)]
    print(f"Current acquisition {i+1}: unique b-values = {unique_bvals}")
    for bval in unique_bvals:
        idx = np.array([j for j in range(size) if np.all(e[curr_idx+j, 3] == bval)])
        nn = max([a for a in n if a <= len(idx)]) if (bval > 10.0 and bdelta[curr_idx] != 0) else 1
        shell_lmax.append(int(np.sqrt(1 + 8 * nn) - 3) // 2)
    e[curr_idx:curr_idx+size, 3] += 20000*i
    curr_idx += size
np.savetxt('shell_lmax.txt', shell_lmax, fmt='%d')
np.savetxt('gbtable_artificial.txt', e, fmt=['%+1.5f', '%+1.5f', '%+1.5f', '%5d'])
END

# ===== PREPARE WEIGHTS AND MOTION CORRECTION =====
# Create comma-separated lmax list
lmax=$(paste -sd, shell_lmax.txt)
echo lmax values per shell: $lmax


# Extract image dimensions
read -r nx ny nz nvol <<< $(mrinfo degibbs.mif -size)

# Create uniform weights
weights="weights.txt"
yes 1 | head -n $((nz * nvol)) | paste -d' ' - - - - | head -n $nz | awk -v nvol=$nvol '{for(i=1;i<=nvol;i++) printf "1 "; print ""}' > "$weights"


n_b0s=${#b0_files[@]}

weights_b0s="weights_b0s.txt"
yes 1 | head -n $((nz * n_b0s)) | paste -d' ' - - - - | head -n $nz | awk -v nvol=$n_b0s '{for(i=1;i<=nvol;i++) printf "1 "; print ""}' > "$weights_b0s"

# ===== MOTION CORRECTION =====
/data/master_github_repos/shard-recon/bin/dwimotioncorrect \
    degibbs.mif \
    -mask reconmask.mif \
    -lmax "$lmax" \
    postmc-mssh.mif \
    -fieldmap fieldmap.nii.gz \
    -fieldidx 0 \
    -rlmax 4,2,0 \
    -mb 2 \
    -grad gbtable_artificial.txt \
    -force \
    -nthreads $nthreads \
    -nocleanup \
    -fixedweights "$weights" \
    -pe_table petable_raw.txt
    # -fixedmotion postmc_b0s_motion_expanded.txt

# ===== CONVERT MSSH TO DWI SIGNAL =====
# Convert spherical harmonic coefficients back to DWI amplitudes
mssh2amp postmc-mssh.mif gbtable_artificial.txt postmc-dwi.mif -nonnegative -force -nthreads $nthreads

# ===== BIAS FIELD CORRECTION =====
# Use ANTS-based correction for B1 inhomogeneities
dwibiascorrect ants postmc-dwi.mif postmc-dwi-bc.mif -bias biasfield.mif -nthreads $nthreads -force

# ===== GENERATE OUTPUT FILES =====
# Save preprocessed DWI in multiple formats
mrconvert postmc-dwi-bc.mif "$output_dir/dwi.nii.gz" -set_property comments "Preprocessed dMRI data." -force
mrconvert postmc-dwi-bc.mif "$output_dir/dwi.mif" -set_property comments "Preprocessed dMRI data." -force

# Extract B0 and generate final mask
dwiextract postmc-dwi-bc.mif -bzero - | mrconvert - "$output_dir/bzero.nii.gz" -coord 3 0 -force
#mri_synthstrip -i "$output_dir/bzero.nii.gz" -m "$output_dir/mask.nii.gz" -o "$output_dir/mask.nii.gz"
#mrconvert "$output_dir/mask.nii.gz" "$output_dir/mask.mif" -force
dwi2mask postmc-dwi-bc.mif $output_dir/mask.mif -force

cd ..