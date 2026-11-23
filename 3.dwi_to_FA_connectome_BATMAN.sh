#!/bin/bash


# Created by Drs Wang and Thompson-Lake 
# June 2023 WVU RNI
# Up to date version at https://github.com/pengwg/neuro_script

# Requires files in BIDS naming format
# Softwares required: mrtrix3, FSL, ANTs, Matlab
# Requires segmentation and fs_default.txt from freesurfer

# functions within the script: 
# Combines the PA files into single file
# Performs denoising and degibbs correction on the DWI data.
# Performs preprocessing steps including b0 extraction, topup, eddy, and bias correction using ANTs.
# Estimates the response function for spherical deconvolution.
# Generates fiber orientation distributions (FODs).
# Performs intensity normalization and saves the normalized FODs.
# Runs DTIFIT to generate diffusion tensor images (DTI).
# Finds and converts the anatomical T1 image to the MIF format.
# Registers T1 image to DWI space and generates 5TT (tissue type) segmentation and seed masks.
# Performs tractography using tckgen and sifts the tracks using tcksift.
# Converts the FreeSurfer parcellation to format and computes the connectome using tck2connectome.

# BATMAN4 edits: commented out SIFT1, Freesurfer folder location changed, added mrview popups for QC, mrconvert T1_FS_correg to a mif file for viewing

#---------------------  User's variables to be modified ---------------------

cores=12

# Absolute or relative path of the data folder to where the script located
data_path=/mnt/evo/FUS-RCT

num_tracks=10M

# Set to 0 to disable quality control popup
QC=0

# Freesurfer subject path
export SUBJECTS_DIR=/mnt/evo/FS

#---------------------------------------------------------------------------

cd $(dirname %0)

basedir=$(pwd)

YELLOW='\033[0;33m'
GREEN='\033[0;32m'
NC='\033[0m'
BOLD='\033[1m'

sub_nums=(001 002 005 006 009 010 011 012 013 014 015 016 018 020 021 022 023 025)
ses_nums=(ses-1-00 ses-1-01 ses-1-07 ses-1-30 ses-1-90 ses-2-00 ses-2-01 ses-2-07 ses-2-30 ses-2-90)

for num in "${sub_nums[@]}"; do
for ses in "${ses_nums[@]}"; do
    sub_name="sub-OUDRC0$num"
    dwi_path=$data_path/$sub_name/$ses/dwi
    
    if [[ ! -d $dwi_path ]]; then
        echo "$dwi_path does not exist!"
        continue
    fi
    
    printf "\n${YELLOW}Entering ${dwi_path} ...$NC\n"
    cd ${dwi_path}

    mkdir -p mrtrix3

# Search NIFTIs by HIGH_RES and 2mm_PA in filesnames and convert them to mif
    sub_dwi_nii=$(ls *acq-hardi_dwi.nii.gz | head -n 1)
    if [ -z "$sub_dwi_nii" ]; then
        echo -e "${YELLOW}DWI files not found.$NC"
        cd $basedir
        continue
    fi
    sub_dwi=$(echo "$sub_dwi_nii" | sed 's/\.nii.*$//')
    
# The following use the session path to construct subject name, e.g. /FUS/sub-212/ses-1/dwi -> sub-212_ses-1    
    sub_ses_name="${sub_name}_$ses"
    
    if ! [ -f "mrtrix3/$sub_ses_name.mif" ]; then
        mrconvert $sub_dwi_nii mrtrix3/$sub_ses_name.mif -fslgrad $sub_dwi.bvec $sub_dwi.bval    
    fi
    
    sub_PA_niis=$(ls *acq-hardi_dir-pa_run*.nii*)
    for sub_PA_nii in $sub_PA_niis; do
        sub_PA=$(echo "$sub_PA_nii" | sed 's/\.nii.*$//')
        if ! [ -f "mrtrix3/$sub_PA.mif" ]; then
            mrconvert $sub_PA_nii mrtrix3/$sub_PA.mif
        fi
    done
    
    cd mrtrix3
    
# Denoise and degibbs
    if ! [ -f "${sub_ses_name}_den.mif" ]; then
        dwidenoise $sub_ses_name.mif ${sub_ses_name}_den.mif -noise noise.mif -nthreads $cores -force
        
        # Clean up and exit if user presses Ctrl->C
        if ! [ $? -eq 0 ]; then
            rm ${sub_ses_name}_den.mif noise.mif
            exit 1
        fi
        mrcalc $sub_ses_name.mif  ${sub_ses_name}_den.mif -subtract residual.mif -force
    fi
    
    if ! [ -f "${sub_ses_name}_den_unr.mif" ]; then
        mrdegibbs ${sub_ses_name}_den.mif ${sub_ses_name}_den_unr.mif -nthreads $cores -force
        
        # Clean up and exit if user presses Ctrl->C
        if ! [ $? -eq 0 ]; then
            rm ${sub_ses_name}_den_unr.mif
            exit 1
        fi
    fi 
    
    # Check 3 PAs alignment
    if ! [ $QC -eq 0 ]; then
        mapfile -t PA_files < <(find . -type f -name \*2mm_PA\*)
        mrview ${PA_files[0]} -overlay.load ${PA_files[1]} -overlay.load ${PA_files[2]} &
    fi       

# Shard-Recon in-slice motion correction
    if ! [ -f "${sub_ses_name}_den_unr_mc.mif" ]; then
        dwimotioncorrect ${sub_ses_name}_den_unr.mif ${sub_ses_name}_den_unr_sh.mif -fslgrad ${dwi_path}/$sub_dwi.bvec ${dwi_path}/$sub_dwi.bval -nthreads $cores -force
        
        # Clean up and exit if user presses Ctrl->C
        if ! [ $? -eq 0 ]; then
            rm ${sub_ses_name}_den_unr_sh.mif
            exit 1
        fi
        mrinfo ${sub_ses_name}_den_unr.mif -export_grad_mrtrix $sub_dwi.b -force
        mssh2amp ${sub_ses_name}_den_unr_sh.mif $sub_dwi.b ${sub_ses_name}_den_unr_mc.mif -force
        # cp ${sub_ses_name}_den_unr.mif ${sub_ses_name}_den_unr_mc.mif
    fi

# Compute b0 AP and PA
    if ! [ -f b0_pair.mif ]; then
        dwiextract ${sub_ses_name}_den_unr_mc.mif - -bzero | mrmath - mean mean_b0_AP.mif -axis 3 -force
        mrcat *acq-hardi_dir-pa_run*.mif -axis 3 - | mrmath - mean mean_b0_PA.mif -axis 3 -force
        mrcat mean_b0_AP.mif mean_b0_PA.mif -axis 3 b0_pair.mif
    fi   
    
# Wrapper for FSL's topup and eddy
    if ! [ -f "${sub_ses_name}_den_unr_mc_preproc.mif" ]; then
        dwifslpreproc ${sub_ses_name}_den_unr_mc.mif ${sub_ses_name}_den_unr_mc_preproc.mif -pe_dir AP -rpe_pair -se_epi b0_pair.mif -topup_options " --nthr="$cores -eddy_options " --slm=linear --data_is_shelled"
        # cp ${sub_ses_name}_den_unr_mc.mif ${sub_ses_name}_den_unr_mc_preproc.mif
        # Clean up and exit if user presses Ctrl->C
        if ! [ $? -eq 0 ]; then
            rm ${sub_ses_name}_den_unr_mc_preproc.mif
            exit 1
        fi
    fi

# Bias correction with ANTs
    if ! [ -f "${sub_ses_name}_den_unr_mc_preproc_unbiased.mif" ]; then
        dwibiascorrect ants ${sub_ses_name}_den_unr_mc_preproc.mif ${sub_ses_name}_den_unr_mc_preproc_unbiased.mif -bias bias_mc.mif -nthreads $cores -force
        if ! [ $? -eq 0 ]; then
            rm ${sub_ses_name}_den_unr_mc_preproc_unbiased.mif 
            exit 1
        fi
        
        dwiextract ${sub_ses_name}_den_unr_mc_preproc_unbiased.mif - -bzero | mrmath - mean mean_b0_preprocessed_mc.mif -axis 3 -force
        mrconvert mean_b0_preprocessed_mc.mif mean_b0_preprocessed_mc.nii.gz -force
    fi
    
    if ! [ $QC -eq 0 ]; then
        mrview ${sub_ses_name}_den_unr_mc_preproc_unbiased.mif -overlay.load bias_mc.mif &
    fi
       
# Estimate response function(s) for spherical deconvolution
    if ! [ -f "wm_mc.txt" ]; then
        dwi2response dhollander ${sub_ses_name}_den_unr_mc_preproc_unbiased.mif wm_mc.txt gm_mc.txt csf_mc.txt -force -nthreads $cores
        
        # Continue script if dwi2response failed
        if ! [ $? -eq 0 ]; then
            rm wm_mc.txt gm_mc.txt csf_mc.txt 
            cd $basedir
            continue
        fi
    fi    
    
    if ! [ $QC -eq 0 ]; then
        shview wm_mc.txt &
    fi
    
# Generate fibre orientation distributions
    if ! [ -f "${sub_ses_name}_den_unr_mc_preproc_unbiased_mask.nii.gz" ]; then
        #dwi2mask ${sub_ses_name}_den_unr_mc_preproc_unbiased.mif mask.mif -force -nthreads $cores
        
        mrconvert ${sub_ses_name}_den_unr_mc_preproc_unbiased.mif ${sub_ses_name}_den_unr_mc_preproc_unbiased.nii.gz -force
        bet ${sub_ses_name}_den_unr_mc_preproc_unbiased.nii.gz ${sub_ses_name}_den_unr_mc_preproc_unbiased -m -n -f 0.2  
        mrconvert ${sub_ses_name}_den_unr_mc_preproc_unbiased_mask.nii.gz mask_mc.mif
    fi
    
    if ! [ -f "wmfod_mc.mif" ]; then
        dwi2fod msmt_csd ${sub_ses_name}_den_unr_mc_preproc_unbiased.mif -mask mask_mc.mif wm_mc.txt wmfod_mc.mif gm_mc.txt gmfod_mc.mif csf_mc.txt csffod_mc.mif -nthreads $cores
        
        # Clean up and exit if user presses Ctrl->C
        if ! [ $? -eq 0 ]; then
            rm wmfod_mc.mif gmfod_mc.mif csffod_mc.mif 
            exit 1
        fi
    fi
    
# Create volume fraction for result inspection
    if ! [ -f "vf_mc.mif" ]; then
        mrconvert -coord 3 0 wmfod_mc.mif - | mrcat csffod_mc.mif gmfod_mc.mif - vf_mc.mif    
    fi      
    
    if ! [ $QC -eq 0 ]; then
        mrview ${sub_ses_name}_den_unr_mc_preproc_unbiased.mif -overlay.load vf_mc.mif &
        # display the white matter FOD on a map which shows the estimated volume fraction of each tissue
        mrview vf_mc.mif -odf.load_sh wmfod_mc.mif &
    fi
 
# Intensity normalization 
    if ! [ -f "wmfod_norm_mc.mif" ]; then
        mtnormalise wmfod_mc.mif wmfod_norm_mc.mif gmfod_mc.mif gmfod_norm_mc.mif csffod_mc.mif csffod_norm_mc.mif -mask mask_mc.mif -force -nthreads $cores
        
        # Clean up and exit if user presses Ctrl->C
        if ! [ $? -eq 0 ]; then
            rm wmfod_norm_mc.mif gmfod_norm_mc.mif csffod_norm_mc.mif
            exit 1
        fi
    fi
    
    echo -e "${GREEN}$sub_name/$ses FOD done.$NC"
    
# Run DTIFIT with weighted least squares
    if ! [ -f "${sub_ses_name}_dti_mc_V1.nii.gz" ]; then
        dtifit -k ${sub_ses_name}_den_unr_mc_preproc_unbiased.nii.gz \
               -o ${sub_ses_name}_dti_mc \
               -m ${sub_ses_name}_den_unr_mc_preproc_unbiased_mask.nii.gz \
               -r ../$sub_dwi.bvec \
               -b ../$sub_dwi.bval \
               -w
    fi
    
    echo -e "${GREEN}$sub_name/$ses DTI done.$NC"
    
    if [ ! -f "${sub_ses_name}_AD_mc.mif" ]; then
        # Computing fractional anisotropy of full 10M track file./
        dwi2tensor ${sub_ses_name}_den_unr_mc_preproc_unbiased.mif tensor_mc.mif -force -nthreads $cores
        tensor2metric tensor_mc.mif -fa ${sub_ses_name}_FA_mc.mif -force -nthreads $cores
        tensor2metric tensor_mc.mif -ad ${sub_ses_name}_AD_mc.mif -force -nthreads $cores
        tensor2metric tensor_mc.mif -rd ${sub_ses_name}_RD_mc.mif -force -nthreads $cores
    fi
# ----------------- Anatomically Constrained Tractography ---------------------

    aparc_file=$(find "$SUBJECTS_DIR" -path "${SUBJECTS_DIR}/${sub_name}*/mri/aparc+aseg.mgz" -print -quit)
    
    if ! [[ -n "$aparc_file" ]]; then
        echo -e "${YELLOW}${SUBJECTS_DIR}/${sub_name}*/mri/aparc+aseg.mgz not found.$NC ******"
        continue
    fi
    
    fs_subject_path=$(dirname "$(dirname "$aparc_file")")
    
    # Create 5tt registered T1 volume and gray matter/white matter boundary seed using freesurfer segmentation
    if ! [ -f "5tt_hsvs.mif" ]; then
        mri_convert $fs_subject_path/mri/brain.mgz T1_FS.nii.gz
        5ttgen hsvs $fs_subject_path 5tt_hsvs.mif -force -nthreads $cores
        
        # Continue script if 5ttgen failed
        if ! [ $? -eq 0 ]; then
            cd $basedir
            continue
        fi
    fi
    mri_convert $fs_subject_path/mri/aparc+aseg.mgz aparc+aseg.nii.gz
       
    cd $basedir
    continue
    
# Skip the rest of the script. Tracks will be generated in AC-PC aligned space  
# *****************************************************************************

# Register freesurfer segmentation to dwi mean_b0
    if ! [ -f "aparc+aseg_coreg.nii.gz" ]; then
        mri_synthmorph register -m rigid -t FS2dwi.lta -T FS2dwi.inv.lta T1_FS.nii.gz mean_b0_preprocessed_mc.nii.gz -g -j $cores
        lta_convert --inlta FS2dwi.lta --outitk FS2dwi.itk.txt
        transformconvert FS2dwi.itk.txt itk_import FS2dwi.matrix.txt
        
        mrtransform T1_FS.nii.gz -linear FS2dwi.matrix.txt T1_FS_coreg.nii.gz -force
        mrtransform aparc+aseg.nii.gz -linear FS2dwi.matrix.txt aparc+aseg_coreg.nii.gz -force
    fi

    labelconvert aparc+aseg_coreg.nii.gz \
                 $FREESURFER_HOME/FreeSurferColorLUT.txt \
                 $(dirname $(which mrview))/../share/mrtrix3/labelconvert/fs_default.txt \
                 fs_parcels_coreg.nii.gz -force

    # Check registration
    if ! [ $QC -eq 0 ]; then
        mrview mean_b0_preprocessed_mc.mif -overlay.load T1_FS_coreg.nii.gz -overlay.load aparc+aseg_coreg.nii.gz &
    fi

#------------------- Whole brain tracks -----------------------------    
    if ! [ -f "gmwmSeed_coreg.mif" ]; then
        mrtransform 5tt_hsvs.mif -linear FS2dwi.matrix.txt 5tt_coreg_hsvs.mif -force
        5tt2gmwmi 5tt_coreg_hsvs.mif gmwmSeed_coreg.mif -nthreads $cores -force
    fi

    if ! [ $QC -eq 0 ]; then
        mrview T1_FS_coreg.nii.gz -overlay.load 5tt_coreg_hsvs.mif &
    fi
    
# Tracks generation
    if ! [ -f "tracks_${num_tracks}.tck" ]; then
        tckgen -act 5tt_coreg_hsvs.mif -backtrack -seed_gmwmi gmwmSeed_coreg.mif -select ${num_tracks} wmfod_norm_mc.mif tracks_${num_tracks}_mc.tck -nthreads $cores
        
        # Clean up and exit if user presses Ctrl->C
        if ! [ $? -eq 0 ]; then
            rm tracks_${num_tracks}.tck
            exit 1
        fi
    fi

    # mrview ${sub_ses_name}_den_preproc_unbiased.mif -tractography.load smallerTracks_200k.tck
    if ! [ -f "sift2_${num_tracks}.txt" ]; then
        # tcksift -act 5tt_coreg.mif -term_number 100k tracks_${num_tracks}.tck wmfod_norm.mif sift2_${num_tracks}.tck -nthreads $cores
        tcksift2 -act 5tt_coreg_hsvs.mif -out_mu sift2_mu.txt -out_coeffs sift2_coeffs.txt tracks_${num_tracks}_mc.tck wmfod_norm_mc.mif sift2_${num_tracks}_mc.txt -nthreads $cores
        tckedit tracks_${num_tracks}_mc.tck -number 500k smallerTracts_500k_mc.tck
    fi
            
    if ! [ $QC -eq 0 ]; then
        mrview T1_FS_coreg.nii.gz –tractography.load smallerTracts_500k_mc.tck &
    fi
    
    echo -e "${GREEN}$sub_name/$ses ACT done.$NC"

# ----------------- Connectome from freesurfer parcels -----------------------
 
                     
    # Connectome with individual freesurfer atlas regions
    if ! [ -f "${sub_ses_name}_${num_tracks}_connectome.csv" ]; then                 
        tck2connectome -symmetric -zero_diagonal -scale_invnodevol \
                       -tck_weights_in sift2_${num_tracks}.txt tracks_${num_tracks}.tck fs_parcels_coreg.nii.gz \
                       ${sub_ses_name}_${num_tracks}_connectome.csv \
                       -out_assignment ${sub_ses_name}_${num_tracks}_connectome_assignments.csv
        tckstats tracks_${num_tracks}.tck -dump lengths.txt
    fi
    
    # Connectome scaled by mean FA
    if ! [ -f "${sub_ses_name}_meanFA_${num_tracks}_connectome.csv" ]; then 
        # Computing the mean FA of tracks 
        tcksample  tracks_${num_tracks}.tck FA.mif tracks_meanFA_${num_tracks}.csv -nthreads $cores -stat_tck mean -force 
   
        tck2connectome -symmetric -zero_diagonal \
                       -tck_weights_in sift2_${num_tracks}.txt tracks_${num_tracks}.tck fs_parcels_coreg.nii.gz \
                       ${sub_ses_name}_meanFA_${num_tracks}_connectome.csv \
                       -scale_file tracks_meanFA_${num_tracks}.csv -stat_edge mean -force 
    fi
   
   
    echo -e "${YELLOW}${BOLD}All done for $sub_name/$ses.$NC  $(date '+%Y-%m-%d %H:%M')" 

    cd $basedir
done
done


