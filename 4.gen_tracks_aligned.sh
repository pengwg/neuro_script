#!/bin/bash

data_path=/mnt/evo/FUS-RCT
SUBJECTS_DIR=/mnt/evo/FS

num_tracks=10M

threads=12
rerun=0

sub_nums=(001 002 005 006 009 010 011 012 013 014 015 016 018 020 021 022 023 025)
ses_nums=(ses-1-00 ses-1-01 ses-1-07 ses-1-30 ses-1-90 ses-2-00 ses-2-01 ses-2-07 ses-2-30 ses-2-90)

treat_data_path=$data_path/exablate-output

YELLOW='\033[0;33m'
GREEN='\033[0;32m'
NC='\033[0m'
BOLD='\033[1m'

cd $(dirname %0)
basedir=$(pwd)

for num in "${sub_nums[@]}"; do
for ses in "${ses_nums[@]}"; do
    sub_name=sub-OUDRC0$num
    dwi_path=$data_path/$sub_name/$ses/dwi
    
    if [[ ! -d $dwi_path ]]; then
        echo "${dwi_path} doesn't exist!"
        continue
    fi
    
    if [[ ! -f "${dwi_path}/mrtrix3/mean_b0_preprocessed_mc.nii.gz" ]]; then
        echo "${dwi_path} run BATMAN first!"
        continue
    fi   

    T1_aligned=$(find $treat_data_path/sub-RCT-$num -name "*acpc-T1w.nii" | head -n 1)
    if [[ ! -f "$T1_aligned" ]]; then
        echo "${sub_name} has no ACPC aligned volume!"
        continue
    fi
    
    printf "\n${YELLOW}Entering ${dwi_path} ...$NC\n"
    cd ${dwi_path}/mrtrix3
    
    if [[ ! -f "T1_aligned_brain.nii.gz" ]]; then
        mri_synthstrip -i $T1_aligned -o T1_aligned_brain.nii.gz -t $threads
    fi

    # Register DWI volume to AC-PC aligned volume       
    if [[ ! -f "b0_brain_aligned.nii.gz" ]]; then
        mri_synthstrip -i mean_b0_preprocessed_mc.nii.gz -o b0_brain.nii.gz -t $threads
        mri_synthmorph register -m rigid -t dwi_mc2aligned.lta -T dwi_mc2aligned.inv.lta b0_brain.nii.gz T1_aligned_brain.nii.gz -j $threads
        lta_convert --inlta dwi_mc2aligned.lta --outitk dwi_mc2aligned.itk.txt
        transformconvert dwi_mc2aligned.itk.txt itk_import dwi_mc2aligned.matrix.txt -force
        mrtransform wmfod_norm_mc.mif -linear dwi_mc2aligned.matrix.txt wmfod_norm_mc_aligned.mif -reorient_fod yes -force
        mrtransform b0_brain.nii.gz -linear dwi_mc2aligned.matrix.txt b0_brain_aligned.nii.gz -force
    fi
    
    if [[ ! -f "${sub_name}_${ses}_FA_mc_aligned.nii.gz" ]]; then
        mrtransform ${sub_name}_${ses}_FA_mc.mif -linear dwi_mc2aligned.matrix.txt ${sub_name}_${ses}_FA_mc_aligned.nii.gz -force
        mrtransform ${sub_name}_${ses}_AD_mc.mif -linear dwi_mc2aligned.matrix.txt ${sub_name}_${ses}_AD_mc_aligned.nii.gz -force
        mrtransform ${sub_name}_${ses}_RD_mc.mif -linear dwi_mc2aligned.matrix.txt ${sub_name}_${ses}_RD_mc_aligned.nii.gz -force
    fi
        
    # Register freesurfer volume to AC-PC aligned
    if [[ ! -f "T1_FS_warped_aligned.nii.gz" ]]; then
        mrgrid b0_brain_aligned.nii.gz regrid -voxel 1 b0_1mm.nii.gz -force
        mri_synthmorph register -r 0.75 -t FS_warp2aligned.nii.gz -T FS_warp2aligned.inv.nii.gz \
            T1_FS.nii.gz b0_1mm.nii.gz -o T1_FS_warped_aligned.nii.gz -g -j $threads
        # mrconvert 5tt_hsvs.mif -datatype float32 5tt_hsvs.nii.gz -force
    fi
    
    if [[ ! -f "5tt_hsvs_warped_aligned.nii.gz" ]]; then
        mrgrid 5tt_hsvs.mif regrid -template T1_FS.nii.gz -interp linear -fill 0 5tt_hsvs_T1grid.mif -datatype float32 -force
        for i in 0 1 2 3 4; do
            mrconvert 5tt_hsvs_T1grid.mif -coord 3 $i -axes 0,1,2 tt${i}.nii.gz -force
            mri_synthmorph apply FS_warp2aligned.nii.gz tt${i}.nii.gz tt${i}_aligned.nii.gz
        done
        mrcat tt{0..4}_aligned.nii.gz -axis 3 5tt_hsvs_warped_aligned.nii.gz -force
    fi

    # Tracks generation
    tracks_name="tracks_${num_tracks}_mc_aligned.tck"
    if [[ ! -f $tracks_name ]]; then      
        5tt2gmwmi 5tt_hsvs_warped_aligned.nii.gz gmwmSeed_warped_aligned.mif -force
        tckgen -act 5tt_hsvs_warped_aligned.nii.gz -backtrack -seed_gmwmi gmwmSeed_warped_aligned.mif -select ${num_tracks} \
               wmfod_norm_mc_aligned.mif $tracks_name -cutoff 0.08 -nthreads $threads
               #-crop_at_gmwmi
        
        # Clean up and exit if user presses Ctrl->C
        if ! [[ $? -eq 0 ]]  ; then
            rm $tracks_name
            exit 1
        fi
        tckedit $tracks_name -number 500k smallerTracts_500k_mc_aligned.tck -force
    fi

    if [[ ! -f "sift2_${num_tracks}_mc_aligned.txt" ]]; then
        tcksift2 -act 5tt_hsvs_warped_aligned.nii.gz $tracks_name wmfod_norm_mc_aligned.mif sift2_${num_tracks}_mc_aligned.txt -nthreads $threads
    fi

# ---------------------------------- Connectome ----------------------------------------
    if [[ ! -f "fs_parcels_warped_aligned.nii.gz" ]]; then
        mri_synthmorph apply -m nearest FS_warp2aligned.nii.gz aparc+aseg.nii.gz aparc+aseg_warped_aligned.nii.gz
        labelconvert aparc+aseg_warped_aligned.nii.gz \
                $FREESURFER_HOME/FreeSurferColorLUT.txt \
                $(dirname $(which mrview))/../share/mrtrix3/labelconvert/fs_default.txt \
                fs_parcels_warped_aligned.nii.gz -force
    fi
    
    # Connectome with individual freesurfer atlas regions
    if ! [ -f "${sub_name}_${ses}_connectome.csv" ]; then                 
        tck2connectome -symmetric -zero_diagonal -scale_invnodevol \
                       -tck_weights_in sift2_${num_tracks}_mc_aligned.txt $tracks_name fs_parcels_warped_aligned.nii.gz \
                       ${sub_name}_${ses}_connectome.csv \
                       -out_assignment ${sub_name}_${ses}_connectome_assignments.csv
    fi
    
    cd $basedir
done
done
