#!/bin/bash

data_path=/mnt/evo/FUS-NV

threads=12
rerun=0

num_tracks=2M

sub_nums=(034)
ses_nums=(ses-00)

YELLOW='\033[0;33m'
GREEN='\033[0;32m'
NC='\033[0m'
BOLD='\033[1m'

cd $(dirname %0)
basedir=$(pwd)

for num in "${sub_nums[@]}"; do
sub_name=sub-OUDNV0$num

T1_aligned=$(find $data_path/$sub_name -name "*_acpc-T1w.nii*")
if [[ ! -f "$T1_aligned" ]]; then
    echo "${sub_name} has no ACPC aligned volume!"
    exit
fi  
treat_path="$(dirname "$T1_aligned")"

if [[ ! -f "$treat_path/nmorphMS_aligned.nii.gz" ]]; then
    mri_synthmorph register -t $treat_path/mni_warp2aligned.nii.gz -T $treat_path/mni_warp2aligned.inv.nii.gz \
        -o $treat_path/mni_aligned.nii.gz mni_icbm152_t1_tal_nlin_asym_09c.nii.gz $T1_aligned -g -j $threads
    mri_synthmorph apply -m nearest $treat_path/mni_warp2aligned.nii.gz nmorphMS_mni.nii.gz $treat_path/nmorphMS_aligned.nii.gz                 
fi

if [[ ! -f "$treat_path/include_roi_L_all.nii.gz" ]]; then
    echo "Calling matlab parcels gen script..."
    matlab -batch "gen_mask_targeting('$treat_path/nmorphMS_aligned.nii.gz')"
fi

for ses in "${ses_nums[@]}"; do
    mrtrix3_path=$data_path/$sub_name/$ses/dwi/mrtrix3
    out_path=$data_path/$sub_name/$ses/targeting
    mkdir -p $out_path

    printf "\n${YELLOW}Entering ${out_path} ...$NC\n"   
    
    #--------------------------------------------------------
    tracks_in="$mrtrix3_path/tracks_${num_tracks}_mc_aligned.tck"
    weights_in="$mrtrix3_path/sift2_${num_tracks}_mc_aligned.txt"
    
        weights_out="$out_path/ROIs_sift2_L_all.txt"
        tracks_out="$out_path/ROIs_sift2_L_all.tck"   
        include_spec="$treat_path/include_roi_L_all.nii.gz"

        if [[ ! -f "$tracks_out" ]] || (( rerun )); then
            tckedit_cmd="tckedit $tracks_in $tracks_out \
                -include $include_spec \
                -ends_only
                -tck_weights_in $weights_in \
                -tck_weights_out $weights_out \
                -nthreads $threads -force"
        
            # echo $tckedit_cmd
            $tckedit_cmd
            
            tckmap $tracks_out $out_path/TDI_ROIs_sift2_L_all.nii.gz -template $T1_aligned -tck_weights_in $weights_out -force -nthreads $threads
        fi
        
        
        weights_out="$out_path/ROIs_sift2_R_all.txt"
        tracks_out="$out_path/ROIs_sift2_R_all.tck"  
        include_spec="$treat_path/include_roi_R_all.nii.gz"

        if [[ ! -f "$tracks_out" ]] || (( rerun )); then
            tckedit_cmd="tckedit $tracks_in $tracks_out \
                -include $include_spec \
                -ends_only
                -tck_weights_in $weights_in \
                -tck_weights_out $weights_out \
                -nthreads $threads -force"
        
            # echo $tckedit_cmd
            $tckedit_cmd
            
            tckmap $tracks_out $out_path/TDI_ROIs_sift2_R_all.nii.gz -template $T1_aligned -tck_weights_in $weights_out -force -nthreads $threads
        fi
        

    #----------------------------------------------------------------
    tracks_in="$out_path/ROIs_sift2_L_all.tck"
    weights_in="$out_path/ROIs_sift2_L_all.txt"
    
    N=({1..5})
    for n in "${N[@]}"; do
        weights_out="$out_path/ROIs_sift2_L$n.txt"
        tracks_out="$out_path/ROIs_sift2_L$n.tck"
        include_spec="$treat_path/include_roi_L$n.nii.gz"

        if [[ ! -f "$tracks_out" ]] || (( rerun )); then
            tckedit_cmd="tckedit $tracks_in $tracks_out \
                -include $include_spec \
                -ends_only
                -tck_weights_in $weights_in \
                -tck_weights_out $weights_out \
                -nthreads $threads -force"
        
            # echo $tckedit_cmd
            $tckedit_cmd
            
            tckmap $tracks_out $out_path/TDI_ROIs_sift2_L$n.nii.gz -template $T1_aligned -tck_weights_in $weights_out -force -nthreads $threads
        fi
    done
    
    tracks_in="$out_path/ROIs_sift2_R_all.tck"
    weights_in="$out_path/ROIs_sift2_R_all.txt"
    
    for n in "${N[@]}"; do
        weights_out="$out_path/ROIs_sift2_R$n.txt"
        tracks_out="$out_path/ROIs_sift2_R$n.tck"
        include_spec="$treat_path/include_roi_R$n.nii.gz"
        
        if [[ ! -f "$tracks_out" ]] || (( rerun )); then
            tckedit_cmd="tckedit $tracks_in $tracks_out \
                -include $include_spec \
                -ends_only
                -tck_weights_in $weights_in \
                -tck_weights_out $weights_out \
                -nthreads $threads -force"
        
            # echo $tckedit_cmd
            $tckedit_cmd
        
            tckmap $tracks_out $out_path/TDI_ROIs_sift2_R$n.nii.gz -template $T1_aligned -tck_weights_in $weights_out -force -nthreads $threads
        fi
    done
done
done
