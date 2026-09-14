#!/bin/bash

data_path=/mnt/evo/FUS-NV

threads=12
rerun=0

sub_nums=(026)
ses_nums=(ses-00)

x0=-9.5
y0=3.5
z0=-1.0

x1=9.0
y1=4.0
z1=-2.0

r=2.5

YELLOW='\033[0;33m'
GREEN='\033[0;32m'
NC='\033[0m'
BOLD='\033[1m'

cd $(dirname %0)
basedir=$(pwd)

for num in "${sub_nums[@]}"; do
sub_name=sub-OUDNV0$num

T1_aligned=$(find $data_path/$sub_name -name "*_acpc-T1w.nii")
if [[ ! -f "$T1_aligned" ]]; then
    echo "${sub_name} has no ACPC aligned volume!"
    exit
fi  
treat_path="$(dirname "$T1_aligned")"

if [[ ! -f "$treat_path/nmorphMS_aligned.nii.gz" ]] || (( rerun )); then
    mri_synthmorph register -t $treat_path/mni_warp2aligned.nii.gz -T $treat_path/mni_warp2aligned.inv.nii.gz \
        -o $treat_path/mni_aligned.nii.gz mni_icbm152_t1_tal_nlin_asym_09c.nii.gz $T1_aligned -g -j $threads
    mri_synthmorph apply -m nearest $treat_path/mni_warp2aligned.nii.gz nmorphMS_mni.nii.gz $treat_path/nmorphMS_aligned.nii.gz                 
fi

include_L="$treat_path/include_ROIs_L.nii.gz"
include_R="$treat_path/include_ROIs_R.nii.gz"

if [[ ! -f "$include_L" ]] || (( rerun )); then
    echo "Calling matlab parcels gen script..."
    matlab -batch "gen_mask_targeting('$treat_path/nmorphMS_aligned.nii.gz')"
fi

for ses in "${ses_nums[@]}"; do
    mrtrix3_path=$data_path/$sub_name/$ses/dwi/mrtrix3
    out_path=$data_path/$sub_name/$ses/targeting
    mkdir -p $out_path

    printf "\n${YELLOW}Entering ${out_path} ...$NC\n"

    weights_tmp="$out_path/weights_PFC_L.txt"
    tracks_tmp="$out_path/tracks_PFC_L.tck"      
#    N=({2..15})
#    for n in "${N[@]}"; do
        tracks_file="$out_path/through_target2PFC_L.tck"
        weights_file="$out_path/through_target2PFC_L_weights.txt"
        
        if [[ ! -f "$tracks_file" ]] || (( rerun )); then
            tckedit_cmd="tckedit $mrtrix3_path/tracks_10M_aligned.tck $tracks_tmp \
                -include $include_L \
                -ends_only
                -tck_weights_in $mrtrix3_path/sift2_10M_aligned.txt \
                -tck_weights_out $weights_tmp \
                -nthreads $threads -force"
        
            # echo $tckedit_cmd
            $tckedit_cmd
        
            tckedit_cmd="tckedit $tracks_tmp $tracks_file \
                -include $x0,$y0,$z0,$r \
                -tck_weights_in $weights_tmp \
                -tck_weights_out $weights_file \
                -nthreads $threads -force"
        
            # echo $tckedit_cmd
            $tckedit_cmd
        fi
#   done
    tckmap $tracks_tmp $out_path/TDI_ROIs_sift2_L.nii.gz -template $T1_aligned -tck_weights_in $weights_tmp -force -nthreads $threads
    tckmap $tracks_file $out_path/TDI_target2ROIs_r${r}_sift2_LL.nii.gz -template $T1_aligned -tck_weights_in $weights_file -force -nthreads $threads
    
    weights_tmp="$out_path/weights_PFC_R.txt"
    tracks_tmp="$out_path/tracks_PFC_R.tck"
#   for n in "${N[@]}"; do
        tracks_file="$out_path/through_target2PFC_R.tck"
        weights_file="$out_path/through_target2PFC_R_weights.txt"
        
        if [[ ! -f "$tracks_file" ]] || (( rerun )); then
            tckedit_cmd="tckedit $mrtrix3_path/tracks_10M_aligned.tck $tracks_tmp \
                -include $include_R \
                -ends_only
                -tck_weights_in $mrtrix3_path/sift2_10M_aligned.txt \
                -tck_weights_out $weights_tmp \
                -nthreads $threads -force"
        
            # echo $tckedit_cmd
            $tckedit_cmd
        
            tckedit_cmd="tckedit $tracks_tmp $tracks_file \
                -include $x1,$y1,$z1,$r \
                -tck_weights_in $weights_tmp \
                -tck_weights_out $weights_file \
                -nthreads $threads -force"
        
            # echo $tckedit_cmd
            $tckedit_cmd
        fi
#    done
    tckmap $tracks_tmp $out_path/TDI_ROIs_sift2_R.nii.gz -template $T1_aligned -tck_weights_in $weights_tmp -force -nthreads $threads
    tckmap $tracks_file $out_path/TDI_target2ROIs_r${r}_sift2_RR.nii.gz -template $T1_aligned -tck_weights_in $weights_file -force -nthreads $threads
done
done
