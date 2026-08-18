#!/bin/bash

data_path=/mnt/evo/FUS-NV

threads=12
rerun=0

sub_nums=(004 006 008 010 011 016 017 018 019 020 021)

YELLOW='\033[0;33m'
GREEN='\033[0;32m'
NC='\033[0m'
BOLD='\033[1m'

for num in "${sub_nums[@]}"; do
for dwi_path in $(find $data_path/sub-OUDNV0$num -type d -name dwi); do  
    printf "\n${YELLOW}Entering ${dwi_path} ...$NC\n"

    mask_file=$(find $data_path/sub-OUDNV0$num -type f -name "*NaviFUS.nii.gz")
    parcles_path=$(dirname $mask_file)
    parcels_file="$parcles_path/parcels_nmorph.nii.gz"

    if [[ ! -f "$parcels_file" ]] || (( rerun )); then
        label_file=$(find $parcles_path -type f -name "*nmorph4.nii.gz" | head -n 1)
        echo "Calling matlab parcels gen script..."
        matlab -batch "gen_parcels_nmorph('$mask_file', '$label_file', '$parcles_path')"
    fi

    out_path=${dwi_path}/../parcel_tracks_aligned
    mkdir -p $out_path    
    
    if [[ ! -f "$out_path/nv2nmorphrois_connectome.csv" ]] || (( rerun )); then                 
        tck2connectome $dwi_path/mrtrix3/tracks_10M_aligned.tck \
                       $parcels_file \
                       $out_path/nv2nmorphrois_connectome.csv \
                       -tck_weights_in $dwi_path/mrtrix3/sift2_10M_aligned.txt \
                       -out_assignment $out_path/nv2nmorphrois_connectome_assignments.csv \
                       -symmetric -zero_diagonal -force
        
        tck2connectome $dwi_path/mrtrix3/tracks_10M_aligned.tck \
                       $parcels_file \
                       $out_path/nv2nmorphrois_connectome_scale.csv \
                       -scale_invnodevol \
                       -tck_weights_in $dwi_path/mrtrix3/sift2_10M_aligned.txt \
                       -out_assignment $out_path/nv2nmorphrois_connectome_assignments_scale.csv \
                       -symmetric -zero_diagonal -force
    fi
    
    N=({2..15})
    for n in "${N[@]}"; do
        include_spec="$parcles_path/include_nmorph$n.nii.gz"
        tracks_file="$out_path/through_nvmask2rois$n.tck"
        weights_file="$out_path/through_nvmask2rois${n}_weights.txt"
        
        weights_tmp="$out_path/weights_tmp.txt"
        tracks_tmp="$out_path/tracks_tmp.tck"
        
        if [[ ! -f "$tracks_file" ]] || (( rerun )); then
            tckedit_cmd="tckedit $dwi_path/mrtrix3/tracks_10M_aligned.tck $tracks_tmp \
                -include $include_spec \
                -ends_only
                -tck_weights_in $dwi_path/mrtrix3/sift2_10M_aligned.txt \
                -tck_weights_out $weights_tmp \
                -nthreads $threads -force"
        
            # echo $tckedit_cmd
            $tckedit_cmd
        
            tckedit_cmd="tckedit $tracks_tmp $tracks_file \
                -include $mask_file \
                -tck_weights_in $weights_tmp \
                -tck_weights_out $weights_file \
                -nthreads $threads -force"
        
            # echo $tckedit_cmd
            $tckedit_cmd
        fi
    done
    
    # tckmap $tracks_file $out_path/TDI_nvmask2rois_sift2.nii.gz -template $mask_file -tck_weights_in $weight_file -force -nthreads $threads
done
done
