#!/bin/bash

data_path=/mnt/evo/FUS-NV

threads=12
rerun=1

sub_nums=(004 006 008 010 011 016 017 018 019 020 021)

YELLOW='\033[0;33m'
GREEN='\033[0;32m'
NC='\033[0m'
BOLD='\033[1m'

for num in "${sub_nums[@]}"; do

mask_file=$(find $data_path/sub-OUDNV0$num -type f -name "*NaviFUS.nii.gz")
parcels_path=$(dirname $mask_file)
parcels_file="$parcels_path/parcels_nmorph.nii.gz"
mask_L="$parcels_path/mask_L.nii.gz"
mask_R="$parcels_path/mask_R.nii.gz"

if [[ ! -f "$mask_L" ]] || (( rerun )); then
    label_file=$(find $parcels_path -type f -name "*acpc_nmorph4.nii.gz" | head -n 1)
    echo "Calling matlab parcels gen script..."
    matlab -batch "gen_parcels_nmorph('$label_file', '$mask_file')"
fi
    
for dwi_path in $(find $data_path/sub-OUDNV0$num -type d -name dwi); do  
    printf "\n${YELLOW}Entering ${dwi_path} ...$NC\n"
    out_path=${dwi_path}/../nv_connectivity_aligned
    mkdir -p $out_path    
    
    weights_tmp="$out_path/weights_tmp.txt"
    tracks_tmp="$out_path/tracks_tmp.tck"
        
    N=({1..17})
    for n in "${N[@]}"; do
        include_spec="$parcels_path/include_nmorph_L$n.nii.gz"
        tracks_file="$out_path/through_Lnv2L$n.tck"
        weights_file="$out_path/through_Lnv2L${n}_weights.txt"
        
        if [[ ! -f "$tracks_file" ]] || (( rerun )); then
            tckedit_cmd="tckedit $dwi_path/mrtrix3/tracks_10M_aligned.tck $tracks_tmp \
                -include $include_spec \
                -ends_only
                -tck_weights_in $dwi_path/mrtrix3/sift2_10M_aligned.txt \
                -tck_weights_out $weights_tmp \
                -nthreads $threads -force"

            $tckedit_cmd
        
            tckedit_cmd="tckedit $tracks_tmp $tracks_file \
                -include $mask_L \
                -tck_weights_in $weights_tmp \
                -tck_weights_out $weights_file \
                -nthreads $threads -force"
        
            $tckedit_cmd
        fi
        
        if ! [ $? -eq 0 ]; then
            exit 1
        fi
    done
    
    for n in "${N[@]}"; do
        include_spec="$parcels_path/include_nmorph_R$n.nii.gz"
        tracks_file="$out_path/through_Rnv2R$n.tck"
        weights_file="$out_path/through_Rnv2R${n}_weights.txt"
        
        if [[ ! -f "$tracks_file" ]] || (( rerun )); then
            tckedit_cmd="tckedit $dwi_path/mrtrix3/tracks_10M_aligned.tck $tracks_tmp \
                -include $include_spec \
                -ends_only
                -tck_weights_in $dwi_path/mrtrix3/sift2_10M_aligned.txt \
                -tck_weights_out $weights_tmp \
                -nthreads $threads -force"
        
            $tckedit_cmd
        
            tckedit_cmd="tckedit $tracks_tmp $tracks_file \
                -include $mask_R \
                -tck_weights_in $weights_tmp \
                -tck_weights_out $weights_file \
                -nthreads $threads -force"
        
            $tckedit_cmd
        fi
        
        if ! [ $? -eq 0 ]; then
            exit 1
        fi
    done
done
done
