#!/bin/bash

data_path=/mnt/evo/FUS-NV

threads=12
rerun=0

sub_nums=(004 006 008 010 011 016 017 018 019 020 021)

for num in "${sub_nums[@]}"; do
    sub_name=sub-OUDNV0$num

    dwi_path=$(find $data_path/${sub_name} -type d -name dwi | head -n 1)   
    anat_path=${dwi_path}/../anat
    out_path=${dwi_path}/../tckmap_aligned

    mkdir -p $out_path

    #if [[ ! -f "$dwi_path/mrtrix3/sift2_10M_aligned.txt" ]]; then
    #    tcksift2 -act $dwi_path/mrtrix3/5tt_hsvs_aligned.mif $dwi_path/mrtrix3/tracks_10M_aligned.tck $dwi_path/mrtrix3/wmfod_norm_aligned.mif $dwi_path/mrtrix3/sift2_10M_aligned.txt -nthreads $threads
    #fi
    
    mask_file=$(find $anat_path -type f -name "*NaviFUS.nii.gz" | head -n 1)   
    parcels_file="$out_path/parcels.nii.gz"
    
    if [[ ! -f "$parcels_file" ]] || (( rerun )); then
        label_file=$(find $anat_path -type f -name "*nmorph4.nii.gz" | head -n 1)
        echo "Calling matlab parcels gen script..."
        matlab -batch "gen_parcels_nmorph('$mask_file', '$label_file', '$out_path')"
    fi

 #   if [[ ! -f "$out_path/nv2nmorphrois_connectome.csv" ]] || (( rerun )); then                 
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
 #  fi
    continue
    
    include_spec="$out_path/nmorph_rois.nii.gz"
    tracks_file="$out_path/nvmask2rois.tck"
    weight_file="$out_path/nvmask2rois_weights.txt"
    
    
    if [[ ! -f "$tracks_file" ]] || (( rerun )); then
        tckedit_cmd="tckedit $dwi_path/mrtrix3/tracks_10M_aligned.tck $tracks_file \
            -include $mask_file \
            -include $include_spec \
            -tck_weights_in $dwi_path/mrtrix3/sift2_10M_aligned.txt \
            -tck_weights_out $weight_file \
            -nthreads $threads -force"
        
        echo $tckedit_cmd
        $tckedit_cmd      
        # mrconvert $out_path/TDI_target2moFC_seedr${r}_sift2_bilateral.mif $out_path/TDI_target2moFC_seedr${r}_sift2_bilateral.nii.gz -datatype float32 -force
    fi

    tckmap $tracks_file $out_path/TDI_nvmask2rois_sift2.nii.gz -template $mask_file -tck_weights_in $weight_file -force -nthreads $threads
done
