#!/bin/bash

data_path=/mnt/evo/FUS-RCT

threads=12
rerun0=0
rerun1=0
rerun2=1

num_tracks=2M

sub_nums=(001 005 006 010 011 012 013 015 016 018 021 022 023 025)
ses_nums=(ses-1-00 ses-1-01 ses-1-07 ses-1-30 ses-1-90 ses-2-00 ses-2-01 ses-2-07 ses-2-30 ses-2-90)

treat_data_path=$data_path/exablate-output

YELLOW='\033[0;33m'
GREEN='\033[0;32m'
NC='\033[0m'
BOLD='\033[1m'

for num in "${sub_nums[@]}"; do
	T1_BL=$(find $treat_data_path/sub-RCT-$num -name "*base-T1w.nii" | head -n 1)
	T1_aligned=$(find $treat_data_path/sub-RCT-$num -name "*-acpc-T1w.nii" | head -n 1)
    	sub_name=sub-OUDRC0$num
    	
	if [[ ! -f "$T1_BL" ]]; then
		echo "${sub_name} has no base line volume!"
		continue
	fi
    echo "Process ${sub_name} ..."
    
	treat_path=$(dirname $T1_BL)

	if [[ ! -f "$treat_path/nmorphMS_aligned.nii.gz" ]] || (( rerun0 )); then
	    echo "Register MNI to ACPC aligned T1 ..."
		mri_synthmorph register -t $treat_path/mni_warp2aligned.nii.gz -T $treat_path/mni_warp2aligned.inv.nii.gz \
			-o $treat_path/mni_aligned.nii.gz template/mni_icbm152_t1_tal_nlin_asym_09c.nii.gz $T1_aligned -g -j $threads
		mri_synthmorph apply -m nearest $treat_path/mni_warp2aligned.nii.gz template/nmorphMS_mni.nii.gz $treat_path/nmorphMS_aligned.nii.gz                 
	fi

	if [[ ! -f "$treat_path/include_nmorph_L_all.nii.gz" ]] || (( rerun0 )); then
		echo "Calling matlab parcels gen script..."
		matlab -batch "gen_parcels_nmorph('$treat_path/nmorphMS_aligned.nii.gz', '')"
	fi

    if [[ ! -f "$treat_path/ALIC_L_aligned.nii" ]] || (( rerun0 )); then
		mri_synthmorph apply -m nearest $treat_path/mni_warp2aligned.nii.gz template/rni-dwiAtlas.nii.gz $treat_path/rni-dwiAtlas_aligned.nii.gz
		matlab -batch "gen_ALIC_masks('$treat_path/rni-dwiAtlas_aligned.nii.gz')"
	fi
	
	mask_L="$treat_path/exablate_mask_L"
	mask_R="$treat_path/exablate_mask_R"
	
	if [[ ! -f "$mask_L.nii.gz" ]] || (( rerun0 )); then
		echo "Call matlab Exablate mask gen script..."
		matlab -batch "gen_exablate_masks('sub-RCT-$num', '$T1_BL')"
	fi

	if [[ ! -f "${mask_L}_aligned.nii" ]] || (( rerun0 )); then
		mri_synthmorph register -m rigid -t $treat_path/BL2aligned.lta -T $treat_path/BL2aligned.inv.lta $T1_BL $T1_aligned -j $threads
		lta_convert --inlta $treat_path/BL2aligned.lta --outitk $treat_path/BL2aligned.itk.txt
		transformconvert $treat_path/BL2aligned.itk.txt itk_import $treat_path/BL2aligned.matrix.txt -force
		mrtransform $mask_L.nii.gz -linear $treat_path/BL2aligned.matrix.txt ${mask_L}_aligned.nii -force
		mrtransform $mask_R.nii.gz -linear $treat_path/BL2aligned.matrix.txt ${mask_R}_aligned.nii -force
		gzip -k ${mask_L}_aligned.nii
		gzip -k ${mask_R}_aligned.nii
	fi
	
	mask_L="$treat_path/ALIC_L"
	mask_R="$treat_path/ALIC_R"
	
	for ses in "${ses_nums[@]}"; do
		dwi_path=$data_path/$sub_name/$ses/dwi
        	if [[ ! -f "$dwi_path/mrtrix3/tracks_${num_tracks}_mc_aligned.tck" ]]; then
		    echo "$dwi_path has no _mc streamlines generated!"
		    continue
	    fi
		
		printf "\n${YELLOW}Entering ${dwi_path} ...$NC\n"
		out_path=${dwi_path}/../connectivity_exablate_aligned
		mkdir -p $out_path    
		
# Connectome with individual rni-dwiAtlas regions
        if ! [ -f "$out_path/${sub_name}_${ses}_dwiAtlas_connectome.csv" ] || (( rerun2 )); then                 
            tck2connectome -symmetric -zero_diagonal -scale_invnodevol -force \
                    -tck_weights_in $dwi_path/mrtrix3/sift2_${num_tracks}_mc_aligned.txt \
                    $dwi_path/mrtrix3/tracks_${num_tracks}_mc_aligned.tck \
                    $treat_path/rni-dwiAtlas_aligned.nii.gz \
                    $out_path/${sub_name}_${ses}_dwiAtlas_connectome.csv \
                    -out_assignment $out_path/${sub_name}_${ses}_dwiAtlas_connectome_assignments.csv
        fi
                
        	if ! [ $? -eq 0 ]; then
			exit 1
		fi
		
		if [[ ! -f "$out_path/tracks_L_all_mc.tck" ]] || (( rerun1 )); then
            tckedit $dwi_path/mrtrix3/tracks_${num_tracks}_mc_aligned.tck $out_path/tracks_L_all_mc.tck \
                    -include $treat_path/include_nmorph_L_all.nii.gz \
                    -ends_only \
                    -tck_weights_in $dwi_path/mrtrix3/sift2_${num_tracks}_mc_aligned.txt \
                    -tck_weights_out $out_path/sift2_L_all_mc.txt \
                    -nthreads $threads -force
        fi
    
		N=({1..17})
		for n in "${N[@]}"; do
			include_spec="$treat_path/include_nmorph_L$n.nii"
			tracks_file="$out_path/through_LALIC2L${n}_mc.tck"
			weights_file="$out_path/through_LALIC2L${n}_weights_mc.txt"
			
			weights_tmp="$out_path/ep_L${n}_weights_mc.txt"
		    tracks_tmp="$out_path/ep_L${n}_mc.tck"
		    
			if [[ ! -f "$tracks_tmp" ]] || (( rerun1 )); then   		
				tckedit_cmd="tckedit $out_path/tracks_L_all_mc.tck $tracks_tmp \
					-include $include_spec \
					-ends_only \
					-tck_weights_in $out_path/sift2_L_all_mc.txt \
					-tck_weights_out $weights_tmp \
					-nthreads $threads -force"

				$tckedit_cmd
			fi
			
			if [[ ! -f "$tracks_file" ]] || (( rerun1 )); then
			    if [ -s $weights_tmp ]; then
			    		echo "Generate $tracks_file ..."
				    tckedit_cmd="tckedit $tracks_tmp $tracks_file \
					    -include ${mask_L}_aligned.nii \
					    -ends_only \
					    -tck_weights_in $weights_tmp \
					    -tck_weights_out $weights_file \
					    -nthreads $threads -force"
			
				    $tckedit_cmd
				fi
			fi
			
			if ! [ $? -eq 0 ]; then
				exit 1
			fi
		done
		
		if [[ ! -f "$out_path/tracks_R_all_mc.tck" ]] || (( rerun1 )); then
            tckedit $dwi_path/mrtrix3/tracks_${num_tracks}_mc_aligned.tck $out_path/tracks_R_all_mc.tck \
                    -include $treat_path/include_nmorph_R_all.nii.gz \
                    -ends_only \
                    -tck_weights_in $dwi_path/mrtrix3/sift2_${num_tracks}_mc_aligned.txt \
                    -tck_weights_out $out_path/sift2_R_all_mc.txt \
                    -nthreads $threads -force
        fi
			
		for n in "${N[@]}"; do
			include_spec="$treat_path/include_nmorph_R$n.nii"
			tracks_file="$out_path/through_RALIC2R${n}_mc.tck"
			weights_file="$out_path/through_RALIC2R${n}_weights_mc.txt"
			
			weights_tmp="$out_path/ep_R${n}_weights_mc.txt"
		    tracks_tmp="$out_path/ep_R${n}_mc.tck"
			
			if [[ ! -f "$tracks_tmp" ]] || (( rerun1 )); then  		    
				tckedit_cmd="tckedit $out_path/tracks_R_all_mc.tck $tracks_tmp \
					-include $include_spec \
					-ends_only \
					-tck_weights_in $out_path/sift2_R_all_mc.txt \
					-tck_weights_out $weights_tmp \
					-nthreads $threads -force"
			
				$tckedit_cmd
			fi
			
			if [[ ! -f "$tracks_file" ]] || (( rerun1 )); then	
			    if [ -s $weights_tmp ]; then
			        echo "Generate $tracks_file ..."
				    tckedit_cmd="tckedit $tracks_tmp $tracks_file \
					    -include ${mask_R}_aligned.nii \
					    -ends_only \
					    -tck_weights_in $weights_tmp \
					    -tck_weights_out $weights_file \
					    -nthreads $threads -force"
			
				    $tckedit_cmd
				fi
			fi
			
			if ! [ $? -eq 0 ]; then
				exit 1
			fi
		done
	done
done
