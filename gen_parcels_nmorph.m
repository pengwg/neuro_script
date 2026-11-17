function gen_parcels_nmorph(atlas_file, mask_file)

brainRegions = {"MFC"; % VMPFC
                ["MOrG", "GRe"]; % Medial OFC
                "ACgG"; % ACC
                "MSFG"; % DMPFC
                ["LOrG", "AOrG"]; % Lateral OFC
                "AIns"; % anterior insula
                "Substantia nigra and ventral tegmental area"; % SN/VTA
                "Amygdala"; % Amygdala
                % --secondary regions--
                "Hippocampus"; % Hippocampus
                "Thalamus"; % Thalamus
                "Ventral Pallidum"; % "Ventral Pallidum"
                "Caudate"; % Caudate
                "Putamen"; % Putamen
                "MFG"; % MFG
                "SFG"; % SFG             
                "PIns"; % posterior insula
                "PCgG"}; % PCC

[LOIsL, LOIsR] = labels_of_interest(brainRegions);

atlas_info = niftiinfo(atlas_file);
atlas_vol = niftiread(atlas_info);
out_path = fileparts(atlas_file);

roi_mask = zeros(size(atlas_vol), 'like', atlas_vol);
roi_mask_all = zeros(size(atlas_vol), 'like', atlas_vol);

for k = 1 : length(LOIsL)
    roi_mask(:) = 0;
    roi_mask(ismember(atlas_vol, LOIsL{k})) = 1;
    roi_mask_all(ismember(atlas_vol, LOIsL{k})) = 1;
    niftiwrite(roi_mask, string(out_path)+"/include_nmorph_L"+k, atlas_info, 'Compressed', false);
end
niftiwrite(roi_mask_all, string(out_path)+"/include_nmorph_L_all", atlas_info, 'Compressed', true);

roi_mask_all(:) = 0;
for k = 1 : length(LOIsR)
    roi_mask(:) = 0;
    roi_mask(ismember(atlas_vol, LOIsR{k})) = 1;
    roi_mask_all(ismember(atlas_vol, LOIsR{k})) = 1;
    niftiwrite(roi_mask, string(out_path)+"/include_nmorph_R"+k, atlas_info, 'Compressed', false);
end
niftiwrite(roi_mask_all, string(out_path)+"/include_nmorph_R_all", atlas_info, 'Compressed', true);

if ~isempty(mask_file)
    split_bilateral_mask(mask_file)
end

end
%%
function [LOIsL, LOIsR] = labels_of_interest(brainRegions)

T = readtable("template/nmorph4mrtrix.csv");
labels = T.Var1;
names = string(T.Var3);
LOIsL = {};
LOIsR = {};

for n = 1 : length(brainRegions)
    brainRegion = "Left " + brainRegions{n};
    matching = false(size(labels));
    for k = 1 : length(brainRegion)
        matching = matching | contains((names), (brainRegion{k}));
    end
    LOIsL{n} = labels(matching);

    brainRegion = "Right " + brainRegions{n};
    matching = false(size(labels));
    for k = 1 : length(brainRegion)
        matching = matching | contains((names), (brainRegion{k}));
    end
    LOIsR{n} = labels(matching);
end

end

%%
function split_bilateral_mask(mask_file)

% Split the mask into left and right
mask_info = niftiinfo(mask_file);
mask_vol_L = niftiread(mask_info);
mask_vol_R = mask_vol_L;

T = mask_info.Transform.T(1:3,1:3);
[~, axisLR] = max(abs(T(1,:)));
signLR = sign(T(1,axisLR));

sz = size(mask_vol_L);
mid = floor(sz(axisLR) / 2);
idxL = repmat({':'}, 1, 3);
idxR = idxL;

if signLR > 0    
    idxR{axisLR} = mid+1:sz(axisLR);
    idxL{axisLR} = 1:mid;
else
    idxL{axisLR} = mid+1:sz(axisLR);
    idxR{axisLR} = 1:mid;
end

out_path = fileparts(mask_file);

mask_vol_L(idxR{:}) = 0;
niftiwrite(mask_vol_L, fullfile(string(out_path), "mask_L"), mask_info, 'Compressed', true);
niftiwrite(mask_vol_L, fullfile(string(out_path), "mask_L"), mask_info, 'Compressed', false);
mask_vol_R(idxL{:}) = 0;
niftiwrite(mask_vol_R, fullfile(string(out_path), "mask_R"), mask_info, 'Compressed', true);
niftiwrite(mask_vol_R, fullfile(string(out_path), "mask_R"), mask_info, 'Compressed', false);

end
