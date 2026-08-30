function gen_parcels_nmorph(mask_file, label_file, out_path)

[LOIsL, LOIsR] = labels_of_interest();

label_info = niftiinfo(label_file);
label_vol = niftiread(label_info);

%% Split the mask into left and right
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

mask_vol_L(idxR{:}) = 0;
niftiwrite(mask_vol_L, string(out_path)+"/mask_L", mask_info, 'Compressed', true);
mask_vol_R(idxL{:}) = 0;
niftiwrite(mask_vol_R, string(out_path)+"/mask_R", mask_info, 'Compressed', true);
%%

% parcels_vol = zeros(size(label_vol), 'like', label_vol);
roi_mask = zeros(size(label_vol), 'like', label_vol);

for k = 1 : length(LOIsL)
    % parcels_vol(ismember(label_vol, LOIsL{k})) = k + 1;
    
    roi_mask(:) = 0;
    roi_mask(ismember(label_vol, LOIsL{k})) = 1;
    niftiwrite(roi_mask, string(out_path)+"/include_nmorph"+(k+1)+"L", label_info, 'Compressed', true);
end

for k = 1 : length(LOIsR)
    % parcels_vol(ismember(label_vol, LOIsL{k})) = k + 1;
    
    roi_mask(:) = 0;
    roi_mask(ismember(label_vol, LOIsR{k})) = 1;
    niftiwrite(roi_mask, string(out_path)+"/include_nmorph"+(k+1)+"R", label_info, 'Compressed', true);
end

% parcels_vol(mask_vol > 0) = 1;
% niftiwrite(parcels_vol, [out_path '/parcels_nmorph'], label_info, 'Compressed', true);

end
%%
function [LOIsL, LOIsR] = labels_of_interest()
 
brainRegionsL = {"Left MFC"; % PFC
                ["Left MOrG", "Left GRe"]; % Medial OFC
                ["Left LOrG", "Left AOrG"]; % Lateral OFC
                "Left ACgG"; % ACC
                "Left Amygdala"; "Left Hippocampus"; 
                "Left AIns"; "Left Thalamus"; "Left Ventral Pallidum"; % "Ventral DC" 
                "Left Substantia nigra and ventral tegmental area"; % VTA
                "Left Caudate"; "Left Putamen"; % Dorsal striatum
                "Left PIns"; "Left PCgG"};

brainRegionsR = {"Right MFC"; % PFC
                ["Right MOrG", "Right GRe"]; % Medial OFC
                ["Right LOrG", "Right AOrG"]; % Lateral OFC
                "Right ACgG"; % ACC
                "Right Amygdala"; "Right Hippocampus"; 
                "Right AIns"; "Right Thalamus"; "Right Ventral Pallidum"; % "Ventral DC" 
                "Right Substantia nigra and ventral tegmental area"; % VTA
                "Right Caudate"; "Right Putamen"; % Dorsal striatum
                "Right PIns"; "Right PCgG"};

T = readtable("nmorph4mrtrix.csv");
labels = T.Var1;
names = string(T.Var3);
LOIsL = {};

for k = 1 : length(brainRegionsL)
    matching = false(size(labels));

    for n = 1 : length(brainRegionsL{k})
        matching = matching | contains((names), (brainRegionsL{k}(n)));
    end

    LOIsL{k} = labels(matching);
end

LOIsR = {};
for k = 1 : length(brainRegionsR)
    matching = false(size(labels));

    for n = 1 : length(brainRegionsR{k})
        matching = matching | contains((names), (brainRegionsR{k}(n)));
    end

    LOIsR{k} = labels(matching);
end

end
