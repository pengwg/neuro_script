function gen_mask_targeting(label_file)

brainRegions = {["MFC", "MOrG", "GRe"]; % VMPFC & Medial OFC 
                 ["ACgG", "MSFG"]; % ACC & DMPFC
                 ["LOrG", "AOrG", "AIns"]; % Lateral OFC & anterior insula
                 "Substantia nigra and ventral tegmental area"; % SN/VTA
                 "Amygdala"};

[LOIs_L, LOIs_R] = labels_of_interest(brainRegions);

label_info = niftiinfo(label_file);
label_vol = niftiread(label_info);
out_path = fileparts(label_file);

roi_mask = zeros(size(label_vol), 'like', label_vol);
roi_mask_all = zeros(size(label_vol), 'like', label_vol);

% Gen ROI group masks
for k = 1 : length(LOIs_L)
    roi_mask(:) = 0;
    roi_mask(ismember(label_vol, LOIs_L{k})) = 1;
    niftiwrite(roi_mask, fullfile(string(out_path), "include_roi_L"+k), label_info, 'Compressed', true);

    roi_mask_all(ismember(label_vol, LOIs_L{k})) = 1;
end
% Gen ROI all group mask
niftiwrite(roi_mask_all, fullfile(string(out_path), "include_roi_L_all"), label_info, 'Compressed', true);

roi_mask_all(:) = 0;
% Gen ROI group masks
for k = 1 : length(LOIs_R)
    roi_mask(:) = 0;
    roi_mask(ismember(label_vol, LOIs_R{k})) = 1;
    niftiwrite(roi_mask, fullfile(string(out_path), "include_roi_R"+k), label_info, 'Compressed', true);

    roi_mask_all(ismember(label_vol, LOIs_R{k})) = 1;
end
% Gen ROI all group mask
niftiwrite(roi_mask_all, fullfile(string(out_path), "include_roi_R_all"), label_info, 'Compressed', true);

% Gen NAc masks
brainRegions = {"Accumbens"};
[NAc_L, NAc_R] = labels_of_interest(brainRegions);

roi_mask(:) = 0;
roi_mask(ismember(label_vol, NAc_L{1})) = 1;
niftiwrite(roi_mask, fullfile(string(out_path), "include_NAc_L"), label_info, 'Compressed', true);

roi_mask(:) = 0;
roi_mask(ismember(label_vol, NAc_R{1})) = 1;
niftiwrite(roi_mask, fullfile(string(out_path), "include_NAc_R"), label_info, 'Compressed', true);

end

%%
function [LOIsL, LOIsR] = labels_of_interest(brainRegions)

T = readtable("../template/nmorph4mrtrix.csv");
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
