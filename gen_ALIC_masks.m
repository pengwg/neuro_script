function gen_ALIC_masks(atlas_file)

brainRegions = {"IntCapAntLimb"; % ALIC
               }; 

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
    % niftiwrite(roi_mask, string(out_path)+"/include_nmorph_L"+k, atlas_info, 'Compressed', false);
end
niftiwrite(roi_mask_all, string(out_path)+"/ALIC_L_aligned", atlas_info, 'Compressed', false);

roi_mask_all(:) = 0;
for k = 1 : length(LOIsR)
    roi_mask(:) = 0;
    roi_mask(ismember(atlas_vol, LOIsR{k})) = 1;
    roi_mask_all(ismember(atlas_vol, LOIsR{k})) = 1;
    % niftiwrite(roi_mask, string(out_path)+"/include_nmorph_R"+k, atlas_info, 'Compressed', false);
end
niftiwrite(roi_mask_all, string(out_path)+"/ALIC_R_aligned", atlas_info, 'Compressed', false);

end
%%
function [LOIsL, LOIsR] = labels_of_interest(brainRegions)

T = readtable("template/rni-dwiAtlas.csv");
labels = T.Index;
names = string(T.Abbr);
LOIsL = {};
LOIsR = {};

for n = 1 : length(brainRegions)
    brainRegion = "L_" + brainRegions{n};
    matching = false(size(labels));
    for k = 1 : length(brainRegion)
        matching = matching | contains((names), (brainRegion{k}));
    end
    LOIsL{n} = labels(matching);

    brainRegion = "R_" + brainRegions{n};
    matching = false(size(labels));
    for k = 1 : length(brainRegion)
        matching = matching | contains((names), (brainRegion{k}));
    end
    LOIsR{n} = labels(matching);
end

end
