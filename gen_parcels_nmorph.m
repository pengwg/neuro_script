function gen_parcels_nmorph(mask_file, label_file, out_path)

LOIs = labels_of_interest();

label_info = niftiinfo(label_file);
label_vol = niftiread(label_info);
mask_vol = niftiread(mask_file);

parcels_vol = zeros(size(label_vol), 'like', label_vol);
roi_mask = zeros(size(label_vol), 'like', label_vol);

for k = 1 : length(LOIs)
    parcels_vol(ismember(label_vol, LOIs{k})) = k + 1;
    
    roi_mask(:) = 0;
    roi_mask(ismember(label_vol, LOIs{k})) = 1;
    niftiwrite(roi_mask, string(out_path)+"/include_nmorph"+(k+1), label_info, 'Compressed', true);
end

parcels_vol(mask_vol > 0) = 1;
niftiwrite(parcels_vol, [out_path '/parcels_nmorph'], label_info, 'Compressed', true);

end
%%
function LOIs = labels_of_interest()
 
brainRegions = {"MFC"; % PFC
                ["MOrG", "GRe"]; % Medial OFC
                ["LOrG", "AOrG"]; % Lateral OFC
                "anterior cingulate"; % ACC
                "Amygdala"; "Hippocampus"; 
                "AIns"; "Thalamus"; "Ventral Pallidum"; % "Ventral DC" 
                "ventral tegmental area"; % VTA
                "Caudate"; "Putamen"; % Dorsal striatum
                "posterior insula"; "posterior cingulate"};

T = readtable("nmorph4mrtrix.csv");
labels = T.Var1;
names = string(T.Var3);
LOIs = {};

for k = 1 : length(brainRegions)
    matching = false(size(labels));

    for n = 1 : length(brainRegions{k})
        matching = matching | contains((names), (brainRegions{k}(n)));
    end

    LOIs{k} = labels(matching);
end

end
