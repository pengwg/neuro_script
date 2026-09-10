function gen_mask_targeting(label_file)

[LOIsL, LOIsR] = labels_of_interest();

label_info = niftiinfo(label_file);
label_vol = niftiread(label_info);
out_path = fileparts(label_file);

roi_mask = zeros(size(label_vol), 'like', label_vol);

for k = 1 : length(LOIsL)
    roi_mask(ismember(label_vol, LOIsL{k})) = 1;
end
niftiwrite(roi_mask, string(out_path)+"/include_PFC_L", label_info, 'Compressed', true);

roi_mask(:) = 0;
for k = 1 : length(LOIsR)
    roi_mask(ismember(label_vol, LOIsR{k})) = 1;
end
niftiwrite(roi_mask, string(out_path)+"/include_PFC_R", label_info, 'Compressed', true);

end
%%
function [LOIsL, LOIsR] = labels_of_interest()
 
brainRegionsL = {"Left MFC"}; % PFC
                % { ["Left MOrG", "Left GRe"] }; % Medial OFC
                % ["Left LOrG", "Left AOrG"]; % Lateral OFC
                % "Left ACgG"; % ACC
                % "Left Amygdala"; "Left Hippocampus"; 
                % "Left AIns"; "Left Thalamus"; "Left Ventral Pallidum" ; % "Ventral DC" 
                % "Left Substantia nigra and ventral tegmental area"; % VTA
                % "Left Caudate"; "Left Putamen"; % Dorsal striatum
                % "Left PIns"; "Left PCgG"};

brainRegionsR = {"Right MFC"}; % PFC
                % { ["Right MOrG", "Right GRe"] }; % Medial OFC
                % ["Right LOrG", "Right AOrG"]; % Lateral OFC
                % "Right ACgG"; % ACC
                % "Right Amygdala"; "Right Hippocampus"; 
                % "Right AIns"; "Right Thalamus"; "Right Ventral Pallidum"; % "Ventral DC" 
                % "Right Substantia nigra and ventral tegmental area"; % VTA
                % "Right Caudate"; "Right Putamen"; % Dorsal striatum
                % "Right PIns"; "Right PCgG"};

T = readtable("../nmorph4mrtrix.csv");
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
