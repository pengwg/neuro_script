function gen_mask_targeting(label_file)

[LOIs_L, LOIs_R] = labels_of_interest();

label_info = niftiinfo(label_file);
label_vol = niftiread(label_info);
out_path = fileparts(label_file);

roi_mask = zeros(size(label_vol), 'like', label_vol);
roi_mask_all = zeros(size(label_vol), 'like', label_vol);

for k = 1 : length(LOIs_L)
    roi_mask(:) = 0;
    roi_mask(ismember(label_vol, LOIs_L{k})) = 1;
    niftiwrite(roi_mask, string(out_path)+"/include_roi_L"+k, label_info, 'Compressed', true);

    roi_mask_all(ismember(label_vol, LOIs_L{k})) = 1;
end
niftiwrite(roi_mask_all, string(out_path)+"/include_roi_L_all", label_info, 'Compressed', true);

roi_mask_all(:) = 0;
for k = 1 : length(LOIs_R)
    roi_mask(:) = 0;
    roi_mask(ismember(label_vol, LOIs_R{k})) = 1;
    niftiwrite(roi_mask, string(out_path)+"/include_roi_R"+k, label_info, 'Compressed', true);

    roi_mask_all(ismember(label_vol, LOIs_R{k})) = 1;
end
niftiwrite(roi_mask_all, string(out_path)+"/include_roi_R_all", label_info, 'Compressed', true);

[NAc_L, NAc_R] = labels_of_NAc();

roi_mask(:) = 0;
roi_mask(ismember(label_vol, NAc_L{1})) = 1;
niftiwrite(roi_mask, string(out_path)+"/include_NAc_L", label_info, 'Compressed', true);

roi_mask(:) = 0;
roi_mask(ismember(label_vol, NAc_R{1})) = 1;
niftiwrite(roi_mask, string(out_path)+"/include_NAc_R", label_info, 'Compressed', true);

end
%%
function [LOIsL, LOIsR] = labels_of_interest()
 
brainRegionsL = {["Left MFC", "Left MOrG", "Left GRe"]; % VMPFC & Medial OFC 
                 ["Left ACgG", "Left MSFG"]; % ACC & DMPFC
                 ["Left LOrG", "Left AOrG", "Left AIns"]; % Lateral OFC & anterior insula
                 "Left Substantia nigra and ventral tegmental area"; % SN/VTA
                 "Left Amygdala"};

brainRegionsR = {["Right MFC", "Right MOrG", "Right GRe"]; % VMPFC & Medial OFC 
                 ["Right ACgG", "Right MSFG"]; % ACC & DMPFC
                 ["Right LOrG", "Right AOrG", "Right AIns"]; % Lateral OFC & anterior insula
                 "Right Substantia nigra and ventral tegmental area"; % SN/VTA
                 "Right Amygdala"};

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

%%
function [LOIsL, LOIsR] = labels_of_NAc()
 
brainRegionsL = {"Left Accumbens"};

brainRegionsR = {"Right Accumbens"};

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
