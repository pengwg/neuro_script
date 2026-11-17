function gen_exablate_masks(sub_name, T1_file)

d = 5;

T = readtable("plan_sum_ras_liveFus.csv");

idx = find(strcmp(string(T.sid), sub_name), 1, "last");

RT = T{idx, ["RTx","RTy","RTz"]};
LT = T{idx, ["LTx","LTy","LTz"]};

info = niftiinfo(T1_file);

IJK_R = ras2ijk(info.Transform.T, RT);
IJK_L = ras2ijk(info.Transform.T, LT);

mask_vol = uint8(zeros(info.ImageSize));

sx = size(mask_vol, 1);
sy = size(mask_vol, 2);

[dx,dy,dz] = ndgrid(-d:d, -d:d, -d:d);
offsets = dx + dy*sx + dz*sx*sy;

IJK = int32(round(IJK_R));
idx0 = sub2ind(size(mask_vol), IJK(:, 1), IJK(:, 2), IJK(:, 3));
idx = bsxfun(@plus, idx0, offsets(:)'); 

info.Datatype = class(mask_vol);
out_path = fileparts(T1_file);

mask_vol(idx(:)) = 1;
% niftiwrite(mask_vol, fullfile(out_path, 'exablate_mask_R'), info, 'Compressed', false)
niftiwrite(mask_vol, fullfile(out_path, 'exablate_mask_R'), info, 'Compressed', true)

IJK = int32(round(IJK_L));
idx0 = sub2ind(size(mask_vol), IJK(:, 1), IJK(:, 2), IJK(:, 3));
idx = bsxfun(@plus, idx0, offsets(:)'); 

mask_vol(:) = 0;
mask_vol(idx(:)) = 1;
% niftiwrite(mask_vol, fullfile(out_path, 'exablate_mask_L'), info, 'Compressed', false)
niftiwrite(mask_vol, fullfile(out_path, 'exablate_mask_L'), info, 'Compressed', true)

end

%%
function ijk = ras2ijk(T, ras)
    ijk_h = [ras 1] / T;
    ijk = ijk_h(:, 1 : 3) + 1;
end
