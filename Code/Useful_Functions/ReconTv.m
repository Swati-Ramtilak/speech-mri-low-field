function ReconTv = ReconTv(kdata, k, dcf, N, lambda_temporal, ...
                           admm_rho, niter, spiralsToDelete, narms, narms_frame, DataPath)
%% CS + Parallel Imaging Reconstruction using BART
%
% Inputs:
%   kdata           - k-space data        [nx, nc, nt]
%   k               - k-space trajectory  [nx, nt]   (complex: real=kx, imag=ky)
%   dcf             - density comp. func. [nx, nt]
%   N               - reconstruction matrix size
%   lambda_temporal - temporal TV regularization weight
%   admm_rho        - ADMM penalty parameter
%   niter           - number of PICS iterations
%   spiralsToDelete - number of leading arms to discard
%   narms           - total arms acquired per frame (before acceleration)
%   narms_frame     - arms per reconstructed frame
%   DataPath        - path for saving output
[nx, nc, ntviews] = size(kdata);
% Arms per reconstructed frame after acceleration
ncoils = [1,2,9,10,11,12];                   %0.55T coil selection; change as needed or use 1:nc for all coils
% Discard leading arms (e.g. steady-state stabilization)
kdata = kdata(:, ncoils, spiralsToDelete+1:end);
k     = k(:,       spiralsToDelete+1:end);
dcf   = dcf(:,     spiralsToDelete+1:end);
nc    = numel(ncoils);
% Number of complete time frames
nt = floor(size(kdata, 3) / narms_frame);
% Trim to integer number of frames
kdata = kdata(:, :, 1:nt*narms_frame);
k     = k(:,        1:nt*narms_frame);
dcf   = dcf(:,      1:nt*narms_frame);

%% --- Coil Sensitivity Estimation (use all arms except last to avoid boundary issues) ---
narms_coil = size(kdata, 3) - 1;
traj_c = zeros(3, nx, narms_coil);
dcf_c  = zeros(1, nx, narms_coil);
kd_c   = zeros(1, nx, narms_coil, nc);
traj_c(1,:,:) = real(permute(k(:, 1:narms_coil),   [3 1 2])) * N;
traj_c(2,:,:) = imag(permute(k(:, 1:narms_coil),   [3 1 2])) * N;
dcf_c(1,:,:)  = dcf(:, 1:narms_coil);
kd_c(1,:,:,:) = permute(kdata(:, :, 1:narms_coil), [4 1 3 2]);  % [1,nx,narms,nc]
img_avg = squeeze(bart('nufft -a -t', traj_c, kd_c .* repmat(dcf_c, [1 1 1 nc])));
sens    = ismrm_estimate_csm_walsh(img_avg, 30);
% BART expects sens as [nx, ny, 1, nc]
sens_bart = zeros(N, N, 1, nc);
sens_bart(:,:,1,:) = sens;

%% --- PICS Reconstruction ---
traj_r = zeros(3, nx, narms_frame, 1, 1, nt);
dcf_r  = zeros(1, nx, narms_frame, 1, 1, nt);
kd_r   = zeros(1, nx, narms_frame, nc, 1, nt);
for n = 1:nt
    idx = (n-1)*narms_frame + 1 : n*narms_frame;
    traj_r(1,:,:,1,1,n) = real(permute(k(:,idx),          [3 1 2])) * N;
    traj_r(2,:,:,1,1,n) = imag(permute(k(:,idx),          [3 1 2])) * N;
    dcf_r(1,:,:,1,1,n)  = dcf(:, idx);
    kd_r(1,:,:,:,1,n)   = permute(kdata(:,:,idx),         [4 1 3 2]);
end
% Write DCF weights for BART
weight_name = fullfile(DataPath, 'weight');
writecfl(weight_name, dcf_r);
% Determine if BART is being invoked via WSL, and convert the path
% used *inside* the bart command string accordingly
[~, isWSL] = get_bart_path();
if isWSL
    weight_name_cmd = wslPathCorrection(weight_name);
else
    weight_name_cmd = weight_name;
end
% temporal + spatial TV:
%cmd = sprintf('pics -d5 -u%f -R T:32:0:%f -R T:7:0:%f -i%d -p %s -t', ...
%               admm_rho, lambda_temporal, lambda_spatial, niter, weight_name_cmd);

% temporal TV only, no spatial regularization:
cmd = sprintf('pics -d5 -u%f -R T:32:0:%f -i%d -p %s -t', ...
              admm_rho, lambda_temporal, niter, weight_name_cmd);

fprintf('Running BART CS+PI reconstruction...\n');
recon   = bart(cmd, traj_r, kd_r, sens_bart);
ReconTv = squeeze(recon);
ReconTv = ReconTv ./ max(abs(ReconTv(:)));
fprintf('Done. Output size: %s\n', mat2str(size(ReconTv)));
% Clean up temp files
delete([weight_name '.cfl']);
delete([weight_name '.hdr']);
% Save results (filename tagged with arms per frame, e.g. CS_TV_3.mat)
save(fullfile(DataPath, sprintf('CS_TV_%d.mat', narms_frame)), ...
     'img_avg', 'ReconTv', 'sens_bart', 'traj_r', '-v7.3');
end