% NUFFT non cartesian spiral data
clear; close all; clc;
addpath('add path to bart toolbox');
addpath('...\Useful_Functions\');  

% Load data
W = load('XXX');                 %MODIFY -- add your own filename
kdata = W.kdata;                 % [nx, nc, narms_total]
k     = W.k;                     % [nx, narms_total]
dcf   = W.dcf;                   % [nx, narms_total]
[nx, nc, narms_total] = size(kdata);

%CHange according to sequence
N = 88;                          
n_arms_per_frame = 9;            
TR_ms = 14;                                            
csm_smoothing = 30;              

%% Nufft Recon
if mod(narms_total, n_arms_per_frame) == 0
    nreps = narms_total / n_arms_per_frame;
else
    nreps = floor(narms_total / n_arms_per_frame);
    n_use = nreps * n_arms_per_frame;
    kdata = kdata(:,:,1:n_use);
    k     = k(:,1:n_use);
    dcf   = dcf(:,1:n_use);
end

% Reshape to separate arms and reps explicitly
kdata_r = reshape(kdata, nx, nc, n_arms_per_frame, nreps);
k_r     = reshape(k,     nx,     n_arms_per_frame, nreps);
dcf_r   = reshape(dcf,   nx,     n_arms_per_frame, nreps);

%Coil Selection
coil_idx = [2, 9];                   %0.55T coil selection; change as needed or use 1:nc for all coils
%coil_idx = [18,21];                 %3T coil selection; change as needed or use 1:nc for all coils
nc_sel = numel(coil_idx);

%% --- Coil Sensitivity Estimation (Walsh) ---
% Use all arms except the last to build a fully sampled time-averaged image
narms_coil = size(kdata, 3) - 1;
traj_c = zeros(3, nx, narms_coil);
dcf_c  = zeros(1, nx, narms_coil);
kd_c   = zeros(1, nx, narms_coil, nc_sel);
traj_c(1,:,:) = real(permute(k(:, 1:narms_coil), [3 1 2])) * N;
traj_c(2,:,:) = imag(permute(k(:, 1:narms_coil), [3 1 2])) * N;
dcf_c(1,:,:)  = dcf(:, 1:narms_coil);
kd_c(1,:,:,:) = permute(kdata(:, coil_idx, 1:narms_coil), [4 1 3 2]);   
img_avg = squeeze(bart(sprintf('nufft -a -d %d:%d:1 -t', N, N), traj_c, kd_c .* repmat(dcf_c, [1 1 1 nc_sel])));
sens    = ismrm_estimate_csm_walsh(img_avg, csm_smoothing);              
sens_norm = sum(abs(sens).^2, 3) + eps;                                 

%% Frames
% first 8 secs of scan
time_per_frame = TR_ms*n_arms_per_frame;
scan_duration = 8000;
frames_needed = floor(scan_duration/time_per_frame);
%for all frames
%frames_needed = nreps;

img_coils_all    = zeros(N, N, nc, frames_needed, 'like', 1i);
img_frames       = zeros(N, N, frames_needed);                 % RSS (ismrm_rss)
img_frames_walsh = zeros(N, N, frames_needed, 'like', 1i);     % Walsh-weighted, complex

tic;
for f = 1:frames_needed
    kdata_f = kdata_r(:,:,:,f);
    k_f     = k_r(:,:,f);
    dcf_f   = dcf_r(:,:,f);
    TR = zeros(3, nx, n_arms_per_frame, 1, 1, 1);
    KD = zeros(1, nx, n_arms_per_frame, nc, 1, 1);
    W_dcf = zeros(1, nx, n_arms_per_frame, 1, 1, 1);
    TR(1,:,:) = real(k_f) * N;
    TR(2,:,:) = imag(k_f) * N;
    W_dcf(1,:,:) = dcf_f;
    KD(1,:,:,:,1,1) = permute(kdata_f, [1 3 2]);
    img = bart(sprintf('nufft -a -d %d:%d:1 -t', N, N), TR, KD.*repmat(W_dcf, [1 1 1 nc]));
    img = squeeze(img);
    img_coils_all(:,:,:,f) = img;
    % Edit 1: RSS via ismrm_rss
    img_frames(:,:,f) = ismrm_rss(img(:,:,coil_idx), 3);
    % Edit 2: Walsh coil-map weighted combination
    img_frames_walsh(:,:,f) = sum(conj(sens) .* img(:,:,coil_idx), 3) ./ sens_norm;
end
img_coils_cavg = mean(img_coils_all, 4);

%% Time-averaged images
img_cavg       = ismrm_rss(img_coils_cavg(:,:,coil_idx), 3);
img_cavg_max   = img_cavg ./ max(img_cavg(:));
img_cavg_walsh = abs(sum(conj(sens) .* img_coils_cavg(:,:,coil_idx), 3) ./ sens_norm);
img_cavg_walsh_max = img_cavg_walsh ./ max(img_cavg_walsh(:));
recon_time = toc;

fprintf('Total reconstruction time: %.2f seconds\n', recon_time);
save('nufft_recon.mat','img_coils_all','img_frames','img_frames_walsh','img_coils_cavg', ...
     'img_cavg','img_cavg_max','img_cavg_walsh','img_cavg_walsh_max','img_avg','sens','coil_idx','-v7.3');