%% Simple FFT recon for Cartesian data 
clear all; close all; clc;
addpath("Useful_Functions\");                     
field = '3T';                                     % '0.55T' or '3T'
csm_smoothing = 30;  

% Load data
W = load('XX');                                  %MODIFY -- add your filename
switch field
case '0.55T'
        kspace = W.kraw_white;                        % [nx, nc, ny, navg]
        ncoils = [2,9];
case '3T'
        kspace = permute(W.kspace_white, [1 3 2 4]);  % [nx, ny, nc, navg] -> [nx, nc, ny, navg]
        ncoils = [18,21];
end
[nx, nc, ny, navg] = size(kspace);
fprintf('%s: nx=%d, nc=%d, ny=%d, navg=%d\n', field, nx, nc, ny, navg);

%% iFFT recon per frame
tic;
img_frames = zeros(nx, ny, nc, navg, 'like', 1i);
for a = 1:navg
for c = 1:nc
        img_frames(:,:,c,a) = ifft2c(squeeze(kspace(:,c,:,a)));
end
end
img_coils = mean(img_frames, 4);

% Edit 1: RSS via ismrm_rss
img_sos = ismrm_rss(img_coils(:,:,ncoils), 3);
img_sos_max = img_sos ./ max(img_sos(:));

% Edit 2: Walsh coil maps from the averaged coil images
sens      = ismrm_estimate_csm_walsh(img_coils(:,:,ncoils), csm_smoothing);   % [nx,ny,nc_sel]
sens_norm = sum(abs(sens).^2, 3) + eps;
img_walsh = abs(sum(conj(sens) .* img_coils(:,:,ncoils), 3) ./ sens_norm);
img_walsh_max = img_walsh ./ max(img_walsh(:));

% Per-average Walsh combination (same maps), complex
img_frames_walsh = squeeze(sum(conj(sens) .* img_frames(:,:,ncoils,:), 3) ./ sens_norm);   % [nx,ny,navg]

recon_time = toc;
fprintf('Total reconstruction time: %.2f seconds\n', recon_time);
save('cartesian_recon.mat', 'img_frames','img_coils','img_sos','img_sos_max', ...
     'sens','img_walsh','img_walsh_max','img_frames_walsh','ncoils','-v7.3');