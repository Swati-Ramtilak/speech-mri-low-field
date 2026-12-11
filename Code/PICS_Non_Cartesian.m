clear all; close all; clc;
% PICS: Parallel Imaging and Compresed Sensing Reconstruction
%For Non Cartesian Data
%Takes input of mat file with dcf, trajectory(k) and kspace data 

% Add BART toolbox path and Useful Functions
addpath('Add path to bart toolbox');                    %MODIFY
addpath('......\Useful_Functions\');                    %MODIFY

% Path to .mat files containing kdata [nx, nc, nt], k [nx, nt], dcf [nx, nt]
Data_path = 'datapath';                                 %MODIFY
inputfile = dir(fullfile(Data_path, 'XX.mat'));         %MODIFY

% Reconstruction parameters
N              = 88;                                    %Matrix Size
lambda_temporal = 0.1;                                  %temporal regularization
lambda_spatial  = 0.01;                                 %spatial regularization (add in ReconTv function if you want to apply spatial regularization)
admm_rho       = 0.1;
niter          = 40;
spiralsToDelete = 0;
narms_full_sampling          = 11;                       
narms_frame = floor(narms_full_sampling / 11);           %MODIFY -- acceleration factor

for f = 1:length(inputfile)
    fname = fullfile(Data_path, inputfile(f).name);
    fprintf('\n=== Processing: %s ===\n', fname);
    data  = load(fname);           
    ReconTv = ReconTv(data.kdata, data.k, data.dcf, N, ...
                               lambda_temporal, lambda_spatial,  ...
                               admm_rho, niter, spiralsToDelete, ...
                               narms_full_sampling, narms_frame, Data_path);
end
