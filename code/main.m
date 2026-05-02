%%
clear all; clc; close all;
global index

filename = 'Ag10'; 
filepath = ['../../45S5-AgO/', filename, '.xyz'];
[dataset, index, expanded_dataset, atoms, L, fractions] = read_xyz_and_plot(filename, filepath, 5);
Si_idx = find(index(:,1)==1);
P_idx = find(index(:,5)==1);

%% RDF
atom_labels = {'Si', 'O', 'Ca', 'Ag', 'P', 'Na'};  % Map type integers to names

% Define pairs to compute
pairs = {[1,1], [1,2], [1,3], [1,4], [1,5], [1,6], [2,2], [2,3], [2,4], [2,5], [2,6], [3,3], [3,4], [3,5], [3,6], [4,4], [4,5], [4,6], [5,5], [5,6], [6,6]};  
       % Si-Si,  Si-O,  Si-Ca  Si-Ag  Si-P  Si-Na   O-O    O-Ca   O-Ag   O-P    O-Na  Ca-Ca   Ca-Ag  Ca-P   Ca-Na Ag-Ag   Ag-P   Ag-Na  P-P    P-Na   Na-Na  

% Parameters
bin_size = 0.05;  % Angstroms
max_r = 5;      % Angstroms

% Compute RDF feature vector
% feature_vector = calculate_RDF_features(atoms, pairs, bin_size, max_r, L);
% RDFcounts = visualize_RDF(filename, feature_vector, pairs, bin_size, max_r, atom_labels);

%% Rings
% Define reference nodes (e.g., a few atom indices)
refnodes = [Si_idx; P_idx];

% Set a cutoff distance (e.g., 2.0 Å, typical for Si-O bonds)
cutoff = 2;

% Compute ring statistics
[ringstat, ngf, rings2keep, rings2period, nRing] = ring_statistics(expanded_dataset, dataset, refnodes, ...
    'cutoff', cutoff, ...
    'verbosity', 1, ...
    'maxlvl', 50, ...
    'mxpths', 1000);

total_rings = sum(ringstat);
fprintf('Total number of rings: %d\n', total_rings);

% animator(expanded_dataset, rings2keep, rings2period)
ringsize_plot(filename, ringstat);

%% Data export

dataStruct.filename = filepath;
dataStruct.number = str2double(regexp(filepath, '\d+', 'match', 'once'));
dataStruct.fractions = fractions;
% dataStruct.counts = RDFcounts;
dataStruct.ringstat = ringstat(1:length(ringstat)/2);
dataStruct.total_rings = total_rings;

save(strcat('data_', regexp(filename, '^[^.]+', 'match', 'once'), '.mat'), 'dataStruct');
saveas(gcf, strcat(regexp(filename, '^[^.]+', 'match', 'once'), '.png'));
