clear all; clc; close all

filename = 'Sr0.xyz';

[dataset, index, atoms, L] = read_xyz_and_plot(filename);
atom_labels = {'Si', 'O', 'Ca', 'Sr'};  % Map type integers to names

% Define pairs to compute
pairs = {[1,1], [1,2], [1,3], [1,4], [2,2], [2,3], [2,4], [3,3], [3,4], [4,4]};  
       % Si-Si,  Si-O,  Si-Ca  Si-Sr  O-O   O-Ca   O-Sr   Ca-Ca   Ca-Sr  Sr-Sr

% Parameters
bin_size = 0.05;  % Angstroms
max_r = 5;      % Angstroms

% Compute RDF feature vector
feature_vector = calculate_RDF_features(atoms, pairs, bin_size, max_r, L);
counts = visualize_RDF(feature_vector, pairs, bin_size, max_r, atom_labels);

% figure; hold on
% plot(feature_vector)







function [dataset, index, atoms, Lx] = read_xyz_and_plot(file_path)

    fid = fopen(file_path, 'r');
    if fid == -1
        error('Cannot open file: %s', file_path);
    end
    n_atoms = str2double(fgetl(fid));
    if isnan(n_atoms)
        error('Invalid number of atoms in file');
    end
    fgetl(fid);
    atom_types = cell(n_atoms, 1);
    coordinates = zeros(n_atoms, 3);
    atoms = zeros(n_atoms, 4);
    for i = 1:n_atoms
        line = fgetl(fid);
        if ~ischar(line)
            error('Unexpected end of file at line %d', i+2);
        end
        data = split(line);
        if length(data) < 4
            error('Invalid format at line %d', i+2);
        end
        atom_types{i} = data{1};
        coordinates(i, :) = [str2double(data{2}), str2double(data{3}), str2double(data{4})];

    end
    fclose(fid);

    dataset = cell(length(atom_types), 4);
    for i = 1:length(atom_types)
        dataset{i,1} = atom_types{i};
        dataset{i,2} = coordinates(i,1);
        dataset{i,3} = coordinates(i,2);
        dataset{i,4} = coordinates(i,3);
        
        if strcmp(atom_types{i}, 'Si')==1
            atoms(i, :) = [1, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        elseif strcmp(atom_types{i}, 'O')==1
            atoms(i, :) = [2, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        elseif strcmp(atom_types{i}, 'Ca')==1
            atoms(i, :) = [3, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        elseif strcmp(atom_types{i}, 'Sr')==1
            atoms(i, :) = [4, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        end
    end

    % Estimate box dimensions from coordinate ranges
    x_min = min(coordinates(:,1));
    x_max = max(coordinates(:,1));
    y_min = min(coordinates(:,2));
    y_max = max(coordinates(:,2));
    z_min = min(coordinates(:,3));
    z_max = max(coordinates(:,3));
    Lx = x_max - x_min;
    Ly = y_max - y_min;
    Lz = z_max - z_min;

    % Create expanded dataset
    si_idx = strcmp(atom_types, 'Si');
    ca_idx = strcmp(atom_types, 'Ca');
    sr_idx = strcmp(atom_types, 'Sr');
    o_idx = strcmp(atom_types, 'O');

    figure; 
    subplot(1,2,1);
    set(gcf, 'DefaultAxesFontName', 'Times New Roman', 'DefaultAxesFontSize', 12, ...
         'DefaultTextFontName', 'Times New Roman', 'DefaultTextFontSize', 12, 'Units', 'Normalized', 'Position', [0.2, 0.3, .7, .5]);
    hold on;
    index = [si_idx, ca_idx, sr_idx, o_idx];
    
    ARS=10;
    % Plot atoms
    scatter3(coordinates(si_idx,1), coordinates(si_idx,2), coordinates(si_idx,3), ...
        ARS*1.18, 'r', 'filled', 'DisplayName', 'Si', 'MarkerFaceAlpha', 1);
    scatter3(coordinates(ca_idx,1), coordinates(ca_idx,2), coordinates(ca_idx,3), ...
        ARS*1.97, 'b', 'filled', 'DisplayName', 'Ca', 'MarkerFaceAlpha', 1);
    scatter3(coordinates(o_idx,1), coordinates(o_idx,2), coordinates(o_idx,3), ...
        ARS*0.74, 'g', 'filled', 'DisplayName', 'O', 'MarkerFaceAlpha', 1);
    scatter3(coordinates(sr_idx,1), coordinates(sr_idx,2), coordinates(sr_idx,3), ...
        ARS*2.15, 'c', 'filled', 'DisplayName', 'Sr', 'MarkerFaceAlpha', 1);

    xlabel('X (Å)'); ylabel('Y (Å)'); zlabel('Z (Å)');
    title(['Atomic positions from ', file_path]);
    legend('show', 'Location', 'north east');
    axis equal; grid on; view(3);
    
    xlim([x_min, x_max]);
    ylim([y_min, y_max]);
    zlim([z_min, z_max]);
    drawnow
end
