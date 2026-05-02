clear all; clc; close all;

files = {'Ag0.xyz', 'Ag1.xyz', 'Ag2.xyz', 'Ag3.xyz', ...
    'Ag5.xyz', 'Ag8.xyz', 'Ag10.xyz'};

screenSize = get(0, 'ScreenSize');
figureWidth = screenSize(3);
figureHeight = screenSize(4);
figureLeft = screenSize(1);
figureBottom = screenSize(2);
figure('Position', [figureLeft, figureBottom, figureWidth, figureHeight]);
tiledlayout(2,4, 'Padding','compact','TileSpacing','compact');  % 4x2 grid
set(gcf, 'DefaultAxesFontName', 'Times New Roman', 'DefaultAxesFontSize', 16, ...
 'DefaultTextFontName', 'Times New Roman', 'DefaultTextFontSize', 18);

numFiles = numel(files);
for i = 1:numFiles
    nexttile;
    hold on;
    plotXYZ(files{i})
end

lgd = legend('show','Location','southoutside','Orientation','horizontal', 'fontsize', 20);
lgd.Layout.Tile = 'south';  % place legend outside tiled layout
lgd.ItemTokenSize = [20,20];

exportgraphics(gcf, 'Atomic positions.png', 'Resolution', 300);

function plotXYZ(file_path)
    fid = fopen(file_path, 'r');
    n_atoms = str2double(fgetl(fid));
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
        elseif strcmp(atom_types{i}, 'Ag')==1
            atoms(i, :) = [4, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        elseif strcmp(atom_types{i}, 'P')==1
            atoms(i, :) = [5, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        elseif strcmp(atom_types{i}, 'Na')==1
            atoms(i, :) = [6, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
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
        
    si_idx = strcmp(atom_types, 'Si');
    ca_idx = strcmp(atom_types, 'Ca');
    Ag_idx = strcmp(atom_types, 'Ag');
    o_idx = strcmp(atom_types, 'O');
    p_idx = strcmp(atom_types, 'P');
    na_idx = strcmp(atom_types, 'Na');
    
    index = [si_idx, o_idx, ca_idx, Ag_idx, p_idx, na_idx];
        
    numTot = size(index,1);
    numSi = sum(index(:,1)==1); SiFrac = numSi/numTot;
    numO  = sum(index(:,2)==1); OFrac  = numO/numTot;
    numCa = sum(index(:,3)==1); CaFrac = numCa/numTot;
    numAg = sum(index(:,4)==1); AgFrac = numAg/numTot;
    numP = sum(index(:,5)==1); PFrac = numP/numTot;
    numNa = sum(index(:,6)==1); NaFrac = numNa/numTot;
    fractions = [SiFrac, OFrac, CaFrac, AgFrac, PFrac, NaFrac];
    
    si_inside = coordinates(si_idx,:);
    ca_inside = coordinates(ca_idx,:);
    Ag_inside = coordinates(Ag_idx,:);
    o_inside = coordinates(o_idx,:);
    p_inside = coordinates(p_idx,:);
    na_inside = coordinates(na_idx,:);
    
    % Plot atoms with different transparency for inside vs. outside
    if ~isempty(si_inside)
        scatter3(si_inside(:,1), si_inside(:,2), si_inside(:,3), ...
            14, 'r', 'filled', 'DisplayName', 'Si', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(ca_inside)
        scatter3(ca_inside(:,1), ca_inside(:,2), ca_inside(:,3), ...
            20, 'b', 'filled', 'DisplayName', 'Ca', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(Ag_inside)
        scatter3(Ag_inside(:,1), Ag_inside(:,2), Ag_inside(:,3), ...
            47, 'g', 'filled', 'DisplayName', 'Ag', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(o_inside)
        scatter3(o_inside(:,1), o_inside(:,2), o_inside(:,3), ...
            8, 'c', 'filled', 'DisplayName', 'O', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(p_inside)
        scatter3(p_inside(:,1), p_inside(:,2), p_inside(:,3), ...
            15, 'm', 'filled', 'DisplayName', 'P', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(na_inside)
        scatter3(na_inside(:,1), na_inside(:,2), na_inside(:,3), ...
            11, 'y', 'filled', 'DisplayName', 'Na', 'MarkerFaceAlpha', 1);
    end
    
    xlabel('X (Å)'); ylabel('Y (Å)'); zlabel('Z (Å)');
    title(['Atomic Positions from ', file_path]);
    axis equal; grid on; view(3);
    
    xlim([x_min, x_max]);
    ylim([y_min, y_max]);
    zlim([z_min, z_max]);
    
    drawnow
end
