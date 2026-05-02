function [dataset, index, expanded_dataset, atoms, Lx, fractions] = read_xyz_and_plot(filename, file_path, delta)

    if nargin < 1
        file_path = 'dump.xyz';
    end
    try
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
    catch e
        if fid ~= -1
            fclose(fid);
        end
        error('Error reading XYZ file: %s', e.message);
    end
    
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
    
    % Helper function to get expanded coordinates including periodic images
    function expanded_coords = get_expanded_coords(coords, Lx, Ly, Lz, delta)
        x_min_exp = x_min - delta;
        x_max_exp = x_max + delta;
        y_min_exp = y_min - delta;
        y_max_exp = y_max + delta;
        z_min_exp = z_min - delta;
        z_max_exp = z_max + delta;
        expanded_coords = [];
        for i = -1:1
            for j = -1:1
                for k = -1:1
                    shifted_coords = coords + [i*Lx, j*Ly, k*Lz];
                    in_range = (shifted_coords(:,1) >= x_min_exp & shifted_coords(:,1) <= x_max_exp) & ...
                               (shifted_coords(:,2) >= y_min_exp & shifted_coords(:,2) <= y_max_exp) & ...
                               (shifted_coords(:,3) >= z_min_exp & shifted_coords(:,3) <= z_max_exp);
                    expanded_coords = [expanded_coords; shifted_coords(in_range, :)];
                end
            end
        end
    end

    % Helper function to split coordinates into inside and outside the original box
    function [inside_coords, outside_coords] = split_inside_outside(coords)
        inside_mask = (coords(:,1) >= x_min & coords(:,1) <= x_max) & ...
                      (coords(:,2) >= y_min & coords(:,2) <= y_max) & ...
                      (coords(:,3) >= z_min & coords(:,3) <= z_max);
        inside_coords = coords(inside_mask, :);
        outside_coords = coords(~inside_mask, :);
    end

    % Create expanded dataset
%     delta = 5;
    si_idx = strcmp(atom_types, 'Si');
    ca_idx = strcmp(atom_types, 'Ca');
    Ag_idx = strcmp(atom_types, 'Ag');
    o_idx = strcmp(atom_types, 'O');
    p_idx = strcmp(atom_types, 'P');
    Na_idx = strcmp(atom_types, 'Na');
    
    si_expanded = get_expanded_coords(coordinates(si_idx, :), Lx, Ly, Lz, delta);
    ca_expanded = get_expanded_coords(coordinates(ca_idx, :), Lx, Ly, Lz, delta);
    Ag_expanded = get_expanded_coords(coordinates(Ag_idx, :), Lx, Ly, Lz, delta);
    o_expanded = get_expanded_coords(coordinates(o_idx, :), Lx, Ly, Lz, delta);
    p_expanded = get_expanded_coords(coordinates(p_idx, :), Lx, Ly, Lz, delta);
    Na_expanded = get_expanded_coords(coordinates(Na_idx, :), Lx, Ly, Lz, delta);
    
    % Combine all expanded coordinates into a new dataset
    total_points = size(si_expanded, 1) + size(ca_expanded, 1) + ...
                   size(Ag_expanded, 1) + size(o_expanded, 1) + ...
                   size(p_expanded, 1) + size(Na_expanded, 1);
    expanded_dataset = cell(total_points, 4);
    current_idx = 1;
    
    % Add Si points
    for i = 1:size(si_expanded, 1)
        expanded_dataset{current_idx, 1} = 'Si';
        expanded_dataset{current_idx, 2} = si_expanded(i, 1);
        expanded_dataset{current_idx, 3} = si_expanded(i, 2);
        expanded_dataset{current_idx, 4} = si_expanded(i, 3);
        current_idx = current_idx + 1;
    end
    
    % Add Ca points
    for i = 1:size(ca_expanded, 1)
        expanded_dataset{current_idx, 1} = 'Ca';
        expanded_dataset{current_idx, 2} = ca_expanded(i, 1);
        expanded_dataset{current_idx, 3} = ca_expanded(i, 2);
        expanded_dataset{current_idx, 4} = ca_expanded(i, 3);
        current_idx = current_idx + 1;
    end
    
    % Add Ag points
    for i = 1:size(Ag_expanded, 1)
        expanded_dataset{current_idx, 1} = 'Ag';
        expanded_dataset{current_idx, 2} = Ag_expanded(i, 1);
        expanded_dataset{current_idx, 3} = Ag_expanded(i, 2);
        expanded_dataset{current_idx, 4} = Ag_expanded(i, 3);
        current_idx = current_idx + 1;
    end
    
    % Add O points
    for i = 1:size(o_expanded, 1)
        expanded_dataset{current_idx, 1} = 'O';
        expanded_dataset{current_idx, 2} = o_expanded(i, 1);
        expanded_dataset{current_idx, 3} = o_expanded(i, 2);
        expanded_dataset{current_idx, 4} = o_expanded(i, 3);
        current_idx = current_idx + 1;
    end

    % Add P points
    for i = 1:size(p_expanded, 1)
        expanded_dataset{current_idx, 1} = 'P';
        expanded_dataset{current_idx, 2} = p_expanded(i, 1);
        expanded_dataset{current_idx, 3} = p_expanded(i, 2);
        expanded_dataset{current_idx, 4} = p_expanded(i, 3);
        current_idx = current_idx + 1;
    end

    % Add Na points
    for i = 1:size(Na_expanded, 1)
        expanded_dataset{current_idx, 1} = 'Na';
        expanded_dataset{current_idx, 2} = Na_expanded(i, 1);
        expanded_dataset{current_idx, 3} = Na_expanded(i, 2);
        expanded_dataset{current_idx, 4} = Na_expanded(i, 3);
        current_idx = current_idx + 1;
    end

    screenSize = get(0, 'ScreenSize');
    figureWidth = screenSize(3) / 1.5; % Half of the screen width
    figureHeight = screenSize(4) / 2; % Half of the screen height
    figureLeft = screenSize(1) + figureWidth / 3; % Align to the center of the screen
    figureBottom = screenSize(2) + figureHeight / 2; % Center it vertically

    figure('Position', [figureLeft, figureBottom, figureWidth, figureHeight]);
    set(gcf, 'DefaultAxesFontName', 'Times New Roman', 'DefaultAxesFontSize', 16, ...
     'DefaultTextFontName', 'Times New Roman', 'DefaultTextFontSize', 18);
 
    subplot(1,2,1);
    hold on;
    index = [si_idx, o_idx, ca_idx, Ag_idx, p_idx, Na_idx];
    
    numTot = size(index,1);
    numSi = sum(index(:,1)==1); SiFrac = numSi/numTot;
    numO  = sum(index(:,2)==1); OFrac  = numO/numTot;
    numCa = sum(index(:,3)==1); CaFrac = numCa/numTot;
    numAg = sum(index(:,4)==1); AgFrac = numAg/numTot;
    numP = sum(index(:,5)==1);  PFrac = numP/numTot;
    numNa = sum(index(:,6)==1); NaFrac = numNa/numTot;
    fractions = [SiFrac, OFrac, CaFrac, AgFrac, PFrac, NaFrac];
    
    % Split into inside and outside coordinates for plotting
    [si_inside, si_outside] = split_inside_outside(si_expanded);
    [ca_inside, ca_outside] = split_inside_outside(ca_expanded);
    [Ag_inside, Ag_outside] = split_inside_outside(Ag_expanded);
    [o_inside, o_outside] = split_inside_outside(o_expanded);
    [p_inside, p_outside] = split_inside_outside(p_expanded);
    [Na_inside, Na_outside] = split_inside_outside(Na_expanded);
    
    % Plot atoms with different transparency for inside vs. outside
    if ~isempty(si_inside)
        scatter3(si_inside(:,1), si_inside(:,2), si_inside(:,3), ...
            14, 'r', 'filled', 'DisplayName', 'Si', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(si_outside)
        scatter3(si_outside(:,1), si_outside(:,2), si_outside(:,3), ...
            14, 'r', 'filled', 'HandleVisibility', 'off', 'MarkerFaceAlpha', 0.1);
    end
    
    if ~isempty(ca_inside)
        scatter3(ca_inside(:,1), ca_inside(:,2), ca_inside(:,3), ...
            20, 'b', 'filled', 'DisplayName', 'Ca', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(ca_outside)
        scatter3(ca_outside(:,1), ca_outside(:,2), ca_outside(:,3), ...
            20, 'b', 'filled', 'HandleVisibility', 'off', 'MarkerFaceAlpha', 0.1);
    end
    
    if ~isempty(Ag_inside)
        scatter3(Ag_inside(:,1), Ag_inside(:,2), Ag_inside(:,3), ...
            12, 'g', 'filled', 'DisplayName', 'Ag', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(Ag_outside)
        scatter3(Ag_outside(:,1), Ag_outside(:,2), Ag_outside(:,3), ...
            12, 'g', 'filled', 'HandleVisibility', 'off', 'MarkerFaceAlpha', 0.1);
    end
    
    if ~isempty(o_inside)
        scatter3(o_inside(:,1), o_inside(:,2), o_inside(:,3), ...
            8, 'c', 'filled', 'DisplayName', 'O', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(o_outside)
        scatter3(o_outside(:,1), o_outside(:,2), o_outside(:,3), ...
            8, 'c', 'filled', 'HandleVisibility', 'off', 'MarkerFaceAlpha', 0.1);
    end
    if ~isempty(p_inside)
        scatter3(p_inside(:,1), p_inside(:,2), p_inside(:,3), ...
            8, 'm', 'filled', 'DisplayName', 'P', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(p_outside)
        scatter3(p_outside(:,1), p_outside(:,2), p_outside(:,3), ...
            8, 'm', 'filled', 'HandleVisibility', 'off', 'MarkerFaceAlpha', 0.1);
    end
    if ~isempty(Na_inside)
        scatter3(Na_inside(:,1), Na_inside(:,2), Na_inside(:,3), ...
            8, 'y', 'filled', 'DisplayName', 'Na', 'MarkerFaceAlpha', 1);
    end
    if ~isempty(Na_outside)
        scatter3(Na_outside(:,1), Na_outside(:,2), Na_outside(:,3), ...
            8, 'y', 'filled', 'HandleVisibility', 'off', 'MarkerFaceAlpha', 0.1);
    end
    
    % Define vertices of the box
    vertices = [
        x_min, y_min, z_min; % 1
        x_max, y_min, z_min; % 2
        x_max, y_max, z_min; % 3
        x_min, y_max, z_min; % 4
        x_min, y_min, z_max; % 5
        x_max, y_min, z_max; % 6
        x_max, y_max, z_max; % 7
        x_min, y_max, z_max  % 8
    ];
    
    % Define edges of the box (12 edges connecting vertices)
    edges = [
        1, 2; % bottom face
        2, 3;
        3, 4;
        4, 1;
        5, 6; % top face
        6, 7;
        7, 8;
        8, 5;
        1, 5; % vertical edges
        2, 6;
        3, 7;
        4, 8
    ];
    
    % Plot box edges using patch
    for i = 1:size(edges, 1)
        edge_vertices = vertices(edges(i,:), :);
        patch('XData', edge_vertices(:,1), 'YData', edge_vertices(:,2), 'ZData', edge_vertices(:,3), ...
            'EdgeColor', 'k', 'LineStyle', '--', 'LineWidth', 1.5, 'Handlevisibility', 'off');
    end
    
    xlabel('X (Å)'); ylabel('Y (Å)'); zlabel('Z (Å)');
    title(['Atomic Positions from ', filename]);
    legend('show', 'Location', 'north west');
    axis equal; grid on; view(3);
    
    % Set axis limits to show the expanded region
%     xlim([x_min - delta, x_max + delta]);
%     ylim([y_min - delta, y_max + delta]);
%     zlim([z_min - delta, z_max + delta]);
    xlim([x_min, x_max]);
    ylim([y_min, y_max]);
    zlim([z_min, z_max]);
   
    drawnow
end