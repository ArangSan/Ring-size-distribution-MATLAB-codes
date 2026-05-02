function nodlnkd = compute_nodlnkd(coordinates, types, cutoff)
    % COMPUTE_NODLNKD Computes neighbor list based on distance cutoff and atom types.
    %   nodlnkd = compute_nodlnkd(coordinates, types, cutoff) returns a cell array
    %   where each cell contains the indices of neighboring atoms within the cutoff,
    %   but only for Si-O and P-O bonds.
    %
    %   Inputs:
    %       coordinates - N x 3 matrix of atomic coordinates.
    %       types - N x 1 vector of atom types (1=Si, 2=O, 5=P, etc.).
    %       cutoff - Scalar, distance cutoff for neighbors (e.g., in Ångstroms).
    %   Output:
    %       nodlnkd - Cell array of neighbor indices.

    num_atoms = size(coordinates, 1);
    nodlnkd = cell(1, num_atoms);
    for i = 1:num_atoms
        % Compute Euclidean distances from atom i to all atoms
        dists = sqrt(sum((coordinates - coordinates(i, :)).^2, 2));
        % Find potential neighbors within cutoff, excluding the atom itself (dist > 0)
        potential_neighbors = find(dists < cutoff & dists > 0);
        
        % Filter to only include Si-O or P-O bonds (undirected)
        valid_neighbors = [];
        ti = types(i);
        for j = potential_neighbors'
            tj = types(j);
            if ((ti == 1 || ti == 5) && tj == 2) || ((tj == 1 || tj == 5) && ti == 2)
                valid_neighbors = [valid_neighbors, j];
            end
        end
        nodlnkd{i} = valid_neighbors;
    end
end

% function nodlnkd = compute_nodlnkd(coordinates, cutoff)
%     % COMPUTE_NODLNKD Computes neighbor list based on distance cutoff.
%     %   nodlnkd = compute_nodlnkd(coordinates, cutoff) returns a cell array
%     %   where each cell contains the indices of neighboring atoms within the cutoff.
%     %
%     %   Inputs:
%     %       coordinates - N x 3 matrix of atomic coordinates.
%     %       cutoff - Scalar, distance cutoff for neighbors (e.g., in Ångstroms).
%     %   Output:
%     %       nodlnkd - Cell array of neighbor indices.
% 
%     num_atoms = size(coordinates, 1);
%     nodlnkd = cell(1, num_atoms);
%     for i = 1:num_atoms
%         % Compute Euclidean distances from atom i to all atoms
%         dists = sqrt(sum((coordinates - coordinates(i, :)).^2, 2));
%         % Find neighbors within cutoff, excluding the atom itself (dist > 0)
%         neighbors = find(dists < cutoff & dists > 0);
%         nodlnkd{i} = neighbors';
%     end
% %     nodlnkd = nodlnkd(~cellfun('isempty', nodlnkd));
% end