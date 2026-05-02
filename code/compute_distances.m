function distances = compute_distances(pos1, pos2, L)
    % Compute pairwise Euclidean distances between two sets of positions with PBC.
    % Inputs:
    %   pos1      - N1 x 3 matrix of positions [X, Y, Z]
    %   pos2      - N2 x 3 matrix of positions [X, Y, Z]
    %   L         - Box size (cubic)
    % Output:
    %   distances - N1 x N2 matrix of distances

    % Compute differences with broadcasting
    dx = bsxfun(@minus, pos1(:,1), pos2(:,1)');
    dx = dx - L * round(dx / L);  % Minimum image convention
    dy = bsxfun(@minus, pos1(:,2), pos2(:,2)');
    dy = dy - L * round(dy / L);
    dz = bsxfun(@minus, pos1(:,3), pos2(:,3)');
    dz = dz - L * round(dz / L);
    
    % Euclidean distance
    distances = sqrt(dx.^2 + dy.^2 + dz.^2);
end