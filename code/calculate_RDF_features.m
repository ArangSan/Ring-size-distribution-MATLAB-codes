function feature_vector = calculate_RDF_features(atoms, pairs, bin_size, max_r, L)
    % Calculate RDF features for a single structure as a feature vector.
    % Inputs:
    %   atoms     - N x 4 matrix, columns: [type, X, Y, Z]
    %               type is an integer (e.g., 1=Si, 2=O, 3=Ca, 4=Sr)
    %               X, Y, Z are coordinates in angstroms
    %   pairs     - Cell array of [A, B], where A and B are atom types (integers)
    %               e.g., {[1,2], [2,2], [4,2], [4,4]} for Si-O, O-O, Sr-O, Sr-Sr
    %   bin_size  - Width of histogram bins (e.g., 0.1 angstroms)
    %   max_r     - Maximum distance for RDF (e.g., 10 angstroms)
    %   L         - Box size for periodic boundary conditions (cubic box)
    % Output:
    %   feature_vector - 1 x (M * num_bins) vector, where M is the number of pairs,
    %                    and num_bins = floor(max_r / bin_size)

    % Define histogram bin edges from 0 to max_r
    edges = 0:bin_size:max_r;
    feature_vector = [];

    % Loop over each specified atom-type pair
    for p = 1:length(pairs)
        A = pairs{p}(1);  % First atom type
        B = pairs{p}(2);  % Second atom type
        
        % Extract positions for atoms of type A and type B
        pos_a = atoms(atoms(:,1) == A, 2:4);
        pos_b = atoms(atoms(:,1) == B, 2:4);

        if A == B
            % Case: Same atom type (e.g., O-O, Sr-Sr)
            % Compute distances for unique pairs only (exclude self-pairs)
            if size(pos_a, 1) > 1
                distances_full = compute_distances(pos_a, pos_a, L);
                % Extract upper triangle to get unique pairs (excludes diagonal)
                distances = distances_full(triu(true(size(distances_full)), 1));
            else
                distances = [];  % No pairs if only one atom
            end
        else
            % Case: Different atom types (e.g., Si-O, Sr-O)
            if ~isempty(pos_a) && ~isempty(pos_b)
                distances = compute_distances(pos_a, pos_b, L);
                distances = distances(:);  % Flatten to a vector
            else
                distances = [];  % No pairs if either type is missing
            end
        end

        % Compute histogram of distances
        hist = histcounts(distances, edges);
        % Append histogram to feature vector
        feature_vector = [feature_vector, hist];
    end
end