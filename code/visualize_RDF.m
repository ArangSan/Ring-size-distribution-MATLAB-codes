function counts = visualize_RDF(filename, feature_vector, pairs, bin_size, max_r, atom_labels)
    % Visualize RDF histograms for each atom-type pair.
    % Inputs:
    %   feature_vector - 1 x (M * num_bins) vector from calculate_RDF_features
    %   pairs          - Cell array of [A, B], atom types (e.g., {[1,2], [2,2], [4,2], [4,4]})
    %   bin_size       - Width of histogram bins (e.g., 0.1 angstroms)
    %   max_r          - Maximum distance for RDF (e.g., 10 angstroms)
    %   atom_labels    - Cell array mapping type integers to names (e.g., {'Si', 'O', 'Ca', 'Sr'})
    % Output:
    %   A plot with RDF histograms for each pair

    % Calculate number of bins
    num_bins = floor(max_r / bin_size);
    num_pairs = length(pairs);

    % Define distance points for plotting (center of each bin)
    bin_edges = 0:bin_size:max_r;
    bin_centers = bin_edges(1:end-1) + bin_size/2;

    subplot(1,3,2);
    hold on;

    % Loop over each pair to extract and plot histogram
    for p = 1:num_pairs
        % Extract histogram for this pair
        start_idx = (p-1) * num_bins + 1;
        end_idx = p * num_bins;
        hist_counts = feature_vector(start_idx:end_idx);
        
        counts(p,:) = hist_counts;

        % Plot histogram as a line
        plot(bin_centers, hist_counts, 'LineWidth', 2, ...
             'DisplayName', sprintf('%s-%s', atom_labels{pairs{p}(1)}, atom_labels{pairs{p}(2)}));
    end

    % Customize plot
    xlabel('Distance (Å)');
    ylabel('Pair Count');
    title(['Radial Distribution Function (RDF) of ', filename]);
    legend('show', 'Location', 'North west');
    grid on;
    hold off;
    drawnow
end