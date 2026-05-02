function [ringstat, ngf, rings2keep, rings2period, nRing_norm] = ring_statistics(dataset, original_dataset, refnodes, varargin)
    % RING_STATISTICS Computes ring statistics for a set of atoms.
    %   [ringstat, ngf, rings] = ring_statistics(dataset, refnodes, ...)
    %   calculates ring statistics using Dijkstra's algorithm based on atomic
    %   coordinates from an XYZ file.
    %
    %   Inputs:
    %       dataset - Cell array from read_xyz_and_plot, with atom types and coordinates.
    %       refnodes - Vector of reference node indices for ring finding.
    %       Name-Value Pairs:
    %           'cutoff' - Distance cutoff for neighbors (required, e.g., 3.0 Å).
    %           'maxlvl' - Max Dijkstra level (default: 12).
    %           'mxpths' - Max paths to explore (default: 1000).
    %           'progress' - Show progress (default: true).
    %           'outfile' - Output JSON file (default: 'rings_out.json').
    %           'verbosity' - Verbosity level (default: 0).
    %           'rsf' - Supercell factor (default: 1).
    %           'deduplicate_rings' - Deduplicate rings (default: true).
    %   Outputs:
    %       ringstat - Vector of normalized ring counts by size.
    %       ngf - Vector of rejection counts [even, odd].
    %       rings - Cell array of ring lists by size.

    % Parse inputs
    p = inputParser;
    addRequired(p, 'dataset', @iscell);
    addRequired(p, 'refnodes', @isvector);
    addParameter(p, 'cutoff', 2, @isscalar);
    addParameter(p, 'maxlvl', 6, @isscalar);
    addParameter(p, 'mxpths', 100, @isscalar);
    addParameter(p, 'progress', true, @islogical);
    addParameter(p, 'outfile', 'rings_out.json', @ischar);
    addParameter(p, 'verbosity', 0, @isscalar);
    addParameter(p, 'rsf', 1, @isscalar);
    addParameter(p, 'deduplicate_rings', true, @islogical);
    parse(p, dataset, refnodes, varargin{:});

    % Validate cutoff
    if isempty(p.Results.cutoff)
        error('Cutoff distance must be specified (e.g., ''cutoff'', 2.0).');
    end

    % Assign parameters
    cutoff = p.Results.cutoff;
    maxlvl = p.Results.maxlvl;
    mxpths = p.Results.mxpths;
    progress = p.Results.progress;
    outfile = p.Results.outfile;
    verbosity = p.Results.verbosity;
    rsf = p.Results.rsf;
    deduplicate_rings = p.Results.deduplicate_rings;

    % Extract coordinates from dataset
    coordinates = cell2mat(dataset(:, 2:4));
    symbols = dataset(:,1);
    numatoms = size(coordinates, 1);

    % Map symbols to numeric types based on atom_labels
    all_symbols = {'Si', 'O', 'Ca', 'Ag', 'P', 'Na'};  % Corresponding to types 1 to 6
    types = zeros(numatoms, 1);
    for i = 1:numatoms
        match_idx = find(strcmp(symbols{i}, all_symbols), 1);
        if ~isempty(match_idx)
            types(i) = match_idx;
        else
            error(['Unknown atom symbol: ' symbols{i} ' at index ' num2str(i)]);
        end
    end

    % Compute neighbor list
    nodlnkd = compute_nodlnkd(coordinates, types, cutoff);
    lnks = cellfun(@length, nodlnkd); % Number of links per atom
    
    % Compute referential distance maps using Dijkstra's algorithm
    if verbosity > 0
        fprintf('Calculating referential distance maps...');
    end
    lvlref = cell(1, length(refnodes));
    for i = 1:length(refnodes)
        lvlref{i} = dijkstra_nonwgt(refnodes(i), maxlvl, lnks, nodlnkd);
    end
    if verbosity > 0
        fprintf('done\n');
    end
    fprintf('Starting ring statistics...\n');

    % Compute ring statistics (assumes single-threaded helper function exists)
    [ringstat, ngf, rings] = ring_statistics_single(numatoms, nodlnkd, lvlref, lnks, maxlvl,...
                                                    mxpths, progress, 1:numatoms, false, verbosity);
    % Deduplicate rings if requested
    if deduplicate_rings
        fprintf('\nDeduplicating rings...\n');
        original_length = floor(numatoms / rsf);
        for ct = 1:length(rings)
            rings{ct} = deduplicate(rings{ct}, original_length);
        end
    end

    coords1 = cell2mat(original_dataset(:, 2:4));
    coords2 = cell2mat(dataset(:, 2:4));

    % Find rows in coords2 that are not in coords1 using ismember
    [~, idx] = ismember(coords2, coords1, 'rows');
    non_common_idx = find(~idx)';

    rings2keep = cell(1,length(rings));
    rings2period = cell(1,length(rings));
    rings2delete = cell(1,length(rings));
    for i = 1:length(rings)
        for j = 1:length(rings{i})
            Rdata = rings{i}{j};
            lia = ismember(Rdata, non_common_idx);
            if sum(lia)==length(lia)
                rings2delete{i}{j} = Rdata;
            elseif 0<sum(lia) && sum(lia)<length(lia)
                rings2period{i}{j} = Rdata;
            elseif sum(lia)==0
                rings2keep{i}{j} = Rdata;
            end
        end
    end
    
    % Normalize ring statistics
    sf = 1:length(ringstat);
    ringstat_normalized = ringstat ./ (sf * rsf);
    
    ndel = zeros(1,length(rings));
    nkeep = zeros(1,length(rings));
    nperiod = zeros(1,length(rings));
    nRing = zeros(1,length(rings));
    ringstat2 = zeros(1, length(ringstat));
    for i = 1:length(rings)
        del=0;
        kee=0;
        per=0;
        for j = 1:length(rings2delete{i})
            del(j) = ~isequal(size(rings2delete{i}{j}), [0, 0]);
            ndel(i) = sum(del);
        end
        for j = 1:length(rings2keep{i})
            kee(j) = ~isequal(size(rings2keep{i}{j}), [0, 0]);
            nkeep(i) = sum(kee);
        end
        for j = 1:length(rings2period{i})
            per(j) = ~isequal(size(rings2period{i}{j}), [0, 0]);
            nperiod(i) = sum(per);
        end
        nRing(i) = nkeep(i) + nperiod(i)/2;
        ringstat2(i) = ringstat_normalized(i) - ndel(i) - nperiod(i)/2;
    end
    
    
    if any(ringstat_normalized ~= floor(ringstat_normalized))
        warning(['Non-integer found in ring stats. This may indicate incomplete or ', ...
                 'extraneous rings. Check refnodes and supercell size!']);
    end

    
    idx = find(ringstat>0);
    ring_stat = zeros(1, length(ringstat));
    ring_stat_normalized = zeros(1, length(ringstat_normalized)/2);
    ring_stat(idx/2)=ringstat(idx);
    ring_stat_normalized(idx/2)=ringstat_normalized(idx);

    idx = find(nRing>0);
    n_ring = zeros(1, length(nRing)/2);
    n_ring(idx/2)=nRing(idx);
    sf = 1:length(n_ring);

    % Display results
    if verbosity > 0
        fprintf('\nNumber of rings eliminated during search (even, odd): %d, %d, %.4f%% of total\n', ...
                ngf(1), ngf(2), (sum(ngf) / (sum(n_ring) + sum(ngf))) * 100);
    end
    fprintf('\nRing Statistics:\n');
    fprintf('Ring Size |            Count\n');
    fprintf('----------|-----------------\n');
    for i = 1:length(n_ring)
        fprintf('%9d | %15.1f\n', sf(i), ring_stat_normalized(i));
%         fprintf('%9d | %15.1f\n', sf(i), ringstat(i));
        % Break if no larger rings are found
        if i > 6 && n_ring(i) == 0 && (i == length(n_ring) || sum(n_ring(i+1:end)) == 0)
            break;
        end
    end

    % Return normalized statistics
    ringstat = ring_stat_normalized;
    nRing_norm = n_ring ./ [1:length(n_ring)];
end