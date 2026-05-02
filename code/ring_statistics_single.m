function [ringstat, ngf, rings] = ring_statistics_single(numatoms, nodlnkd, lvlref, lnks, maxlvl, mxpths, progress, nods, parallel, verbosity)
    % RING_STATISTICS_SINGLE Computes ring statistics for a subset of atoms.
    %   [ringstat, ngf, rings] = ring_statistics_single(...) processes a subset of nodes.
    %
    %   Inputs:
    %       numatoms - Integer, total number of atoms.
    %       nodlnkd - Cell array, neighbor list.
    %       lvlref - Cell array, referential distances.
    %       lnks - Vector, number of links.
    %       maxlvl - Integer, max Dijkstra level (default: 12).
    %       mxpths - Integer, max number of paths (default: 1000).
    %       progress - Boolean, show progress (default: true).
    %       nods - Vector, node indices to process (default: all).
    %       parallel - Boolean, unused here (default: false).
    %       verbosity - Integer, verbosity level (default: 0).
    %   Outputs:
    %       ringstat, ngf, rings - Statistics, rejections, and ring lists.

    ringstat = zeros(1, 2 * maxlvl);
    ngf = [0, 0];
    rings = cell(1, 2 * maxlvl);
    for i = 1:length(rings), rings{i} = {}; end

    if verbosity > 0 && progress
        fprintf('Progress: ');
    end

    for ct = 1:length(nods)
        nodsrc = nods(ct);
        if progress && mod(nodsrc, floor(length(nods)/20)) == 0
            fprintf(' ..%d%%', floor(ct/length(nods) * 100));
            if nodsrc == numatoms - 1, fprintf('\n'); end
        end

        lvldist = dijkstra_nonwgt(nodsrc, maxlvl, lnks, nodlnkd);
        primes = find(lvldist < (maxlvl - mod(maxlvl, 2)) / 2 & lvldist >= 1);

        for prime = primes
            % Even ring case
            neighbors = nodlnkd{prime};
            if sum(lvldist(neighbors) == lvldist(prime) - 1) > 1
                pths = 0;
                strpth = zeros(mxpths, ceil(maxlvl/2));
                strpthx = zeros(1, ceil(maxlvl/2));
                [pths, strpth, strpthx] = strpth_record(prime, lvldist(prime), lvldist(prime), ...
                                                        pths, strpth, strpthx, lvldist, lnks, nodlnkd);
                querng = [];
                for pth1 = 1:pths
                    for pth2 = pth1:pths
                        inter = intersect(strpth(pth1, :), strpth(pth2, :));
                        if isempty(inter) || isequal(inter, 0)
                            querng = [querng; [pth1, pth2]];
                        end
                    end
                end
                [ngf, rings, ringstat] = prime_ring(0, lvldist(prime), lnks, lvldist, lvlref, ringstat, ...
                                                    nodlnkd, querng, strpth, strpth, prime, prime, ...
                                                    nodsrc, ngf, rings, maxlvl);
            end

            % Odd ring case
            equal_lvls = find(lvldist([nodlnkd{prime}]) == lvldist(prime));
            if ~isempty(equal_lvls)
                prime1 = prime;
                pths = 0;
                strpth = zeros(mxpths, ceil(maxlvl/2));
                strpthx = zeros(1, ceil(maxlvl/2));
                [pths, strpth, strpthx] = strpth_record(prime1, lvldist(prime1), lvldist(prime1), ...
                                                        pths, strpth, strpthx, lvldist, lnks, nodlnkd);
                for idx = equal_lvls'
                    prime2 = nodlnkd{prime1}(idx);
                    if prime2 < prime1, continue; end
                    querng = [];
                    pths2 = 0;
                    strpth2 = zeros(mxpths, ceil(maxlvl/2));
                    strpthx2 = zeros(1, ceil(maxlvl/2));
                    [pths2, strpth2, strpthx2] = strpth_record(prime2, lvldist(prime2), lvldist(prime2), ...
                                                              pths2, strpth2, strpthx2, lvldist, lnks, nodlnkd);
                    for pth1 = 1:pths
                        for pth2 = 1:pths2
                            inter = intersect([prime1, strpth(pth1, :)], [prime2, strpth2(pth2, :)]);
                            if isempty(inter) || (length(inter) == 1 && inter(1) == 0)
                                querng = [querng; [pth1, pth2]];
                            end
                        end
                    end
                    [ngf, rings, ringstat] = prime_ring(1, lvldist(prime), lnks, lvldist, lvlref, ringstat, ...
                                                        nodlnkd, querng, strpth, strpth2, prime1, prime2, ...
                                                        nodsrc, ngf, rings, maxlvl);
                end
            end
        end
    end
    
    for i = 1:length(rings)
        for j = 1:length(rings{i})
            rings{i}{j}=cell2mat(rings{i}{j});
        end
    end
end