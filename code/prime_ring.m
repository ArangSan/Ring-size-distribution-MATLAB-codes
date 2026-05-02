function [ngf, rings, ringstat] = prime_ring(iodd, lvlprim, lnks, lvldist, lvlref, ringstat, nodlnkd, querng, srtpth1, srtpth2, prime1, prime2, nodsrc, ngf, rings, maxlvl)
    % PRIME_RING Determines if a ring is prime and updates statistics.
    %   [ngf, rings, ringstat] = prime_ring(...) checks for prime rings.
    %
    %   Inputs:
    %       iodd - Integer, 1 for odd, 0 for even rings.
    %       lvlprim - Integer, prime-mid-node's Dijkstra level.
    %       lnks - Vector, number of links per node.
    %       lvldist - Vector, distances from source.
    %       lvlref - Cell array, distances from reference nodes.
    %       ringstat - Vector, ring statistics.
    %       nodlnkd - Cell array, neighbor list.
    %       querng - Matrix, queue of ring path indices.
    %       srtpth1, srtpth2 - Matrices, shortest paths for prime nodes.
    %       prime1, prime2 - Integers, prime-mid-node indices.
    %       nodsrc - Integer, source node.
    %       ngf - Vector, rejection counts.
    %       rings - Cell array, lists of rings by size.
    %       maxlvl - Integer, max Dijkstra level.
    %   Outputs:
    %       ngf, rings, ringstat - Updated rejection counts, ring lists, and stats.
    lvlprim = lvlprim(end);

    rngs = size(querng, 1);
    for irng = 1:rngs
        pth1 = querng(irng, 1);
        pth2 = querng(irng, 2);
        if pth1 > 0
            skip_ring = false;
            for lvlmax = lvlprim:lvlprim+iodd
                for lvlchk = 1:lvlmax-1
                    nodchk = srtpth1(pth1, lvlchk);
                    nodmid = srtpth2(pth2, lvlmax - lvlchk);
                    if nodmid == 0, nodmid = prime2; end
                    if nodchk == 0, nodchk = prime1; end

                    lr = length(lvlref);
                    limit = zeros(lr, 2);
                    for i = 1:lr-1
                        if lvlref{i}(nodmid) > maxlvl
                            limit(i, 1) = 10000;
                        else
                            limit(i, 1) = lvlref{i}(nodmid) + lvlprim - 1;
                        end
                        if lvlref{i}(nodmid) > maxlvl
                            limit(i, 2) = -10000;
                        else
                            limit(i, 2) = lvlref{i}(nodmid) - lvlprim + 1;
                        end
                    end
                    limit(lr, 1) = lvldist(nodmid) + lvlprim - 1;
                    limit(lr, 2) = lvldist(nodmid) - lvlprim + 1;

                    goal_found = pair_search(nodchk, nodmid, limit, false, lvlref, lvldist, lnks, nodlnkd, maxlvl);
                    if goal_found
                        ngf(iodd + 1) = ngf(iodd + 1) + 1;
                        for irgx = irng + 1:rngs
                            p1x = querng(irgx, 1);
                            p2x = querng(irgx, 2);
                            if p1x > 0
                                if iodd == 1
                                    if srtpth1(p1x, lvlchk) == nodchk && srtpth2(p2x, lvlmax - lvlchk) == nodmid
                                        querng(irgx, 1) = 0;
                                    end
                                else
                                    if (srtpth1(p1x, lvlchk) == nodchk && srtpth1(p2x, lvlmax - lvlchk) == nodmid) || ...
                                       (srtpth1(p2x, lvlchk) == nodchk && srtpth1(p1x, lvlmax - lvlchk) == nodmid)
                                        querng(irgx, 1) = 0;
                                    end
                                end
                            end
                        end
                        skip_ring = true;
                        break;
                    end
                end
                if skip_ring, break; end
            end
            if ~skip_ring
                rs = 2 * lvlprim + iodd;
                ringstat(rs) = ringstat(rs) + 1;
                if iodd == 1
                    primes = [prime1, prime2];
                else
                    primes = prime1;
                end
                half_len = floor((rs - (2 + iodd)) / 2);
                r = {nodsrc, srtpth1(pth1, 1:half_len), primes, fliplr(srtpth2(pth2, 1:half_len))};
                rings{rs} = [rings{rs}; {r}];
            end
        end
    end
end