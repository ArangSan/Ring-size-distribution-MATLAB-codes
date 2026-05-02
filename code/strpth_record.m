function [pths, strpth, strpthx] = strpth_record(nodcrt, lvlcrt, lvlprim, pths, strpth, strpthx, lvldist, lnks, nodlnkd)
    % STRPTH_RECORD Records shortest paths recursively.
    %   [pths, strpth, strpthx] = strpth_record(...) records paths to prime nodes.
    %
    %   Inputs:
    %       nodcrt - Integer, current node index.
    %       lvlcrt - Integer, current node's Dijkstra level.
    %       lvlprim - Integer, prime nodes' Dijkstra level.
    %       pths - Integer, number of paths recorded.
    %       strpth - Matrix, stores recorded paths.
    %       strpthx - Vector, auxiliary array for path recording.
    %       lvldist - Vector, shortest distances from source.
    %       lnks - Vector, number of links per node.
    %       nodlnkd - Cell array, linked nodes per node.
    %   Outputs:
    %       pths, strpth, strpthx - Updated path count and arrays.

    for lnkscrt = 1:lnks(nodcrt)
%         nodprb = nodlnkd{nodcrt}(lnkscrt);
        nodprb1 = [nodlnkd{nodcrt}];
        nodprb = nodprb1(lnkscrt);
        lvlprb = lvldist(nodprb);

        if lvlprb == 0
            pths = pths + 1;
            if pths > size(strpth, 1)
                error('Paths from node %d to %d exceed %d. Try increasing mxpths.', ...
                      nodcrt, nodprb, size(strpth, 1));
            end
            strpth(pths, 1:lvlprim) = strpthx(1:lvlprim);
        elseif lvlprb == lvlcrt - 1
            strpthx(lvlprb) = nodprb;
            [pths, strpth, strpthx] = strpth_record(nodprb, lvlprb, lvlprim, ...
                                                    pths, strpth, strpthx, ...
                                                    lvldist, lnks, nodlnkd);
        end
    end
end