function goal_found = pair_search(nodcrt, nodgoal, limit, goal_found, lvlref, lvldist, lnks, nodlnkd, maxlvl)
    % PAIR_SEARCH Searches for shorter paths between nodes.
    %   goal_found = pair_search(...) recursively searches using referential distance maps.
    %
    %   Inputs:
    %       nodcrt - Integer, current node.
    %       nodgoal - Integer, target node.
    %       limit - Matrix, distance limits.
    %       goal_found - Boolean, indicates if goal is found.
    %       lvlref - Cell array, referential distances.
    %       lvldist - Vector, distances to source.
    %       lnks - Vector, number of links.
    %       nodlnkd - Cell array, neighbor list.
    %       maxlvl - Integer, max Dijkstra level.
    %   Output:
    %       goal_found - Boolean, true if a shorter path is found.

    lr = length(lvlref);
    if nodcrt == nodgoal
        goal_found = true;
        return;
    end

    for lnkscrt = 1:lnks(nodcrt)
        nodprb = nodlnkd{nodcrt}(lnkscrt);
        skip = false;
        for iref = 1:lr-1
            if lvlref{iref}(nodprb) >= maxlvl || ...
               lvlref{iref}(nodprb) >= limit(iref, 1) || ...
               lvlref{iref}(nodprb) <= limit(iref, 2)
                skip = true;
                break;
            end
        end
        if skip || lvldist(nodprb) >= limit(lr, 1) || lvldist(nodprb) <= limit(lr, 2)
            continue;
        end
        lmtx = limit;
        lmtx(:, 1) = limit(:, 1) - 1;
        lmtx(:, 2) = limit(:, 2) + 1;
        goal_found = pair_search(nodprb, nodgoal, lmtx, goal_found, lvlref, lvldist, lnks, nodlnkd, maxlvl);
        if goal_found
            return;
        end
    end
end