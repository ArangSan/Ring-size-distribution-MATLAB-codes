function lvldist = dijkstra_nonwgt(nodsrc, lvlreq, lnks, nodlnkd)
    % DIJKSTRA_NONWGT Computes shortest distances in an unweighted graph.
    %   lvldist = dijkstra_nonwgt(nodsrc, lvlreq, lnks, nodlnkd) uses
    %   Dijkstra's algorithm for non-weighted graphs.
    %
    %   Inputs:
    %       nodsrc - Integer, source node index.
    %       lvlreq - Integer, required level of distances.
    %       lnks - Vector, number of links per node.
    %       nodlnkd - Cell array, linked nodes for each node.
    %   Output:
    %       lvldist - Vector, shortest distances from the source node.

    num_nodes = length(lnks);
    lvldist = (lvlreq + 2) * ones(1, num_nodes);
    lvldist(nodsrc) = 0;
    queue = zeros(1, num_nodes); % Pre-allocate queue
    queue(1) = nodsrc;
    quebgn = 0;
    quend = 1;

    while quebgn < quend
        quebgn = quebgn + 1;
        nodcrt = queue(quebgn);
        lvlprb = lvldist(nodcrt) + 1;

        for lnlscrt = 1:lnks(nodcrt)
            nodprb = nodlnkd{nodcrt}(lnlscrt);
            if lvldist(nodprb) > lvlprb
                lvldist(nodprb) = lvlprb;
                if lvlprb < lvlreq
                    quend = quend + 1;
                    queue(quend) = nodprb;
                end
            end
        end
    end
end