function lvlref_tmp = process_refnodes_chunk(chunk, refnodes, maxlvl, lnks, nodlnkd)
    % PROCESS_REFNODES_CHUNK Computes distance maps for a chunk of reference nodes.
    %   lvlref_tmp = process_refnodes_chunk(...) runs Dijkstra for each node in chunk.

    lvlref_tmp = cell(1, length(chunk));
    for i = 1:length(chunk)
        lvlref_tmp{i} = dijkstra_nonwgt(refnodes(chunk(i)), maxlvl, lnks, nodlnkd);
    end
end