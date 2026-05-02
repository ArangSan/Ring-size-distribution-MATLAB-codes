function unique_rings = deduplicate(ring_list, original_length)
    % DEDUPLICATE Removes duplicate rings based on cyclic permutations.
    %   unique_rings = deduplicate(ring_list, original_length) deduplicates rings.

    % Map supercell indices back to original cell
%     for i = 1:length(ring_list)
%         ring_list{i} = mod(ring_list{i}{1} - 1, original_length) + 1;
%     end
    unique_rings = {};
    for ct = 1:length(ring_list)
        ring = ring_list{ct};
        is_unique = true;
        for j = ct+1:length(ring_list)
            if are_permutations(ring, ring_list{j})
                is_unique = false;
                break;
            end
        end
        if is_unique
            unique_rings{end+1} = ring;
        end
    end
end