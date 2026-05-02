function isCyclic = isCyclicPermutation(list1, list2)
    % Check if two lists are cyclic permutations of each other
    % Input: list1, list2 - vectors to compare
    % Output: isCyclic - true if cyclic permutations, false otherwise

    % Check if lengths are equal
    if length(list1) ~= length(list2)
        isCyclic = false;
        return;
    end

    % Check if lists are empty
    if isempty(list1)
        isCyclic = true;
        return;
    end

    % Concatenate list1 with itself
    concatList = [list1, list1];
    
    % Convert lists to strings for strfind (optional, works with numeric arrays too)
    % If lists are non-numeric, ensure they can be compared
    isCyclic = ~isempty(strfind(concatList, list2));
end