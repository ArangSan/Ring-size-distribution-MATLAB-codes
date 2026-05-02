function tf = are_permutations(list1, list2)
    % ARE_PERMUTATIONS Checks if two lists are cyclic permutations.
    %   tf = are_permutations(list1, list2) returns true if lists are
    %   cyclic permutations or reversed cyclic permutations.
%     list1=cell2mat(list1);
%     list2=cell2mat(list2);

    if length(list1) ~= length(list2) || sum(list1) ~= sum(list2) || ~isequal(sort(list1), sort(list2))
        tf = false;
        return;
    end
    n = length(list1);
    for shift = 0:n-1
        if list1 == circshift(list2, shift)
            tf = true;
            return;
        end
    end
    list2rev = fliplr(list2);
    for shift = 0:n-1
        if list1 == circshift(list2rev, shift)
            tf = true;
            return;
        end
    end
    tf = false;
end