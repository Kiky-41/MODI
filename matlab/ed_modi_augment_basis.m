function basis = ed_modi_augment_basis(basis)
%ED_MODI_AUGMENT_BASIS Add zero-valued basic cells so the basis forms a
%spanning tree with exactly m+n-1 cells (required for MODI potentials to
%be uniquely determined). Ported from augment_basis_to_tree.
[m, n] = size(basis);
required = m + n - 1;
basis = logical(basis);

while nnz(basis) < required
    comp = ed_modi_components(basis);
    added = false;

    for i = 1:m
        for j = 1:n
            if basis(i,j), continue; end
            if comp(i) ~= comp(m+j)
                basis(i,j) = true;
                added = true;
                break;
            end
        end
        if added, break; end
    end

    if ~added
        error('ed_modi_augment_basis:stuck', 'Could not augment transportation basis.');
    end
end

end
