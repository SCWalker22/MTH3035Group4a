% Takes the original non-sym 11x11 matrix A. Calculates fill-in for 
% - John's originally proposed "Greedy Minimum" algorithm's perm
% - Markowitz pivoting perm
% - Optimal perm


n = 11; % square matrix dimensions

% Cell array of ordering method functions
methods = {@Original, @markowitz_pattern_order, @GreedyMinimum, @Optimal};
method_names = ["Original", "Markowitz Pivoting", "Greedy Minimum-cost", "UB Optimal"];
m = length(methods);

% Fill-ins for each permutation
fill_ins = zeros(m,1);

A = [1 0 0 1 1 0 0 0 0 0 0;...
    0 1 0 0 0 0 0 0 0 1 0;...
    0 0 1 0 0 0 0 0 0 0 1;...
    0 1 1 1 0 0 0 0 0 0 0;...
    1 1 1 1 0 0 0 0 0 0 0;...
    0 1 1 1 0 1 1 1 1 0 0;...
    1 1 0 0 1 1 1 1 0 1 0;...
    1 0 1 0 1 1 1 0 1 0 1;...
    1 0 0 0 1 1 1 0 0 0 0;...
    0 0 0 0 1 1 0 1 0 0 0;...
    0 0 0 0 1 1 0 0 1 0 0];

figure

for j = 1:m

    % Permute A
    if  isequal(methods{j}, @Original)
        A_perm = sparse(A);

    elseif isequal(methods{j}, @GreedyMinimum)
        rperm = [2	3	10	11	4	1	5	8	9	6	7];
        cperm = [10	11	8	9	3	4	2	5	6	1	7];
        A_perm = sparse(A(rperm, cperm));

    elseif isequal(methods{j}, @markowitz_pattern_order)
        [P, Q] = markowitz_pattern_order(full(A));
        A_perm = sparse(A(P, Q));

    elseif isequal(methods{j}, @Optimal)
        rperm = [2 3 10 4 9 11 8 1 5 7 6];
        cperm = [10 11 8 2 7 9 6 5 3 1 4];
        A_perm = sparse(A(rperm, cperm));
        
    

    else

        

    end

    

    % Replace 1s with random values to avoid numerical cancellation 
    % (accurate fill-in for general elements)
    rng(0);
    [r, c] = find(A_perm);
    A_num = sparse(r, c, rand(size(r)) + 1, n, n);

    % Fill-in in lu
    [L, U] = lu(A_num, 0);
    fill_ins(j) = nnz(L) + nnz(U) - n - nnz(A);

    % plot sparsity
    subplot(2, m, j)
    spy(A_perm)
    title(method_names(j),'FontSize', 16)

    % plot combined sparsity pattern of L and U
    subplot(2, m, j + m)
    spy(spones(L) + spones(U))
    title(method_names(j) + ": L and U combined",'FontSize', 12)
    xlabel("Fill-in: " + fill_ins(j))

end
