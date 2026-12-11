% Produces histogram plots for fill-ins of each ordering method.
% Also displays some fill-in quantities for each method.

% Used to compare how well ordering methods perform against each other.

n = 100; % square matrix dimensions
density = 0.1; % density of generated matrix
t = 10000; % test number

id_perm = @(A) 1:n; % returns original permutation of matrix

% cell array of ordering method functions
methods = {id_perm, @symrcm, @amd, @markowitz_pattern_order, @dissect};
method_names = ["Original", "RCM", "AMD", "MP", "ND"];
m = length(methods);

% fill-ins for each method
fill_ins = zeros(t, m);

% testing
for i = 1:t
    rng(i); % set seed for reproducibility

    % generate random n x n matrix with density
    A = sprand(n, n, density) + speye(n);
    
    % fill-in for each method
    for j = 1:m
        % reorder A
        % Markowitz returns distinct row and column permutations
        if isequal(methods{j}, @markowitz_pattern_order)
            [P, Q] = markowitz_pattern_order(A);
            A_perm = A(P, Q);
        else
            perm = methods{j}(A);
            A_perm = A(perm, perm);
        end
            
        % fill-in
        % second input stops lu() from pivoting matrix when performing LU
        [L, U] = lu(A_perm, 0);
        fill_ins(i, j) = nnz(L) + nnz(U) - n - nnz(A_perm);
    end
end

% quantities of each method
disp("Fill-in quantities for each method" + newline)
for i = 1:m
    fill_in = fill_ins(:, i);
    [prcnt, edges] = histcounts(fill_in, 'Normalization', 'probability');
    disp(method_names(i) + newline + newline + ...
        "Bin percentage: " + num2str(prcnt) + newline + ...
        "Bin edges: " + num2str(edges) + newline + ...
        "Mean: " + mean(fill_in) + newline +  ...
        "Standard deviation: " + std(fill_in) + newline + ...
        "Minimum: " + min(fill_in) + newline + ...
        "Maximum: " + max(fill_in) + newline + ...
        "----------------------------------------------------" + newline)
end

% plotting histogram with fitted normal distribution
figure
sgtitle("Permutation count for each fill-in value", FontSize = 20)

bins = max(3, floor(15 * log10(n + 1) - 10)); % histogram bins
[min_fill_in, max_fill_in] = bounds(fill_ins(:)); % min and max fill-in

for i = 1:m
    subplot(m, 1, i)
    h = histfit(fill_ins(:, i), bins);
    h(2).Color = "red";
    set(gca, FontSize = 10);
    subtitle(method_names(i), FontSize = 15)
    ylabel("No. perms", FontSize = 13);
    xlabel("Fill-in", FontSize = 13);
    xlim([min_fill_in, max_fill_in]); % useful to compare distributions
    %xlim([min_fill_in, Inf]) % useful to see individual distributions
end
