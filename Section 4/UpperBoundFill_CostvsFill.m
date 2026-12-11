

% Strategy:
% - Only consider orderings with non-zero diagonal
%   (otherwise elimination without pivoting would hit a zero pivot).
% - Try many random orderings of that kind and keep the best one.
%
% The best fill-in found is an UPPER BOUND on the true minimum, because we
% only sample the space of orderings rather than checking all of it.



%% SETUP 

numSamples = 200000;     % random orderings to try
numPlotted = 20000;      % how many of them to show in the scatter plot

A = [1 0 0 1 1 0 0 0 0 0 0;
     0 1 0 0 0 0 0 0 0 1 0;
     0 0 1 0 0 0 0 0 0 0 1;
     0 1 1 1 0 0 0 0 0 0 0;
     1 1 1 1 0 0 0 0 0 0 0;
     0 1 1 1 0 1 1 1 1 0 0;
     1 1 0 0 1 1 1 1 0 1 0;
     1 0 1 0 1 1 1 0 1 0 1;
     1 0 0 0 1 1 1 0 0 0 0;
     0 0 0 0 1 1 0 1 0 0 0;
     0 0 0 0 1 1 0 0 1 0 0];

pattern = (A ~= 0);          % where the matrix is nonzero
n = size(pattern, 1);

%% STEP 1: list every way to put nonzeros on the diagonal 
% A "matching" gives each row its own column, at a nonzero entry.
% matchings(k, r) = the column that row r is paired with in matching k.
%
% Any ordering with a nonzero diagonal can be built as:
%     pick a matching,  pick an order for the rows (rowOrder),
%     then  colOrder = matching(rowOrder).
% So we never need to look at orderings with a zero on the diagonal.

matchings    = findAllMatchings(pattern);
numMatchings = size(matchings, 1);
fprintf('Found %d perfect matchings.\n', numMatchings);

%% STEP 2: try random valid orderings ---------------------------------------

fillIn = zeros(numSamples, 1);   % fill-in of each sample
cost   = zeros(numSamples, 1);   % flop cost of each sample

bestFill     = Inf;
bestRowOrder = [];
bestColOrder = [];

for s = 1:numSamples

    % Random valid ordering
    matching = matchings(randi(numMatchings), :);
    rowOrder = randperm(n);
    colOrder = matching(rowOrder);

    permutedPattern = pattern(rowOrder, colOrder);

    % Fill-in: run a real elimination on random numbers placed on the
    % pattern, then count entries that became nonzero but weren't before.
    randomValues = rand(n) .* pattern;
    fillIn(s) = countFillIn(randomValues(rowOrder, colOrder), permutedPattern);

    % Flop cost, from a symbolic elimination on the pattern
    cost(s) = countFlops(permutedPattern);

    % Keep the best so far
    if fillIn(s) < bestFill
        bestFill     = fillIn(s);
        bestRowOrder = rowOrder;
        bestColOrder = colOrder;
        fprintf('  sample %6d: new best fill-in = %d\n', s, bestFill);
    end
end

bestCost = countFlops(pattern(bestRowOrder, bestColOrder));

fprintf('\nBest fill-in found: %d (from %d samples)\n', bestFill, numSamples);
fprintf('  rowOrder = [%s]\n', num2str(bestRowOrder));
fprintf('  colOrder = [%s]\n', num2str(bestColOrder));
fprintf('  cost of that ordering = %d\n', bestCost);

%% STEP 3: plot fill-in against cost 

% Plot a random subset so the figure isn't overcrowded
shown = randperm(numSamples, min(numPlotted, numSamples));

% Values are whole numbers, so add a little jitter to stop points overlapping
jitter = @(x) x + 0.15 * randn(size(x));

figure
plot(jitter(cost(shown)), jitter(fillIn(shown)), '.', ...
     'MarkerSize', 7, 'Color', [0.9 0.6 0.9])
hold on
plot(bestCost, bestFill, 'rp', 'MarkerSize', 16, 'MarkerFaceColor', 'r')
hold off

r = corrcoef(cost(shown), fillIn(shown));

xlabel('Cost (as in count\_cost.m)','FontSize',15)
ylabel('Fill-in','FontSize',15)
title(sprintf('%d random orderings with nonzero diagonal, Pearson r = %.2f', ...
      numel(shown), r(1,2)))
legend('Random orderings with nonzero diagonal', ...
       sprintf('Best fill-in found (fill-in = %d, cost = %d)', bestFill, bestCost), ...
       'Location', 'northwest')
set(gca, 'fontsize', 16)
grid on


%% FUNCTIONS 

function matchings = findAllMatchings(pattern)
% Return every way to give each row its own column at a nonzero entry.
% Each row of the output is one matching: matchings(k, r) = column for row r.
n = size(pattern, 1);
matchings = zeros(0, n);
matchings = addMatchings(pattern, [], matchings);
end

function matchings = addMatchings(pattern, columnsSoFar, matchings)
% Recursive helper: columnsSoFar(r) is the column already given to row r,
% for the rows assigned so far. Try every unused column for the next row.
n       = size(pattern, 1);
nextRow = numel(columnsSoFar) + 1;

if nextRow > n                          % every row has a column: save it
    matchings = [matchings; columnsSoFar];
    return
end

for col = find(pattern(nextRow, :))     % columns where this row is nonzero
    if ~ismember(col, columnsSoFar)     % ...and that no other row has taken
        matchings = addMatchings(pattern, [columnsSoFar col], matchings);
    end
end
end

function fill = countFillIn(M, permutedPattern)
% Gaussian elimination WITHOUT pivoting on the numeric matrix M, then count
% the fill-in. Equivalent to nnz(L) + nnz(U) - n - nnz(original matrix).
%
% L's multipliers are stored in the lower triangle of M, U in the upper.
% Fill-in = entries that are nonzero afterwards but were zero in the pattern.
n = size(M, 1);

for c = 1:n
    if M(c, c) == 0                     % zero pivot: this ordering is unusable
        fill = Inf;
        return
    end

    % Rows below the pivot that have a nonzero in this column
    rowsToEliminate = c + find(M(c+1:n, c))';

    for r = rowsToEliminate
        multiplier = M(r, c) / M(c, c);
        M(r, c+1:n) = M(r, c+1:n) - multiplier * M(c, c+1:n);
        M(r, c) = multiplier;           % store the multiplier (L part)
    end
end

fill = nnz((M ~= 0) & ~permutedPattern);
end

function cost = countFlops(pattern)
% Flop count for Gaussian elimination on a 0/1 pattern with nonzero
% diagonal. A silent version of count_cost.m.
n = size(pattern, 1);
S = double(pattern);                    % working copy; fill-in gets added here

costDown = 0;                           % forward elimination
for c = 1:n
    nnzInPivotRow = sum(S(c, :) > 0);
    costDown = costDown + nnzInPivotRow;            % rescale the pivot row

    for r = c+1:n
        if S(r, c) > 0                              % row r needs eliminating
            costDown = costDown + nnzInPivotRow;    % subtract scaled pivot row
            S(r, c) = 0;
            % Row r now has a nonzero wherever the pivot row does (fill-in)
            S(r, c+1:n) = max(S(r, c+1:n), S(c, c+1:n));
        end
    end
end

% Back substitution: one operation per remaining off-diagonal nonzero
costUp = sum(S(:) > 0) - n;

cost = costDown + costUp;
end
