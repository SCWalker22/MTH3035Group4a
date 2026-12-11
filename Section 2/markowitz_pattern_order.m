% Used in sections other than helmholtz

function [rperm, cperm] = markowitz_pattern_order(S)
    % Pattern-only Markowitz pivoting.
    % For each nonzero candidate a(i, j) in the active submatrix, use
    % (row_nnz(i) - 1) * (column_nnz(j) - 1) as the Markowitz fill estimate.
    % The selected row and column are moved to the next pivot position.
    
    B = logical(full(S));
    n = size(B,1);
    rperm = 1:n;
    cperm = 1:n;
    
    for step = 1:n
        C = B(step:n, step:n);
        rowCount = sum(C, 2);
        colCount = sum(C, 1);
        [ii, jj] = find(C);
    
        if isempty(ii)
            error('Markowitz ordering failed: no structural pivot in the active submatrix.');
        end
    
        score = (rowCount(ii) - 1) .* (colCount(jj).' - 1);
        [~, which] = min(score);
        pivotRow = step + ii(which) - 1;
        pivotCol = step + jj(which) - 1;
    
        % Apply the pivot's independent row and column permutations.
        if pivotRow ~= step
            B([step pivotRow], :) = B([pivotRow step], :);
            rperm([step pivotRow]) = rperm([pivotRow step]);
        end
        if pivotCol ~= step
            B(:, [step pivotCol]) = B(:, [pivotCol step]);
            cperm([step pivotCol]) = cperm([pivotCol step]);
        end
    
        % Symbolic Schur-complement update: every row with a nonzero in the
        % pivot column is connected to every column with a nonzero in the pivot row.
        rows = find(B(step + 1:n, step)) + step;
        cols = find(B(step, step + 1:n)) + step;
        
        B(rows, cols) = true;
        B(step + 1:n, step) = false;
    end
end
