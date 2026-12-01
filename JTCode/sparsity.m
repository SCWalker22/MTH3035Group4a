% Investigate sparsity and operation count for Gaussian elimination

% Original matrix
% This has fewer nonzero entries than the current matrix - a slight
% reformulation was needed to ensure the sparisty pattern did not change
% when cloud water was present
% A = [1 1 0 1 1 1 1 0 0 1 0;...
%         1 1 0 1 1 0 0 1 1 0 1;...
%         0 0 1 0 0 1 0 1 0 0 0;...
%         1 1 0 1 1 0 0 0 0 0 0;...
%         1 1 0 0 0 0 1 0 0 0 0;...
%         1 1 0 0 0 0 0 0 1 0 0;...
%         0 0 0 0 0 1 0 0 0 1 0;...
%         0 0 0 0 0 0 0 1 0 0 1;...
%         1 0 1 1 0 0 0 0 0 0 0;...
%         0 0 0 0 0 0 0 0 0 1 0;...
%         0 0 0 0 0 0 0 0 0 0 1];

% Current matrix used in PTerodaCTILES (v1p0 to v3p0)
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

% A = [1 0 0 0 1;...
%      1 1 0 0 1;...
%      0 1 1 0 1;...
%      0 0 1 1 1;...
%      0 0 0 1 1];


% Markersize
ms = 32;


[m,n] = size(A);
spy(A,ms)
% Cost of Gaussian elimination accounting for sparsity
cost = count_cost(A)
title(['cost = ',num2str(cost)])
set(gca,'fontsize',16)
% Cost of a full Gaussian elimination not allowing for sparsity
fullcost = m*(m+1)*(2*m+1)/6 + m*(m-1)/2
% For comparison, the best we could possibly hope for is to rescale the diagonal entries and
% eliminate the rest
bestcost = sum(A,'all')
pause

% % Run heuristic optimisation scheme
% [Aopt,rperm,cperm] = optimizeGE(A)
% spy(Aopt,ms)
% cost = count_cost(Aopt)
% title(['cost = ',num2str(cost)])
% set(gca,'fontsize',16)
% fullcost = m*(m+1)*(2*m+1)/6 + m*(m-1)/2
% bestcost = sum(Aopt,'all')

% New optimisation Algorithms
[P, Q] = MarkowitzPivoting(A);
A_mark = A(P, Q);
spy(A_mark, ms)
cost = count_cost(A_mark)
title(['cost = ',num2str(cost)])
set(gca,'fontsize',16)
fullcost = m*(m+1)*(2*m+1)/6 + m*(m-1)/2
bestcost = sum(A_mark, 'all')

amd_perm = amd(sparse(A));
A_amd = A(amd_perm, amd_perm);
spy(A_amd, ms)
cost = count_cost(A_amd)
title(['cost = ',num2str(cost)])
set(gca,'fontsize',16)
fullcost = m*(m+1)*(2*m+1)/6 + m*(m-1)/2
bestcost = sum(A_amd, 'all')

rcm_perm = symrcm(sparse(A));
A_rcm = A(rcm_perm, rcm_perm);
spy(A_rcm, ms)
cost = count_cost(A_rcm)
title(['cost = ',num2str(cost)])
set(gca,'fontsize',16)
fullcost = m*(m+1)*(2*m+1)/6 + m*(m-1)/2
bestcost = sum(A_rcm, 'all')