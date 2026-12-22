function [G, m] = fit(V)
% Linear fit m + G'*x, x from -1 to 1, of the corner values V (corners x functions x n-cubes) of every n-cube.
    [c, M, K] = size(V);
    N = round(log2(c));
    G = reshape((2*corners(N) - 1)'*reshape(V, c, M*K)/c, N, M, K);
    m = reshape(sum(V, 1)/c, M, K);
end
