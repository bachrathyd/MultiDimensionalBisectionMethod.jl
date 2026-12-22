function s = strides(n)
% s*X is the number (key) of the grid point with the coordinates X, from 0, in a grid of n(1) x n(2) x ... points.
    s = cumprod([1, n(1:end-1)]);
end
