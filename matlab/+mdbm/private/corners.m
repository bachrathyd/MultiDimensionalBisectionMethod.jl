function b = corners(N)
% The corners of an n-cube, one per row: 0 lower, 1 upper side; the first axis changes fastest.
    b = mod(floor((0:2^N-1)'./2.^(0:N-1)), 2);
end
