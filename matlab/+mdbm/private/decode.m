function X = decode(key, n)
% Coordinates, from 0, of the points with the given keys (a row); see strides.
    X = zeros(numel(n), numel(key));
    for d = 1:numel(n) - 1
        rest = floor(key/n(d));
        X(d, :) = key - rest*n(d);
        key = rest;
    end
    X(end, :) = key;
end
