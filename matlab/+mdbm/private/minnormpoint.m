function [ok, x, y] = minnormpoint(G, m)
% Closest point to the centre with m + G'*x = 0, for all n-cubes at once. G: axes x functions x n-cubes, m: functions x n-cubes.
% y: the multipliers of the gradients scaled to unit length.
    [N, M, K] = size(G);
    len = sqrt(sum(G.^2, 1));
    G = G./len;
    y = reshape(-m, M, 1, K)./permute(len, [2 1 3]);
    A = zeros(M, M, K);
    for i = 1:M
        for j = 1:M, A(i, j, :) = sum(G(:, i, :).*G(:, j, :), 1); end
    end
    D = ones(1, 1, K);                              % determinant: small if the gradients are nearly parallel
    for i = 1:M
        D = D.*A(i, i, :);
        for j = i+1:M
            q = A(j, i, :)./A(i, i, :);
            A(j, i:M, :) = A(j, i:M, :) - q.*A(i, i:M, :);
            y(j, 1, :) = y(j, 1, :) - q.*y(i, 1, :);
        end
    end
    for i = M:-1:1
        for j = i+1:M, y(i, 1, :) = y(i, 1, :) - A(i, j, :).*y(j, 1, :); end
        y(i, 1, :) = y(i, 1, :)./A(i, i, :);
    end
    x = reshape(sum(G.*permute(y, [2 1 3]), 2), N, K);
    y = reshape(y, M, K);
    ok = reshape(all(len > 0, 2) & D > 1e-12, 1, K) & all(isfinite(x), 1);
end
