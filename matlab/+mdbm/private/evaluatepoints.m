function Y = evaluatepoints(g, P, vectorized, useparallel)
% Values of the user's function g at the columns of P, one column per point.
    [N, n] = size(P);
    if vectorized
        x = num2cell(P, 2);
        Y = double(g(x{:}));
        if size(Y, 2) == 1 && n > 1, Y = repmat(Y, 1, n); end                % a constant
    elseif useparallel
        Y = cell(1, n);
        parfor i = 1:n
            x = num2cell(P(:, i));
            Y{i} = reshape(double(g(x{:})), [], 1);
        end
        Y = [Y{:}];
    else
        x = num2cell(P(:, 1));
        y = double(g(x{:}));
        Y = zeros(numel(y), n);
        Y(:, 1) = y(:);
        switch N                                                           % without a cell array: three times faster
            case 1, for i = 2:n, Y(:, i) = g(P(1,i)); end
            case 2, for i = 2:n, Y(:, i) = g(P(1,i), P(2,i)); end
            case 3, for i = 2:n, Y(:, i) = g(P(1,i), P(2,i), P(3,i)); end
            case 4, for i = 2:n, Y(:, i) = g(P(1,i), P(2,i), P(3,i), P(4,i)); end
            otherwise, for i = 2:n, x = num2cell(P(:, i)); Y(:, i) = g(x{:}); end
        end
    end
end
