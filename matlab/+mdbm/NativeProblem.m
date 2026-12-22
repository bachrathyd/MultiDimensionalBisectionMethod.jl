classdef NativeProblem < handle
% NativeProblem  Reduced version of the Multi-Dimensional Bisection Method written in MATLAB: no Julia is needed.
%
%   p = mdbm.NativeProblem(f, axes, constraint=c, vectorized=true)
%   solve(p, 5)
%   [x, y, z] = getinterpolatedsolution(p);
%   mdbmplot(reconstruct(p))
%
% The arguments and functions are those of mdbm.MDBMProblem. It gives the same n-cubes and points as the Julia package, for
%   - one to four parameters and at least one equation, constraints c >= 0,
%   - uniform halving: solve(p, steps) halves every n-cube "steps" times.
% Only mdbm.MDBMProblem has the refinement to a tolerance (abstol), regions given by constraints alone, side data, periodic
% parameters, the test for jumps and poles, and curved pieces (smooth).
%
% See also mdbm.MDBMProblem, mdbm.Reconstruction.
    properties (SetAccess = private)
        names string            % names of the parameters
        f                       % the functions of the user
        constraint cell
        vectorized logical
        useparallel logical
        contour_level_f double
    end
    properties (Hidden, SetAccess = private)
        ticks cell              % the initial grid
        level = -1              % number of halvings (-1: not started)
        cubes                   % bracketing n-cubes: number of the cell along every axis, from 0
        point                   % solution point in the n-cube, from -1 to 1
        gradient                % fitted gradients in this coordinate: parameters x functions x n-cubes
        sides                   % the solution leaves the n-cube through this side (lower, upper of axis 1, lower, ...)
        examined                % keys of all n-cubes that were tested on this level, sorted
        tables                  % one for every constraint function and one for f: keys of the points (sorted), values (rows)
    end

    methods
        function p = NativeProblem(f, axes, options)
            arguments
                f (1,1) function_handle
                axes
                options.constraint = {}
                options.vectorized (1,1) logical = false
                options.useparallel (1,1) logical = false
                options.contour_level_f double = 0
            end
            if isstruct(axes)
                p.names = string(fieldnames(axes));
                axes = struct2cell(axes);
            else
                p.names = "x" + (1:numel(axes))';
            end
            p.ticks = cellfun(@(t) double(t(:)'), axes(:), 'UniformOutput', false);
            if numel(axes) > 4, error('mdbm:native', 'At most four parameters; use mdbm.MDBMProblem.'); end
            if any(cellfun(@(t) numel(t) < 2 || any(diff(t) <= 0), p.ticks)), error('mdbm:axes', 'The ticks must increase, two at least.'); end
            p.f = f;
            c = options.constraint;
            if isempty(c), c = {}; elseif ~iscell(c), c = {c}; end
            p.constraint = c(:);
            p.vectorized = options.vectorized;
            p.useparallel = options.useparallel;
            p.contour_level_f = options.contour_level_f(:)';
            p.tables = repmat(struct('key', zeros(0, 1), 'val', []), numel(c) + 1, 1);
        end

        function varargout = solve(p, steps, options)
        % solve(p, steps): halve every n-cube "steps" times, then look for lost parts next to the ones found.
        % A second call continues. verbosity=0: no output.
            arguments
                p
                steps (1,1) double {mustBeInteger, mustBeNonnegative}
                options.verbosity (1,1) double = 1
            end
            clock = tic;
            if p.level < 0
                p.level = 0;
                clear(p);
                stage(p, decode((0:prod(cells(p))-1), cells(p)));
            end
            for k = 1:steps
                refine(p);
                if isolated(p), checkneighbour(p); end
            end
            if ~isolated(p), checkneighbour(p); end
            if options.verbosity > 0
                fprintf('MDBM (MATLAB): %d n-cubes, %d evaluations, %.3g s\n', ncubes(p), evaluations(p), toc(clock));
                if ncubes(p) == 0, fprintf('  no bracketing n-cube was found; the initial grid may be too coarse\n'); end
            end
            if nargout, varargout{1} = p; end
        end

        function added = checkneighbour(p)
        % n = checkneighbour(p): test the n-cubes behind every side through which the solution leaves; the number of new ones.
            first = 1;
            n = cells(p);
            total = ncubes(p);
            while first <= ncubes(p)
                C = p.cubes(:, first:end);
                S = p.sides(:, first:end);
                first = ncubes(p) + 1;
                next = cell(1, 2*numel(n));
                for d = 1:numel(n)
                    next{2*d-1} = C(:, S(2*d-1, :) & C(d, :) > 0) - unit(d, numel(n));
                    next{2*d} = C(:, S(2*d, :) & C(d, :) < n(d) - 1) + unit(d, numel(n));
                end
                k = unique(strides(n)*[next{:}]);
                k = k(~ismember(k, p.examined));
                if isempty(k), break, end
                stage(p, decode(k, n));
            end
            added = ncubes(p) - total;
        end

        function varargout = getinterpolatedsolution(p)
        % P = getinterpolatedsolution(p) (one column per n-cube), or [x, y, ...] = getinterpolatedsolution(p)
            [lower, upper] = getcubes(p);          % a point slightly outside its n-cube is placed with the scale of the n-cube
            varargout = rowsof((lower + upper)/2 + p.point.*(upper - lower)/2, nargout);
        end
        function G = getinterpolatedgradient(p)
        % G(:, j, i): gradient of equation (or constraint) j in n-cube i; zero for a constraint that does not limit the point
            [lower, upper] = getcubes(p);
            G = p.gradient./reshape((upper - lower)/2, numel(p.ticks), 1, []);
        end
        function [lower, upper] = getcubes(p)
        % lower and upper corners of the n-cubes, one column each
            lower = position(p, p.cubes);
            upper = position(p, p.cubes + 1);
        end
        function varargout = getevaluatedpoints(p)
        % the points at which the function was evaluated
            varargout = rowsof(position(p, decode(p.tables(end).key', cells(p) + 1)), nargout);
        end
        function F = getevaluatedfunctionvalues(p)
        % the function values at getevaluatedpoints, one row per equation
            F = p.tables(end).val';
        end
        function n = ncubes(p)
        % number of bracketing n-cubes
            n = size(p.cubes, 2);
        end
        function n = evaluations(p)
        % number of points at which the function was evaluated
            n = numel(p.tables(end).key);
        end
    function R = reconstruct(p, options)
    % R = reconstruct(p): the solution set as points, segments, triangles or tetrahedra. constraints: "cut" or "none".
        arguments
            p
            options.constraints (1,1) string {mustBeMember(options.constraints, ["cut" "none"])} = "cut"
        end
        % Every chain n-cube > side > side of the side > ... that ends in a face with one point is a simplex. A face
        % belongs to all n-cubes around it, so their simplices join without a search for neighbours.
        N = numel(p.ticks);
        K = ncubes(p);
        nf = size(p.tables(end).val, 2);
        nc = size(p.gradient, 2) - nf;
        n = cells(p);
        tables = p.tables;
        F = tables(end).val - p.contour_level_f;
        tiny = 1e-12*median(abs(F), 1, 'omitnan');
        if nf > 1                               % a root at a grid point belongs to exactly one face
            small = abs(F) <= tiny;
            shift = repmat(tiny, size(F, 1), 1);
            F(small) = shift(small);
        end
        tables(end).val = F;
        % faces of the n-cube, one per row: -1 lower, 1 upper side, 0 free. A face is numbered by the grid point (of a
        % grid with half the step) in its middle, so that an odd coordinate is a free axis
        E = mod(floor((0:3^N-1)'./3.^(0:N-1)), 3) - 1;
        fine = 2*n + 1;
        s = strides(fine);
        middle = s*(2*p.cubes + 1);
        vertex = zeros(3^N, K);                 % number of the point of every face of every n-cube, 0: none
        U = zeros(N, 0);                        % the points, in cells of the present grid
        cv = zeros(nc, 0);                      % values of the constraints there
        for k = nf:N
            rows = find(sum(E == 0, 2) == k);
            [key, ~, j] = unique(reshape(E(rows, :)*s' + middle, [], 1));
            X = decode(key', fine)/2;
            X = reshape(X, N, []);
            P = nan(N, numel(key));
            C = zeros(nc, numel(key));
            free = mod(X, 1) > 0;
            type = 2.^(0:N-1)*free;
            for t = unique(type)
                i = find(type == t);
                a = find(free(:, i(1)));
                B = zeros(2^k, N);
                B(:, a) = corners(k) - 0.5;
                corner = strides(n + 1)*X(:, i) + B*strides(n + 1)';
                V = lookup(tables(end), corner);
                if k == nf
                    [ok, x] = root(V);
                    Q = X(:, i);
                else
                    [G, m] = fit(V);
                    [ok, x] = minnormpoint(G, m);
                    ok = ok & all(abs(x) <= 1 + 1e-9, 1);
                    [Q, some] = facetmean(key(i)', a, s, before, U);
                    inside = ok;
                    Q(:, inside) = X(:, i(inside));
                    x(:, ~inside) = 0;
                    ok = some;
                end
                Q(a, :) = Q(a, :) + x/2;
                P(:, i(ok)) = Q(:, ok);
                if nc > 0
                    V = zeros(2^k, 0, numel(i));
                    for g = 1:numel(tables)-1, V = cat(2, V, lookup(tables(g), corner)); end
                    C(:, i) = reshape(interpolate(V, 2*(Q(a, :) - X(a, i))), nc, []);
                end
            end
            found = ~isnan(P(1, :));
            id = zeros(numel(key), 1);
            id(found) = size(U, 2) + (1:nnz(found));
            U = [U, P(:, found)]; %#ok<AGROW>
            cv = [cv, C(:, found)]; %#ok<AGROW>
            vertex(rows, :) = reshape(id(j), numel(rows), K);
            before = struct('key', key, 'id', id);
        end
        T = zeros(0, N - nf + 1);
        cube = zeros(0, 1);
        for c = chains(E, nf)'
            t = reshape(vertex(c, :), numel(c), K)';
            ok = all(t > 0, 2);
            T = [T; t(ok, :)]; %#ok<AGROW>
            cube = [cube; find(ok)]; %#ok<AGROW>
        end
        if options.constraints == "cut"
            for l = 1:nc, [T, cube, U, cv] = cut(T, cube, U, cv, l); end
        end
        [T, cube] = weld(T, cube, U);
        [used, ~, j] = unique(T(:));
        R = mdbm.Reconstruction(p, struct('number', NaN, 'points', position(p, U(:, used)), ...
            'simplices', reshape(j, size(T))', 'cube', cube));
    end
end

methods (Access = private)
    function n = cells(p)
        % number of cells of the present grid along the axes
            n = (cellfun(@numel, p.ticks)' - 1)*2^p.level;
        end
        function yes = isolated(p)
        % As many equations as parameters: isolated points. The linear fit could reject the n-cube with the root, so every
        % n-cube with a sign change is kept, as in Julia.
            yes = size(p.tables(end).val, 2) == numel(p.ticks) && numel(p.ticks) > 1;
        end
        function clear(p)
            N = numel(p.ticks);
            p.cubes = zeros(N, 0);
            p.point = zeros(N, 0);
            p.gradient = zeros(N, 0, 0);
            p.sides = false(2*N, 0);
            p.examined = zeros(1, 0);
        end

        function refine(p)
            old = cells(p) + 1;
            C = p.cubes;
            p.level = p.level + 1;
            n = cells(p);
            if prod(2*n + 1) > flintmax, error('mdbm:native', 'The grid is too fine for this version; use mdbm.MDBMProblem.'); end
            for g = 1:numel(p.tables)               % numbers of the points on the finer grid; their order does not change
                p.tables(g).key = (2*strides(n + 1)*decode(p.tables(g).key', old))';
            end
            N = numel(n);
            clear(p);
            stage(p, reshape(2*reshape(C, N, 1, []) + corners(N)', N, []));
        end

        function stage(p, C)
        % Evaluate the new corner points of the n-cubes C, fit, and keep those that contain a solution point.
            if isempty(C), return, end
            N = size(C, 1);
            n = cells(p);
            p.examined = sort([p.examined, strides(n)*C]);
            V = cell(1, numel(p.tables));
            for g = 1:numel(p.tables)               % the constraints in their order, then the equations
                V{g} = cornervalues(p, g, C);
                if g < numel(p.tables)
                    ok = reshape(all(any(V{g} >= 0, 1), 2), 1, []);
                    C = C(:, ok);
                    for j = 1:g, V{j} = V{j}(:, :, ok); end
                end
                if isempty(C), return, end
            end
            V = cat(2, V{end}, V{1:end-1});         % corners x functions x n-cubes
            K = size(C, 2);
            M = size(V, 2);
            nf = size(p.tables(end).val, 2);
            [G, m] = fit(V);
            pos = V >= 0;
            neg = V <= 0;
            if isolated(p)
                ok = reshape(all(any(pos(:, 1:nf, :), 1) & any(neg(:, 1:nf, :), 1), 2), 1, K);
                x = zeros(N, K);
                rows = nf+1:M;
            else
                [ok, x] = minnormpoint(G(:, 1:nf, :), m(1:nf, :));
                rows = 1:M;
            end
            if M > nf                               % where a constraint is violated at the point: the closest feasible one
                size1 = reshape(sqrt(sum(G(:, nf+1:M, :).^2, 1)), M - nf, K);
                c = m(nf+1:M, :) + reshape(sum(G(:, nf+1:M, :).*reshape(x, N, 1, K), 1), M - nf, K);
                active = [true(nf, K); false(M - nf, K)];
                for i = find(ok & any(c < -1e-10*(abs(m(nf+1:M, :)) + size1), 1))
                    [ok(i), x(:, i), active(rows, i)] = closestfeasible(G(:, rows, i), m(rows, i), nf - rows(1) + 1);
                end
                G = G.*reshape(active, 1, M, K);
            end
            % the limit keeps every n-cube that is cut by its own linear model
            tol = max(0.5, N^(1/20)*(sqrt(N) + 1)/2 - 1 + 1e-9);
            ok = ok & sum(abs(x).^20, 1).^(1/20) < 1 + tol & all(isfinite(m), 1);
            S = false(2*N, K);
            for d = 1:N
                for upper = 0:1
                    b = corners(N);
                    b = b(:, d) == upper;
                    S(2*d - 1 + upper, :) = all(any(pos(b, :, :), 1), 2) & all(any(neg(b, 1:nf, :), 1), 2);
                end
            end
            p.cubes = [p.cubes, C(:, ok)];
            p.point = [p.point, x(:, ok)];
            p.gradient = cat(3, reshape(p.gradient, N, M, []), G(:, :, ok));
            p.sides = [p.sides, S(:, ok)];
        end

        function V = cornervalues(p, g, C)
        % Values of function g at the corners (rows) of the n-cubes C (pages); the new points are evaluated in one call.
            n = cells(p) + 1;
            s = strides(n);
            [k, ~, j] = unique(reshape(corners(numel(n))*s' + s*C, [], 1));
            t = p.tables(g);
            [known, place] = ismember(k, t.key);
            new = k(~known);
            if ~isempty(new)
                if g == numel(p.tables), fun = p.f; else, fun = p.constraint{g}; end
                y = evaluatepoints(fun, position(p, decode(new', n)), p.vectorized, p.useparallel)';
                old = numel(t.key);
                if old == 0, t.val = zeros(0, size(y, 2)); end
                [t.key, order] = sort([t.key; new]);
                t.val = [t.val; y];
                t.val = t.val(order, :);
                rank(order, 1) = 1:numel(order);
                place(known) = rank(place(known));
                place(~known) = rank(old+1:end);
                p.tables(g) = t;
            end
            V = permute(reshape(t.val(place(j), :), 2^numel(n), size(C, 2), []), [1 3 2]);
            if g == numel(p.tables), V = V - p.contour_level_f; end
        end

        function X = position(p, U)
        % parameter values at the grid coordinates U (from 0, in cells of the present grid)
            X = zeros(size(U));
            for d = 1:size(U, 1)
                X(d, :) = interp1(0:numel(p.ticks{d})-1, p.ticks{d}, U(d, :)/2^max(p.level, 0));
            end
        end
    end
end

function e = unit(d, N)
    e = double((1:N)' == d);
end

function c = rowsof(P, n)
    if n < 2, c = {P}; else, c = num2cell(P, 2); end
end

function [ok, x, active] = closestfeasible(G, m, nf)
% Closest point to the centre with m + G'x = 0 for the first nf rows and >= 0 for the others: a violated constraint becomes
% an equation, one with a negative multiplier is released.
    M = numel(m);
    active = (1:M)' <= nf;
    len = sqrt(sum(G.^2, 1))';
    [ok, x, y] = pinned(G, m, active);
    for it = 1:2*(M - nf) + 2
        if ~ok, return, end
        c = m + G'*x;
        bad = ~active & c < -1e-10*(abs(m) + len);
        if any(bad)
            if any(bad & len == 0) || nnz(active) >= size(G, 1), ok = false; return, end
            c(~bad) = 0;
            [~, j] = min(c./max(len, realmin));
            active(j) = true;
        else
            y((1:M)' <= nf | ~active) = 0;
            [lowest, j] = min(y);
            if lowest >= 0, return, end
            active(j) = false;
        end
        [ok, x, y] = pinned(G, m, active);
    end
    ok = ok && all(active | m + G'*x >= -1e-10*(abs(m) + len));
end

function [ok, x, y] = pinned(G, m, active)
    y = zeros(size(m));
    x = zeros(size(G, 1), 1);
    ok = true;
    if any(active), [ok, x, y(active)] = minnormpoint(G(:, active), m(active)); end
end

function V = lookup(t, k)
% The stored values at the points k (corners x faces): corners x functions x faces.
    [~, place] = ismember(k, t.key);
    V = permute(reshape(t.val(place, :), size(k, 1), size(k, 2), []), [1 3 2]);
end

function [ok, x] = root(V)
% Common root of the multilinear interpolants of the corner values: as many functions as free axes.
    [~, k, K] = size(V);
    if k == 1
        a = reshape(V(1, 1, :), 1, K);
        b = reshape(V(2, 1, :), 1, K);
        ok = (a < 0) ~= (b < 0) & ~isnan(a + b);
        x = min(max(2*a./(a - b) - 1, -1), 1);
        x(~ok) = 0;
        return
    end
    [G, m] = fit(V);
    [ok, x] = minnormpoint(G, m);
    go = find(ok);
    for it = 1:12
        if isempty(go), break, end
        [r, J] = interpolate(V(:, :, go), x(:, go));
        [fine, step] = minnormpoint(J, reshape(r, k, []));
        ok(go(~fine)) = false;
        go = go(fine);
        step = step(:, fine);
        x(:, go) = x(:, go) + step;
        far = max(abs(x(:, go)), [], 1) > 3;
        ok(go(far)) = false;
        go = go(~far & max(abs(step), [], 1) >= 1e-13);
    end
    ok = ok & all(abs(x) <= 1 + 1e-13, 1);
end

function [r, J] = interpolate(V, x)
% Multilinear interpolant of the corner values V (corners x functions x faces) at x (axes x faces), and its gradients.
    [k, K] = size(x);
    S = 2*corners(k) - 1;
    w = (1 + S.*reshape(x, 1, k, K))/2;             % corners x axes x faces
    r = sum(prod(w, 2).*V, 1);
    if nargout < 2, return, end
    J = zeros(k, size(V, 2), K);
    for d = 1:k
        J(d, :, :) = sum(S(:, d)/2.*prod(w(:, [1:d-1, d+1:k], :), 2).*V, 1);
    end
end

function [Q, some] = facetmean(key, a, s, before, U)
% Mean of the points on the sides of the faces "key" with the free axes a; some: there is at least one.
    Q = zeros(size(U, 1), numel(key));
    number = zeros(1, numel(key));
    for side = [s(a), -s(a)]
        [there, place] = ismember(key + side, before.key);
        id = zeros(1, numel(key));
        id(there) = before.id(place(there));
        Q(:, id > 0) = Q(:, id > 0) + U(:, id(id > 0));
        number = number + (id > 0);
    end
    Q = Q./number;
    some = number > 0;
end

function L = chains(E, nf)
% The chains of faces from the n-cube down to a face with nf free axes: one per row, as rows of E.
    L = find(all(E == 0, 2));
    s = 3.^(0:size(E, 2)-1);
    for k = size(E, 2):-1:nf+1
        next = zeros(0, size(L, 2) + 1);
        for i = 1:size(L, 1)
            for d = find(E(L(i, end), :) == 0)
                next = [next; L(i, :), L(i, end) - s(d); L(i, :), L(i, end) + s(d)]; %#ok<AGROW>
            end
        end
        L = next;
    end
end

function [T, cube, U, cv] = cut(T, cube, U, cv, l)
% Cut the simplices at the zero of constraint l: halved on the edge with a sign change that has the smallest pair of point
% numbers, so that neighbours cut a common side in the same way, until no simplex has both signs.
    done = zeros(0, size(T, 2));
    donecube = zeros(0, 1);
    base = 2^26;
    edges = zeros(0, 1);
    middle = zeros(0, 1);
    while ~isempty(T)
        c = reshape(cv(l, T), size(T));
        negative = any(c < 0, 2);
        positive = any(c > 0, 2);
        done = [done; T(~negative, :)]; %#ok<AGROW>
        donecube = [donecube; cube(~negative)]; %#ok<AGROW>
        both = negative & positive;
        T = T(both, :);
        cube = cube(both);
        c = c(both, :);
        if isempty(T), break, end
        pair = nchoosek(1:size(T, 2), 2);
        k = inf(size(T, 1), size(pair, 1));
        for e = 1:size(pair, 1)
            opposite = c(:, pair(e, 1)).*c(:, pair(e, 2)) < 0;
            t = sort(T(opposite, pair(e, :)), 2);
            k(opposite, e) = t*[base; 1];
        end
        [k, e] = min(k, [], 2);
        new = setdiff(k, edges);
        a = floor(new/base);
        b = new - a*base;
        t = (cv(l, a)./(cv(l, a) - cv(l, b)));
        edges = [edges; new(:)]; %#ok<AGROW>
        middle = [middle; size(U, 2) + (1:numel(new))']; %#ok<AGROW>
        U = [U, U(:, a) + t.*(U(:, b) - U(:, a))]; %#ok<AGROW>
        value = cv(:, a) + t.*(cv(:, b) - cv(:, a));
        value(l, :) = 0;
        cv = [cv, value]; %#ok<AGROW>
        [~, place] = ismember(k, edges);
        rows = (1:size(T, 1))';
        T1 = T;
        T2 = T;
        T1(sub2ind(size(T), rows, pair(e, 1))) = middle(place);
        T2(sub2ind(size(T), rows, pair(e, 2))) = middle(place);
        T = [T1; T2];
        cube = [cube; cube]; %#ok<AGROW>
    end
    T = done;
    cube = donecube;
end

function [T, cube] = weld(T, cube, U)
% Join the points that coincide (the solution passes through an edge or a corner of a cell) and remove the simplices that
% collapse. Of simplices that become equal one stays, or none if it was a fold between two n-cubes.
    [~, first, j] = unique(round(U'/4e-8), 'rows');
    T = reshape(first(j(T)), size(T));
    sorted = sort(T, 2);
    ok = all(diff(sorted, 1, 2) > 0, 2);
    T = T(ok, :);
    cube = cube(ok);
    [S, first, j] = unique(sorted(ok, :), 'rows');
    times = accumarray(j, 1, [size(S, 1), 1]);
    keep = true(size(S, 1), 1);
    D = size(S, 2);
    if D > 1 && any(times > 1)
        others = zeros(size(S));                    % simplices next to the one in question at each of its sides
        for q = 1:D, others(:, q) = (1:size(S, 1))' + (q-1)*size(S, 1); end
        sides = zeros(0, D - 1);
        for q = 1:D, sides = [sides; S(:, [1:q-1, q+1:D])]; end %#ok<AGROW>
        [~, ~, i] = unique(sides, 'rows');
        number = accumarray(i, 1);
        others(:) = number(i) - 1;
        kept = sum(mod(others, 2) == 0, 2);         % sides with an odd number of simplices if one copy stays ...
        gone = sum(mod(others, 2) == 1, 2);         % ... and if none does
        keep = times == 1 | kept < gone | (kept == gone & all(others <= 1, 2));
    end
    T = T(first(keep), :);
    cube = cube(first(keep));
end
