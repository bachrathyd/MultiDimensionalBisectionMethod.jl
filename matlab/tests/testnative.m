classdef testnative < matlab.unittest.TestCase
% The native MATLAB version gives the n-cubes, points and evaluations of the Julia package: runtests("testnative").
% Without the Julia part (mdbm.setup) only the test "alone" can run.
    methods
        function compare(t, f, axes, steps, args)
            if nargin < 5, args = {}; end
            p = solve(mdbm.NativeProblem(f, axes, args{:}), steps, verbosity=0);
            q = solve(mdbm.MDBMProblem(f, axes, args{:}), steps, jumpcheck=0, verbosity=0);
            t.verifyEqual([ncubes(p), evaluations(p)], [ncubes(q), evaluations(q)]);
            [a, i] = sortrows(round(getcubes(p)', 9));
            [b, j] = sortrows(round(getcubes(q)', 9));
            t.verifyEqual(a, b);
            P = getinterpolatedsolution(p);
            Q = getinterpolatedsolution(q);
            t.verifyEqual(P(:, i), Q(:, j), 'AbsTol', 1e-10);
            G = getinterpolatedgradient(p);
            H = getinterpolatedgradient(q);
            t.verifyEqual(G(:, :, i), H(:, :, j), 'RelTol', 1e-7, 'AbsTol', 1e-7);
            t.verifyEqual(sortrows([getevaluatedpoints(p); getevaluatedfunctionvalues(p)]'), ...
                sortrows([getevaluatedpoints(q); getevaluatedfunctionvalues(q)]'), 'AbsTol', 1e-12);
            R = reconstruct(p);
            S = reconstruct(q);
            t.verifyEqual(sum(content(R)), sum(content(S)), 'RelTol', 1e-9);
            t.verifyEqual(size(boundaryfacets(R)), size(boundaryfacets(S)));
            t.verifyEqual([size(R.simplices), size(R.points)], [size(S.simplices), size(S.points)]);
            t.verifyEqual(sortrows(round(R.points', 8)), sortrows(round(S.points', 8)), 'AbsTol', 2e-8);
            if size(R.simplices, 2) == 2
                t.verifyEqual(sort(cellfun(@numel, polylines(R))), sort(cellfun(@numel, polylines(S))));
            end
        end
    end
    methods (Test)
        function alone(t)
            a = -1.5:0.5:1.5;
            p = mdbm.NativeProblem(@(x, y, z) [x^2 + y^2 + z^2 - 1; z - 0.3*x], struct(x=a, y=a, z=a), constraint=@(x, y, z) x + 0.4);
            solve(p, 4, verbosity=0);
            [x, y, z] = getinterpolatedsolution(p);
            t.verifyLessThan(max(abs(x.^2 + y.^2 + z.^2 - 1)), 2e-3);
            t.verifyLessThan(max(abs(z - 0.3*x)), 1e-12);
            R = reconstruct(p);
            t.verifyEqual([numel(polylines(R)), size(boundaryfacets(R), 1)], [1 2]);
            r = 1/sqrt(1.09);                                       % half axis of the ellipse in x; arc with x > -0.4
            t.verifyEqual(sum(content(R)), 2*acos(-0.4/r), 'AbsTol', 2e-3);
            t.verifyError(@() mdbm.NativeProblem(@(varargin) 1, repmat({0:1}, 1, 5)), 'mdbm:native');
            mdbmplot(R, parent=axes(figure('Visible', 'off')));
            close all
        end
        function oneparameter(t)
            compare(t, @(x) sin(x), {[-1 0.5 2 4 4.5 7]}, 9);
        end
        function curves(t)
            compare(t, @(x, y) 0.03*x + x.^2 + y.^2 - 4, struct(x=[-3 -2 -0.5 0 1 3], y=-3:0.7:3), 5, {'vectorized', true});
            compare(t, @(x, y) x.^2 + y.^2, {-3:3, -3:3}, 4, {'vectorized', true, 'contour_level_f', 4});
            compare(t, @(x, y) x.*y, {-1:2, -1:2}, 3, {'vectorized', true});                          % two crossing lines on the grid
            compare(t, @(x, y) y - x + 0./(x >= 0), {-1:0.5:1, -1:0.5:1}, 3, {'vectorized', true});  % NaN in one half
            compare(t, @(x, y) y - 0.3*sin(3*x) - 0.8*exp(-40*(x-0.31).^2), {-2:2, -2:2}, 5, {'vectorized', true});    % neighbour check
        end
        function curveinspace(t)
            a = -1.5:0.5:1.5;
            compare(t, @(x, y, z) [x.^2 + y.^2 + z.^2 - 1; z - 0.3*x], {a, a, a}, 4, {'vectorized', true});
            compare(t, @(x, y, z) [x.^2 + y.^2 - 1.1; y.^2 + z.^2 - 1], {a, a, a}, 4, {'vectorized', true});
        end
        function surfaces(t)
            a = -1.5:0.5:1.5;
            compare(t, @(x, y, z) x.^2 + y.^2 + z.^2 - 1, {a, a, a}, 2, {'vectorized', true});
            compare(t, @(x, y, z) x.^2 + y.^2 - z.^2 + 0.13, {a, a, a}, 2, {'vectorized', true, 'constraint', {@(x, y, z) x + y + 0.21}});
        end
        function fourparameters(t)
            a = -1.2:0.6:1.2;
            compare(t, @(x, y, z, w) [x.^2 + y.^2 - 1; z.^2 + w.^2 - 0.5], {a, a, a, a}, 1, {'vectorized', true});
            compare(t, @(x, y, z, w) [x.^2 + y.^2 - 1; z - 0.4*x; w + 0.3*y.*z], {a, a, a, a}, 2, {'vectorized', true});
            compare(t, @(x, y, z, w) x.^2 + y.^2 + z.^2 + w.^2 - 1.03, {a, a, a, a}, 0, {'vectorized', true});
        end
        function constraints(t)
            c = {@(x, y) x + 0.4, @(x, y) [y + 0.9; 0.9 - y]};
            compare(t, @(x, y) x.^2 + y.^2 - 1, {-1.5:0.5:1.5, -1.5:0.5:1.5}, 4, {'vectorized', true, 'constraint', c});
            a = -1.5:0.5:1.5;
            compare(t, @(x, y, z) [x.^2 + y.^2 + z.^2 - 1; z - 0.3*x], {a, a, a}, 3, {'vectorized', true, 'constraint', @(x, y, z) y + 0.33*x + 0.1});
        end
        function isolatedpoints(t)
            compare(t, @(x, y) [x.^2 + y.^2 - 1.3; y - x.^3], {-2:2, -2:2}, 8, {'vectorized', true});
            compare(t, @(x, y, z) [x.^3 + y.*x + z; 3*x.^2 + y; x - 0.1], {-2:2, -2:2, -2:2}, 5, {'vectorized', true});
        end
        function secondcall(t)
            f = @(x, y) x.^2 + y.^2 - 1;
            p = solve(mdbm.NativeProblem(f, {-2:2, -2:2}), 2, verbosity=0);
            solve(p, 2, verbosity=0);
            q = solve(mdbm.NativeProblem(f, {-2:2, -2:2}, vectorized=true), 4, verbosity=0);
            t.verifyEqual(getinterpolatedsolution(p), getinterpolatedsolution(q), 'AbsTol', 1e-14);
        end
    end
end

function v = content(R)
% length, area or volume of every simplex
    D = size(R.simplices, 2) - 1;
    v = zeros(size(R.simplices, 1), 1);
    for i = 1:numel(v)
        X = R.points(:, R.simplices(i, :));
        E = X(:, 2:end) - X(:, 1);
        v(i) = sqrt(max(det(E'*E), 0))/factorial(D);
    end
end
