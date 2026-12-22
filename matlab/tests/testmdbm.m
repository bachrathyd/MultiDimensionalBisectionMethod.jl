classdef testmdbm < matlab.unittest.TestCase
% Tests of the MATLAB wrapper: runtests("testmdbm"). The reference numbers of n-cubes and evaluations are those of the Julia package.
    properties
        ax = -1.5:0.5:1.5
        f = @(x, y, z) [x.^2 + y.^2 + z.^2 - 1; z - 0.3*x]
    end
    methods (Test)
        function curve(t)
            box = struct(x=t.ax, y=t.ax, z=t.ax);
            for v = [false true]
                p = mdbm.MDBMProblem(t.f, box, vectorized=v);
                solve(p, 3, verbosity=0);
                [x, y, z] = getinterpolatedsolution(p);
                t.verifyLessThan(max(abs(x.^2 + y.^2 + z.^2 - 1)), 0.01);
                t.verifyLessThan(max(abs(z - 0.3*x)), 1e-12);
                t.verifyEqual([numel(x), ncubes(p)], [1 1]*size(getcubeerror(p), 2));
                R = reconstruct(p);
                lines = polylines(R);
                t.verifyEqual([numel(lines), lines{1}(1)], [1, lines{1}(end)]);
                t.verifyEmpty(boundaryfacets(R));
                t.verifyEqual(size(R.simplices, 2), 2);
                ref(v+1, :) = [ncubes(p), evaluations(p), sum(R.points, 'all')]; %#ok<AGROW>
            end
            t.verifyEqual(ref(1, :), ref(2, :), 'AbsTol', 1e-9);
        end
        function adaptive(t)
            p = mdbm.MDBMProblem(t.f, struct(x=t.ax, y=t.ax, z=t.ax), vectorized=true);
            solve(p, abstol=1e-4, verbosity=0);
            t.verifyLessThan(max(getcubeerror(p)), 1e-4);
            q = mdbm.MDBMProblem(t.f, {t.ax, t.ax, t.ax}, vectorized=true);
            solve(q, 40, abstol=[1e-2 1e-3 1e-2], selection="count", refinementratio=0.5, verbosity=0);
            t.verifyLessThan(max(getcubeerror(q)), 1);
            t.verifyGreaterThan(numel(unique(getcubelevel(q))), 1);
            solve(mdbm.MDBMProblem(t.f, struct(x=t.ax, y=t.ax, z=t.ax)), 2, directions=["x" "z"], neighbourcheck="every", verbosity=0);
        end
        function constraintsandsidedata(t)
            p = mdbm.MDBMProblem(t.f, struct(x=t.ax, y=t.ax, z=t.ax), constraint={@(x,y,z) x + 0.4, @(x,y,z) [y + 0.9; 0.9 - y]}, sidedata=@(x,y,z) [x*y; z]);
            solve(p, 3, verbosity=0);
            P = getinterpolatedsolution(p);
            t.verifyGreaterThan(min(P(1, :)), -0.4 - 1e-9);
            t.verifyLessThan(max(abs(P(2, :))), 0.9 + 1e-9);
            [X, V] = getsidedata(p);
            t.verifyEqual(V, [X(1, :).*X(2, :); X(3, :)]);
            R = reconstruct(p);
            t.verifyEqual(interpolatesidedata(p, R, 2), R.points(3, :), 'AbsTol', 1e-9);
            G = getinterpolatedgradient(p);
            t.verifyEqual(size(G), [3 5 ncubes(p)]);
            t.verifyEqual(squeeze(G(:, 2, :)), repmat([-0.3; 0; 1], 1, ncubes(p)), 'AbsTol', 1e-9);
            t.verifyEqual([size(getevaluatedfunctionvalues(p)), size(getevaluatedconstraintvalues(p), 1)], [2, evaluations(p), 3]);
        end
        function regionlevelsaxes(t)
            a = -3:3;
            p = mdbm.MDBMProblem([], {a, a}, constraint=@(x,y) 4 - x.^2 - y.^2, vectorized=true);
            solve(p, 4, verbosity=0);
            R = reconstruct(p);
            A = R.points(:, R.simplices(:, 1)); B = R.points(:, R.simplices(:, 2)); C = R.points(:, R.simplices(:, 3));
            t.verifyEqual(sum(abs((B(1,:)-A(1,:)).*(C(2,:)-A(2,:)) - (B(2,:)-A(2,:)).*(C(1,:)-A(1,:))))/2, 4*pi, 'AbsTol', 0.02);
            q = solvelevels(mdbm.MDBMProblem(@(x,y) x^2 + y^2, struct(x=a, y=a)), [1 4], 4, verbosity=0);
            for k = 1:2, P = getinterpolatedsolution(q{k}); t.verifyEqual(hypot(P(1,:), P(2,:)), k*ones(1, size(P, 2)), 'AbsTol', 1e-2); end
            h = mdbm.MDBMProblem(@(x,y) x^2 + y^2 - 4, struct(x=0:3, y=a));
            solve(h, 3, verbosity=0);
            n = ncubes(h);
            solve(axesextend(h, "x", prepend=-3:-1), 3, verbosity=0);
            t.verifyGreaterThan(ncubes(h), 1.5*n);
            w = mdbm.MDBMProblem(@(phi, r) r - 1.5 - 0.3*cos(phi), struct(phi=linspace(0, 2*pi, 9), r=0:0.5:3), periodic="phi");
            solve(w, 3, verbosity=0);
            t.verifyEmpty(boundaryfacets(reconstruct(w)));
            t.verifyEqual(checkneighbour(w), 0);
            [lo, up] = getcubes(w);
            t.verifyTrue(all(up > lo, 'all'));
            one = mdbm.MDBMProblem(@(x) cos(x), {0:1:7});                    % one parameter: the zeros of a function
            solve(one, 12, verbosity=0);
            t.verifyEqual(uniquetol(getinterpolatedsolution(one), 1e-6), [0.5 1.5]*pi, 'AbsTol', 1e-6);
            none = mdbm.MDBMProblem(@(x, y) 1, {a, a}, vectorized=true);
            solve(none, 2, verbosity=0);
            t.verifySize(getinterpolatedsolution(none), [2 0]);
        end
        function jumpsandsmooth(t)
            p = mdbm.MDBMProblem(@(x, y) tan(x) - y, {0:0.5:6, -3:0.5:3}, vectorized=true);
            solve(p, 7, verbosity=0);
            j = jumpcubes(p);
            t.verifyTrue(any(j) && ~all(j));
            [x, y] = getinterpolatedsolution(dropcubes(p, j));
            t.verifyLessThan(max(abs(tan(x) - y)), 0.1);
            s = mdbm.MDBMProblem(@(x, y, z) sqrt(x.^2 + y.^2 + z.^2) - 1.2, {t.ax, t.ax, t.ax}, vectorized=true);
            solve(s, 1, verbosity=0);
            worst = @(R) max(abs(vecnorm(R.points) - 1.2));
            t.verifyLessThan(worst(reconstruct(s, smooth=1)), 0.2*worst(reconstruct(s)));
        end
        function errors(t)
            p = mdbm.MDBMProblem(@late, {-1:0.5:1, -1:0.5:1});
            t.verifyError(@() solve(p, 3, verbosity=0), 'user:licence');
            t.verifyError(@() solve(p, 3, verbosity=0), ?MException);          % create it again
            q = mdbm.MDBMProblem(@(x, y) x + y, {-1:0.5:1, -1:0.5:1});
            t.verifyError(@() solve(q, 3, abstoll=1), ?MException);
            solve(q, 2, verbosity=0);                                           % a wrong keyword does no harm
            t.verifyGreaterThan(ncubes(q), 0);
            n = mdbm.MDBMProblem(@(x, y) y - x + 0/(x >= 0), {-1:0.5:1, -1:0.5:1});
            solve(n, 3, verbosity=0);
            P = getinterpolatedsolution(n);
            t.verifyGreaterThan(min(P(1, :)), -1e-9);
            function v = late(x, y)
                if x > 0.1 && x ~= 0.5, error('user:licence', 'no licence'); end
                v = x + y;
            end
        end
        function plots(t)
            fig = figure('Visible', 'off');
            c = onCleanup(@() close(fig));
            p = mdbm.MDBMProblem(t.f, struct(x=t.ax, y=t.ax, z=t.ax));
            solve(p, 2, verbosity=0);
            R = reconstruct(p);
            mdbmplot(R);
            mdbmplot(R, dims=[1 3], color=R.points(1, :));
            s = mdbm.MDBMProblem(@(x, y, z) x^2 + y^2 + z^2 - 1, struct(x=t.ax, y=t.ax, z=t.ax));
            solve(s, 1, verbosity=0);
            clf(fig);
            mdbmplot(reconstruct(s));
            t.verifyEqual(string(get(get(gca, 'ZLabel'), 'String')), "z");
        end
    end
end
