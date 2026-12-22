% Hello world: 3 parameters, 2 equations. The solution is a curve: a sphere cut by the saddle z = x*y.
% Run mdbm.setup once before. Without Julia: write mdbm.NativeProblem instead of mdbm.MDBMProblem.
f = @(x, y, z) [x^2 + y^2 + z^2 - 1; z - x*y];             % both must be zero

ticks = -1.5:0.5:1.5;                                      % coarse initial grid
problem = mdbm.MDBMProblem(f, struct(x=ticks, y=ticks, z=ticks));
solve(problem, 4);                                         % halve every bracketing cube four times

[x, y, z] = getinterpolatedsolution(problem);              % one point per cube
fprintf('%d points, largest residual %.1e\n', numel(x), max(abs([x.^2 + y.^2 + z.^2 - 1, z - x.*y])));

curve = reconstruct(problem);                              % the points joined to segments
fprintf('%d closed curve, %d segments\n', numel(polylines(curve)), size(curve.simplices, 1));
figure
mdbmplot(curve)
grid on
