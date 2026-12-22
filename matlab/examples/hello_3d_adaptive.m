% 3 parameters, 2 equations, with an error tolerance: a circle with a sharp peak in z.
% Only the cubes whose estimated error is above the tolerance are halved, each along the axes that need it.
% Vectorized function: x, y, z are row vectors with all new points of a step, the result has one column per point.
f = @(x, y, z) [x.^2 + y.^2 - 1; z - exp(-((x - 0.6).^2 + (y - 0.8).^2)/0.02)];

ticks = -1.5:0.5:1.5;
problem = mdbm.MDBMProblem(f, struct(x=ticks, y=ticks, z=ticks), vectorized=true);
solve(problem, abstol=1e-3);                               % until the estimated error is below 1e-3 everywhere

[lower, upper] = getcubes(problem);
edge = upper - lower;                                      % one row per parameter; z is hardly halved: f is linear in z
fprintf('%d cubes, edges along x from %.4f to %.4f, along z from %.4f, %d evaluations, largest estimated error %.1e\n', ...
    ncubes(problem), min(edge(1, :)), max(edge(1, :)), min(edge(3, :)), evaluations(problem), max(getcubeerror(problem)));

curve = reconstruct(problem);
figure
mdbmplot(curve)
hold on
[x, y, z] = getinterpolatedsolution(problem);              % dense only at the peak
plot3(x, y, z, 'k.')
grid on
