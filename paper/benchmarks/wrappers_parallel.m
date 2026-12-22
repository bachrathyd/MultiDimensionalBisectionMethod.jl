% See wrappers.jl: a function of 2 ms on one and on six workers
a = {-1.5:0.5:1.5, -1.5:0.5:1.5, -1.5:0.5:1.5};
t = tic; parpool('local', 6); fprintf('pool %.1f s\n', toc(t));
solve(mdbm.MDBMProblem(@slow, a, useparallel=true), 1, verbosity=0);
t = tic; p = mdbm.MDBMProblem(@slow, a); solve(p, 3, verbosity=0); t1 = toc(t);
t = tic; q = mdbm.MDBMProblem(@slow, a, useparallel=true); solve(q, 3, verbosity=0); t2 = toc(t);
t = tic; r = mdbm.NativeProblem(@slow, a, useparallel=true); solve(r, 3, verbosity=0); t3 = toc(t);
fprintf('%d evaluations, serial %.2f s, 6 workers %.2f s, native 6 workers %.2f s, equal %d\n', evaluations(p), t1, t2, t3, isequal(getinterpolatedsolution(p), getinterpolatedsolution(q)));
function y = slow(x, y, z)
t = tic; while toc(t) < 2e-3, end
y = [x^2 + y^2 + z^2 - 1; z - 0.3*x];
end
