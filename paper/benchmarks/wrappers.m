% See wrappers.jl. Needs the folder "matlab" of the package on the path (after mdbm.setup), and for the comparison the earlier
% MATLAB code (File Exchange 69414), whose function is mdbm.m. Columns: task, n-cubes, evaluations, -, ms
warning off
a = -1.5:0.5:1.5; ax = struct(x=a, y=a, z=a);
f = @(x, y, z) [x.^2 + y.^2 + z.^2 - 1; z - 0.3*x];
g = @(x, y, z) x.^2 + y.^2 + z.^2 - 1;
t = tic; p = mdbm.MDBMProblem(f, ax, vectorized=true); t1 = toc(t); solve(p, 1, verbosity=0); fprintf('server start and first problem %.2f s, first solve %.2f s\n', t1, toc(t) - t1);
C = {'curve uniform 3', f, {3, 'jumpcheck', 0}; 'curve uniform 6', f, {6, 'jumpcheck', 0}; 'curve uniform 9', f, {9, 'jumpcheck', 0}; 'curve abstol 1e-3', f, {'abstol', 1e-3}; 'curve abstol 1e-5', f, {'abstol', 1e-5}; 'surface uniform 4', g, {4, 'jumpcheck', 0}};
for v = [true false]
  s = {' pointwise', ' vectorized'}; s = s{v+1};
  for k = 1:size(C, 1)
    F = C{k, 2}; o = C{k, 3};
    run = @() solve(mdbm.MDBMProblem(F, ax, vectorized=v), o{:}, 'verbosity', 0);
    p = run(); fprintf('solve %s%s wrapper,%d,%d,,%.2f\n', C{k,1}, s, ncubes(p), evaluations(p), best(run));
    if v, fprintf('reconstruct %s wrapper,%d,%d,,%.2f\n', C{k,1}, ncubes(p), evaluations(p), best(@() reconstruct(p))); end
    if isnumeric(o{1})
      run = @() solve(mdbm.NativeProblem(F, ax, vectorized=v), o{1}, verbosity=0);
      p = run(); fprintf('solve %s%s native,%d,%d,,%.2f\n', C{k,1}, s, ncubes(p), evaluations(p), best(run));
      if v, fprintf('reconstruct %s native,%d,%d,,%.2f\n', C{k,1}, ncubes(p), evaluations(p), best(@() reconstruct(p))); end
      if v && ~(k == 3)
        ma(1).val = a; ma(2).val = a; ma(3).val = a;
        h = @(x, varargin) F(x(1,:), x(2,:), x(3,:));
        run = @() mdbm_old(ma, h, o{1}); [~, q] = evalc('run()'); fprintf('solve %s old,%d,%d,,%.2f\n', C{k,1}, size(q.ncubelin, 2), size(q.linindex, 2), best(@() quiet(run)));
      end
    end
  end
end
function q = quiet(run), [~, q] = evalc('run()'); end
function m = mdbm_old(ma, h, n), m = feval('mdbm', ma, h, n, mdbmset('funcallimit', 1e8, 'timelimit', 600)); end
function m = best(h), h(); m = inf; T = tic; for i = 1:5, t = tic; h(); m = min(m, 1e3*toc(t)); if toc(T) > 4, break, end, end, end
