function test()
% mdbm.test  Short check of the installation: the unit circle.
    p = mdbm.MDBMProblem(@(x, y) x^2 + y^2 - 1, struct(x=-1.5:0.5:1.5, y=-1.5:0.5:1.5));
    solve(p, 5, verbosity=0);
    [x, y] = getinterpolatedsolution(p);
    fprintf('%d points of the unit circle, largest error %.1e\n', numel(x), max(abs(hypot(x, y) - 1)));
end
