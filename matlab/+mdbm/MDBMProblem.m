classdef MDBMProblem < handle
% MDBMProblem  Multi-Dimensional Bisection Method: f(x) = 0 with c(x) >= 0 in a box of the parameters.
%
%   p = mdbm.MDBMProblem(f, axes)
%   p = mdbm.MDBMProblem(f, axes, constraint=c, sidedata=s, vectorized=true, ...)
%   solve(p, 5)                      % five halvings of every n-cube
%   solve(p, abstol=1e-4)            % adaptive: halve only where the error is above the tolerance
%   [x, y] = getinterpolatedsolution(p);
%   mdbmplot(reconstruct(p))
%
% The work is done by the Julia package MultiDimensionalBisectionMethod.jl; run mdbm.setup once. The names of the
% functions and keywords are those of the package (without "!"), see
% https://bachrathyd.github.io/MultiDimensionalBisectionMethod.jl
%
%   f            function handle of N numbers that returns one value per equation, e.g. @(x,y,z) [x^2+y^2+z^2-1; z-0.3*x],
%                or [] for a region given by the constraints alone. Return NaN where it is not defined.
%   axes         struct with the ticks of the initial grid, struct(x=-2:0.5:2, y=0:0.1:1), or a cell array of ticks.
%   constraint   function handle, or a cell array of handles (the cheap ones first)
%   sidedata     function evaluated and stored at the feasible corner points
%   vectorized   true: the functions get N row vectors and return a matrix with one column per point. All new points of a
%                step are given in one call. Default false: one call per point.
%   useparallel  true: the points of a step are evaluated in a parfor loop (functions that take milliseconds)
%   periodic     names of the parameters whose last tick is the first one again (angles)
%   contour_level_f, contour_level_c   solve f = level, c >= level
%
% See also mdbm.setup, mdbm.Reconstruction.
    properties (SetAccess = private)
        names string            % names of the parameters
        f                       % the functions of the user
        constraint cell
        sidedata
        vectorized logical
        useparallel logical
    end
    properties (Hidden, SetAccess = private)
        id = NaN                % number of the problem in the Julia process
        running = false
    end

    methods
        function p = MDBMProblem(f, axes, options)
            arguments
                f = []
                axes = {}
                options.constraint = {}
                options.sidedata = []
                options.vectorized (1,1) logical = false
                options.useparallel (1,1) logical = false
                options.periodic string = strings(0)
                options.contour_level_f double = []
                options.contour_level_c double = []
            end
            if nargin == 0, return, end
            if isstruct(axes)
                p.names = string(fieldnames(axes));
                axes = struct2cell(axes);
            else
                p.names = "x" + (1:numel(axes))';
            end
            unknown = setdiff(options.periodic, p.names);
            if ~isempty(unknown), error('mdbm:axes', 'periodic: there is no parameter "%s"', unknown(1)); end
            p.f = f;
            c = options.constraint;
            if isempty(c), c = {}; elseif ~iscell(c), c = {c}; end
            p.constraint = c(:);
            p.sidedata = options.sidedata;
            p.vectorized = options.vectorized;
            p.useparallel = options.useparallel;
            ax = struct('name', num2cell(p.names), 'ticks', cellfun(@(t) double(t(:)), axes(:), 'UniformOutput', false), ...
                'periodic', num2cell(ismember(p.names, options.periodic)));
            followrequests(p, mdbm.server("open", ax, ~isempty(f), numel(c), ~isempty(p.sidedata), column(options.contour_level_f), column(options.contour_level_c)));
        end

        function delete(p)
            if ~isnan(p.id)
                try mdbm.server("close", p.id); catch, end
            end
        end

        function varargout = solve(p, varargin)
        % solve(p, steps, Name=Value, ...) or solve(p, abstol=1e-3, ...): refine; a second call continues.
        %   abstol, refinementratio, selection="count", directions, interpolationorder, neighbourcheck="every",
        %   timelimit, evaluationlimit, verbosity, ...: the keywords of solve! in Julia; words as strings.
            steps = -1;
            if ~isempty(varargin) && isnumeric(varargin{1})
                steps = double(varargin{1});
                varargin(1) = [];
            end
            followrequests(p, mdbm.server("start", p.id, steps, keywords(varargin)));
            if nargout, varargout{1} = p; end
        end

        function added = checkneighbour(p, varargin)
        % n = checkneighbour(p, Name=Value, ...): the neighbour check alone; returns the number of added n-cubes.
            n = mdbm.server("sessionsummary", p.id).ncubes;
            followrequests(p, mdbm.server("startneighbours", p.id, keywords(varargin)));
            added = mdbm.server("sessionsummary", p.id).ncubes - n;
        end

        function q = recreate(p, options)
        % q = recreate(p, contour_level_f=1.5): new problem for another level that shares the stored values.
            arguments
                p
                options.contour_level_f double = []
                options.contour_level_c double = []
            end
            q = mdbm.MDBMProblem();
            for name = ["names" "f" "constraint" "sidedata" "vectorized" "useparallel"], q.(name) = p.(name); end
            q.id = mdbm.server("sessionrecreate", p.id, column(options.contour_level_f), column(options.contour_level_c));
        end

        function q = solvelevels(p, levels, varargin)
        % q = solvelevels(p, levels, steps, Name=Value, ...): one solved problem per level on the same stored values.
            q = arrayfun(@(level) solve(recreate(p, contour_level_f=level), varargin{:}), levels(:), 'UniformOutput', false);
        end

        function p = axesextend(p, name, options)
        % axesextend(p, "x", append=3:0.5:5): more ticks before or after the range; everything computed is kept.
            arguments
                p
                name (1,1) string
                options.prepend double = []
                options.append double = []
                options.initialcubes (1,1) logical = true
            end
            mdbm.server("sessionextend", p.id, name, column(options.prepend), column(options.append), options.initialcubes);
        end

        function varargout = getinterpolatedsolution(p)
        % P = getinterpolatedsolution(p) (one column per n-cube), or [x, y, ...] = getinterpolatedsolution(p)
            varargout = rowsof(result(p, "points", numel(p.names)), nargout);
        end
        function G = getinterpolatedgradient(p)
        % G(:, j, i): gradient of equation (or constraint) j in n-cube i
            G = result(p, "gradients", 0);
            G = reshape(G, numel(p.names), [], size(G, 2));
        end
        function e = getcubeerror(p)
        % error indicator of every n-cube, the quantity compared with abstol
            e = result(p, "errors", 1);
        end
        function l = getcubelevel(p)
        % number of halvings of every n-cube (the largest over the parameters)
            l = result(p, "levels", 1);
        end
        function [lower, upper] = getcubes(p)
        % lower and upper corners of the n-cubes, one column each
            N = numel(p.names);
            C = result(p, "cubes", 2*N);
            lower = C(1:N, :);
            upper = C(N+1:end, :);
        end
        function varargout = getevaluatedpoints(p)
        % the points at which the function was evaluated
            varargout = rowsof(result(p, "evaluatedpoints", numel(p.names)), nargout);
        end
        function F = getevaluatedfunctionvalues(p)
        % the function values at getevaluatedpoints, one row per equation
            F = result(p, "functionvalues", 0);
        end
        function C = getevaluatedconstraintvalues(p)
        % the stored constraint values, one row per constraint
            C = result(p, "constraintvalues", 0);
        end
        function [P, V] = getsidedata(p)
        % the points with side data and the values, one column per point
            P = result(p, "sidepoints", numel(p.names));
            V = result(p, "sidevalues", 0);
        end
        function flags = jumpcubes(p)
        % flags of the n-cubes that lie on a jump or a pole of the function
            flags = logical(result(p, "jumpcubes", 1));
        end
        function p = dropcubes(p, drop)
        % remove the flagged n-cubes from the result
            mdbm.server("sessiondrop", p.id, column(drop));
        end

        function R = reconstruct(p, options)
        % R = reconstruct(p): the solution set as segments, triangles or tetrahedra. smooth=4: corrected points and
        % curved pieces, four per edge; smooth=1: corrected points only. constraints: "cut", "snap" or "none".
            arguments
                p
                options.constraints (1,1) string = "cut"
                options.smooth (1,1) double = 0
            end
            R = mdbm.Reconstruction(p, mdbm.server("sessionmesh", p.id, options.constraints, options.smooth));
        end
        function v = interpolatesidedata(p, R, component)
        % v = interpolatesidedata(p, R, k): component k (default 1) of the side data at the points of the mesh
            if nargin < 3, component = 1; end
            v = reshape(mdbm.server("sessionsidedata", p.id, R.number, component), 1, []);
        end

        function n = ncubes(p)
        % number of bracketing n-cubes
            n = mdbm.server("sessionsummary", p.id).ncubes;
        end
        function n = evaluations(p)
        % number of points at which the function was evaluated
            n = mdbm.server("sessionsummary", p.id).fevaluations;
        end
        function disp(p)
            if isscalar(p) && isvalid(p) && ~isnan(p.id), disp(mdbm.server("sessionsummary", p.id).text); else, builtin('disp', p); end
        end
    end

    methods (Access = private)
        function followrequests(p, q)
        % Julia asks for the values of one function at all new points of a step, until it is ready.
            p.id = q.id;
            p.running = true;
            stop = onCleanup(@() stopped(p));      % an error in the user's function, or Ctrl-C
            while ~q.done
                q = mdbm.server("answer", q.id, evaluate(p, q.which, q.points));
            end
            p.running = false;
        end
        function stopped(p)
            if p.running
                p.running = false;
                mdbm.server("abort", p.id);
            end
        end

        function Y = evaluate(p, which, P)
            if which == 0, g = p.f; elseif which < 0, g = p.sidedata; else, g = p.constraint{which}; end
            Y = evaluatepoints(g, P, p.vectorized, p.useparallel);
        end

        function A = result(p, what, rows)
            A = mdbm.server("sessionresult", p.id, what);
            if isempty(A), A = zeros(rows, 0); end
        end
    end
end

function v = column(v)
    v = reshape(double(v), [], 1);
end

function c = rowsof(P, n)
    if n < 2, c = {P}; else, c = num2cell(P, 2); end
end

function o = keywords(args)
% name-value pairs as the struct array that Julia expects
    if mod(numel(args), 2), error('mdbm:keywords', 'Give the options as Name=Value pairs.'); end
    o = struct('name', {}, 'text', {}, 'numbers', {});
    for k = 1:2:numel(args)
        v = args{k+1};
        if ischar(v) || isstring(v) || iscellstr(v)
            o(end+1, 1) = struct('name', string(args{k}), 'text', join(string(v), ","), 'numbers', zeros(0, 1)); %#ok<AGROW>
        elseif isnumeric(v) || islogical(v)
            o(end+1, 1) = struct('name', string(args{k}), 'text', "", 'numbers', column(v)); %#ok<AGROW>
        else
            error('mdbm:keywords', '%s: a number, a vector or a string is needed.', string(args{k}));
        end
    end
end
