classdef Reconstruction
% Reconstruction  The solution set as a mesh, made by reconstruct(p).
%   points      one column per vertex, one row per parameter
%   simplices   one row per segment, triangle, ...: indices of its vertices (the form that patch expects)
%   cube        number of the n-cube in which each simplex lies
%   names       names of the parameters
% Functions: polylines(R), boundaryfacets(R), mdbmplot(R), interpolatesidedata(p, R).
    properties (SetAccess = private)
        points double
        simplices double
        cube double
        names string
    end
    properties (Hidden, SetAccess = private)
        problem                 % keeps the problem alive in the Julia process
        number
    end
    methods
        function R = Reconstruction(p, d)
            R.problem = p;
            R.number = d.number;
            R.names = p.names;
            R.points = d.points;
            R.simplices = d.simplices';
            R.cube = d.cube(:)';
            if isempty(R.points), R.points = zeros(numel(p.names), 0); end
        end
        function lines = polylines(R)
        % lines = polylines(R): the branches of a curve, a cell array of point indices: x = R.points(1, lines{1})
            if isa(R.problem, 'mdbm.NativeProblem'), lines = walk(R.simplices); return, end
            b = mdbm.server("sessionbranches", R.problem.id, R.number);
            ends = [0; find(b(:) == 0)];
            lines = arrayfun(@(i, j) b(i+1:j-1)', ends(1:end-1), ends(2:end), 'UniformOutput', false);
        end
        function F = boundaryfacets(R)
        % F = boundaryfacets(R): the facets that belong to one simplex only (ends of a curve, border of a surface), one per row
            k = size(R.simplices, 2);
            F = zeros(0, k-1);
            if k == 1                   % isolated points
                return
            elseif isa(R.problem, 'mdbm.NativeProblem')
                for j = 1:k, F = [F; R.simplices(:, [1:j-1, j+1:k])]; end %#ok<AGROW>
                [F, ~, j] = unique(sort(F, 2), 'rows');
                F = F(accumarray(j, 1, [size(F, 1), 1]) == 1, :);
            else
                B = mdbm.server("sessionboundary", R.problem.id, R.number)';
                if ~isempty(B), F = B; end
            end
        end
        function h = mdbmplot(R, options)
        % mdbmplot(R): draw the curve or surface in two or three parameters. color: a colour, or one value per point;
        % dims: the parameters to draw, e.g. [1 3]; parent: the axes.
            arguments
                R
                options.color = [0 0.447 0.741]
                options.dims double = 1:min(numel(R.names), 3)
                options.parent = gca
            end
            d = options.dims;
            args = {'Parent', options.parent, 'Vertices', R.points(d, :)', 'Faces', R.simplices};
            pervertex = isnumeric(options.color) && numel(options.color) == size(R.points, 2) && numel(options.color) ~= 3;
            if pervertex, args = [args {'FaceVertexCData', options.color(:)}]; c = 'interp'; else, c = options.color; end
            if size(R.simplices, 2) == 2
                h = patch(args{:}, 'FaceColor', 'none', 'EdgeColor', c, 'LineWidth', 1.5);
            elseif size(R.simplices, 2) == 3
                h = patch(args{:}, 'FaceColor', c, 'EdgeColor', 'none');
                if numel(d) == 3 && isempty(findobj(options.parent, 'Type', 'light')), camlight(options.parent); lighting(options.parent, 'gouraud'); end
            else
                error('mdbm:plot', 'Only curves and surfaces can be drawn.');
            end
            xlabel(options.parent, R.names(d(1)));
            ylabel(options.parent, R.names(d(2)));
            if numel(d) == 3, zlabel(options.parent, R.names(d(3))); view(options.parent, 3); end
            axis(options.parent, 'tight');
            if ~nargout, clear h, end
        end
    end
end

function lines = walk(S)
% The branches of the segments S as lists of points; a closed branch ends with its first point.
    n = max([S(:); 0]);
    ends = accumarray(S(:), 1, [n 1]);
    [~, order] = sort(S(:));                    % the segments at point i: segment(first(i):first(i+1)-1)
    segment = mod(order - 1, size(S, 1)) + 1;
    first = cumsum([1; ends]);
    free = true(size(S, 1), 1);
    lines = {};
    for start = [find(ends ~= 2 & ends > 0); find(ends == 2)]'              % open branches first, then the closed ones
        for s = segment(first(start):first(start+1)-1)'
            if ~free(s), continue, end
            line = start;
            while true
                free(s) = false;
                line(end+1) = S(s, 1) + S(s, 2) - line(end); %#ok<AGROW>
                if ends(line(end)) ~= 2, break, end
                next = segment(first(line(end)):first(line(end)+1)-1);
                next = next(free(next));
                if isempty(next), break, end
                s = next(1); %#ok<FXSET>
            end
            lines{end+1, 1} = line; %#ok<AGROW>
        end
    end
end
