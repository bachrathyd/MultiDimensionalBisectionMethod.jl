function out = server(name, varargin)
% mdbm.server  The Julia process in which the method runs. It starts at the first use and ends with MATLAB.
%   mdbm.server("stop") ends it now; the problems that exist are lost.
%   mdbm.server(name, ...) calls the function "name" of MultiDimensionalBisectionMethod.Interop.
%
% Several threads for large problems: setenv("JULIA_NUM_THREADS", "4") before the first use.
    persistent J
    if name == "stop"
        J = [];
        return
    end
    if isempty(J)
        if any(name == ["close" "abort"]), out = true; return, end
        folder = mdbm.folder();
        if ~isfolder(fullfile(folder, '@matfrostjulia'))
            error('mdbm:setup', 'The Julia part is not installed yet: run mdbm.setup once.');
        end
        addpath(folder);
        J = matfrostjulia(project=folder);
    end
    out = J.MultiDimensionalBisectionMethod.Interop.(name)(varargin{:});
end
