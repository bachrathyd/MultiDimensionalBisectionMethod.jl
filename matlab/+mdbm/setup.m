function setup(options)
% mdbm.setup  Installs the Julia part of the wrapper; needed once per computer (a few minutes, internet access).
%   Julia itself (1.10 or newer) must be installed: https://julialang.org/install
%   Nothing is changed in the other Julia environments of the user; everything is in mdbm.folder.
%
%   mdbm.setup                          the released package; run it again to update
%   mdbm.setup(path="C:\...\MDBM.jl")   a local copy of the Julia package
    arguments
        options.path (1,1) string = ""
    end
    if verLessThan('matlab', '9.11') %#ok<VERLESSMATLAB>
        error('mdbm:setup', 'MATLAB R2021b or newer is needed.');
    end
    if isunix, clean = 'LD_LIBRARY_PATH= '; else, clean = ''; end      % the libraries of MATLAB are not for Julia
    [failed, version] = system([clean 'julia --version']);
    if failed
        error('mdbm:setup', 'The command "julia" was not found. Install Julia from https://julialang.org/install and restart MATLAB.');
    end
    fprintf('%s', version);
    mdbm.server("stop");
    folder = mdbm.folder();
    if ~isfolder(folder), mkdir(folder); end
    script = fullfile(fileparts(mfilename('fullpath')), 'private', 'setup.jl');
    failed = system(sprintf('%sjulia --startup-file=no --project="%s" "%s" "%s" "%s"', clean, folder, script, folder, options.path));
    if failed, error('mdbm:setup', 'The installation failed, see the messages above.'); end
    rehash
    disp('Ready. Try: mdbm.test');
end
