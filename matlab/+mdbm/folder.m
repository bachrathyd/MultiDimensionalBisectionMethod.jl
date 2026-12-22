function f = folder()
% mdbm.folder  Folder of the Julia environment of this wrapper (made by mdbm.setup).
    if ispc, home = getenv('USERPROFILE'); else, home = getenv('HOME'); end
    f = fullfile(home, '.julia', 'environments', 'mdbm_matlab');
end
