# Called by setup.m: the environment of the MATLAB wrapper in the folder ARGS[1]; ARGS[2]: local copy of the package, or empty.
import Pkg
const FOLDER, SOURCE = ARGS[1], get(ARGS, 2, "")
const PACKAGE = "MultiDimensionalBisectionMethod"
if isempty(SOURCE)
    Pkg.add([Pkg.PackageSpec(name=PACKAGE, version="1.4"), Pkg.PackageSpec(name="MATFrost", version="0.7")])
    Pkg.update()
else
    Pkg.develop(path=SOURCE)
    Pkg.add(name="MATFrost", version="0.7")
end
Pkg.precompile()
using MATFrost
MATFrost.install(FOLDER)
