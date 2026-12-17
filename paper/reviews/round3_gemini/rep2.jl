import MultiDimensionalBisectionMethod as MDBM
q=(;verbosity=0,warnings=false)
for k in (30,35,37,39); m=MDBM.MDBMProblem((x,y)->(x-0.3,y-0.7),(0:1/16:1.0,0:1/16:1.0)); try MDBM.solve!(m,k;ncubetolerance=1.0,neighbourcheck=:every,q...); R=MDBM.reconstruct(m); println("steps $k: ",length(m.ncubes)," cubes, ",length(R.points)," points") catch e; println("steps $k THROWS ",first(sprint(showerror,e),120)) end end
m=MDBM.MDBMProblem(nothing,(-1:0.25:1,-1:0.25:1);constraint=(x,y)->1-x^2-y^2,sidedata=(x,y)->x); r=MDBM.solvelevels(m,[0.0,0.5],2;q...)
for p in r; d=MDBM.getsidedata(p); println("side data: ",typeof(d)," "); xs=d[1]; println(length.(d isa Tuple ? d : (d,))); try P=d[1]; x,y=P; println("infeasible for level 0.5: ",count(1 .-x.^2 .-y.^2 .<0.5)," of ",length(x)) catch e println(e) end end
