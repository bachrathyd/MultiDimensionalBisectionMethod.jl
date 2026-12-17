import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra
T(f,n)=try println(n,": ",f()) catch e; println(n,": THROWS ",first(sprint(showerror,e),160)) end
badf(m)=count(nc->any(b->!all(isfinite,MDBM.fvalue(m.core,MDBM.cornerkey(nc,b))),0:3),m.ncubes)
badc(m)=count(nc->any(b->!all(isfinite,MDBM.cvalue(m.core,MDBM.cornerkey(nc,b))),0:3),m.ncubes)
q=(;verbosity=0,warnings=false)
T("1a order 0, NaN in f: kept cubes with NaN corner") do; m=MDBM.MDBMProblem((x,y)->(x<0&&y<0) ? NaN : x+y-0.5,(-1:0.5:1,-1:0.5:1)); MDBM.solve!(m,0;interpolationorder=0,q...); a=badf(m); MDBM.solve!(m,3;interpolationorder=0,q...); (a,badf(m),length(m.ncubes)) end
for st in (0,1,3); T("1b NaN in c, steps $st") do; m=MDBM.MDBMProblem((x,y)->x^2+y^2-1,(-2:0.5:2,-2:0.5:2);constraint=(x,y)->x<0 ? NaN : 1.0); MDBM.solve!(m,st;q...); (badc(m),length(m.ncubes),minimum(MDBM.getinterpolatedsolution(m)[1])) end; end
T("1c NaN in c off grid") do; m=MDBM.MDBMProblem((x,y)->x^2+y^2-1,(-2:0.5:2,-2:0.5:2);constraint=(x,y)->x<0.13 ? NaN : 1.0); MDBM.solve!(m,4;q...); (badc(m),length(m.ncubes),minimum(MDBM.getinterpolatedsolution(m)[1])) end
T("3 seam, boundary edges with both ends on the seam") do; ax=(MDBM.GridAxis(range(0,2π;length=9),:φ;periodic=true),:r=>0:0.5:3.0); m=MDBM.MDBMProblem(nothing,ax;constraint=(φ,r)->1.5+0.3cos(φ)-r); MDBM.solve!(m,3;q...); R=MDBM.reconstruct(m); B=MDBM.boundaryfacets(R)
 on(p)=min(abs(p[1]),abs(p[1]-2π))<1e-9; (count(((i,j),)->on(R.points[i])&&on(R.points[j]),B),length(B),[(R.points[i],R.points[j]) for (i,j) in B if on(R.points[i])&&on(R.points[j])][1:min(end,2)]) end
T("6 overflow, deep levels") do; m=MDBM.MDBMProblem((x,y)->x-0.3+0y,(0:1/16:1.0,0:0.5:1.0)); MDBM.solve!(m,36;directions=(1,),q...) ; R=MDBM.reconstruct(m); (length(m.ncubes),length(R.simplices)) end
T("6 collapse: adaptive region") do; m=MDBM.MDBMProblem(nothing,(0:0.25:1.0,0:0.25:1.0);constraint=(x,y)->0.3001-x); MDBM.solve!(m,60;abstol=1e-9,refinementratio=0.5,selection=:count,q...); R=MDBM.reconstruct(m); A=sum(s->(a=R.points[s[1]];b=R.points[s[2]];c=R.points[s[3]];abs((b[1]-a[1])*(c[2]-a[2])-(c[1]-a[1])*(b[2]-a[2]))/2),R.simplices); (maximum(MDBM.getcubelevel(m)),A-0.3001) end
T("7 nonuniform grid, linear f: evals auto vs uniform grid") do; a=map(([0.0,0.1,1.0],[0.0,0.5,1.0])) do t; m=MDBM.MDBMProblem((x,y)->x-0.05+0.1y,(t,[0.0,1.0])); MDBM.solve!(m,30;abstol=1e-4,refinementratio=0.5,selection=:count,q...); length(m.fcache) end end
T("10 side data of a shifted level") do; m=MDBM.MDBMProblem(nothing,(-1:0.25:1,-1:0.25:1);constraint=(x,y)->1-x^2-y^2,sidedata=(x,y)->x); r=MDBM.solvelevels(m,[0.0,0.5],2;q...); (length(MDBM.getsidedata(r[1])[1]),length(MDBM.getsidedata(r[2])[1])) end
T("errorhistogram limits 0") do; m=MDBM.solve!(MDBM.MDBMProblem((x,y)->x^2+y^2-1,(-2:0.5:2,-2:0.5:2)),3;q...); sprint(io->MDBM.errorhistogram(io,m;limits=(0.0,1.0)))|>length end
disp(kx,ky,kz)=-2*(cos(kx)+cos(ky)+cos(kz))+(cos(kx)*cos(ky)+cos(ky)*cos(kz)+cos(kz)*cos(kx))
for μ in (1.0,0.97,0.9), sh in (0.0,0.1)
 T("Fermi μ=$μ shift=$sh, open edges") do; bz=ntuple(i->MDBM.GridAxis(range(-π,π;length=9).+sh*i,Symbol(:k,i);periodic=true),3); m=MDBM.MDBMProblem((k...)->disp(k...)-μ,bz); MDBM.solve!(m,3;q...); R=MDBM.reconstruct(m); (length(R.simplices),length(MDBM.boundaryfacets(R))) end end
