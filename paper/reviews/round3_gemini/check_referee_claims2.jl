import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, Random, Statistics
S0=(refinementratio=0.5,selection=:count,verbosity=0,warnings=false)
function run1(f,ax,tol;dirs=:auto,maxit=30,kw...)
    m=MDBM.MDBMProblem(f,ax); t=@elapsed MDBM.solve!(m,maxit;abstol=tol,directions=dirs,S0...,kw...); m,length(m.fcache),t
end
println("== rotated ellipse 1:0.04")
for deg in (0,10,30,45)
    c,s=cosd(deg),sind(deg); f(x,y)=(u=c*x+s*y;v=-s*x+c*y;sqrt(u^2+(v/0.04)^2)-1)
    r=map((:auto,:all)) do d; m,n,_=run1(f,[-1.53:0.25:1.5,-1.53:0.25:1.5],1e-4;dirs=d); n; end
    # uniform: first level whose largest first-order error is below 1e-4
    g(x,y)=(h=1e-7;hypot(f(x+h,y)-f(x-h,y),f(x,y+h)-f(x,y-h))/(2h)); u=0
    for k in 1:13
        m=MDBM.MDBMProblem(f,[-1.53:0.25:1.5,-1.53:0.25:1.5]); MDBM.solve!(m,k;verbosity=0,warnings=false); p=MDBM.getinterpolatedsolution(m)
        if maximum(abs(f(x,y))/g(x,y) for (x,y) in zip(p...))<1e-4; u=length(m.fcache); break; end
    end
    println(deg,"  auto ",r[1]," all ",r[2]," uniform ",u)
end
println("== overhead")
for (nm,f,ax,tol) in (("peak",(x,y)->y-1/(1+(x/0.05)^2),[-2:0.25:2.0,-0.52:0.25:1.5],1e-5),("sin(1/x)",(x,y)->y-sin(1/x),[0.02:0.05:1.02,-1.53:0.25:1.5],1e-5)), d in (:auto,:all)
    run1(f,ax,tol;dirs=d); t=minimum(run1(f,ax,tol;dirs=d)[3] for _ in 1:5); n=run1(f,ax,tol;dirs=d)[2]; println(nm," ",d," evals ",n," us/eval ",round(1e6*t/n,digits=1)," s ",round(t,digits=3))
end
println("== missing warning"); m=MDBM.MDBMProblem((x,y)->x^2+y^2-1,[-2:0.5:2,-2:0.5:2]); MDBM.solve!(m,4;abstol=1e-6); println("largest |r-1|/tol ",maximum(abs(hypot(x,y)-1) for (x,y) in zip(MDBM.getinterpolatedsolution(m)...))/1e-6)
println("== tan"); m=MDBM.MDBMProblem((x,y)->y-tan(x),[-5:0.5:5,-5:0.5:5]); MDBM.solve!(m,20;abstol=1e-2); p=collect(zip(MDBM.getinterpolatedsolution(m)...)); println(count(((x,y),)->abs(y-tan(x))>1&&abs(cos(x))<0.1&&abs(y*cos(x)-sin(x))>0.1,p)," false of ",length(p))
