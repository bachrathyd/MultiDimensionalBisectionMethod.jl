function level_time(levdir, mdbmdir, outfile)
% Run time of LEVEL (Breda, Maset, Vermiglio 2009) without its drawing, on the problems of run_level.m, and of the
% MATLAB version of MDBM (uniform refinement) on the same functions, box and first grid; one thread.
% matlab -batch "level_time('<folder of level.m>', '<folder of mdbm.m>', '<output file>')"
% level_time.jl measures the package and makes the table.
maxNumCompThreads(1); set(0,'DefaultFigureVisible','off');
warning('off','MATLAB:dispatcher:nameConflict');
quiet = tempname; mkdir(quiet);                  % the drawing commands of LEVEL (one plot per segment) replaced by nothing
for c={'plot','figure','box','hold','axis'}
  fid = fopen(fullfile(quiet,[c{1} '.m']),'w'); fprintf(fid,'function varargout=%s(varargin)\nend\n',c{1}); fclose(fid);
end
addpath(levdir); addpath(mdbmdir);
c30=cosd(30); s30=sind(30);
C = { 'test1',  @(x,y)(sin(pi*x)-1)/2+(x+1)/sqrt(2)-y, 0, [0 2 0 2];
      'test2',  @(x,y)3*(1-x).^2.*exp(-x.^2-(y+1).^2)-10*(x/5-x.^3-y.^5).*exp(-x.^2-y.^2)-exp(-(x+1).^2-y.^2)/3, 3, [-3 3 -3 3];
      'circle', @(x,y)hypot(x-0.0123,y-0.0071)-1, 0, [-2 2 -2 2];
      'peak',   @(x,y)y-0.3*sin(3*x)-0.8*exp(-40*(x-0.31).^2), 0, [-2 2 -2 2];
      'peak30', @(x,y)(c30*y-s30*x)-0.3*sin(3*(c30*x+s30*y))-0.8*exp(-40*((c30*x+s30*y)-0.31).^2), 0, [-2 2 -2 2] };
out = fopen(outfile,'w'); fprintf(out,'program,case,tolerance_or_steps,evaluations,seconds,seconds_with_drawing,function_ns\n');
for k=1:size(C,1)
  f = C{k,2}; z = C{k,3}; r = C{k,4};
  X = r(1)+(r(2)-r(1))*rand(1,1e5); Y = r(3)+(r(4)-r(3))*rand(1,1e5);
  tf = best(@() calls(f,X,Y), 5)/1e5;            % one point per call, as in LEVEL
  tv = best(@() f(X,Y), 5)/1e5;                  % all points in one call, as in the MATLAB version of MDBM
  for tol=[1e-1 1e-2 1e-3 1e-4 1e-5]
    drawn = NaN;
    if tol==1e-3, drawn = best(@() drawing(f,z,r,tol), 2); end
    addpath(quiet); level(f,z,r,1e-2);
    h = tic; nev = level(f,z,r,tol); t = toc(h);
    t = min(t, best(@() level(f,z,r,tol), min(20,ceil(1/t)))); rmpath(quiet);
    fprintf(out,'LEVEL,%s,%g,%d,%.6f,%.6f,%.1f\n',C{k,1},tol,nev,t,drawn,1e9*tf);
  end
  for steps=[3 5 7]
    [~,n] = evalc('steprun(f,z,r,steps)'); t = inf;
    for i=1:4, [~,~,s] = evalc('steprun(f,z,r,steps)'); t = min(t,s); end
    fprintf(out,'MDBM MATLAB,%s,%d,%d,%.6f,NaN,%.1f\n',C{k,1},steps,n,t,1e9*tv);
  end
end
fclose(out); rmdir(quiet,'s');
end
function drawing(f,z,r,tol), close all; level(f,z,r,tol); drawnow; end
function s=calls(f,X,Y), s=0; for i=1:numel(X), s=s+f(X(i),Y(i)); end, end
function t=best(g,n), t=inf; for i=1:n, h=tic; g(); t=min(t,toc(h)); end, end
function [n,s]=steprun(f,z,r,steps)
ax(1).val=linspace(r(1),r(2),11); ax(2).val=linspace(r(3),r(4),11);
h=tic; m=mdbm(ax,@(a,varargin)f(a(1,:),a(2,:))-z,steps,mdbmset('funcallimit',1e8,'timelimit',600)); s=toc(h);
n=size(m.linindex,2);
end
