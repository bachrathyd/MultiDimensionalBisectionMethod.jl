function level_special(levdir, outdir)
% LEVEL (Breda, Maset, Vermiglio 2009) on cases outside of one smooth function on commensurate axes.
% matlab -batch "level_special('<folder of level.m>', '<output folder>')"; level_special.jl compares the segments with MDBM.
% A run is stopped after 3e6 evaluations or 120 s.
maxNumCompThreads(1); warning('off','all'); set(0,'RecursionLimit',500);
quiet = tempname; mkdir(quiet);
for c={'figure','box','hold','axis'}, w(quiet,c{1},''); end
w(quiet,'plot','segments(''add'',varargin{1:2});');
addpath(levdir); addpath(quiet); addpath(pwd); if ~exist(outdir,'dir'), mkdir(outdir); end
cx=0.0123; cy=0.0071; b=[-2 2 -2 2]; circ=@(x,y) hypot(x-cx,y-cy)-1; tol=1e-3;
C = { 'circle',        circ,                                   b, tol
      'value_1e-3',    @(x,y) 1e-3*circ(x,y),                  b, tol
      'value_1e-1',    @(x,y) 1e-1*circ(x,y),                  b, tol
      'value_1e3',     @(x,y) 1e3*circ(x,y),                   b, tol
      'axis_10',       @(x,y) circ(x/10,y),                    [-20 20 -2 2], tol
      'axis_100',      @(x,y) circ(x/100,y),                   [-200 200 -2 2], tol
      'axis_1000',     @(x,y) circ(x/1000,y),                  [-2000 2000 -2 2], tol
      'axis_5000',     @(x,y) circ(x/5000,y),                  [-10000 10000 -2 2], tol
      'undefined',     @(x,y) nanif(circ(x,y), x+y>0.5),       b, tol
      'exact_zero',    @(x,y) hypot(x,y)-1,                    b, tol
      'pole',          @(x,y) 1/(x-0.1234)-y,                  b, tol
      'indicator',     @(x,y) 1-2*(circ(x,y)<0),               b, tol
      'touching',      @(x,y) circ(x,y)^2,                     b, tol
      'crossing',      @(x,y) (x-cx)^2-(y-cy)^2,               b, tol
      'corner',        @(x,y) abs(x-cx)+abs(y-cy)-1,           b, tol
      'small',         @(x,y) hypot(x-0.2123,y-0.2071)-0.1,    b, tol
      'noise_1e-3',    @(x,y) circ(x,y)+1e-3*noise(x,y),       b, tol
      'julia',         @basilica,                              b, 1e-2
      'mandelbrot',    @mandel,                                [-2.5 1.5 -2 2], 1e-2
      'outside',       circ,                                   [-2 2 -1.3 1.3], tol };
f = fopen(fullfile(outdir,'level_special.csv'),'w'); fprintf(f,'case,evaluations,segments,xmin,xmax,ymin,ymax,seconds,end\n');
for k=1:size(C,1)
  counted('reset'); segments('reset'); g=C{k,2}; h=tic; msg='finished';
  try, level(@(x,y) counted('call',g,x,y),0,C{k,3},C{k,4}); catch e, msg=regexprep(e.message,'[,\n\r]',' '); end
  t=toc(h); [n,r]=counted('get'); s=segments('get');
  writematrix(s,fullfile(outdir,[C{k,1} '.csv']));
  fprintf(f,'%s,%d,%d,%g,%g,%g,%g,%.2f,%s\n',C{k,1},n,size(s,1),r,t,msg);
  fprintf('%s %d %d %.1f s %s\n',C{k,1},n,size(s,1),t,msg);
end
fclose(f); rmpath(quiet); rmdir(quiet,'s');
end
function w(d,name,body), f=fopen(fullfile(d,[name '.m']),'w'); fprintf(f,'function varargout=%s(varargin)\n%s\nend\n',name,body); fclose(f); end
function v=nanif(v,c), if c, v=NaN; end, end
function v=noise(x,y), v=2*mod(abs(sin(x*12.9898+y*78.233)*43758.5453),1)-1; end
function v=basilica(x,y), z=complex(x,y); for i=1:1000, z=z*z-1; if abs(z)>4, break, end, end, v=abs(z)-2; end
function v=mandel(x,y), c=complex(x,y); z=0; for i=1:1000, z=z*z+c; if abs(z)>4, break, end, end, v=abs(z)-2; end
function varargout=counted(cmd,g,x,y)
persistent n r h
switch cmd
  case 'reset', n=0; r=[inf -inf inf -inf]; h=tic;
  case 'get', varargout={n,r};
  case 'call'
    n=n+1; r=[min(r(1),x) max(r(2),x) min(r(3),y) max(r(4),y)];
    if n>3e6, error('stopped after 3e6 evaluations'), end
    if mod(n,1000)==0 && toc(h)>120, error('stopped after 120 s'), end
    varargout={g(x,y)};
end
end
