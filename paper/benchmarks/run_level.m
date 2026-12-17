function run_level(levdir, out)
addpath(levdir); set(0,'DefaultFigureVisible','off');
c30=cosd(30); s30=sind(30);
C = { 'test1',  @(x,y)(sin(pi*x)-1)/2+(x+1)/sqrt(2)-y, 0, [0 2 0 2];
      'test2',  @(x,y)3*(1-x)^2*exp(-x^2-(y+1)^2)-10*(x/5-x^3-y^5)*exp(-x^2-y^2)-exp(-(x+1)^2-y^2)/3, 3, [-3 3 -3 3];
      'circle', @(x,y)hypot(x-0.0123,y-0.0071)-1, 0, [-2 2 -2 2];
      'peak',   @(x,y)y-0.3*sin(3*x)-0.8*exp(-40*(x-0.31)^2), 0, [-2 2 -2 2];
      'peak30', [], 0, [-2 2 -2 2] };
p = C{4,2}; C{5,2} = @(x,y)p(c30*x+s30*y, -s30*x+c30*y);
fid = fopen(fullfile(out,'summary.csv'),'w'); fprintf(fid,'case,tol,nev,calls,unique,seconds,segments\n');
for k=1:size(C,1)
  for tol=[1e-1 5e-2 1e-2 5e-3 1e-3 1e-4 1e-5]
    close all; counter('reset');
    f = C{k,2}; t=tic;
    try
      nev = level(@(x,y)counted(f,x,y), C{k,3}, C{k,4}, tol);
    catch err
      fprintf('%s %g: %s\n', C{k,1}, tol, err.message); continue
    end
    sec = toc(t); P = counter('get');
    h = findobj(figure(100),'Type','line'); Q = [];
    for i=1:numel(h)
      X=h(i).XData; Y=h(i).YData;
      Q=[Q; X(1:end-1)' Y(1:end-1)' X(2:end)' Y(2:end)']; %#ok<AGROW>
    end
    writematrix(Q, fullfile(out, sprintf('%s_%g.csv', C{k,1}, tol)));
    fprintf(fid,'%s,%g,%d,%d,%d,%.3f,%d\n',C{k,1},tol,nev,size(P,1),size(unique(P,'rows'),1),sec,size(Q,1));
    fprintf('%s %g: nev %d calls %d segments %d\n',C{k,1},tol,nev,size(P,1),size(Q,1));
  end
end
fclose(fid);
end
function z=counted(f,x,y), counter('add',x,y); z=f(x,y); end
function r=counter(cmd,x,y)
persistent P n
switch cmd
  case 'reset', P=zeros(1e6,2); n=0;
  case 'add', n=n+1; P(n,:)=[x y];
  case 'get', r=P(1:n,:);
end
end
