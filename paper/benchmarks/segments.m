function r=segments(cmd,X,Y)
% Collects the segments that LEVEL draws (level_special.m replaces plot by a call of this function).
persistent S n
switch cmd
  case 'reset', S=zeros(1e6,4); n=0;
  case 'add', for i=1:numel(X)-1, n=n+1; S(n,:)=[X(i) Y(i) X(i+1) Y(i+1)]; end
  case 'get', r=S(1:n,:);
end
end
