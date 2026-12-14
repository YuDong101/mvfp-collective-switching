function P=b2_occupancy(x,rho,separators)
% Piecewise-linear density integral cut at separator. At a grid node this
% equals the original trapz(x(x<=s),rho(x<=s,:)), including half cut-node.
% It does NOT assign an entire nodal volume to the cut-node (an O(dx) shift).
x=x(:);assert(size(rho,1)==numel(x));P=zeros(numel(separators),size(rho,2));
for k=1:numel(separators)
 s=separators(k);if s<=x(1),continue;elseif s>=x(end),P(k,:)=trapz(x,rho,1);continue;end
 j=find(x<=s,1,'last');P(k,:)=trapz(x(1:j),rho(1:j,:),1);
 if s>x(j),h=s-x(j);v=rho(j,:)+(rho(j+1,:)-rho(j,:))*h/(x(j+1)-x(j));P(k,:)=P(k,:)+h*(rho(j,:)+v)/2;end
end
end
