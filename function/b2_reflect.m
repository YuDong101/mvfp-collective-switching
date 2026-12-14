function x=b2_reflect(x,L)
% Triangular folding: exact reflection for arbitrarily many overshoots.
y=mod(x+L,4*L);x=L-abs(y-2*L);
end
