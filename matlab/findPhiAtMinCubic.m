function phiPlus = findPhiAtMinCubic(T,p)
%
% phiPlus = findPhiAtMin(T,p) - Finds the symmetry-breaking minimum of a
%                                cubic potential V =
% (1/2)*gamma*(T^2 - T_0^2)phi^2 - (1/3)*delta*T*phi^3 + (1/4)*lambda*phi^4
%
% Equation B2 in Kamionkowski, Kosowsky, Turner 1992

if numel(p(1,:)) ~= 4
    error('findTcCubic: error: incorrect number of parameters')
end

T0 = p(:,1);
gamma = p(:,2);
delta = p(:,3);
lambda = p(:,4);

% Scale formula by T^2 so it's defined at T = 0
xT2 = ((9*gamma.*lambda)./(2*delta.^2)).*(T.^2 - T0.^2);

phiPlus = (0.5*delta./lambda).*(T+sqrt(T.^2-(8*xT2/9)));
