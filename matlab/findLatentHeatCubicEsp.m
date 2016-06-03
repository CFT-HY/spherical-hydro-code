function L = findLatentHeatCubicEsp(T,p)
%
% l = findLatentHeatCubicEsp(T,p) - Latent Heat in a cubic potential V = 
% (1/2)*gamma*(T^2 - T_0^2)phi^2 - (1/3)*delta*T*phi^3 + (1/4)*lambda*phi^4
%
% Espinosa et al 2010 definition
% L = -V + (1/4)T(dV/dT)|_phiAtMin

if numel(p(1,:)) ~= 4
    error('findLatentHeatCubicEsp: error: incorrect number of parameters')
end

% szT = size(T);
% szp = size(p);
% 
% if (szp(1) == 1) && (szT(1) > 1) 
%     p = ones(szT)*p;
% end

T0 = p(:,1);
gamma = p(:,2);
delta = p(:,3);
lambda = p(:,4);

phiPlus = findPhiAtMinCubic(T,p);

L = -0.25*(gamma.*(T.^2 -2*T0.^2).*phiPlus.^2 - delta.*T.*phiPlus.^3 + lambda.*phiPlus.^4);