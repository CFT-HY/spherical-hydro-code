function k = kappa(vw,alpha)
%
% function k = kappa(vw,alpha) - Efficiency coefficient, as given by 
%                                Espinosa et al 1004.4187 Appendix A
%


cs = 1/sqrt(3);
sqrtAl = sqrt(alpha);
% Jouguet velocity
vJ = (sqrt((2/3)*alpha + alpha.^2) + sqrt(1/3))./(1+alpha);
% vw << cs
kA = vw.^(1.2)*6.9*(alpha./(1.36 - 0.037*sqrtAl+alpha));
% vw = cs
kB = ones(size(vw))*(alpha.^0.4./(0.017+(0.997+alpha).^0.4));
% vw = vJ
kC = ones(size(vw))*(sqrtAl./(0.135+sqrt(0.98+alpha)));
% vw -> 1
kD = ones(size(vw))*(alpha./(0.73+0.083*sqrtAl+alpha));

vwM = vw*ones(size(alpha));
vJM = vJ*ones(size(alpha));


% Subsonic deflagrations
kLow = cs^2.2*kA.*kB./((cs^2.2-vwM.^2.2).*kB + cs^1.2*vwM.*kA);
% Supersonic detonations
kHigh = (vJM-1).^3.*(vJM./vwM).^2.5.*kC.*kD;
kHigh = kHigh./(((vJM - 1).^3 - (vwM-1).^3).*vJM.^2.5.*kC + (vwM-1).^3.*kD);
% In between (supersonic deflagration)
dk = -0.9*ones(size(vw))*log(sqrtAl./(1+sqrtAl));

k = kB + (vwM-cs).*dk + (kC-kB - (vJM-cs).*dk).*(vwM-cs).^3./(vJM-cs).^3;
%k = NaN*ones(size(kLow));
k(vwM < cs) = kLow(vwM < cs);
k(vwM >= vJM) = kHigh(vwM >= vJM);
