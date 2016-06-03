function [alpha1,alpha2] = findAlphaCubic(T,p,g)
%
% alpha = findAlpha(V,T,p) - Finds the ratio of the latent heat of a
%                                potential V to the thermal energy
%

if ~exist('g','var')
    g = 34.25;
end

[l1,l2] = findLatentHeatCubic(T,p);

rho = (pi^2/30)*g*T.^4;

alpha1 = l1./rho;
alpha2 = l2./rho;
