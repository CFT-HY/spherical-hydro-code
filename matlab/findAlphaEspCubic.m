function alpha = findAlphaEspCubic(T,p,g)
%
% alpha = findAlphaPlusCubic(T,p,g) - Finds the ratio of the trace anomaly of a
%                                     thermal potential to thermal energy,
% using Espinosa et al 2010 definition Eq 20:
%
% alpha_+ = [(e-3p)_+/4 - (e-3p)_-/4]/a_+T_+^4
%
% a_+ = (pi^2/30)g_+
%
% Ignores difference between alpha_+ at infinity in front of wall and
% value just in front of wall

if ~exist('g','var')
    g = 34.25;
end

theta = findTraceAnomaly(T,p);

rho = (pi^2/30)*g*T.^4;

alpha = theta./rho;