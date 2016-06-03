function [alphaT,alphaEsp] = getAlphasPrace(project)
%
% Uses: findAlphaCubic, findAlphaPlusCubic
%

if ~exist('project','var') || strcmp(project,'old')
    nTypes = 3;
    project = 'old';
elseif strcmp(project,'prace')
        nTypes = 2;
else
    error('getAlphas: argument not recognised (blank, old or prace)')
end

alphaT = zeros(1,nTypes);
alphaEsp = zeros(1,nTypes);

% Original parameters
T0 = 1/sqrt(2);gamma=1/18;delta=sqrt(10)/72;lambda=10/648;

if strcmp(project,'prace')
    g = 106.75;
    grat = 106.75/34.25; % ratio d.o.f.
    kari = 2/sqrt(grat);
else
    g = 34.25;
    grat = 1;
    kari = 1;
end

n = 1;
% Weak transition
pweak = [T0,gamma*grat*kari^2,delta*grat*kari^3,lambda*grat*kari^4];
%findLatentHeatCubic(0.86,pweak)
alphaT(n)=findAlphaCubic(0.86,pweak,g);
alphaEsp(n)=findAlphaEspCubic(0.86,pweak,g);
n = n+1;

if strcmp(project,'old')
    % Weak scaled transition
    pweaksc = [T0,4*gamma,8*delta,16*lambda];
    %findLatentHeatCubic(0.86,pweaksc)
    alphaT(n)=findAlphaCubic(0.86,pweaksc,g);
    alphaEsp(n)=findAlphaEspCubic(0.86,pweaksc,g);
    n = n+1;
end

% Intermediate transition
pinter = [T0,2*gamma*grat*kari^2,delta*grat*kari^3,0.5*lambda*grat*kari^4];
%findLatentHeatCubic(0.8,pinter)
alphaT(n)=findAlphaCubic(0.8,pinter,g);
alphaEsp(n)=findAlphaEspCubic(0.8,pinter,g);


end