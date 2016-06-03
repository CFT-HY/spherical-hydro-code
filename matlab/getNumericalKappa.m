function [kappaAlpha,xiw,vmax] = getNumericalKappa(file_spec,params,timestep,inPath)
%
% Script to generate numerical estimates of efficiency parameter kappa
% from 1D spherical hydro simulation
%
%  getKappa_1D - calculates fluid 1D fluid kinetc energy relative to energy
%                in new phase in bubble.  
%                Assumes w(outside) =(4/3)e(inside), which can be improved
%

% Looking for filenames like
% weak/results-weak-scaled_etatilde0.51_v0.68_dx2/data-extracted.00740.txt
% intermediate/sresults-intermediate-scaled_etatilde0.62_v0.44_dx2

% % Gets weak intermediate (for Prace runs)
% [alphaT,alphaEsp] = getAlphas('prace');

kappaAlpha = zeros(size(timestep));
% kappa1D = zeros(size(timestep));
% kappaEsp = zeros(size(timestep));
xiw = zeros(size(timestep));
vmax = zeros(size(timestep));

dt = params(4);

for n = 1:numel(timestep)
    nt = timestep(n);
    ppath = [sprintf(inPath,params(1:3)) sprintf(file_spec,nt)];
%     disp(ppath)
    t = nt*dt;
    [kappaAlpha(n),xiw(n),vmax(n)] = getKappa_1D(ppath,t);
%     kappaEsp(n) = kappa(xiw(n),alphaPlus(1));
end

% kappa1D = kappaAlpha/alphaPlus(1);
% Ubarf = sqrt((3/4)*kappaAlpha);
% UbarfEsp = sqrt((3/4)*kappaEsp*alphaPlus(1));

