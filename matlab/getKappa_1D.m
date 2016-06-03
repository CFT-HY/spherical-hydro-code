function [kk,xiw,vmax] = getKappa_1D(file,t,fig)
%
% kk = getKappa_1D(file,t,h)
%


if exist(file,'file')
%     disp(['Loading file ' file])
    data = load(file);
    
    sd = size(data);
%     disp(['data file size: ' num2str(sd)])
    
    switch sd(2)
        
        case 3 
        xi = data(:,1);
        v = data(:,2);
        phi = data(:,3);
        case 4 
        xi = data(:,1)/t;
        v = data(:,2);
        phi = data(:,3);
        T = data(:,4);
        case 5
        xi = data(:,1)/t;
        v = data(:,4);
        phi = data(:,5);
        otherwise
            error('getKappa_1D: data file format not recognised')
    end
    
    L = max(xi);
    N = length(xi);
    dphi=zeros(size(xi));
    dphi(2:end) = diff(phi)./diff(xi);
    mindphi = min(dphi); % maximum abs gradient
    xiw = xi((dphi==mindphi)); % wall velocity from position of max scalar grad
    vmax = max(v);
    
    kk = (3*(4/3)/xiw^3)*trapz(xi,v.^2.*xi.^2);
    
%     disp(['size kk: ' num2str(size(kk))])
    
    if exist('fig','var')
        figure(fig)
        subplot(2,1,1)
        plot(xi,phi),axis([0.0 0.8 0 max(phi)*1.2])
        xlabel('R/t')
        ylabel('\phi')
        subplot(2,1,2)
        plot(xi,v),axis([0.0 0.8 0 max(v)*1.2])
        xlabel('R/t')
        ylabel('v_r')
    end
        
else
    
    error(['Error: file ' file ' not found.'])

end
