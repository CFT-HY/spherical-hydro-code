function getAllKappa(git_root)
%
%
% Plot kappa, vw, vmax for prace runs
% Save data in a file
%

% Assumes executed in
% git_root/spherical-hydro-code/run/dimensionless/prace/
%
% and that prace reults dir is in
% git_root/prace-results/
%

if ~exist('git_root','var')
    git_root = '../../../../';
end

dt = 0.125; % default
interval = 100;
timestep = 20:20:800;

% Values for prace campaign
etatilde_weak = [0.19, 0.35, 0.51, 0.59, 0.93,0.51, 0.59, 0.93,]; 
v_weak = [0.92, 0.80, 0.68, 0.56, 0.44,0.68, 0.56, 0.44];
dx_weak = [2,2,2,1,2,2,1,2];
Nb_weak = [84,84,84,11,84,5376,5376,5376];
dt_weak = interval*[dt,dt,dt,0.1,dt,dt,0.1,dt];

params_weak = [etatilde_weak;v_weak;dx_weak;dt_weak];

etatilde_int = [0.17, 0.40,0.62];
v_int = [0.92,0.68,0.44];
Nb_int = [84,11,84];
dx_int = [2,1,2];
dt_int = interval*[dt,0.2,dt];

params_int = [etatilde_int;v_int;dx_int;dt_int];

file_pattern = 'data-extracted.%.5d.txt';
path_pattern_weak = 'weak/results-weak-scaled_etatilde%.2f_v%.2f_dx%g/';
path_pattern_int = 'intermediate/results-intermediate-scaled_etatilde%.2f_v%.2f_dx%g/';

% save_file_pattern_weak = 'weak/Ubarfs-xiw-vmax_etatilde%.2f_v%.2f_dx%g.txt';
% save_file_pattern_int = 'intermediate/Ubarfs-xiw-vmax_etatilde%.2f_v%.2f_dx%g.txt';
save_file_path_weak = [git_root 'prace-results/original_data/L4200-new-%.2f-Nb-%.2d-dx%g'];
save_file_path_int = [git_root 'prace-results/original_data/L4200-new-intermediate-%.2f-Nb-%.2d-dx%g'];
save_file = '/Ubarfs-xiw-vmax.txt';

% Gets weak intermediate (for Prace runs)
[~,alphaPlus] = getAlphas('prace');

figure(1)
doIt(etatilde_weak,v_weak,dx_weak,Nb_weak,dt_weak,path_pattern_weak,save_file_path_weak) 

figure(2)
doIt(etatilde_int,v_int,dx_int,Nb_int,dt_int,path_pattern_int,save_file_path_int) 


function doIt(etatilde,v,dx,Nb,dt,path_pattern,save_file_path)

    if length(strfind(path_pattern,'intermediate')) > 0
        type = 'intermediate';
        a_index=2;
    elseif length(strfind(path_pattern,'weak')) > 0
        type = 'weak';
        a_index=1;
    end
        
    n_runs = length(etatilde);

    params = [etatilde;v;dx;dt];

    kA = zeros(length(timestep),(n_runs));
    kAEsp = zeros(length(timestep),(n_runs));
    xiw = zeros(length(timestep),(n_runs));
    vmax = zeros(length(timestep),(n_runs));
    Ubarf = zeros(length(timestep),(n_runs));
    UbarfEsp = zeros(length(timestep),(n_runs));

    xiw_max=zeros(1,length(n_runs));
    xiw_t7k=zeros(1,length(n_runs));

    

    for n = 1:n_runs
        t = timestep*dt(n);
        [kA(:,n),xiw(:,n),vmax(:,n)] = getNumericalKappa(file_pattern,params(:,n)',timestep,path_pattern);

        kAEsp(:,n) = kappa(xiw(:,n),alphaPlus(a_index))*alphaPlus(a_index)/(1+alphaPlus(a_index));
        Ubarf(:,n) = sqrt((3/4)*kA(:,n));
        UbarfEsp(:,n) = sqrt((3/4)*kAEsp(:,n));

        subplot(3,1,1)
        if (n>1), hold on; end
        plot(t,Ubarf(:,n),t,UbarfEsp(:,n),'k--'), hold off

%         xiw_max(n) = max(xiw(end-10:end,n)); % cludge, bu might be good enough
        xiw_max(n) = max(xiw(10:end-10,n)); % cludge, bu might be good enough
        nxiw_max = max(find(xiw(:,n)==xiw_max(n)));

        t7k = min(abs(t - 7000));
        nt7k = max(find(abs(t - 7000) == t7k));
        xiw_t7k(n) = max(xiw(nt7k,n)); 
        
%         disp(['nt7k: ' num2str(nt7k) ' ' num2str(t(nt7k)) ' ' num2str(t(nt7k-1))])
        
    %     disp(['Etatilde ' num2str(etatilde(n)) ' ' num2str(xiw_max(n)) ' ' num2str(Ubarf(nxiw_max,n)) ' & ' num2str(UbarfEsp(nxiw_max,n)) ])
%         disp([type ' ' num2str(etatilde(n)) ' ' num2str(Nb(n)) ' ' num2str(xiw_max(n)) ' Ubarf, Ubarf_Esp ' num2str(Ubarf(nxiw_max,n)) '  ' num2str(UbarfEsp(nxiw_max,n))])
        disp([type ' ' num2str(etatilde(n)) ' ' num2str(Nb(n)) ' ' num2str(xiw_t7k(n)) ' ' num2str(xiw_max(n)) ' Ubarf, Ubarf_Esp ' num2str(Ubarf(nt7k,n)) '  ' num2str(UbarfEsp(nt7k,n))])

        subplot(3,1,2)
        if (n>1), hold on; end
        plot(t,xiw(:,n)), hold off

        subplot(3,1,3)
        if (n>1), hold on; end
        plot(t,vmax(:,n)), hold off

        if strcmp(type,'weak') % correct anomalous filenames
            if (Nb(n)==5376 && etatilde(n)==0.51)
                save_file_path_corrected = [save_file_path '-rerun'];
            else
                save_file_path_corrected = save_file_path;
            end
            if (Nb(n)==5376 && etatilde(n)==0.59)
                   dx(n) = 2;
            end
        end

        if strcmp(type,'intermediate') % correct anomalous filenames
            if (etatilde(n)==0.62)
                save_file_path_corrected = [save_file_path '-rerun'];
            else
                save_file_path_corrected = save_file_path;
            end
        end
        
        leg_text{n} = num2str(v_weak(n));
            
        save_file_full_path = sprintf([save_file_path_corrected save_file],[etatilde(n),Nb(n),dx(n)]);
%         disp(save_file_full_path)
         M = [t',Ubarf(:,n),UbarfEsp(:,n),xiw(:,n),vmax(:,n)];
          save(save_file_full_path,'M','-ascii')

    end

    subplot(3,1,2)

    legend(leg_text)
    
end

end