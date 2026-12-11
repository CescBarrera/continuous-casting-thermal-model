%RUN_AXIAL_VERIFICACIO  Verificacio del solucionador complet (axial_solver.m).
%   1) Prova analitica (mode de Bessel) de l'equacio completa vs la reduida.
%   2) El solucionador 2D amb axial = 0 i Euler implicit reprodueix casting_solver.
%   3) Convergencia de malla (Nr, Nz) del solucionador complet al cas de referencia.
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(here);  addpath(fullfile(here,'..','matlab'));
logf = fullfile(here,'sortida_verificacio.txt');  if exist(logf,'file'), delete(logf); end;  diary(logf);

%% 1) Prova analitica
fprintf('=== 1) Prova analitica: T = Tw + A J0(lambda eta) exp(-mu z) ===\n');
lam = fzero(@(x) besselj(0,x), 2.4);
k = 330; rho = 8350; c = 500; v = 0.05; R0 = 0.04;
mu0 = k*lam^2/(rho*c*v*R0^2);
mu  = (-rho*c*v + sqrt((rho*c*v)^2 + 4*k^2*lam^2/R0^2))/(2*k);
fprintf('  analitic: mu0 (reduida) = %.5f 1/m, mu (completa) = %.5f 1/m\n', mu0, mu);
fprintf('            mu - mu0 = %+.5f 1/m (%+.3f %%)\n\n', mu-mu0, (mu/mu0-1)*100);
Pa = casting_params();
Pa.rl = rho; Pa.rs = rho; Pa.kl = k; Pa.ks = k; Pa.cp = c; Pa.Lf = 0;
Pa.v = v; Pa.R0 = R0; Pa.hbig = 1e10; Pa.Tw = 25; Pa.zend = 0.4;
Amp = 100;  zfit = [0.10 0.35];
fit = @(o) -polyfit(o.z(o.z>=zfit(1) & o.z<=zfit(2)), ...
               log(o.T(1,o.z>=zfit(1) & o.z<=zfit(2)) - Pa.Tw)', 1) * [1;0];
fprintf('  scheme  Nr    Nz   dz[mm]  mu_red     mu_comp    dmu_num    dmu_exact  err(dmu)\n');
cas = {'be',100,[100 200 400 800 1600]; 'bdf2',100,[100 200 400 800 1600]; ...
       'bdf2',[50 200],800; 'be',[50 200],1600};
for cc = 1:size(cas,1)
    for Nr = cas{cc,2}
        for Nz = cas{cc,3}
            P = Pa;  P.Nr = Nr;  P.Nz = Nz;
            eta = (0:Nr)'/Nr;  Tin = P.Tw + Amp*besselj(0,lam*eta);
            Tg = repmat(Tin,1,Nz+1);  R = R0*ones(Nz+1,1);
            o0 = axial_solver(P,R,Tg,struct('axial',0,'scheme',cas{cc,1},'Tin',Tin));
            o1 = axial_solver(P,R,o0.T,struct('axial',1,'scheme',cas{cc,1},'Tin',Tin));
            m0 = fit(o0);  m1 = fit(o1);  dm = m1 - m0;
            fprintf('  %-5s %4d %5d  %6.3f  %.5f   %.5f   %+.5f   %+.5f   %+6.2f %%\n', ...
                cas{cc,1}, Nr, Nz, P.zend/Nz*1e3, m0, m1, dm, mu-mu0, (dm/(mu-mu0)-1)*100);
        end
    end
end

%% 2) Coherencia amb casting_solver i efecte de l'arrodoniment dels colzes
fprintf('\n=== 2) Cas de referencia: coherencia amb casting_solver ===\n');
P = casting_params();  ofs = casting_solver(P);  rf = axial_post(ofs);
o = axial_solver(P, ofs.R, ofs.T, struct('axial',0,'scheme','be'));
fprintf('  axial_solver (axial = 0, Euler implicit, sense arrodonir) vs casting_solver: max|dT| = %.1e K\n', ...
        max(abs(o.T(:)-ofs.T(:))));
fprintf('  casting_solver: crosta %.4f mm, z_S %.4f m, Q_motlle %.3f kW\n', rf.shell, rf.zS, rf.Qmot);
fprintf('  Arrodoniment dels colzes de f_l (delta) -- reduit i complet, BDF2, Nr = 100, Nz = 1200:\n');
fprintf('   delta[K] | crosta red [mm]  dif.comp-red | z_S red [m]  dif [mm] | Q_mot red [kW]  dif [kW] | max|dT| [K] | max|T_red - T_ref| [K]\n');
for sm = [0.02 0.05 0.1]
    P = casting_params();  P.smooth = sm;
    [red, full] = axial_cas(P, 'bdf2');  c = axial_compara(red, full);
    fprintf('   %5.2f   |  %8.4f   %+8.4f     |  %7.4f  %+7.2f   |  %8.3f   %+7.3f    | %8.2f    | %6.3f\n', sm, ...
        c.r0.shell, c.r1.shell-c.r0.shell, c.r0.zS, (c.r1.zS-c.r0.zS)*1e3, c.r0.Qmot, c.r1.Qmot-c.r0.Qmot, ...
        c.dTmax, max(abs(red.T(:)-ofs.T(:))));
end

%% 3) Convergencia de malla del solucionador complet (cas de referencia)
fprintf('\n=== 3) Convergencia de malla (cas de referencia, delta = 0,05 K) ===\n');
mal = [50 600; 100 1200; 200 2400; 100 2400; 100 4800];
for s = {'bdf2','be'}
    fprintf('  Esquema %s\n', upper(s{1}));
    fprintf('   Nr    Nz  | crosta comp [mm] dif  | z_S comp [m]  dif [mm] | Q_mot comp [kW]  dif [kW] | max|dT| [K] (eta, z [m])   despl. eq. [mm] | max|dT| motlle [K]\n');
    for m = 1:size(mal,1)
        if strcmp(s{1},'be') && m > 3, continue; end
        P = casting_params();  P.Nr = mal(m,1);  P.Nz = mal(m,2);
        [red, full] = axial_cas(P, s{1});  c = axial_compara(red, full);
        fprintf('  %4d %5d  |  %7.4f  %+8.4f  |  %7.4f  %+7.2f   |  %8.3f  %+7.3f     |  %6.2f (%4.2f, %6.4f)   %6.3f      |  %6.3f\n', ...
            mal(m,1), mal(m,2), c.r1.shell, c.r1.shell-c.r0.shell, c.r1.zS, (c.r1.zS-c.r0.zS)*1e3, ...
            c.r1.Qmot, c.r1.Qmot-c.r0.Qmot, c.dTmax, c.eta, c.z, c.dfront, c.dTmold);
    end
end
diary off;
