%RUN_REFERENCIA  Cas de referencia: mapa T(r,z), pou liquid, R(z), air gap i fluxos.
%   Valors esperats (implementacio Python, parametres de casting_params.m):
%   crosta(Lmot) = 3.879 mm | air gap(Lmot) = 0.164 mm | Q_motlle = 145.6 kW
%   z_L = 1.525 m | z_S = 1.58 m | R_final = 39.153 mm | error balanc = -1.23 %
clear; clc;
P = casting_params();
tic; out = casting_solver(P); fprintf('Temps de calcul: %.1f s\n', toc);
r = casting_post(out);
fprintf('Crosta a la sortida del motlle (f_s = 0.5): %.3f mm\n', r.shell);
fprintf('Air gap a la sortida del motlle           : %.3f mm\n', r.gap);
fprintf('Temperatura superficial a Lmot            : %.1f C\n', r.Tsurf);
fprintf('Calor extreta al motlle                   : %.1f kW\n', r.Qmot);
fprintf('Pou liquid: z_L = %.3f m (inici a l''eix), z_S = %.3f m (final)\n', r.zL, r.zS);
fprintf('Radi final = %.3f mm (R_min teoric = %.3f mm)\n', r.Rend, P.R0*sqrt(P.rl/P.rs)*1e3);
fprintf('Error del balanc global d''energia         : %+.2f %%\n', r.err);

[Z,Rm] = deal(repmat(out.z',P.Nr+1,1), out.eta*out.R'*1e3);
Ts = P.Tl - P.dTreg;
figure('Name','Mapa de temperatures','Position',[100 100 900 380]);
pcolor(Z,Rm,out.T); shading interp; colorbar; hold on;
contour(Z,Rm,out.T,[P.Tl P.Tl],'w-','LineWidth',1.6);
contour(Z,Rm,out.T,[Ts Ts],'k--','LineWidth',1.6);
plot([P.Lmot P.Lmot],[0 P.R0*1e3],'k:','LineWidth',1.2);
xlabel('z [m]'); ylabel('r [mm]'); title('T(r,z) [^\circC]; blanc: T_l, negre discontinu: T_s; punts: sortida del motlle');
saveas(gcf,'fig_mapa_T.png');

figure('Name','Radi, air gap i fluxos','Position',[100 100 900 700]);
subplot(2,2,1); plot(out.z,out.R*1e3,'LineWidth',1.5); grid on;
xlabel('z [m]'); ylabel('R(z) [mm]'); title('Radi de la barra');
subplot(2,2,2); plot(out.z,(P.R0-out.R)*1e3,'LineWidth',1.5); grid on;
xlabel('z [m]'); ylabel('R_a(z) [mm]'); title('Air gap (cota superior)');
subplot(2,2,3); plot(out.z,out.q/1e3,'LineWidth',1.5); grid on;
xlabel('z [m]'); ylabel('q_{ext} [kW/m^2]'); title('Flux de calor a la superficie');
subplot(2,2,4); plot(out.z,out.T(end,:),'LineWidth',1.5); hold on; plot(out.z,out.T(1,:),'--','LineWidth',1.5);
grid on; legend('superficie','eix','Location','northeast');
xlabel('z [m]'); ylabel('T [^\circC]'); title('Temperatura superficial i a l''eix');
saveas(gcf,'fig_radi_flux.png');
