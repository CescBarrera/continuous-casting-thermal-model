%RUN_SENSIBILITAT  Estudi de parametres: finestra de v_z, model de l'air gap i h_c, esprais.
%   Valors esperats (implementacio Python; crosta a f_s=0.5, Q_motlle en kW, z_S en m):
%     v_z = 30/40/50/65/80 mm/s : crosta 6.03/4.70/3.88/3.08/2.56 mm ; z_S 1.24/1.41/1.58/1.85/2.11
%     h_c = 500/2000/10000      : crosta 1.61/3.88/4.64 mm ; Q_motlle 96.4/145.6/161.1
%     sense air gap (contacte)  : crosta 14.70 mm ; Q_motlle 354.6
%     Nozaki A = 500/1000/1500  : z_S 2.02/1.58/1.42
clear; clc;
% --- 1) velocitat d'extraccio (finestra de breakout)
vz = [0.03 0.04 0.05 0.065 0.08];  S1 = zeros(numel(vz),3);
for m = 1:numel(vz)
    P = casting_params();  P.v = vz(m);  P.zend = 120*vz(m);          % mateix nombre de passos
    r = casting_post(casting_solver(P));  S1(m,:) = [r.shell r.zS r.Qmot];
end
fprintf('\n v_z [mm/s]   crosta(Lmot) [mm]   z_S [m]   Q_motlle [kW]\n');
fprintf(' %8.0f   %14.2f   %9.2f   %10.1f\n', [vz*1e3; S1']);
% --- 2) conductancia de contacte i model de l'air gap
hc = [500 2000 10000];  S2 = zeros(numel(hc)+1,2);
for m = 1:numel(hc)
    P = casting_params();  P.hc = hc(m);
    r = casting_post(casting_solver(P));  S2(m,:) = [r.shell r.Qmot];
end
P = casting_params();  P.gap = 'contact';
r = casting_post(casting_solver(P));  S2(end,:) = [r.shell r.Qmot];
fprintf('\n model                crosta(Lmot) [mm]   Q_motlle [kW]\n');
nom = {'h_c = 500','h_c = 2000 (ref.)','h_c = 10000','sense air gap'};
for m = 1:4, fprintf(' %-18s %12.2f   %14.1f\n', nom{m}, S2(m,1), S2(m,2)); end
% --- 3) esprais (nomes afecten el final del pou)
Av = [500 1000 1500];  S3 = zeros(size(Av));
for m = 1:numel(Av)
    P = casting_params();  P.A = Av(m);  r = casting_post(casting_solver(P));  S3(m) = r.zS;
end
fprintf('\n Nozaki A    z_S [m]\n'); fprintf(' %8.0f   %6.2f\n', [Av; S3]);

figure('Position',[100 100 900 350]);
subplot(1,2,1); plot(vz*1e3,S1(:,1),'o-','LineWidth',1.5); grid on;
xlabel('v_z [mm/s]'); ylabel('crosta a la sortida del motlle [mm]'); title('Finestra de velocitat');
subplot(1,2,2); bar(S2(:,1)); set(gca,'XTickLabel',nom); grid on;
ylabel('crosta a la sortida del motlle [mm]'); title('Sensibilitat al model de contacte / air gap');
saveas(gcf,'fig_sensibilitat.png');
save('resultats_sensibilitat.mat','vz','S1','hc','S2','Av','S3');
