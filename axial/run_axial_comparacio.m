%RUN_AXIAL_COMPARACIO  Equacio reduida vs completa (amb conduccio axial).
%   Cas de referencia (casting_params) i v = 0,02 / 0,01 / 0,005 m/s amb
%   zend = 120 v i la malla per defecte (Nr = 100, Nz = 1200), com a run_sensibilitat.m.
%   Esquema principal en z: Euler implicit (el del document; monoton i robust).
%   Comprovacio: BDF2 (difusio numerica O(dz^2)) a v = 0,05 i 0,02 m/s. A v <= 0,01
%   el Newton 2D amb BDF2 no convergeix (el tancament del pou a l'eix fa un salt
%   gairebe discontinu en z i BDF2 no es monoton); vegeu INFORME_axial.md.
%   Nomes son significatives les DIFERENCIES complet - reduit a la mateixa malla.
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(here);  addpath(fullfile(here,'..','matlab'));
logf = fullfile(here,'sortida_comparacio.txt');  if exist(logf,'file'), delete(logf); end;  diary(logf);
vz  = [0.05 0.02 0.01 0.005];
sch = {'be','bdf2'};
vsch = {vz, [0.05 0.02]};
C = cell(numel(vz), numel(sch));
for s = 1:numel(sch)
    for m = 1:numel(vz)
        if ~ismember(vz(m), vsch{s}), continue; end
        P = casting_params();  P.v = vz(m);  P.zend = 120*vz(m);
        t0 = tic;
        [red, full] = axial_cas(P, sch{s});
        C{m,s} = axial_compara(red, full);
        C{m,s}.conv = red.conv && full.conv;  C{m,s}.time = toc(t0);
        fprintf('  [%s] v = %.3f m/s fet en %.0f s (convergit: %d)\n', sch{s}, vz(m), C{m,s}.time, C{m,s}.conv);
    end
end
save(fullfile(here,'resultats_comparacio.mat'), 'C', 'vz', 'sch');

for s = 1:numel(sch)
    fprintf('\n=== Esquema en z: %s  (Nr = 100, Nz = 1200, zend = 120 v, arrodoniment 0,05 K) ===\n', upper(sch{s}));
    fprintf(' v[m/s] zend[m]  Pe_L   Pe_R | crosta red/comp [mm]  (dif %%) | z_S red/comp [m]   (dif mm) | Q_mot red/comp [kW]   (dif %%)\n');
    for m = 1:numel(vz)
        c = C{m,s};  if isempty(c), continue; end
        fprintf(' %5.3f  %5.2f  %6.0f  %5.1f | %7.3f / %7.3f (%+6.2f) | %6.4f / %6.4f (%+6.1f) | %7.2f / %7.2f (%+6.2f)\n', ...
            vz(m), 120*vz(m), c.PeL, c.PeR, c.r0.shell, c.r1.shell, (c.r1.shell/c.r0.shell-1)*100, ...
            c.r0.zS, c.r1.zS, (c.r1.zS-c.r0.zS)*1e3, c.r0.Qmot, c.r1.Qmot, (c.r1.Qmot/c.r0.Qmot-1)*100);
    end
    fprintf('\n v[m/s] | max|dT| [K] signe (eta, z [m])  | despl. isoterma eq. [mm] | max|dT| a z<=Lmot [K] (eta, z [m])\n');
    for m = 1:numel(vz)
        c = C{m,s};  if isempty(c), continue; end
        fprintf(' %5.3f  | %8.2f  %+2d  (%4.2f, %6.4f) | %8.3f                 | %8.2f  (%4.2f, %6.4f)\n', ...
            vz(m), c.dTmax, c.dTsign, c.eta, c.z, c.dfront, c.dTmold, c.etamold, c.zmold);
    end
end
fprintf('\nNotes: crosta a f_s = 1/2 a z = Lmot (NaN si zend < Lmot); Q_mot integrat a [0, min(Lmot,zend)];\n');
fprintf('       z_S interpolat linealment a l''eix (NaN si l''eix no solidifica abans de zend);\n');
fprintf('       Pe amb alpha = ks/(rs cp) del solid; "despl. isoterma" = max|dT| / |grad T| (camp reduit).\n');
diary off;
