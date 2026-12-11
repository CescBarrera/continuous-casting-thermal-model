%RUN_VERIFICACIO  Proves de verificacio V1, V2 i convergencia de malla (seccio 18).
%   Executa'l primer: si no coincideix amb els valors "esperats", hi ha un error
%   al codi i no te sentit seguir. Els valors esperats venen del implementacio en Python.
clear; clc;
fprintf('=== V1: conduccio pura vs serie de Bessel (annex C) ===\n');
n = 1:40;  lam = zeros(size(n));
for k = n, lam(k) = fzero(@(x) besselj(0,x), (k-0.25)*pi + [-0.4 0.4]); end
serie = @(e,Fo) sum(2./(lam.*besselj(1,lam)).*besselj(0,lam*e).*exp(-lam.^2*Fo));
Nzs = [200 400 800];  esp = [6.3e-3 3.2e-3 1.6e-3];
for m = 1:3
    P = casting_params();
    P.rs = P.rl;  P.ks = P.kl;  P.Lf = 0;  P.Tw = 300;  P.hbig = 1e9;
    al = P.kl/(P.rl*P.cp);  Foend = 0.4;
    P.zend = Foend*P.R0^2*P.v/al;  P.Nz = Nzs(m);
    out = casting_solver(P);  err = 0;
    for Fo = [0.05 0.1 0.2 0.4]
        [~,j] = min(abs(out.z - Fo*P.R0^2*P.v/al));
        Foj = al*out.z(j)/(P.R0^2*P.v);
        th = (out.T(:,j)-P.Tw)/(P.T0-P.Tw);
        ex = arrayfun(@(e) serie(e,Foj), out.eta);
        err = max(err, max(abs(th-ex)));
    end
    fprintf('  Nz = %4d   error maxim = %.2e   (esperat ~ %.1e; ha de dividir-se per 2 en doblar Nz)\n', Nzs(m), err, esp(m));
end

fprintf('\n=== V2: crosta tipus Stefan vs solucio de Neumann (annex C) ===\n');
mal = [1000 100; 2000 200; 4000 400];
espv = [2.6 3.4 2.4; 2.3 0.6 0.5; 0.4 0.2 0.2];
for m = 1:3
    P = casting_params();
    P.rs = P.rl;  P.ks = P.kl;  P.R0 = 1.0;  P.T0 = P.Tl;  P.dTreg = 1.0;
    P.Tw = P.Tl - 100;  P.hbig = 1e9;
    P.Nr = mal(m,1);  P.Nz = mal(m,2);  P.zend = 10*P.v;
    al = P.ks/(P.rs*P.cp);  Tm = P.Tl - P.dTreg/2;
    Ste = P.cp*(Tm-P.Tw)/P.Lf;
    lamN = fzero(@(l) l*exp(l^2)*erf(l) - Ste/sqrt(pi), [1e-6 3]);
    out = casting_solver(P);
    fprintf('  Nr = %4d, Nz = %3d  (Ste = %.3f, lambda = %.4f)\n', P.Nr, P.Nz, Ste, lamN);
    kk = 0;
    for t = [2.5 5 10]
        kk = kk + 1;
        [~,j] = min(abs(out.z/P.v - t));  T = out.T(:,j);
        idx = find(T >= Tm, 1, 'last');  i2 = idx;  i1 = idx + 1;
        s  = (1 - (out.eta(i2) + (T(i2)-Tm)/(T(i2)-T(i1))*(out.eta(i1)-out.eta(i2))))*P.R0;
        ex = 2*lamN*sqrt(al*out.z(j)/P.v);
        fprintf('     t = %5.2f s   s_num = %7.3f mm   s_Neumann = %7.3f mm   error = %+.2f %%   (esperat ~ +%.1f %%)\n', ...
                out.z(j)/P.v, s*1e3, ex*1e3, (s/ex-1)*100, espv(m,kk));
    end
end

fprintf('\n=== Convergencia de malla (cas de referencia) ===\n');
fprintf('  esperat: crosta 3.871 / 3.879 / 3.880 mm ; Q_motlle 145.2 / 145.6 / 145.8 kW ; z_S = 1.58 m\n');
for mm = [50 600; 100 1200; 200 2400]'
    P = casting_params();  P.Nr = mm(1);  P.Nz = mm(2);
    r = casting_post(casting_solver(P));
    fprintf('  Nr = %3d, Nz = %4d : crosta = %.3f mm   Q_motlle = %.1f kW   z_S = %.2f m   error balanc = %+.2f %%\n', ...
            mm(1), mm(2), r.shell, r.Qmot, r.zS, r.err);
end
