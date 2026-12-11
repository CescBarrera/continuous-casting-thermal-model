function out = casting_solver(P)
%CASTING_SOLVER  Marxa en z del model de colada continua.
%   Esquema: volums finits en eta = r/R(z), Euler implicit en z, formulacio
%   entalpica, Newton amb jacobia tridiagonal (Thomas) i punt fix per a R(z).
%   Correspon a les seccions 14-16 del document.
%   Sortida: out.z, out.R, out.q (flux de contorn), out.T(i,j) (node radial i, pas j),
%            out.eta, out.P
N = P.Nr;  de = 1/N;
eta  = (0:N)'*de;
etaf = ((0:N-1)'+0.5)*de;            % eta_{i+1/2}, i = 0..N-1
dz = P.zend/P.Nz;
T = P.T0*ones(N+1,1);  R = P.R0;
out.z = zeros(P.Nz+1,1);  out.R = zeros(P.Nz+1,1);
out.q = nan(P.Nz+1,1);    out.T = zeros(N+1,P.Nz+1);
out.R(1) = R;  out.T(:,1) = T;
for j = 1:P.Nz
    z = j*dz;
    [T,R,q] = pas(P,T,R,dz,z,eta,etaf);
    out.z(j+1) = z;  out.R(j+1) = R;  out.q(j+1) = q;  out.T(:,j+1) = T;
end
out.eta = eta;  out.P = P;
end

% ---------------------------------------------------------------------
function [T,Rn,q] = pas(P,Told,Rold,dz,z,eta,etaf)
N = P.Nr;  de = 1/N;
[~,~,hold,~] = props(Told,P);
VN = de/2*(1-de/4);
Rn = Rold;  T = Told;
for fp = 1:30                                   % punt fix per a R
    a = -eta*(Rn-Rold)/(dz*Rn);                 % terme de deriva (eta mobil)
    for it = 1:60                               % Newton
        [F,rho,Cs,kb,~,dq] = resid(P,T,hold,Rn,a,dz,z,eta,etaf,VN);
        ii  = (2:N)';
        cpl = etaf(ii).*kb(ii)./(eta(ii)*de^2);
        cml = etaf(ii-1).*kb(ii-1)./(eta(ii)*de^2);
        dg  = rho*P.v.*Cs.*(1/dz + a/de);
        lo  = zeros(N+1,1);  up = zeros(N+1,1);
        dg(ii) = dg(ii) + (cpl+cml)/Rn^2;
        lo(ii) = -cml/Rn^2 - rho(ii)*P.v.*a(ii).*Cs(ii-1)/de;
        up(ii) = -cpl/Rn^2;
        c0 = 4*kb(1)/(Rn^2*de^2);
        dg(1) = rho(1)*P.v*Cs(1)/dz + c0;   up(1) = -c0;
        cN = etaf(N)*kb(N)/de;
        dg(N+1) = dg(N+1) + (Rn*dq + cN)/(Rn^2*VN);
        lo(N+1) = -cN/(Rn^2*VN) - rho(N+1)*P.v*a(N+1)*Cs(N)/de;
        dlt = thomas(lo,dg,up,-F);
        w = 1;  n0 = max(abs(F));                % cerca lineal
        for ls = 1:8
            Tt = T + w*dlt;
            F2 = resid(P,Tt,hold,Rn,a,dz,z,eta,etaf,VN);
            if max(abs(F2)) < n0 || n0 < 1e-3, break; end
            w = w/2;
        end
        T = Tt;
        if max(abs(w*dlt)) < 1e-7, break; end
    end
    rho = props(T,P);
    rb = de*sum(rho(1:N).*eta(1:N) + rho(2:N+1).*eta(2:N+1));   % rho mitjana (trapezi)
    Rnew = P.R0*sqrt(P.rl/rb);                  % conservacio de la massa
    if abs(Rnew-Rn)/P.R0 < 1e-10, Rn = Rnew; break; end
    if fp > 6, Rn = 0.5*Rn + 0.5*Rnew; else, Rn = Rnew; end
end
[q,~] = qext(P,T(end),Rn,z);
end

% ---------------------------------------------------------------------
function [F,rho,Cs,kb,q,dq] = resid(P,T,hold,Rn,a,dz,z,eta,etaf,VN)
N = P.Nr;  de = 1/N;
[rho,k,h,Cs] = props(T,P);
kb = 0.5*(k(2:end)+k(1:end-1));                 % k_{i+1/2}, i = 0..N-1
[q,dq] = qext(P,T(end),Rn,z);
ii  = (2:N)';
cpl = etaf(ii).*kb(ii)./(eta(ii)*de^2);
cml = etaf(ii-1).*kb(ii-1)./(eta(ii)*de^2);
D = zeros(N+1,1);
D(ii)  = (cpl.*(T(ii+1)-T(ii)) - cml.*(T(ii)-T(ii-1)))/Rn^2;
D(1)   = 4*kb(1)*(T(2)-T(1))/(Rn^2*de^2);
D(N+1) = (-Rn*q - etaf(N)*kb(N)*(T(N+1)-T(N))/de)/(Rn^2*VN);
adv = zeros(N+1,1);
adv(2:N+1) = a(2:N+1).*(h(2:N+1)-h(1:N))/de;    % upwind
F = rho*P.v.*((h-hold)/dz + adv) - D;
end

% ---------------------------------------------------------------------
function [rho,k,h,Cs] = props(T,P)
Ts = P.Tl - P.dTreg;
fl  = min(max((T-Ts)/(P.Tl-Ts),0),1);
rho = fl*P.rl + (1-fl)*P.rs;
k   = fl*P.kl + (1-fl)*P.ks;
gl  = P.rl*fl./rho;                              % fraccio massica de liquid
h   = P.cp*(T-Ts) + gl*P.Lf;                     % entalpia (ref. h(Ts)=0)
mush = (T > Ts) & (T < P.Tl);
dgl = zeros(size(T));
dgl(mush) = P.rl*P.rs./(rho(mush).^2*(P.Tl-Ts));
Cs  = P.cp + P.Lf*dgl;                           % capacitat equivalent C_p*
end

% ---------------------------------------------------------------------
function [q,dq] = qext(P,T,R,z)
sig = 5.670e-8;  TK = T + 273.15;
if ~isempty(P.hbig)                              % mode de prova (T superficial fixa)
    q = P.hbig*(T-P.Tw);  dq = P.hbig;  return
end
if strcmp(P.gap,'contact'), Rg = P.R0; else, Rg = R; end
if z <= P.Lmot                                   % zona 1: air gap + radiacio
    Rl = max(log(P.R0/Rg),1e-12);
    hg = 1/(1/P.hc + Rg*Rl/P.ka);
    Xi = 1/P.ecu + (1-P.emot)/P.emot*Rg/P.R0;
    TmK = P.Tmot + 273.15;
    q  = hg*(T-P.Tmot) + sig*(TK^4-TmK^4)/Xi;
    dq = hg + 4*sig*TK^3/Xi;
else                                             % zona 2: esprai + radiacio + natural
    if z <= P.Lmot + P.Lspr, Wz = P.W; else, Wz = 0; end
    if Wz > 0, hs = P.A*Wz^P.n*(1-P.B*P.Tw); else, hs = 0; end
    q  = hs*(T-P.Tw) + P.ecu*sig*(TK^4-(P.Tamb+273.15)^4) + P.hnat*(T-P.Tamb);
    dq = hs + 4*P.ecu*sig*TK^3 + P.hnat;
end
end

% ---------------------------------------------------------------------
function x = thomas(a,b,c,d)
% Algorisme de Thomas (annex D): a = subdiagonal, b = diagonal, c = superdiagonal
n = numel(d);  cp = zeros(n,1);  dp = zeros(n,1);
cp(1) = c(1)/b(1);  dp(1) = d(1)/b(1);
for i = 2:n
    m = b(i) - a(i)*cp(i-1);
    cp(i) = c(i)/m;  dp(i) = (d(i)-a(i)*dp(i-1))/m;
end
x = zeros(n,1);  x(n) = dp(n);
for i = n-1:-1:1
    x(i) = dp(i) - cp(i)*x(i+1);
end
end
