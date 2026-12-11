function r = casting_post(out)
%CASTING_POST  Indicadors d'enginyeria (seccio 19 del document).
%   r.shell  gruix de crosta a la sortida del motlle [mm], definit a f_s = 0.5
%            (T = Tl - dTreg/2). NO es defineix a T = Ts: depen massa de dTreg.
%   r.gap    air gap a la sortida del motlle [mm]
%   r.Qmot   calor extreta al motlle [kW]  (observable mesurable: cabal d'aigua * dT)
%   r.zL,r.zS  inici i final de la solidificacio a l'eix [m]
%   r.err    error del balanc global d'energia [%]
%   r.Tsurf  temperatura superficial a la sortida del motlle [C]
P = out.P;  N = P.Nr;  dz = P.zend/P.Nz;
jm = round(P.Lmot/dz) + 1;                       % index (1-based) de z = Lmot
Ts = P.Tl - P.dTreg;  Tc = P.Tl - P.dTreg/2;
T = out.T(:,jm);  R = out.R(jm);  eta = out.eta;
i = find(T <= Tc, 1);
if isempty(i), r.shell = 0; elseif i == 1, r.shell = R*1e3;
else
    e = eta(i-1) + (T(i-1)-Tc)/(T(i-1)-T(i))*(eta(i)-eta(i-1));
    r.shell = (1-e)*R*1e3;
end
r.gap   = (P.R0-R)*1e3;
r.Tsurf = T(end);
Qint = cumsum(out.q(2:end).*2*pi.*out.R(2:end))*dz;       % [W] acumulat
r.Qmot = Qint(jm-1)/1e3;
Tc0 = out.T(1,:);
r.zL = out.z(find(Tc0 <= P.Tl,1));
r.zS = out.z(find(Tc0 <= Ts,1));
E = zeros(P.Nz+1,1);
for j = 1:P.Nz+1
    [rho,~,h] = propsE(out.T(:,j),P);
    E(j) = 2*pi*P.v*out.R(j)^2*trapz(eta,rho.*h.*eta);
end
r.err = (E(1)-E(end)-Qint(end))/(E(1)-E(end))*100;
r.Rend = out.R(end)*1e3;
end

function [rho,k,h] = propsE(T,P)
Ts = P.Tl - P.dTreg;
fl  = min(max((T-Ts)/(P.Tl-Ts),0),1);
rho = fl*P.rl + (1-fl)*P.rs;  k = fl*P.kl + (1-fl)*P.ks;
h   = P.cp*(T-Ts) + P.rl*fl./rho*P.Lf;
end
