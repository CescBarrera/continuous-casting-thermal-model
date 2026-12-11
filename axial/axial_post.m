function r = axial_post(out)
%AXIAL_POST  Indicadors per comparar reduit i complet (mateixes definicions que
%   casting_post.m), pero robust quan zend < Lmot i amb z_S interpolat linealment
%   (cal resolucio per sota de dz per veure diferencies petites).
%   r.shell  crosta a f_s = 1/2 a z = Lmot [mm] (NaN si Lmot > zend)
%   r.zS     final de la solidificacio a l'eix [m] (interpolat; NaN si no s'assoleix)
%   r.Qmot   calor extreta per la superficie en [0, min(Lmot,zend)] [kW]
%   r.zmot   longitud on s'ha integrat Q_motlle [m]
P = out.P;  dz = P.zend/P.Nz;  eta = out.eta;
Ts = P.Tl - P.dTreg;  Tc = P.Tl - P.dTreg/2;
jm = round(P.Lmot/dz) + 1;
if jm <= P.Nz + 1
    T = out.T(:,jm);  R = out.R(jm);
    i = find(T <= Tc, 1);
    if isempty(i), r.shell = 0; elseif i == 1, r.shell = R*1e3;
    else
        e = eta(i-1) + (T(i-1)-Tc)/(T(i-1)-T(i))*(eta(i)-eta(i-1));
        r.shell = (1-e)*R*1e3;
    end
else
    r.shell = NaN;  jm = P.Nz + 1;
end
r.zmot = out.z(jm);
q = out.q(:);  q(1) = 0;
r.Qmot = sum(q(2:jm).*2*pi.*out.R(2:jm))*dz/1e3;      % mateixa quadratura que casting_post
Tax = out.T(1,:);
j = find(Tax <= Ts, 1);
if isempty(j), r.zS = NaN;
elseif j == 1, r.zS = 0;
else, r.zS = out.z(j-1) + (Tax(j-1)-Ts)/(Tax(j-1)-Tax(j))*dz;
end
end
