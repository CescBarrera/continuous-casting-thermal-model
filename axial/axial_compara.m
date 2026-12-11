function c = axial_compara(red, full)
%AXIAL_COMPARA  Indicadors reduit vs complet (mateixa malla, mateix R(z)).
%   c.r0, c.r1   : axial_post del reduit i del complet
%   c.dTmax      : max |T_complet - T_reduit| [K];  c.eta, c.z: on es
%   c.dfront     : desplacament d'isoterma equivalent a c.dTmax, |dT|/|grad T| [mm]
%   c.dTmold     : max |dT| a z <= min(Lmot,zend)
%   c.PeL, c.PeR : v zend/alpha i v R0/alpha (alpha del solid)
P = red.P;  N = P.Nr;  dz = P.zend/P.Nz;
c.r0 = axial_post(red);  c.r1 = axial_post(full);
dT = full.T - red.T;
[c.dTmax, ix] = max(abs(dT(:)));  [i,j] = ind2sub(size(dT), ix);
c.eta = red.eta(i);  c.z = red.z(j);  c.dTsign = sign(dT(ix));
% gradient del camp reduit al punt del maxim
T = red.T;  R = red.R(j);  de = 1/N;
if i == 1, gr = 0; elseif i == N+1, gr = (T(i,j)-T(i-1,j))/(de*R);
else, gr = (T(i+1,j)-T(i-1,j))/(2*de*R); end
if j == P.Nz+1, gz = (T(i,j)-T(i,j-1))/dz; else, gz = (T(i,j+1)-T(i,j-1))/(2*dz); end
c.grad = hypot(gr,gz);
c.dfront = c.dTmax/max(c.grad,1e-12)*1e3;
jm = min(round(P.Lmot/dz)+1, P.Nz+1);
Dm = abs(dT(:,1:jm));  [c.dTmold, ix] = max(Dm(:));  [i,j] = ind2sub(size(Dm), ix);
c.etamold = red.eta(i);  c.zmold = red.z(j);
al = P.ks/(P.rs*P.cp);
c.PeL = P.v*P.zend/al;  c.PeR = P.v*P.R0/al;
end
